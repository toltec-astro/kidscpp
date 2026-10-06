// Measurement consumer of installed production operations, not a second fitter.
#include <kids/reduce/workflow.h>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>

int main(int argc, char **argv) {
    if (argc != 5) return 2; // input, ECSV output, timing JSON, channel workers
    try {
        using Clock = std::chrono::steady_clock;
        namespace kr = kids::reduce;
        std::map<std::string, double> seconds;
        auto start = Clock::now(), checkpoint = start;
        auto record = [&](const char *name) {
            const auto now = Clock::now();
            seconds[name] = std::chrono::duration<double>(now - checkpoint).count();
            checkpoint = now;
        };
        const auto threads = std::stoi(argv[4]);
        kr::Execution execution{threads == 1 ? "seq" : "thr", threads};
        kids::io::ToltecReader input(argv[1]);
        const auto &info = input.info();
        record("open_metadata");
        const auto snapshot = kr::BlockIdentify({.completion = {.last_block_complete = true}})(input);
        if (!snapshot.status.last_complete_block) throw std::runtime_error("no completed block");
        const auto block = *snapshot.status.last_complete_block;
        const auto &index = snapshot.index;
        const auto window = index.block_table[block].samples;
        const Eigen::Map<const kr::Matrix> tones(index.chan_axis.f_tone.data(),
                                                index.block_table.size(), info.channels.size());
        record("identify");
        const auto samples = input.read(window);
        record("read_iq_time");
        const auto sweep = kr::SweepReduce({.blocks = {block}})(
            samples.i, samples.q, index, info.channels, tones, info.lo_center_hz, window);
        record("sweep_reduce");
        auto fitted = kr::SweepFitter({}, execution)(sweep);
        fitted.model_params.accumlen = info.accumlen;
        fitted.model_params.source = info.source;
        record("fit");
        kr::DataProdOutput({.output = argv[2]})(info, fitted, {}, snapshot.status, index);
        record("output");
        seconds["total_in_main"] = std::chrono::duration<double>(checkpoint - start).count();
        std::ofstream report(argv[3]);
        report << std::setprecision(17) << "{\"channels\":" << info.channels.size()
               << ",\"samples\":" << window.size() << ",\"block\":" << block
               << ",\"threads\":" << threads << ",\"seconds\":{";
        bool first = true;
        for (const auto &[name, value] : seconds) {
            if (!first) report << ',';
            first = false;
            report << '"' << name << "\":" << value;
        }
        report << "}}\n";
        if (!report) throw std::runtime_error("unable to write timing report");
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
