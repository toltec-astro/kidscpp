// Non-hardware integration: use the controller's actual report, repeater and
// header classes. Controller scheduling and DAC/LUT upload are not emulated.
#include <ToltecTuneReport.h>
#include <ToltecModelWire.h>
#include <ToltecModelHeader.h>
#include <array>
#include <iostream>

struct Payload {
    ToltecModelWire wire;
    std::vector<char *> names;
    std::vector<std::vector<double>> storage;
    std::vector<double *> columns;
    explicit Payload(const ToltecTuneReport &report) {
        std::array<char, 8000> packet{};
        ToltecModelWire{report.labels, report.model_schema}.encode(packet.data(), packet.size());
        wire = ToltecModelWire::decode(packet.data(), packet.size(), report.num_cols);
        if (wire.names != report.labels || wire.schema != report.model_schema)
            throw std::runtime_error("repeater changed model layout");
        storage.resize(report.num_cols, std::vector<double>(report.num_rows));
        for (int c = 0; c < report.num_cols; ++c) {
            names.push_back(wire.names[c].data());
            for (int r = 0; r < report.num_rows; ++r) storage[c][r] = report.data[r][c];
            columns.push_back(storage[c].data());
        }
    }
};

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: model_roundtrip ACQUISITION PREVIOUS_REPORT FIRST_SWEEP_REPORT\n";
        return 2;
    }
    try {
        netCDF::NcFile file(argv[1], netCDF::NcFile::write);
        const auto tones = file.getDim("toneFreqLen"), blocks = file.getDim("numSweeps");
        int roach;
        file.getVar("Header.Toltec.RoachIndex").getVar(&roach);
        ToltecTuneReport previous, first;
        previous.read(argv[2], tones.getSize(), roach);
        first.read(argv[3], tones.getSize(), roach);
        Payload old_model(previous), new_model(first);
        try { file.redef(); } catch (const netCDF::exceptions::NcInDefineMode &) {}
        ToltecModelHeader header;
        header.create(file, blocks, tones, previous.num_cols, previous.num_rows,
                      old_model.names.data(), old_model.columns.data());
        // The current controller prepopulates reserved slots at open, then
        // replaces slot 1 on exec_update. Contents do not identify a new block.
        for (std::size_t slot = 0; slot < blocks.getSize(); ++slot)
            header.write(file, slot, previous.num_cols, previous.num_rows,
                         old_model.names.data(), old_model.columns.data(), old_model.wire.schema.c_str());
        header.write(file, 1, first.num_cols, first.num_rows,
                     new_model.names.data(), new_model.columns.data(), new_model.wire.schema.c_str());
        file.sync();
        for (int slot = 0; slot < 2; ++slot) {
            const auto &expected = slot ? new_model : old_model;
            auto variable = file.getVar("Header.Toltec.ModelParams");
            for (std::size_t c = 0; c < expected.storage.size(); ++c) {
                std::vector<double> restored(tones.getSize());
                variable.getVar({static_cast<std::size_t>(slot), c, 0}, {1, 1, tones.getSize()}, restored.data());
                for (std::size_t r = 0; r < restored.size(); ++r)
                    if (restored[r] != expected.storage[c][r] &&
                        !(std::isnan(restored[r]) && std::isnan(expected.storage[c][r])))
                        throw std::runtime_error("model header changed numeric values");
            }
        }
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
