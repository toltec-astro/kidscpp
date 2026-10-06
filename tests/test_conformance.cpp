#include <gtest/gtest.h>
#include <array>
#include <kids/reduction/acquisition.h>
#include <kids/reduction/sweep.h>
#include <kids/reduction/timestream.h>
#include <kids/reduction/model.h>
#include <yaml-cpp/yaml.h>

namespace kr = kids::reduction;
namespace {
kr::Matrix matrix(const YAML::Node &n) {
    kr::Matrix m(n.size(), n[0].size());
    for (Eigen::Index r = 0; r < m.rows(); ++r) {
        for (Eigen::Index c = 0; c < m.cols(); ++c) {
            m(r, c) = n[r][c].as<double>();
        }
    }
    return m;
}

void match(kr::Samples actual, kr::Samples expected) {
    ASSERT_EQ(actual.rows(), expected.rows());
    ASSERT_EQ(actual.cols(), expected.cols());
    for (Eigen::Index r = 0; r < actual.rows(); ++r) {
        for (Eigen::Index c = 0; c < actual.cols(); ++c) {
            if (std::isnan(expected(r, c))) {
                EXPECT_TRUE(std::isnan(actual(r, c)));
            } else {
                EXPECT_NEAR(actual(r, c), expected(r, c),
                            1e-12 * std::max(1.0, std::abs(expected(r, c))));
            }
        }
    }
}
kr::AcquisitionIndex acquisition_index(const YAML::Node &node) {
    kr::IndexOptions options;
    options.sample_origin = node["sample_origin"].as<kr::Index>(0);
    options.f_lo_center = node["lo_center_hz"].as<double>(100);
    options.split_resets = node["split_resets"].as<bool>(true);
    std::vector<kr::SampleRange> ranges;
    if (node["explicit_blocks"])
        for (const auto &r : node["explicit_blocks"])
            ranges.push_back({r[0].as<kr::Index>(), r[1].as<kr::Index>()});
    auto result = kr::index_sweep(node["lo_hz"].as<std::vector<double>>(), options, ranges);
    if (node["data_kind"]) {
        const auto kinds = node["data_kind"].as<std::vector<kr::Index>>();
        if (kinds.size() != static_cast<std::size_t>(result.block_table.size()))
            throw std::runtime_error("fixture kind count disagrees with block count");
        for (kr::Index b = 0; b < result.block_table.size(); ++b)
            result.block_table.data_kind(b) = kinds[b];
    }
    return result;
}
std::vector<kr::SweepExpectation> expectations(const YAML::Node &node) {
    std::vector<kr::SweepExpectation> result;
    if (node["expectations"])
        for (const auto &e : node["expectations"])
            result.push_back({e[0].as<kr::Index>(), e[1].as<kr::Index>(), e[2].as<kr::Index>()});
    return result;
}
kr::CompletionEvidence evidence(const YAML::Node &node) {
    kr::CompletionEvidence result;
    if (node["completed_through"]) result.completed_through = node["completed_through"].as<kr::Index>();
    result.last_block_complete = node["last_block_complete"].as<bool>(false);
    result.accept_sweep_heuristic = node["accept_sweep_heuristic"].as<bool>(false);
    result.sweep_completion_fraction = node["sweep_completion_fraction"].as<double>(0.9);
    return result;
}
template <typename F> void expect_error(const YAML::Node &node, F &&action) {
    try {
        action();
        FAIL() << "expected error: " << node.as<std::string>();
    } catch (const kr::Error &error) {
        constexpr std::array names{"shape", "selection", "frequency", "calibration", "normalization", "input"};
        EXPECT_EQ(std::string(names.at(static_cast<std::size_t>(error.code()))), node.as<std::string>());
    }
}
void match_optional(std::optional<kr::Index> actual, const YAML::Node &expected) {
    ASSERT_TRUE(expected.IsDefined());
    if (expected.IsNull()) EXPECT_FALSE(actual);
    else EXPECT_EQ(actual, expected.as<kr::Index>());
}
} // namespace

TEST(Conformance, AcquisitionIndexStatusAndPacketCases) {
    const auto fixture = YAML::LoadFile(KIDS_ACQUISITION_CONFORMANCE_FILE);
    ASSERT_EQ(fixture["contract"].as<std::string>(), kr::contract_version);
    ASSERT_EQ(fixture["profile"].as<std::string>(), "acquisition-index/1");
    ASSERT_GT(fixture["cases"].size(), 0);
    for (const auto &test : fixture["cases"]) {
        SCOPED_TRACE(test["id"].as<std::string>());
        const auto index = acquisition_index(test);
        const auto expected = test["expected"];
        EXPECT_EQ(index.samples.begin, expected["samples"][0].as<kr::Index>());
        EXPECT_EQ(index.samples.end, expected["samples"][1].as<kr::Index>());
        ASSERT_EQ(index.block_table.size(), expected["blocks"].size());
        ASSERT_EQ(index.probe_axis.size(), expected["probes"].size());
        EXPECT_EQ(index.chan_axis.size(), 0);
        EXPECT_TRUE((index.block_table.chan_start == 0).all());
        EXPECT_TRUE((index.block_table.chan_end == 0).all());
        for (kr::Index b = 0; b < index.block_table.size(); ++b) {
            const auto block = index.block_table[b];
            EXPECT_EQ((std::vector<kr::Index>{index.block_table.block(b), index.block_table.data_kind(b),
                        block.samples.begin, block.samples.end, block.probe_start, block.probe_end}),
                       expected["blocks"][b].as<std::vector<kr::Index>>());
        }
        for (kr::Index p = 0; p < index.probe_axis.size(); ++p) {
            const auto probe = index.probe_axis[p];
            const auto e = expected["probes"][p];
            EXPECT_EQ(probe.block, e[0].as<kr::Index>());
            EXPECT_EQ(probe.step, e[1].as<kr::Index>());
            EXPECT_EQ(probe.samples.begin, e[2].as<kr::Index>());
            EXPECT_EQ(probe.samples.end, e[3].as<kr::Index>());
            EXPECT_DOUBLE_EQ(probe.f_lo, e[4].as<double>());
            EXPECT_DOUBLE_EQ(index.probe_axis.f_sweep(p), e[5].as<double>());
            EXPECT_EQ(index.probe_axis.n_samples(p), e[6].as<kr::Index>());
        }
        const auto ex = expectations(test);
        const auto baseline = kr::inspect_acquisition(index, {}, ex);
        std::size_t covered = 0;
        for (const auto &block : baseline.blocks) covered += block.sweep_coverage.has_value();
        ASSERT_EQ(covered, expected["coverage"].size());
        for (const auto &e : expected["coverage"]) {
            const auto &block = baseline.blocks.at(e[0].as<std::size_t>());
            ASSERT_TRUE(block.sweep_coverage);
            const auto &c = *block.sweep_coverage;
            EXPECT_EQ(c.expected_samples, e[1].as<kr::Index>());
            EXPECT_EQ(c.expected_probes, e[2].as<kr::Index>());
            EXPECT_EQ(c.observed_probes, e[3].as<kr::Index>());
            EXPECT_EQ(c.short_probes, e[4].as<kr::Index>());
            EXPECT_EQ(c.absent_probes, e[5].as<kr::Index>());
            EXPECT_NEAR(c.received_fraction, e[6].as<double>(), 1e-12);
            EXPECT_EQ(c.likely_complete, e[7].as<bool>());
            EXPECT_EQ(block.expected_samples_present, e[8].as<bool>());
            EXPECT_DOUBLE_EQ(c.completion_threshold, 0.9);
        }
        if (test["packet_counts"]) {
            const auto packets = kr::inspect_packets(index, test["packet_counts"].as<std::vector<std::uint32_t>>());
            const auto e = expected["packet_check"];
            EXPECT_EQ(packets.missing_packet_ids, e["missing_packet_ids"].as<std::uint64_t>());
            EXPECT_EQ(packets.duplicates, e["duplicates"].as<kr::Index>());
            EXPECT_EQ(packets.backwards, e["backwards"].as<kr::Index>());
            ASSERT_EQ(packets.gaps.size(), e["gaps"].size());
            for (std::size_t g = 0; g < packets.gaps.size(); ++g) {
                const auto &gap = packets.gaps[g];
                const auto row = e["gaps"][g];
                EXPECT_EQ(gap.sample, row[0].as<kr::Index>());
                EXPECT_EQ(gap.probe, row[1].as<kr::Index>());
                EXPECT_EQ(gap.previous, row[2].as<std::uint32_t>());
                EXPECT_EQ(gap.current, row[3].as<std::uint32_t>());
                EXPECT_EQ(gap.missing_packet_ids, row[4].as<std::uint32_t>());
                constexpr std::array names{"missing", "duplicate", "backward"};
                EXPECT_EQ(std::string(names.at(static_cast<std::size_t>(gap.kind))), row[5].as<std::string>());
            }
        }
        for (const auto &policy : test["policies"]) {
            const auto ev = evidence(policy["input"]);
            if (policy["error"]) {
                expect_error(policy["error"], [&] { (void)kr::inspect_acquisition(index, ev, ex); });
                continue;
            }
            const auto status = kr::inspect_acquisition(index, ev, ex);
            const auto e = policy["expected"];
            match_optional(status.last_complete_block, e["last_complete_block"]);
            match_optional(status.ongoing_block, e["ongoing_block"]);
            match_optional(status.last_complete_probe, e["last_complete_probe"]);
            match_optional(status.ongoing_probe, e["ongoing_probe"]);
            EXPECT_EQ(status.completed_sample_end, e["completed_sample_end"].as<kr::Index>());
            ASSERT_EQ(status.blocks.size(), e["sources"].size());
            for (std::size_t b = 0; b < status.blocks.size(); ++b) {
                constexpr std::array sources{"unconfirmed", "next_block", "caller", "sample_coverage_heuristic"};
                EXPECT_EQ(std::string(sources.at(static_cast<std::size_t>(status.blocks[b].completion))),
                          e["sources"][b].as<std::string>());
            }
        }
        if (const auto s = test["reduction"]) {
            const auto plan = kr::prepare_sweep(index, s["channels"].as<std::vector<kr::Index>>(),
                                                s["selected_channels"].as<std::vector<kr::Index>>());
            const auto result = kr::reduce_sweep(matrix(s["i"]), matrix(s["q"]), plan,
                                                 matrix(s["tone_hz"]), test["lo_center_hz"].as<double>(100));
            const auto e = s["expected"];
            match(result.i, matrix(e["i"]));
            match(result.q, matrix(e["q"]));
            match(result.std_i.array().square().matrix(), matrix(e["variance_i"]));
            match(result.frequency_hz, matrix(e["frequency_hz"]));
            EXPECT_EQ(result.acquired, e["acquired"].as<std::vector<kr::Index>>());
            ASSERT_EQ(plan.bins.size(), e["bin_probes"].size());
            for (std::size_t b = 0; b < plan.bins.size(); ++b)
                EXPECT_EQ(plan.bins[b].probes, e["bin_probes"][b].as<std::vector<kr::Index>>());
        }
    }
    ASSERT_GT(fixture["errors"].size(), 0);
    for (const auto &test : fixture["errors"]) {
        SCOPED_TRACE(test["id"].as<std::string>());
        const auto stage = test["stage"].as<std::string>();
        expect_error(test["error"], [&] {
            const auto index = acquisition_index(test);
            if (stage == "packets") (void)kr::inspect_packets(index, test["packet_counts"].as<std::vector<std::uint32_t>>());
            else if (stage == "status") (void)kr::inspect_acquisition(index, {}, expectations(test));
            else if (stage != "index") throw std::runtime_error("unknown fixture error stage");
        });
    }
}
TEST(Conformance, IndependentSweepAndSolveCases) {
    const auto fixture = YAML::LoadFile(KIDS_CONFORMANCE_FILE);
    ASSERT_EQ(fixture["contract"].as<std::string>(), kr::contract_version);
    const auto s = fixture["sweep"], expected = s["expected"];
    auto index =
        kr::index_sweep(s["lo_hz"].as<std::vector<double>>(),
                        {s["split_resets"].as<bool>(), s["sample_origin"].as<kr::Index>()});
    ASSERT_EQ(index.probe_axis.size(), expected["probes"].size());
    for (std::size_t n = 0; n < index.probe_axis.size(); ++n) {
        const auto &p = index.probe_axis[n];
        const auto e = expected["probes"][n];
        EXPECT_EQ(p.block, e[0].as<std::size_t>());
        EXPECT_EQ(p.step, e[1].as<std::size_t>());
        EXPECT_EQ(p.samples.begin, e[2].as<kr::Index>());
        EXPECT_EQ(p.samples.end, e[3].as<kr::Index>());
        EXPECT_DOUBLE_EQ(p.f_lo, e[4].as<double>());
    }
    auto plan = kr::prepare_sweep(index, s["channels"].as<std::vector<kr::Index>>(),
                                  s["selected_channels"].as<std::vector<kr::Index>>());
    auto result = kr::reduce_sweep(matrix(s["i"]), matrix(s["q"]), plan, matrix(s["tone_hz"]),
                                   s["lo_center_hz"].as<double>());
    for (std::size_t b = 0; b < plan.bins.size(); ++b) {
        EXPECT_EQ(plan.bins[b].probes, expected["bin_probes"][b].as<std::vector<kr::Index>>());
    }
    match(result.i, matrix(expected["i"]));
    match(result.q, matrix(expected["q"]));
    match(result.frequency_hz, matrix(expected["frequency_hz"]));
    match(result.std_i.array().square().matrix(), matrix(expected["variance_i"]));
    EXPECT_EQ(result.acquired, expected["acquired"].as<std::vector<kr::Index>>());
    const auto t = fixture["solve"], e = t["expected"];
    kr::Calibration cal;
    cal.model = kr::S21WithGainLinTrend::schema();
    cal.channels = t["channels"].as<std::vector<kr::Index>>();
    cal.parameters = matrix(t["parameters"]);
    cal.f_in_hz.resize(cal.channels.size());
    for (std::size_t n = 0; n < cal.channels.size(); ++n) {
        cal.f_in_hz(n) = t["f_in_hz"][n].as<double>();
    }
    auto solved = kr::solve_timestream(matrix(t["i"]), matrix(t["q"]),
                                       kr::prepare_calibration(cal, cal.channels),
                                       t["normalization"].as<double>());
    match(solved.x, matrix(e["x"]));
    match(solved.r, matrix(e["r"]));
    match(solved.flags.cast<double>(), matrix(e["flags"]));
}
