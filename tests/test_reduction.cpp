#include "block_data_fixture.h"
#include <complex>
#include <gtest/gtest.h>
#include <kids/reduce/sweep.h>
#include <kids/data/acquisition.h>
#include <kids/reduce/timestream.h>
#include <kids/model/gainlintrend.h>
#include <limits>

namespace kr = kids::reduce;
namespace {
kr::ModelParamsTable model_params() {
    kr::ModelParamsTable c;
    c.model = kr::S21WithGainLinTrend::schema();
    c.channels = {9, 3};
    c.f_in_hz.resize(2);
    c.f_in_hz << 101, 103;
    c.parameters.resize(2, c.model.parameters.size());
    c.parameters << 100, 2, 4, 100, 2, 1, 0, 0.5, 0.25, 2, 3, 100, 2, 8, 100, 1, 2, 3, 0.5, 0.25, 2,
        3;
    c.accumlen = 8;
    return c;
}
} // namespace

TEST(Reduction, BlockViewsBorrowCoordinatesAndEigenStorage) {
    auto index = kr::index_sweep(std::vector<double>{100, 100});
    kr::Matrix i(2, 2), q(2, 2), tones(1, 2);
    i << 1, 10, 3, 30;
    q = -i;
    tones << 7, 11;
    auto owned = fixture_data(index, i, q, {0, 1}, tones, 100);
    const auto view = owned.view();
    EXPECT_EQ(&view.index, &owned.index);
    EXPECT_EQ(view.channels.data(), owned.channels.data());
    EXPECT_EQ(view.blocks.data(), owned.blocks.data());
    EXPECT_EQ(view.i.data(), owned.i.data());
    EXPECT_EQ(view.q.data(), owned.q.data());
    EXPECT_FALSE(view.time);
    // The same computation also accepts caller-owned Eigen matrices.
    const kr::BlockView external{owned.index, owned.blocks, owned.channels,
                                 owned.samples, i, q, std::nullopt};
    const auto baseline = kr::SweepReduce{}(owned);
    EXPECT_TRUE(kr::SweepReduce{}(external).i.isApprox(baseline.i, 0));
    i(0, 0) = 5;
    const auto reduced = kr::SweepReduce{}(external);
    EXPECT_DOUBLE_EQ(reduced.i(0, 0), 4);
    EXPECT_DOUBLE_EQ(reduced.std_i(0, 0), 1);
    EXPECT_DOUBLE_EQ(kr::SweepReduce{}(owned).i(0, 0), 2);
    EXPECT_DOUBLE_EQ(owned.index.probe_axis.f_lo(0), 100);
}

TEST(Reduction, AcquisitionLifecycleIsIndependentOfCoverageAndBlockKind) {
    const std::vector<kr::SampleRange> blocks{{40, 42}, {42, 44}, {44, 46}, {46, 48}, {48, 50}};
    const std::vector<double> lo{100, 102, 100, 100, 100, 102, 100, 100, 100, 102};
    auto index = kr::index_sweep(lo, {.sample_origin = 40}, blocks);
    index.block_table.data_kind << 1, 8, 2, 8, 4;
    const std::vector<kr::SweepExpectation> expectations{{0, 2, 2}, {2, 2, 1}, {4, 2, 1}};
    auto status = kr::inspect_acquisition(index, {}, expectations);
    EXPECT_EQ(status.last_complete_block, 3);
    EXPECT_EQ(status.ongoing_block, 4);
    EXPECT_EQ(status.completed_sample_end, 48);
    EXPECT_EQ(status.last_complete_probe, 6);
    EXPECT_EQ(status.ongoing_probe, 7);
    EXPECT_EQ(status.blocks[0].completion, kr::CompletionSource::next_block);
    EXPECT_EQ(status.blocks[0].expected_samples_present, false); // closed despite packet shortage
    EXPECT_EQ(status.blocks[4].expected_samples_present, true); // nominally full, still unconfirmed
    auto confirmed = kr::inspect_acquisition(index, {.completed_through = 50}, expectations);
    EXPECT_EQ(confirmed.last_complete_block, 4);
    EXPECT_FALSE(confirmed.ongoing_block);
    EXPECT_FALSE(confirmed.ongoing_probe);
    EXPECT_EQ(confirmed.last_complete_probe, 7);
    EXPECT_EQ(confirmed.blocks.back().completion, kr::CompletionSource::caller);
    EXPECT_THROW((void)kr::inspect_acquisition(index, {.completed_through = 49}), kr::Error);
    EXPECT_THROW((void)kr::inspect_acquisition(index, {.completed_through = 51}), kr::Error);
    auto empty = kr::inspect_acquisition(kr::index_sweep({}));
    EXPECT_FALSE(empty.last_complete_block);
    EXPECT_FALSE(empty.ongoing_block);
}

TEST(Reduction, SweepWindowDoesNotRequireUnselectedOrOngoingSamples) {
    const std::vector<double> lo{100, 102, 100, 102, 100};
    auto index = kr::index_sweep(lo, {.sample_origin = 40});
    const std::vector<kr::Index> channels{0};
    kr::SweepReduce reduce;
    kr::Matrix i(2, 1), q(2, 1), tones(3, 1);
    i << 10, 20;
    q << 30, 40;
    tones << 1, 2, 3;
    auto out = reduce(fixture_data(index, i, q, channels, tones, 100, {}, {1}, kr::SampleRange{42, 44}));
    EXPECT_TRUE(out.i.isApprox(i, 0));
    EXPECT_TRUE(out.q.isApprox(q, 0));
    EXPECT_EQ(out.frequency_hz(0, 0), 102);
    EXPECT_EQ(out.frequency_hz(1, 0), 104);
    EXPECT_THROW((void)reduce(fixture_data(index, i, q, channels, tones, 100, {}, {1}, kr::SampleRange{43, 45})), kr::Error);
}

TEST(Reduction, SweepCompletionHeuristicAllowsDistributedPacketLoss) {
    // Ten dwells, each missing one of ten packets. No dwell has nominal coverage.
    std::vector<double> lo;
    for (int step = 0; step < 10; ++step)
        for (int repeat = 0; repeat < 9; ++repeat) lo.push_back(100 + step * 2);
    auto index = kr::index_sweep(lo);
    const std::vector<kr::SweepExpectation> expected{{0, 10, 10}};
    auto status = kr::inspect_acquisition(index, {}, expected);
    ASSERT_TRUE(status.blocks[0].sweep_coverage);
    auto coverage = *status.blocks[0].sweep_coverage;
    EXPECT_EQ(coverage.expected_samples, 100);
    EXPECT_DOUBLE_EQ(coverage.received_fraction, 0.9);
    EXPECT_EQ(coverage.short_probes, 10);
    EXPECT_TRUE(coverage.likely_complete);
    EXPECT_EQ(status.blocks[0].expected_samples_present, false);
    EXPECT_EQ(status.ongoing_block, 0); // estimate is exposed independently of acceptance
    status = kr::inspect_acquisition(index, {.accept_sweep_heuristic = true}, expected);
    EXPECT_EQ(status.last_complete_block, 0);
    EXPECT_EQ(status.blocks[0].completion, kr::CompletionSource::sample_coverage_heuristic);
    status = kr::inspect_acquisition(index, {.last_block_complete = true, .accept_sweep_heuristic = true}, expected);
    EXPECT_EQ(status.blocks[0].completion, kr::CompletionSource::caller);
    lo.pop_back();
    index = kr::index_sweep(lo);
    status = kr::inspect_acquisition(index, {.accept_sweep_heuristic = true}, expected);
    EXPECT_EQ(status.ongoing_block, 0);
    EXPECT_FALSE(status.blocks[0].sweep_coverage->likely_complete);
    EXPECT_THROW((void)kr::inspect_acquisition(index, {.sweep_completion_fraction = 0}, expected), kr::Error);
    EXPECT_THROW((void)kr::inspect_acquisition(index, {.sweep_completion_fraction = NAN}, expected), kr::Error);
    EXPECT_THROW((void)kr::inspect_acquisition(index, {},
        std::vector<kr::SweepExpectation>{{0, std::numeric_limits<kr::Index>::max(), 2}}), kr::Error);
}

TEST(Reduction, PacketContinuityIsProbeLocalWrapAwareAndDiagnostic) {
    const std::vector<double> lo{100, 100, 100, 100, 100, 100, 102, 102, 102, 102};
    const auto index = kr::index_sweep(lo, {.sample_origin = 40});
    const auto max = std::numeric_limits<std::uint32_t>::max();
    const std::vector<std::uint32_t> counters{max - 2, max - 1, max, 0, 2, 3, 1000, 1000, 999, 1001};
    auto check = kr::inspect_packets(index, counters);
    EXPECT_EQ(check.missing_packet_ids, 2);
    EXPECT_EQ(check.duplicates, 1);
    EXPECT_EQ(check.backwards, 1);
    ASSERT_EQ(check.gaps.size(), 4);
    EXPECT_EQ(check.gaps[0].sample, 44);
    EXPECT_EQ(check.gaps[0].probe, 0);
    EXPECT_EQ(check.gaps[0].kind, kr::PacketGapKind::missing);
    EXPECT_EQ(check.gaps[0].missing_packet_ids, 1);
    EXPECT_EQ(check.gaps[1].sample, 47); // 3 -> 1000 at dwell boundary is deliberately ignored
    EXPECT_EQ(check.gaps[1].kind, kr::PacketGapKind::duplicate);
    EXPECT_EQ(check.gaps[2].kind, kr::PacketGapKind::backward);
    EXPECT_THROW((void)kr::inspect_packets(index, std::span(counters).first(9)), kr::Error);
}

TEST(Reduction, MissingSamplesAndWholeDwellsKeepReceivedFrequencyIqPairs) {
    // The 102-Hz dwell is short, and the entire nominal 106-Hz dwell is absent.
    const std::vector<double> lo{100, 100, 102, 104, 104, 108, 108};
    const auto index = kr::index_sweep(lo);
    const auto status = kr::inspect_acquisition(index, {.last_block_complete = true},
                                               std::vector<kr::SweepExpectation>{{0, 5, 2}});
    EXPECT_EQ(status.blocks[0].sweep_coverage->short_probes, 1);
    EXPECT_EQ(status.blocks[0].sweep_coverage->absent_probes, 1);
    const std::vector<kr::Index> channels{0};
    kr::Matrix i(7, 1), q(7, 1), tones(1, 1);
    i << 10, 12, 20, 30, 34, 50, 54;
    q = -i;
    tones << 7;
    const auto out = kr::SweepReduce{}(fixture_data(index, i, q, channels, tones, 100));
    ASSERT_EQ(out.i.rows(), 4); // No invented point at the missing frequency.
    const std::vector<double> means{11, 20, 32, 52}, frequencies{107, 109, 111, 115};
    for (int b = 0; b < 4; ++b) {
        EXPECT_DOUBLE_EQ(out.i(b, 0), means[b]);
        EXPECT_DOUBLE_EQ(out.q(b, 0), -means[b]);
        EXPECT_DOUBLE_EQ(out.frequency_hz(b, 0), frequencies[b]);
    }
    EXPECT_EQ(out.acquired, (std::vector<kr::Index>{2, 1, 2, 2}));
}

TEST(Reduction, IndexKeepsAbsoluteSpansAndExplicitBoundaries) {
    static_assert(std::is_same_v<kr::Index, Eigen::Index>);
    static_assert(std::is_same_v<kr::IndexColumn::Scalar, Eigen::Index>);
    const std::vector<double> lo{100, 100, 102, 101, 101, 103};
    auto idx = kr::index_sweep(lo, {.sample_origin = 40});
    ASSERT_EQ(idx.block_table.size(), 2);
    ASSERT_EQ(idx.probe_axis.size(), 4);
    EXPECT_EQ(idx.block_table[0].samples, (kr::SampleRange{40, 43}));
    EXPECT_EQ(idx.probe_axis[2].samples, (kr::SampleRange{43, 45}));
    EXPECT_EQ(idx.probe_axis[2].block, 1);
    EXPECT_EQ(idx.probe_axis[2].step, 0);
    const std::vector<kr::SampleRange> blocks{{40, 42}, {42, 46}};
    auto explicit_idx = kr::index_sweep(lo, {.sample_origin = 40}, blocks);
    EXPECT_EQ(explicit_idx.block_table[1].samples, blocks[1]);
    EXPECT_EQ(explicit_idx.probe_axis[2].block, 1);
    EXPECT_TRUE(kr::index_sweep({}).block_table.empty());
    EXPECT_THROW((void)kr::index_sweep(lo, {.sample_origin = -1}), kr::Error);
    EXPECT_THROW((void)kr::index_sweep(std::vector<double>{0}), kr::Error);
    EXPECT_THROW((void)kr::index_sweep(lo, {}, blocks), kr::Error);
    auto columns = kr::index_sweep(lo, {.sample_origin = 40, .f_lo_center = 100});
    EXPECT_EQ(columns.probe_axis.n_samples.sum(), 6);
    EXPECT_DOUBLE_EQ(columns.probe_axis.f_sweep(1), 2);
    // Editing a column updates row access immediately; there is no row cache.
    columns.probe_axis.sample_end(0) = 41;
    EXPECT_EQ(columns.probe_axis[0].samples.end, 41);
    EXPECT_THROW((void)kr::validate_index(columns), kr::Error);
    columns = kr::index_sweep(lo);
    columns.probe_axis.step.resize(0);
    EXPECT_THROW((void)kr::validate_index(columns), kr::Error);
    EXPECT_THROW(
        (void)kr::SweepReduce{}(fixture_data(idx, kr::Matrix::Zero(6, 1), kr::Matrix::Zero(6, 1), {0}, kr::Matrix::Zero(2, 1), 100, {}, {-1})),
        kr::Error);
}

TEST(Reduction, ValidatedProbesAreMaximalWithinEachBlock) {
    auto index = kr::index_sweep(std::vector<double>{100, 102}, {.f_lo_center = 100});
    index.probe_axis.f_lo(1) = 100;
    index.probe_axis.f_sweep(1) = 0;
    EXPECT_THROW(kr::validate_index(index), kr::Error);
    EXPECT_THROW((void)kr::inspect_acquisition(index), kr::Error);
    EXPECT_THROW((void)kr::validate_index(index), kr::Error);
    // An explicit block boundary still separates two probes at the same LO.
    index = kr::index_sweep(std::vector<double>{100, 100}, {},
                           std::vector<kr::SampleRange>{{0, 1}, {1, 2}});
    EXPECT_NO_THROW(kr::validate_index(index));
    for (double invalid : {0.0, -1.0, std::numeric_limits<double>::quiet_NaN()}) {
        index.probe_axis.f_lo(0) = invalid;
        try {
            kr::validate_index(index);
            FAIL() << "invalid probe frequency accepted";
        } catch (const kr::Error &error) {
            EXPECT_EQ(error.code(), kr::ErrorCode::frequency);
        }
    }
}

TEST(Reduction, IdentifiedProbeOrderAndMandatoryUncertaintyPreserveChannelIdentity) {
    const std::vector<double> lo{100, 100, 102, 100};
    const std::vector<kr::Index> channels{9, 3}, selected{3, 9};
    auto idx = kr::index_sweep(lo, {.split_resets = false});
    kr::SweepReduce reduce;
    kr::Matrix i(4, 2);
    i << 1, 10, 3, 30, 5, 50, 8, 80;
    kr::Matrix q = -i, tones(1, 2);
    tones << 7, 11;
    auto out = reduce(fixture_data(idx, i, q, channels, tones, 100, selected));
    ASSERT_EQ(out.i.rows(), 3);
    EXPECT_DOUBLE_EQ(out.i(0, 0), 20);
    EXPECT_DOUBLE_EQ(out.i(0, 1), 2);
    EXPECT_DOUBLE_EQ(out.i(1, 0), 50);
    EXPECT_DOUBLE_EQ(out.i(2, 0), 80); // revisit stays separate and in order
    EXPECT_DOUBLE_EQ(out.std_i(0, 0), 10);
    EXPECT_DOUBLE_EQ(out.std_i(0, 1), 1);
    EXPECT_DOUBLE_EQ(out.std_i(1, 0), 0); // finite singleton
    EXPECT_DOUBLE_EQ(out.std_i(2, 0), 0);
    EXPECT_TRUE(out.std_q.isApprox(out.std_i, 0));
    EXPECT_EQ(out.acquired, (std::vector<kr::Index>{2, 1, 1}));
    EXPECT_EQ(out.finite_i(0, 0), 2);
    for (kr::Index p = 0; p < 3; ++p) {
        EXPECT_EQ(out.bins[p].probes, (std::vector<kr::Index>{p}));
        EXPECT_EQ(out.bins[p].spans, (std::vector<kr::SampleRange>{idx.probe_axis[p].samples}));
    }
    EXPECT_TRUE((out.index.probe_axis.f_lo == idx.probe_axis.f_lo).all());
    EXPECT_DOUBLE_EQ(out.frequency_hz(0, 0), 111);
    EXPECT_DOUBLE_EQ(out.frequency_hz(1, 1), 109);
    EXPECT_DOUBLE_EQ(out.frequency_hz(2, 0), 111);
    i(0, 1) = std::numeric_limits<double>::quiet_NaN();
    out = reduce(fixture_data(idx, i, q, channels, tones, 100, selected));
    EXPECT_TRUE(std::isnan(out.i(0, 0)));
    EXPECT_TRUE(std::isnan(out.std_i(0, 0)));
    EXPECT_EQ(out.finite_i(0, 0), 1);
    EXPECT_DOUBLE_EQ(out.q(0, 0), -20);
    EXPECT_DOUBLE_EQ(out.i(2, 0), 80); // another visit cannot absorb bad samples
    EXPECT_THROW((void)kr::SweepReduce{}(fixture_data(idx, i, q, channels, tones, 100, {3, 3})), kr::Error);
    idx.probe_axis.sample_end(0) = 1000;
    EXPECT_THROW((void)reduce(fixture_data(idx, i, q, channels, tones, 100, selected)), kr::Error);
}

TEST(Reduction, SolverMatchesIndependentComplexInverseAndChunking) {
    auto c = model_params();
    const std::vector<kr::Index> channels{3, 9};
    auto prepared = kr::TimeStreamSolver(c, channels);
    EXPECT_EQ(prepared.model_params().channels, channels);
    kr::Matrix i(7, 2), q(7, 2);
    for (int s = 0; s < 7; ++s) {
        i.row(s).setConstant(10 + s);
        q.row(s).setConstant(6 - s);
    }
    const double norm = kr::iq_normalization(12, 8);
    EXPECT_DOUBLE_EQ(norm, 1.5);
    const auto out = kr::solve_timestream(i, q, prepared, norm);
    for (int s = 0; s < 7; ++s) {
        for (int ch = 0; ch < 2; ++ch) {
            const auto p = prepared.model_params().parameters.row(ch);
            const auto df = prepared.model_params().f_in_hz(ch) - p(0);
            const auto z = (std::complex<double>{i(s, ch), q(s, ch)} / norm -
                            std::complex<double>{p(9) + df * p(7), p(10) + df * p(8)}) /
                           std::complex<double>{p(5), p(6)};
            const auto inv = std::complex<double>{1, p(4)} / z / (2 * p(2));
            EXPECT_NEAR(out.x(s, ch), inv.imag(), 1e-14);
            EXPECT_NEAR(out.r(s, ch), inv.real(), 1e-14);
            EXPECT_EQ(out.flags(s, ch), 0);
        }
    }
    kr::Matrix x(7, 2), r(7, 2);
    kr::Mask flags(7, 2);
    kr::SolveWorkspace w;
    for (int start = 0; start < 7; start += 3) {
        int n = std::min(3, 7 - start);
        kr::solve_into(i.middleRows(start, n), q.middleRows(start, n), prepared, norm,
                       x.middleRows(start, n), r.middleRows(start, n), flags.middleRows(start, n),
                       w);
    }
    EXPECT_TRUE(x.isApprox(out.x, 1e-15));
    EXPECT_TRUE(r.isApprox(out.r, 1e-15));
    EXPECT_THROW((void)kr::solve_into(i, q, prepared, norm, i, r, flags, w), kr::Error);
    EXPECT_THROW((void)kr::solve_into(w.di, w.dq, prepared, norm, w.u, w.v, flags, w), kr::Error);
    auto empty = kr::solve_timestream(kr::Matrix(0, 2), kr::Matrix(0, 2), prepared);
    EXPECT_EQ(empty.x.rows(), 0);
    EXPECT_EQ(empty.x.cols(), 2);
}

TEST(Reduction, PreservesBadModelParamsTableChannelsAndFlagsInvalidResponses) {
    auto c = model_params();
    auto p = kr::TimeStreamSolver(c, c.channels);
    kr::Matrix i(2, 2), q(2, 2);
    i.row(0) = p.coefficients().row(0);
    q.row(0) = p.coefficients().row(1);
    i.row(1).setConstant(std::numeric_limits<double>::infinity());
    q.row(1).setZero();
    auto out = kr::solve_timestream(i, q, p);
    EXPECT_TRUE(std::isnan(out.x(0, 0)));
    EXPECT_EQ(out.flags(0, 0), kr::singular_response | kr::nonfinite_output);
    EXPECT_TRUE(out.flags(1, 0) & kr::nonfinite_input);
    i.setConstant(1e300);
    q.setZero();
    out = kr::solve_timestream(i, q, p);
    EXPECT_EQ(out.flags(0, 0), kr::nonfinite_output);
    EXPECT_TRUE(std::isnan(out.x(0, 0)));
    EXPECT_THROW((void)kr::iq_normalization(1, 0), kr::Error);
    EXPECT_THROW((void)kr::TimeStreamSolver(c, std::vector<kr::Index>{77}), kr::Error);
    c.parameters(0, 2) = 0;
    p = kr::TimeStreamSolver(c, c.channels);
    EXPECT_EQ(p.flags()(0), kr::nonphysical_model | kr::unusable_model);
    i.setConstant(10);
    q.setConstant(3);
    out = kr::solve_timestream(i, q, p);
    EXPECT_EQ(out.x.cols(), 2);
    EXPECT_TRUE(out.x.col(0).array().isNaN().all());
    EXPECT_TRUE(out.x.col(1).allFinite());
    EXPECT_EQ(out.flags(0, 0), kr::invalid_model);
    EXPECT_NO_THROW((void)kr::TimeStreamSolver(c, std::vector<kr::Index>{3}));
    c.channels[1] = c.channels[0];
    EXPECT_THROW((void)kr::TimeStreamSolver(c, c.channels), kr::Error);
}

TEST(Reduction, FitQualityDoesNotDropOrInvalidateComputableChannels) {
    auto cal = model_params();
    cal.fit_flags = {256, 64};
    cal.f_out_hz = cal.f_in_hz;
    kr::Matrix i = kr::Matrix::Constant(2, 2, 10), q = kr::Matrix::Constant(2, 2, 3);
    auto good = kr::solve_timestream(i, q, kr::TimeStreamSolver(cal, cal.channels));
    cal.parameters(0, 1) = -200; // Qr is not an operand of the inverse.
    auto prepared = kr::TimeStreamSolver(cal, cal.channels);
    EXPECT_EQ(prepared.flags()(0), kr::nonphysical_model);
    EXPECT_EQ(prepared.model_params().fit_flags, cal.fit_flags);
    auto out = kr::solve_timestream(i, q, prepared);
    EXPECT_TRUE(out.x.isApprox(good.x, 0));
    EXPECT_TRUE(out.r.isApprox(good.r, 0));
    EXPECT_TRUE((out.flags.array() == 0).all());
    auto reversed = kr::TimeStreamSolver(cal, std::vector<kr::Index>{3, 9});
    EXPECT_EQ(reversed.model_params().fit_flags, (std::vector<std::uint32_t>{64, 256}));
    EXPECT_EQ(reversed.model_params().f_out_hz(1), cal.f_out_hz(0));
    cal.parameters(0, 5) = std::numeric_limits<double>::quiet_NaN();
    out = kr::solve_timestream(i, q, kr::TimeStreamSolver(cal, cal.channels));
    EXPECT_TRUE(out.x.col(0).array().isNaN().all());
    EXPECT_TRUE(out.x.col(1).allFinite());
    EXPECT_EQ(out.flags(0, 0), kr::invalid_model);
}

TEST(Reduction, SignalViewsBorrowArraysAndValidateCoordinateShapes) {
    kr::Matrix i(2, 1), q(2, 1), frequency(2, 1);
    i << 3, 5;
    q << 4, 12;
    frequency << 100, 102;
    kr::SweepView sweep{i, q, frequency};
    kr::TimestreamView stream{i, q};
    EXPECT_EQ(sweep.I().data(), i.data());
    EXPECT_EQ(stream.Q().data(), q.data());
    kr::Matrix amplitude = sweep.amplitude();
    EXPECT_DOUBLE_EQ(amplitude(0, 0), 5);
    EXPECT_DOUBLE_EQ(amplitude(1, 0), 13);
    q(0, 0) = 0;
    EXPECT_DOUBLE_EQ(stream.amplitude()(0, 0), 3);
    kr::Matrix wrong(1, 1);
    EXPECT_THROW((kr::SweepView{i, q, wrong}), kr::Error);
    EXPECT_THROW((kr::TimestreamView{i, wrong}), kr::Error);
}
