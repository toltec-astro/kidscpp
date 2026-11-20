#include <complex>
#include <cstdlib>
#include <csv_parser/parser.hpp>
#include <fstream>
#include <gtest/gtest.h>
#include <kids/reduce/workflow.h>
#include <netcdf.h>
#include <random>
#include <source_location>
#include <tula/ecsv/table.h>
#include <yaml-cpp/yaml.h>

namespace kr = kids::reduce;
namespace ki = kids::io;
namespace kw = kids::reduce;
namespace {
template <typename F> void expect_error(kr::ErrorCode code, F action) {
    try {
        action();
        FAIL() << "expected a reduction error";
    } catch (const kr::Error &error) {
        EXPECT_EQ(error.code(), code) << error.what();
    }
}
void nc(int status, const std::source_location &where=std::source_location::current()) {
    if (status != NC_NOERR) {
        throw std::runtime_error(std::to_string(where.line())+": "+nc_strerror(status));
    }
}
struct File {
    int id{-1};
    ~File() {
        if (id >= 0) {
            nc_close(id);
        }
    }
    int var(const char *name) const {
        int v;
        nc(nc_inq_varid(id, name, &v));
        return v;
    }
    std::vector<double> values(const char *name, std::size_t count) const {
        std::vector<double> out(count);
        nc(nc_get_var_double(id, var(name), out.data()));
        return out;
    }
    std::vector<double> axis(const char *group, const char *name, std::size_t count) const {
        int g, v;
        nc(nc_inq_grp_full_ncid(id, group, &g));
        nc(nc_inq_varid(g, name, &v));
        std::vector<double> out(count);
        nc(nc_get_var_double(g, v, out.data()));
        return out;
    }
};
// Encode the same ECSV header used by the standalone model report.
void model_header(const File &f, int block, double accumlen,
                  kr::ModelSchema schema=kr::S21WithGainLinTrend::schema()) {
    YAML::Node header;
    header["delimiter"]=" ";
    header["meta"]["schema"]="kids.fit/1";
    header["meta"]["Header.Toltec.AccumLen"]=accumlen;
    header["meta"]["model_schema"]["name"]=schema.name;
    header["meta"]["model_schema"]["version"]=schema.version;
    std::vector<std::string> names{"chan", "f_in"};
    header["datatype"].push_back(tula::ecsv::make_column_node<std::int64_t>("chan"));
    auto input=tula::ecsv::make_column_node<double>("f_in"); input["unit"]="Hz";
    header["datatype"].push_back(input);
    for (const auto &p:schema.parameters) {
        YAML::Node parameter; parameter["name"]=p.name; parameter["unit"]=p.unit;
        header["meta"]["model_schema"]["parameters"].push_back(parameter);
        auto col=tula::ecsv::make_column_node<double>(p.name);
        if (!p.unit.empty()) col["unit"]=p.unit;
        header["datatype"].push_back(col); names.push_back(p.name);
    }
    for (const auto *name:{"f_out","flag"}) {
        auto col=tula::ecsv::make_column_node<double>(name);
        if (std::string(name)=="f_out") col["unit"]="Hz";
        header["datatype"].push_back(col); names.push_back(name);
    }
    std::ostringstream text;
    tula::ecsv::spec::dump_yaml_header(text,header);
    for (std::size_t i=0;i<names.size();++i) text<<(i?" ":"")<<names[i];
    text<<'\n';
    const auto encoded=text.str(), attr="ecsv_header_"+std::to_string(block);
    nc(nc_put_att_text(f.id,f.var("Header.Toltec.ModelParams"),attr.c_str(),encoded.size(),encoded.data()));
}
struct ReductionIO : testing::Test {
    std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                ("kidscpp-test-" + std::to_string(std::random_device{}()));
    void SetUp() override { ASSERT_TRUE(std::filesystem::create_directory(dir)); }
    void TearDown() override { std::filesystem::remove_all(dir); }
    std::filesystem::path raw(int kind = 1, bool packed = false, bool optional_tones = true,
                              int nsamples = 7, bool packet_time = false, bool model_only = false) {
        auto path = dir / (model_only ? "input_kids_model_stub.nc" : "input.nc");
        File f;
        nc(nc_create(path.c_str(), NC_NETCDF4 | NC_NOCLOBBER, &f.id));
        auto dim = [&](const char *name, std::size_t n) {
            int d;
            nc(nc_def_dim(f.id, name, n, &d));
            return d;
        };
        int sample = dim("sample", nsamples), channel = dim("channel", 2), block = dim("block", 2);
        int param = dim("param", 15), name = dim("name", 16), time = dim("time_field", packet_time ? 6 : 2);
        auto var = [&](const char *name, nc_type type, std::initializer_list<int> dims) {
            int v;
            nc(nc_def_var(f.id, name, type, dims.size(), dims.begin(), &v));
            return v;
        };
        auto scalar = [&](const char *name, double value) {
            int v = var(name, NC_DOUBLE, {});
            nc(nc_put_var_double(f.id, v, &value));
        };
        scalar("Header.Toltec.ObsType", kind);
        scalar("Header.Toltec.RoachIndex", 8);
        scalar("Header.Toltec.ObsNum", 42);
        scalar("Header.Toltec.SubObsNum", 0);
        scalar("Header.Toltec.ScanNum", 1);
        scalar("Header.Toltec.LoCenterFreq", 100);
        scalar("Header.Toltec.AccumLen", 12);
        scalar("Header.Toltec.SampleFreq", 488);
        scalar("Header.Toltec.NumSweepSteps", 2);
        scalar("Header.Toltec.NumSamplesPerSweepStep", 2);
        int iv = var(model_only ? "unused_i" : "Data.Toltec.Is", NC_DOUBLE, {sample, channel});
        int qv = var(model_only ? "unused_q" : "Data.Toltec.Qs", NC_DOUBLE, {sample, channel});
        std::vector<double> i(2 * nsamples), q(2 * nsamples), ts((packet_time ? 6 : 2) * nsamples);
        for (int k = 0; k < 2 * nsamples; ++k) {
            i[k] = k + 1;
            q[k] = 3;
        }
        for (std::size_t k = 0; k < ts.size(); ++k) ts[k] = 1000 + k;
        if (packed) {
            double scale = 2, fill = -999;
            nc(nc_put_att_double(f.id, iv, "scale_factor", NC_DOUBLE, 1, &scale));
            nc(nc_put_att_double(f.id, iv, "_FillValue", NC_DOUBLE, 1, &fill));
            i[0] = fill;
        }
        nc(nc_put_var_double(f.id, iv, i.data()));
        nc(nc_put_var_double(f.id, qv, q.data()));
        nc(nc_put_var_double(f.id, var("Data.Toltec.Ts", packet_time ? NC_INT : NC_DOUBLE, {sample, time}), ts.data()));
        const double tones[]{7, 11, 8, 12};
        std::vector<double> lo(nsamples);
        for (int s = 0; s < nsamples; ++s) lo[s] = 100 + (s % 4 >= 2 ? 2 : 0);
        if (nsamples == 7) lo = {100, 100, 102, 102, 100, 101, 101};
        nc(nc_put_var_double(f.id, var("Data.Toltec.LoFreq", NC_DOUBLE, {sample}), lo.data()));
        nc(nc_put_var_double(f.id,
                             var("Header.Toltec.ToneFreq", NC_DOUBLE,
                                 {kind < 2 ? dim("tone_block", 1) : block, channel}),
                             tones));
        int tone_dim;
        nc(nc_inq_dimid(f.id, kind < 2 ? "tone_block" : "block", &tone_dim));
        const double amp[]{0.1, 0.2, 0.3, 0.4}, mask[]{1, 0, 0, 1}, phase[]{0, 1, 2, 3};
        if (optional_tones) {
            nc(nc_put_var_double(f.id, var("Header.Toltec.ToneAmp", NC_DOUBLE, {tone_dim, channel}),
                                 amp));
            nc(nc_put_var_double(
                f.id, var("Header.Toltec.ToneMask", NC_DOUBLE, {tone_dim, channel}), mask));
        }
        nc(nc_put_var_double(f.id, var("Header.Toltec.TonePhase", NC_DOUBLE, {tone_dim, channel}),
                             phase));
        std::vector<std::string> fields{"f_in"};
        for (auto name : kr::S21WithGainLinTrend::parameter_names) {
            fields.emplace_back(name);
        }
        fields.emplace_back("f_out");
        fields.emplace_back("flag");
        fields.emplace_back("chan");
        std::vector<char> names(15 * 16, 0);
        for (int p = 0; p < 15; ++p) {
            std::copy(fields[p].begin(), fields[p].end(), names.begin() + 16 * p);
        }
        nc(nc_put_var_text(f.id, var("Header.Toltec.ModelParamsHeader", NC_CHAR, {param, name}),
                           names.data()));
        const double params[]{101, 100, 2, 4, 100, 2, 1, 0, 0, 0, 0, 0, 0, 0};
        std::vector<double> values(2 * 15 * 2);
        for (int b = 0; b < 2; ++b) {
            for (int p = 0; p < 15; ++p) {
                for (int c = 0; c < 2; ++c) {
                    values[(b * 15 + p) * 2 + c] = p == 12 ? 100 + tones[b * 2 + c]
                                                                  : p == 13 ? b * 256 : p == 14 ? c : params[p];
                }
            }
        }
        nc(nc_put_var_double(f.id,
                             var("Header.Toltec.ModelParams", NC_DOUBLE, {block, param, channel}),
                             values.data()));
        if (model_only)
            for (const auto *name:{"Master","TargSweepObsNum","TargSweepSubObsNum","TargSweepScanNum","DriveAtten","SenseAtten"})
                scalar((std::string("Header.Toltec.")+name).c_str(),1);
        model_header(f, 0, 8);
        model_header(f, 1, 8);
        return path;
    }
    std::filesystem::path synthetic_tune() {
        constexpr int steps = 161, repeats = 3, count = 2 * steps * repeats;
        auto path = raw(4, false, true, count);
        File f;
        nc(nc_open(path.c_str(), NC_WRITE, &f.id));
        double center = 500e6, nsteps = steps, nrepeats = repeats;
        nc(nc_put_var_double(f.id, f.var("Header.Toltec.LoCenterFreq"), &center));
        nc(nc_put_var_double(f.id, f.var("Header.Toltec.NumSweepSteps"), &nsteps));
        nc(nc_put_var_double(f.id, f.var("Header.Toltec.NumSamplesPerSweepStep"), &nrepeats));
        std::vector<double> lo(count), i(2 * count), q(2 * count);
        for (int s = 0; s < count; ++s) {
            const int b = s / (steps * repeats), k = s / repeats % steps;
            lo[s] = center + (k - 80) * 1500;
            for (int c = 0; c < 2; ++c) {
                const double fp = center + 7 + 4 * c + b, fr = fp + (b ? 4321 : -3210);
                auto y = std::complex<double>(1.2e7, -2.5e7) /
                         std::complex<double>(1, 2 * 13500 * (lo[s] + 7 + 4 * c + b - fr) / fr);
                y += std::complex<double>(3e7, 2e7) +
                     (lo[s] - center) * std::complex<double>(12, -18);
                // Channel 1 is a failed detector. Its identity and input tone
                // must survive fitting, including the acquisition report.
                i[2 * s + c] = c ? 0 : y.real() + (s % 3 - 1);
                q[2 * s + c] = c ? 0 : y.imag() + 2 * (s % 3 - 1);
            }
        }
        nc(nc_put_var_double(f.id, f.var("Data.Toltec.LoFreq"), lo.data()));
        nc(nc_put_var_double(f.id, f.var("Data.Toltec.Is"), i.data()));
        nc(nc_put_var_double(f.id, f.var("Data.Toltec.Qs"), q.data()));
        return path;
    }
    std::filesystem::path ecsv(bool ids = true, bool bad_fits = false) {
        auto path = dir / "cal.ecsv";
        std::ofstream out(path);
        out << "# %ECSV 1.0\n# ---\n# datatype:\n";
        if (ids) {
            out << "# - {name: channel_id, datatype: int64}\n";
        }
        out << "# - {name: f_in, datatype: float64, unit: Hz}\n";
        for (auto name : kr::S21WithGainLinTrend::parameter_names) {
            out << "# - {name: " << name << ", datatype: float64}\n";
        }
        if (bad_fits)
            out << "# - {name: flag, datatype: float64}\n# - {name: f_out, datatype: "
                   "float64, unit: Hz}\n";
        out << "# meta: !!omap\n# - {Header.Toltec.AccumLen: 8}\n";
        if (ids) {
            out << "channel_id ";
        }
        out << "f_in fp Qr Qc fr A normI normQ slopeI slopeQ interceptI interceptQ";
        if (bad_fits) out << " flag f_out";
        out << '\n';
        for (int c : {1, 0}) {
            if (ids) {
                out << c << ' ';
            }
            if (bad_fits)
                out << (c == 1 ? "101 100 -2 4 100 2 1 0 0 0 0 0 256 111\n"
                               : "101 100 2 4 100 2 nan 0 0 0 0 0 512 107\n");
            else out << "101 100 2 4 100 2 1 0 0 0 0 0\n";
        }
        return path;
    }
};
} // namespace

TEST_F(ReductionIO, ReaderSelectionPackingAndBlockModelParams) {
    ki::ToltecAcquisition input(raw(1, true));
    const auto index = kr::BlockIdentify{}(input).index();
    auto cal = input.model_params_table(index, 0);
    EXPECT_EQ(cal.block, 0);
    EXPECT_THROW((void)input.model_params_table(index, 1), kr::Error);
    const auto override = input.model_params_table(index, 0, 1);
    EXPECT_EQ(override.block, 0);
    EXPECT_EQ(override.fit_flags, (std::vector<std::uint32_t>{256, 256}));
    EXPECT_EQ(cal.accumlen, 8);
    EXPECT_DOUBLE_EQ(cal.f_in_hz(0), 101);
    auto samples = input.read({0, 3}, std::vector<kr::Index>{1, 0});
    EXPECT_DOUBLE_EQ(samples.i(0, 0), 4);
    EXPECT_TRUE(std::isnan(samples.i(0, 1)));
    EXPECT_DOUBLE_EQ(samples.time(0, 0), 1000);
    EXPECT_THROW((void)input.read({0, 8}), kr::Error);
    EXPECT_THROW((void)input.read_model_params_header(2), kr::Error);
    auto c = ki::read_model_params_ecsv(ecsv());
    EXPECT_EQ(c.channels, (std::vector<kr::Index>{1, 0}));
    EXPECT_EQ(c.accumlen, 8);
    EXPECT_THROW((void)ki::read_model_params_ecsv(ecsv(false)), kr::Error);
    EXPECT_NO_THROW(
        (void)ki::read_model_params_ecsv(dir / "cal.ecsv", std::vector<kr::Index>{0, 1}));
}

TEST_F(ReductionIO, CoordinatesMustShareTheAcquisitionDimension) {
    // Equal lengths do not establish coordinate identity. This also catches
    // Ts accidentally interpreted as packet counters from an unrelated axis.
    for (const auto *name : {"Data.Toltec.LoFreq", "Data.Toltec.SampleType", "Data.Toltec.Ts"}) {
        SCOPED_TRACE(name);
        const auto path = raw(4, false, true, 7, true);
        {
            File file;
            nc(nc_open(path.c_str(), NC_WRITE, &file.id));
            const bool type = std::string_view(name) == "Data.Toltec.SampleType";
            const bool time = std::string_view(name) == "Data.Toltec.Ts";
            if (!type) nc(nc_rename_var(file.id, file.var(name), "unrelated_original"));
            int dims[2], v;
            nc(nc_def_dim(file.id, "unrelated_sample", 7, &dims[0]));
            nc(nc_inq_dimid(file.id, "time_field", &dims[1]));
            nc(nc_def_var(file.id, name, NC_INT, time ? 2 : 1, dims, &v));
            std::vector<int> values(time ? 42 : 7, type ? 1 : 100);
            nc(nc_put_var_int(file.id, v, values.data()));
        }
        expect_error(kr::ErrorCode::shape, [&] {
            ki::ToltecAcquisition reader(path);
            (void)reader.status(reader.sample_index());
        });
        std::filesystem::remove(path);
    }
}

TEST_F(ReductionIO, MissingLoFallbackIsOnlyForObservedTimestreams) {
    const auto path = raw(1);
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        nc(nc_rename_var(file.id, file.var("Data.Toltec.LoFreq"), "unused_lo"));
    }
    {
        ki::ToltecAcquisition reader(path);
        const auto index = reader.sample_index();
        ASSERT_EQ(index.probe_axis.size(), 1);
        EXPECT_EQ(index.probe_axis.f_lo(0), 100);
        EXPECT_EQ(index.block_table.data_kind(0), 8);
    }
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        int sample, type;
        nc(nc_inq_dimid(file.id, "sample", &sample));
        nc(nc_def_var(file.id, "Data.Toltec.SampleType", NC_INT, 1, &sample, &type));
        const int types[]{0, 0, 1, 1, 1, 1, 1};
        nc(nc_put_var_int(file.id, type, types));
    }
    expect_error(kr::ErrorCode::frequency, [&] {
        ki::ToltecAcquisition reader(path);
        (void)reader.sample_index();
    });
}

TEST_F(ReductionIO, InspectionKeepsTypeBoundariesAxesAndPacketChecksTogether) {
    const auto path = raw(4, false, true, 8, true);
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        const double lo[]{100, 100, 102, 102, 102, 102, 104, 104};
        nc(nc_put_var_double(file.id, file.var("Data.Toltec.LoFreq"), lo));
        int sample, type;
        nc(nc_inq_dimid(file.id, "sample", &sample));
        nc(nc_def_var(file.id, "Data.Toltec.SampleType", NC_INT, 1, &sample, &type));
        const int types[]{1, 1, 1, 1, 2, 2, 2, 2};
        nc(nc_put_var_int(file.id, type, types));
        const std::size_t start[]{0, 3}, count[]{8, 1};
        const int counters[]{10, 11, 20, 21, 200, 201, 300, 301};
        nc(nc_put_vara_int(file.id, file.var("Data.Toltec.Ts"), start, count, counters));
    }
    ki::ToltecAcquisition reader(path);
    const auto acquisition = reader.identify_index({.indexing = {.split_resets = false}});
    const auto &index = acquisition;
    const auto &status = acquisition.status;
    ASSERT_EQ(index.block_table.size(), 2);
    ASSERT_EQ(index.probe_axis.size(), 4);
    EXPECT_TRUE((index.block_table.data_kind == 4).all());
    EXPECT_EQ(index.block_table[0].samples, (kr::SampleRange{0, 4}));
    EXPECT_EQ(index.block_table[1].samples, (kr::SampleRange{4, 8}));
    EXPECT_EQ(index.probe_axis.step(2), 0);
    EXPECT_EQ(index.probe_axis.f_lo(1), index.probe_axis.f_lo(2));
    ASSERT_EQ(index.chan_axis.size(), 4);
    EXPECT_EQ(index.chan_axis.f_tone(0), 7);
    EXPECT_EQ(index.chan_axis.f_tone(2), 8);
    EXPECT_EQ(status.last_complete_block, 0);
    EXPECT_EQ(status.ongoing_block, 1);
    ASSERT_TRUE(status.packet_check);
    EXPECT_TRUE(status.packet_check->gaps.empty()); // pause at a same-LO block boundary
    EXPECT_EQ(status.blocks[1].expected_samples_present, true);
    const auto confirmed = reader.identify_index({.completion = {.last_block_complete = true}});
    EXPECT_EQ(confirmed.status.last_complete_block, 1);
    EXPECT_FALSE(confirmed.status.ongoing_block);
    // Explicit boundaries intentionally override raw-type boundaries when the
    // canonical kinds match. Diagnostics use that same overridden partition.
    const auto merged = reader.identify_index({.explicit_blocks = {{0, 8}}, .include_channel_axis = false});
    ASSERT_EQ(merged.block_table.size(), 1);
    EXPECT_EQ(merged.probe_axis.size(), 3);
    EXPECT_EQ(merged.status.packet_check->missing_packet_ids, 178);
    EXPECT_EQ(merged.status.blocks[0].sweep_coverage->received_fraction, 2);
    expect_error(kr::ErrorCode::selection, [&] {
        (void)reader.identify_index({.tone_block = 0, .include_channel_axis = false});
    });
}

TEST_F(ReductionIO, RawSampleKindsAndUnknownValuesAreCheckedAcrossObsTypes) {
    for (int obs = 0; obs <= 4; ++obs) {
        SCOPED_TRACE(obs);
        const auto path = raw(obs, false, true, 4);
        {
            File file;
            nc(nc_open(path.c_str(), NC_WRITE, &file.id));
            int sample, type;
            nc(nc_inq_dimid(file.id, "sample", &sample));
            nc(nc_def_var(file.id, "Data.Toltec.SampleType", NC_DOUBLE, 1, &sample, &type));
            const double types[]{0, 1, 2, 2};
            nc(nc_put_var_double(file.id, type, types));
        }
        {
            ki::ToltecAcquisition reader(path);
            const auto acquisition = reader.identify_index({.include_channel_axis = false});
            const auto &index = acquisition;
            ASSERT_EQ(index.block_table.size(), 3);
            EXPECT_EQ(index.block_table.data_kind(0), 8);
            EXPECT_EQ(index.block_table.data_kind(1), obs < 2 ? 7 : 1 << (obs - 2));
            EXPECT_EQ(index.block_table.data_kind(2), 4);
            EXPECT_EQ(index.chan_axis.size(), 0);
            EXPECT_FALSE(acquisition.status.blocks[0].sweep_coverage);
            ASSERT_TRUE(acquisition.status.blocks[1].sweep_coverage);
            EXPECT_EQ(acquisition.status.blocks[1].sweep_coverage->expected_samples, 4);
            expect_error(kr::ErrorCode::selection, [&] {
                (void)reader.identify_index({.explicit_blocks = {{0, 4}}, .include_channel_axis = false});
            });
        }
        for (double invalid : {3.0, NC_FILL_DOUBLE, std::numeric_limits<double>::quiet_NaN()}) {
            {
                File file;
                nc(nc_open(path.c_str(), NC_WRITE, &file.id));
                const std::size_t start = 1;
                nc(nc_put_var1_double(file.id, file.var("Data.Toltec.SampleType"), &start, &invalid));
            }
            expect_error(kr::ErrorCode::input, [&] {
                ki::ToltecAcquisition reader(path);
                (void)reader.identify_index({.include_channel_axis = false});
            });
        }
        std::filesystem::remove(path);
    }
}

TEST_F(ReductionIO, LatestSweepSelectionCanPrecedeACompletedTimestream) {
    const auto path = raw(4, false, true, 8);
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        int sample, type;
        nc(nc_inq_dimid(file.id, "sample", &sample));
        nc(nc_def_var(file.id, "Data.Toltec.SampleType", NC_INT, 1, &sample, &type));
        const int types[]{1, 1, 1, 1, 0, 0, 0, 0};
        nc(nc_put_var_int(file.id, type, types));
    }
    for (bool all : {false, true}) {
        kw::SweepConfig job;
        job.sweep.input = path;
        job.output = dir / (all ? "all-sweeps.nc" : "latest-sweep.nc");
        job.sweep.all_blocks = all;
        EXPECT_EQ(kw::run(job).samples, 4);
        File out;
        nc(nc_open(job.output.c_str(), NC_NOWRITE, &out.id));
        EXPECT_EQ(out.values("bin_block", 2), (std::vector<double>{0, 0}));
        EXPECT_EQ(out.axis("/blocks/index", "data_kind", 2), (std::vector<double>{4, 8}));
        EXPECT_EQ(out.values("chan", 2), (std::vector<double>{0, 1}));
        job.output = dir / "non-sweep.nc";
        job.sweep.all_blocks = false;
        job.sweep.blocks = {1};
        expect_error(kr::ErrorCode::selection, [&] { (void)kw::run(job); });
        EXPECT_FALSE(std::filesystem::exists(job.output));
    }
}

TEST_F(ReductionIO, StreamingProductMatchesComplexOracleAndGrppiBackends) {
    kw::SolveConfig job;
    job.input = raw();
    job.model_params_block = 0;
    job.samples = kr::SampleRange{1, 7};
    job.channels = {1, 0};
    job.execution.chunk_samples = 2;
    job.output = dir / "seq.nc";
    auto report = kw::run(job);
    EXPECT_EQ(report.samples, 6);
    EXPECT_EQ(report.channels, 2);
    File output;
    nc(nc_open(job.output.c_str(), NC_NOWRITE, &output.id));
    auto x = output.values("x", 12), r = output.values("r", 12), flags = output.values("flags", 12);
    EXPECT_EQ(output.values("sample_index", 6), (std::vector<double>{1, 2, 3, 4, 5, 6}));
    EXPECT_EQ(output.values("chan", 2), (std::vector<double>{1, 0}));
    EXPECT_EQ(output.values("time_values", 12).front(), 1002);
    for (int row = 0; row < 6; ++row) {
        for (int col = 0; col < 2; ++col) {
            double i = 2 * (row + 1) + (col == 0 ? 2 : 1);
            auto inv = std::complex<double>{1, 2} / (std::complex<double>{i, 3} / 1.5) / 8.0;
            EXPECT_NEAR(x[row * 2 + col], inv.imag(), 1e-14);
            EXPECT_NEAR(r[row * 2 + col], inv.real(), 1e-14);
            EXPECT_EQ(flags[row * 2 + col], 0);
        }
    }
    EXPECT_THROW((void)kw::run(job), kr::Error);
    for (auto mode : {"thr", "omp"}) {
        job.output = dir / (std::string(mode) + ".nc");
        job.execution = {mode, 2, 2};
        // An unavailable optional backend must report an explicit error.
        try {
            (void)kw::run(job);
        } catch (const kr::Error &e) {
            if (std::string(e.what()).find("not compiled in") != std::string::npos) {
                continue;
            }
            throw;
        }
        File other;
        nc(nc_open(job.output.c_str(), NC_NOWRITE, &other.id));
        EXPECT_EQ(other.values("x", 12), x);
        EXPECT_EQ(other.values("r", 12), r);
    }
    job.output = dir / "ecsv.nc";
    job.model_params_block.reset();
    job.model_params_file = ecsv();
    job.execution = {};
    (void)kw::run(job);
    File other;
    nc(nc_open(job.output.c_str(), NC_NOWRITE, &other.id));
    EXPECT_EQ(other.values("x", 12), x);
    job.output = dir / "failed.nc";
    job.model_params_file = dir / "missing.ecsv";
    EXPECT_THROW((void)kw::run(job), kr::Error);
    EXPECT_FALSE(std::filesystem::exists(job.output));
}

TEST_F(ReductionIO, SweepProductPreservesProbeMembershipAndPerBlockTones) {
    kw::SweepConfig job;
    job.sweep.input = raw(3);
    job.output = dir / "sweep.nc";
    job.probe_output = dir / "probes.ecsv";
    job.block_output = dir / "blocks.ecsv";
    job.chan_output = dir / "chans.ecsv";
    job.sweep.channels = {1, 0};
    job.sweep.all_blocks = true;
    auto report = kw::run(job);
    EXPECT_EQ(report.blocks, 2);
    EXPECT_EQ(report.probes, 4);
    File f;
    nc(nc_open(job.output.c_str(), NC_NOWRITE, &f.id));
    EXPECT_EQ(f.values("i", 8), (std::vector<double>{3, 2, 7, 6, 10, 9, 13, 12}));
    EXPECT_EQ(f.values("acquired", 4), (std::vector<double>{2, 2, 1, 2}));
    EXPECT_EQ(f.values("frequency_hz", 8),
              (std::vector<double>{111, 107, 113, 109, 112, 108, 113, 109}));
    EXPECT_EQ(f.values("membership_probe", 4), (std::vector<double>{0, 1, 2, 3}));
    EXPECT_EQ(f.axis("/blocks/probe", "sample_start", 4), (std::vector<double>{0, 2, 4, 5}));
    EXPECT_EQ(f.axis("/blocks/probe", "sample_end", 4), (std::vector<double>{2, 4, 5, 7}));
    EXPECT_EQ(f.axis("/blocks/probe", "f_sweep", 4), (std::vector<double>{0, 2, 0, 1}));
    EXPECT_EQ(f.axis("/blocks/index", "chan_start", 2), (std::vector<double>{0, 2}));
    EXPECT_EQ(f.axis("/blocks/index", "chan_end", 2), (std::vector<double>{2, 4}));
    EXPECT_EQ(f.axis("/blocks/index", "probe_start", 2), (std::vector<double>{0, 2}));
    EXPECT_EQ(f.axis("/blocks/index", "probe_end", 2), (std::vector<double>{2, 4}));
    EXPECT_EQ(f.axis("/blocks/index", "data_kind", 2), (std::vector<double>{2, 2}));
    EXPECT_EQ(f.axis("/blocks/chan", "chan", 4), (std::vector<double>{0, 1, 0, 1}));
    EXPECT_EQ(f.axis("/blocks/chan", "f_chan", 4), (std::vector<double>{107, 111, 108, 112}));
    EXPECT_EQ(f.axis("/blocks/chan", "tone_mask", 4), (std::vector<double>{1, 0, 0, 1}));
    EXPECT_TRUE(std::filesystem::exists(*job.probe_output));
    // Exercise Tula's actual typed column store, including int64 and bool.
    auto load = [](const std::filesystem::path &path) {
        std::ifstream stream(path);
        auto header = tula::ecsv::ECSVHeader::read(stream);
        auto table = std::make_unique<tula::ecsv::ECSVTable>(std::move(header));
        auto parser = aria::csv::CsvParser(stream).delimiter(' ');
        table->load_rows(parser);
        return table; // Keep Tula's internal header views at a stable address.
    };
    auto blocks = load(*job.block_output), probes = load(*job.probe_output),
         chans = load(*job.chan_output);
    EXPECT_EQ(blocks->rows(), 2);
    EXPECT_EQ(probes->rows(), 4);
    EXPECT_EQ(chans->rows(), 4);
    EXPECT_EQ(blocks->col<std::int64_t>("sample_end")(1), 7);
    EXPECT_DOUBLE_EQ(probes->col<double>("f_sweep")(1), 2);
    EXPECT_DOUBLE_EQ(chans->col<double>("tone_amp")(2), 0.3);
    EXPECT_FALSE(chans->col<bool>("tone_mask")(1));
    EXPECT_TRUE(chans->col<bool>("tone_mask")(3));
    EXPECT_EQ(chans->header().meta()["array_name"].as<std::string>(), "a1400");
    EXPECT_EQ(chans->header().meta()["obsnum"].as<int>(), 42);
    EXPECT_EQ(chans->header().meta()["row_dimension"].as<std::string>(), "chan_entry");
    EXPECT_EQ(chans->col<double>("f_chan").col.unit, "Hz");
}

TEST_F(ReductionIO, RollingAndPostBlockInvocationsHaveDistinctCompletionEvidence) {
    for (int samples : {2, 4, 6, 7, 8}) {
        const auto path = raw(3, false, true, samples);
        if (samples == 4) {
            // At the first reduction the future slot need not be initialized.
            File file;
            nc(nc_open(path.c_str(), NC_WRITE, &file.id));
            const std::size_t start[]{1, 0}, count[]{1, 2};
            const double unset[]{NAN, NAN};
            for (const auto *name : {"Header.Toltec.ToneFreq", "Header.Toltec.ToneMask"})
                nc(nc_put_vara_double(file.id, file.var(name), start, count, unset));
        }
        {
            ki::ToltecAcquisition reader(path);
            auto index = reader.index();
            const auto rolling = reader.status(index);
            const auto completed = reader.status(index, {.last_block_complete = true});
            const int block = samples <= 4 ? 0 : 1;
            EXPECT_EQ(rolling.ongoing_block, block);
            EXPECT_EQ(completed.last_complete_block, block);
            EXPECT_FALSE(completed.ongoing_block);
            EXPECT_EQ(completed.blocks[block].expected_samples_present, samples == 4 || samples == 8);
            const auto recorded = reader.model_params_table(index, block);
            EXPECT_EQ(recorded.fit_flags, (std::vector<std::uint32_t>{unsigned(block * 256), unsigned(block * 256)}));
            EXPECT_EQ(recorded.f_out_hz(0), block == 0 ? 107 : 108);
            kw::SweepConfig job;
            job.sweep.input = path;
            job.output = dir / ("stage-" + std::to_string(samples) + ".nc");
            job.sweep.rolling = true;
            if (samples <= 4) {
                EXPECT_FALSE(rolling.last_complete_block);
                EXPECT_THROW((void)kw::run(job), kr::Error);
                EXPECT_FALSE(std::filesystem::exists(job.output));
            } else {
                EXPECT_EQ(rolling.last_complete_block, 0);
                EXPECT_EQ(kw::run(job).samples, 4); // no detector reads from the ongoing block
                File out;
                nc(nc_open(job.output.c_str(), NC_NOWRITE, &out.id));
                EXPECT_EQ(out.values("chan", 2), (std::vector<double>{0, 1}));
                EXPECT_EQ(out.values("bin_block", 2), (std::vector<double>{0, 0}));
                EXPECT_EQ(out.values("frequency_hz", 4),
                          (std::vector<double>{107, 111, 109, 113}));
            }
            job.output = dir / ("confirmed-" + std::to_string(samples) + ".nc");
            job.sweep.rolling = false;
            EXPECT_EQ(kw::run(job).samples, index.block_table[block].samples.size());
            File out;
            nc(nc_open(job.output.c_str(), NC_NOWRITE, &out.id));
            const auto nprobes = index.block_table[block].probe_end - index.block_table[block].probe_start;
            EXPECT_EQ(out.values("bin_block", nprobes), std::vector<double>(nprobes, block));
        }
        std::filesystem::remove(path);
    }
}

TEST_F(ReductionIO, BadFitsPreserveInputChannelCountOrderAndFlags) {
    kw::SolveConfig job;
    job.input = raw();
    job.output = dir / "bad-fits.nc";
    job.model_params_file = ecsv(true, true);
    job.execution = {.mode = "thr", .threads = 2, .chunk_samples = 2};
    auto report = kw::run(job);
    EXPECT_EQ(report.channels, 2);
    File out;
    nc(nc_open(job.output.c_str(), NC_NOWRITE, &out.id));
    EXPECT_EQ(out.values("chan", 2), (std::vector<double>{0, 1}));
    EXPECT_EQ(out.values("fit_flag", 2), (std::vector<double>{512, 256}));
    EXPECT_EQ(out.values("f_out", 2), (std::vector<double>{107, 111}));
    EXPECT_EQ(out.values("calibration_flags", 2), (std::vector<double>{3, 1}));
    const auto x = out.values("x", 14), flags = out.values("flags", 14);
    for (int s = 0; s < 7; ++s) {
        EXPECT_TRUE(std::isnan(x[2 * s]));
        EXPECT_TRUE(std::isfinite(x[2 * s + 1]));
        EXPECT_EQ(flags[2 * s], kr::invalid_model);
        EXPECT_EQ(flags[2 * s + 1], 0);
    }
}

TEST_F(ReductionIO, SweepCheckRetainsDroppedPacketPairsAndPublishesDiagnostics) {
    const auto path = raw(4, false, true, 18, true);
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        const double reps = 10;
        nc(nc_put_var_double(file.id, file.var("Header.Toltec.NumSamplesPerSweepStep"), &reps));
        std::vector<double> lo(18, 102);
        std::fill_n(lo.begin(), 9, 100);
        nc(nc_put_var_double(file.id, file.var("Data.Toltec.LoFreq"), lo.data()));
        // Signed NC_INT preserves the uint32 rollover bits; one internal gap
        // per dwell, plus a deliberate pause between the two frequency steps.
        const std::vector<int> packets{-7, -6, -5, -4, -3, -1, 0, 1, 2,
                                      100, 101, 102, 103, 105, 106, 107, 108, 109};
        const std::size_t start[]{0, 3}, count[]{18, 1};
        nc(nc_put_vara_int(file.id, file.var("Data.Toltec.Ts"), start, count, packets.data()));
    }
    ki::ToltecAcquisition reader(path);
    const auto status = reader.status(reader.index());
    ASSERT_TRUE(status.packet_check);
    EXPECT_EQ(status.packet_check->missing_packet_ids, 2);
    EXPECT_EQ(status.packet_check->backwards, 0);
    EXPECT_EQ(status.packet_check->duplicates, 0);
    ASSERT_EQ(status.packet_check->gaps.size(), 2);
    EXPECT_EQ(status.packet_check->gaps[0].sample, 5);
    EXPECT_EQ(status.packet_check->gaps[1].sample, 13);
    EXPECT_TRUE(status.blocks[0].sweep_coverage->likely_complete);
    EXPECT_EQ(status.blocks[0].sweep_coverage->short_probes, 2);
    EXPECT_EQ(status.ongoing_block, 0);

    kw::SweepConfig job;
    job.sweep.input = path;
    job.output = dir / "loss-tolerant.nc";
    job.sweep.rolling = true;
    EXPECT_THROW((void)kw::run(job), kr::Error);
    job.sweep.accept_sweep_heuristic = true;
    EXPECT_EQ(kw::run(job).samples, 18);
    File output;
    nc(nc_open(job.output.c_str(), NC_NOWRITE, &output.id));
    EXPECT_EQ(output.values("i", 4), (std::vector<double>{9, 10, 27, 28}));
    EXPECT_EQ(output.values("q", 4), (std::vector<double>{3, 3, 3, 3}));
    EXPECT_EQ(output.values("acquired", 2), (std::vector<double>{9, 9}));
    EXPECT_EQ(output.values("frequency_hz", 4), (std::vector<double>{107, 111, 109, 113}));
    std::size_t length;
    nc(nc_inq_attlen(output.id, NC_GLOBAL, "acquisition_status", &length));
    std::string report(length, '\0');
    nc(nc_get_att_text(output.id, NC_GLOBAL, "acquisition_status", report.data()));
    const auto parsed = YAML::Load(report);
    EXPECT_EQ(parsed["blocks"][0]["completion_source"].as<std::string>(), "sample_coverage_heuristic");
    EXPECT_EQ(parsed["packet_check"]["missing_packet_ids"].as<int>(), 2);
    EXPECT_EQ(parsed["packet_check"]["gaps"].size(), 2);
    EXPECT_EQ(parsed["blocks"][0]["sweep_coverage"]["received_fraction"].as<double>(), 0.9);
}

TEST_F(ReductionIO, GrowingClassicFileSnapshotsTrackManyMixedBlocksWithoutReadingHeaderSlots) {
    const auto path = dir / "growing.nc";
    File writer;
    nc(nc_create(path.c_str(), NC_CLOBBER, &writer.id));
    int time, chan, slots;
    nc(nc_def_dim(writer.id, "time", NC_UNLIMITED, &time));
    nc(nc_def_dim(writer.id, "chan", 2, &chan));
    nc(nc_def_dim(writer.id, "numSweeps", 2, &slots));
    auto var = [&](const char *name, nc_type type, std::initializer_list<int> dims) {
        int v;
        nc(nc_def_var(writer.id, name, type, dims.size(), dims.begin(), &v));
        return v;
    };
    const auto iv = var("Data.Toltec.Is", NC_DOUBLE, {time, chan});
    const auto qv = var("Data.Toltec.Qs", NC_DOUBLE, {time, chan});
    const auto lv = var("Data.Toltec.LoFreq", NC_DOUBLE, {time});
    const auto tv = var("Data.Toltec.SampleType", NC_INT, {time});
    (void)var("Header.Toltec.ToneFreq", NC_DOUBLE, {slots, chan}); // deliberately unpopulated
    const auto kind = var("Header.Toltec.ObsType", NC_DOUBLE, {});
    const auto center = var("Header.Toltec.LoCenterFreq", NC_DOUBLE, {});
    const auto steps = var("Header.Toltec.NumSweepSteps", NC_DOUBLE, {});
    const auto reps = var("Header.Toltec.NumSamplesPerSweepStep", NC_DOUBLE, {});
    nc(nc_enddef(writer.id));
    for (const auto &[v, value] : {std::pair{kind, 4.0}, {center, 100.0}, {steps, 2.0}, {reps, 2.0}})
        nc(nc_put_var_double(writer.id, v, &value));
    nc(nc_sync(writer.id));
    ki::ToltecAcquisition reader(path);
    EXPECT_TRUE(reader.info().acquisition_unlimited);
    EXPECT_EQ(reader.info().acquisition_dimension, "time");
    EXPECT_EQ(reader.info().tone_header_slots, 2);
    EXPECT_TRUE(reader.status(reader.sample_index()).blocks.empty());
    std::size_t written = 0;
    auto append = [&](std::vector<double> lo, std::vector<int> type) {
        ASSERT_EQ(lo.size(), type.size());
        const std::size_t start[]{written, 0}, count[]{lo.size(), 2};
        std::vector<double> iq(2 * lo.size(), 42);
        nc(nc_put_vara_double(writer.id, iv, start, count, iq.data()));
        nc(nc_put_vara_double(writer.id, qv, start, count, iq.data()));
        nc(nc_put_vara_double(writer.id, lv, start, count, lo.data()));
        nc(nc_put_vara_int(writer.id, tv, start, count, type.data()));
        written += lo.size();
        nc(nc_sync(writer.id));
    };
    append({100, 100, 102, 102}, {1, 1, 1, 1});
    EXPECT_EQ(reader.info().samples, 0); // extent stays frozen until explicit refresh
    reader.refresh();
    const auto first = reader.sample_index();
    auto status = reader.status(first);
    EXPECT_EQ(status.ongoing_block, 0);
    EXPECT_FALSE(status.last_complete_block);
    EXPECT_EQ(status.blocks[0].expected_samples_present, true);
    EXPECT_EQ(reader.status(first, {.completed_through = 4}).last_complete_block, 0);
    // A decreasing LO inside timestream must not create additional blocks.
    append({102, 100, 99, 100, 102, 102, 102, 100, 100}, {0, 0, 0, 1, 1, 1, 0, 2, 2});
    EXPECT_EQ(reader.lo_hz().size(), 4);
    EXPECT_EQ(reader.sample_index().block_table.size(), 1);
    EXPECT_THROW((void)reader.read({0, 13}), kr::Error);
    reader.refresh();
    EXPECT_THROW((void)reader.status(first), kr::Error); // old extent is not the new snapshot
    auto index = reader.sample_index();
    ASSERT_EQ(index.block_table.size(), 5);
    EXPECT_EQ(index.chan_axis.size(), 0); // status never treats reserved slots as data
    EXPECT_EQ(index.block_table.data_kind(0), 4);
    EXPECT_EQ(index.block_table.data_kind(1), 8);
    EXPECT_EQ(index.block_table[1].samples, (kr::SampleRange{4, 7}));
    EXPECT_EQ(index.block_table.data_kind(2), 4);
    status = reader.status(index);
    EXPECT_EQ(status.last_complete_block, 3);
    EXPECT_EQ(status.ongoing_block, 4);
    EXPECT_EQ(status.completed_sample_end, 11);
    EXPECT_EQ(status.blocks[2].expected_samples_present, false);
    EXPECT_FALSE(status.blocks[1].expected_samples_present.has_value());
    EXPECT_EQ(reader.status(index, {.completed_through = 13}).last_complete_block, 4);
    EXPECT_THROW((void)reader.sample_index({}, std::vector<kr::SampleRange>{{0, 13}}), kr::Error);
}

TEST_F(ReductionIO, UnfinishedWriterDoesNotPublishAndEmptyTimestreamIsValid) {
    ki::ToltecAcquisition input(raw());
    auto cal = input.read_model_params_header(0);
    auto prepared = kr::TimeStreamSolver(cal, cal.channels);
    auto path = dir / "partial.nc";
    {
        ki::TimeStreamWriter writer(path, input.info(), prepared, {0, 7}, 1.5);
        EXPECT_THROW(writer.finish(), kr::Error);
    }
    EXPECT_FALSE(std::filesystem::exists(path));
    EXPECT_EQ(std::distance(std::filesystem::directory_iterator(dir),
                            std::filesystem::directory_iterator()),
              1);
    kw::SolveConfig job;
    job.input = dir / "input.nc";
    job.output = dir / "empty.nc";
    job.model_params_block = 0;
    job.samples = kr::SampleRange{2, 2};
    EXPECT_EQ(kw::run(job).samples, 0);
}

TEST_F(ReductionIO, AxisDefaultsUnitsAndTimestreamInteriorAreExplicit) {
    auto path = raw(1, false, false);
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        const char unit[] = "degree";
        nc(nc_put_att_text(file.id, file.var("Header.Toltec.TonePhase"), "units", 6, unit));
        // Matching endpoints must not conceal a change in the interior.
        const double lo[]{100, 100, 101, 101, 100, 100, 100};
        nc(nc_put_var_double(file.id, file.var("Data.Toltec.LoFreq"), lo));
    }
    ki::ToltecAcquisition reader(path);
    auto axes = reader.index();
    EXPECT_EQ(axes.block_table.size(), 1);
    EXPECT_EQ(axes.probe_axis.size(), 3);
    EXPECT_EQ(axes.probe_axis.n_samples.sum(), 7);
    EXPECT_TRUE(axes.chan_axis.tone_mask.all());
    EXPECT_TRUE(axes.chan_axis.tone_amp.isNaN().all());
    EXPECT_NEAR(axes.chan_axis.tone_phase(1), std::acos(-1) / 180, 1e-16);
    EXPECT_EQ(reader.info().missing_tone_fields,
              (std::vector<std::string>{"tone_amp", "tone_mask"}));
    auto table_path = dir / "unknown-amplitude.ecsv";
    ki::write_axis_ecsv(table_path, reader.info(), axes, ki::AxisTable::chan);
    std::ifstream stream(table_path);
    tula::ecsv::ECSVTable table(tula::ecsv::ECSVHeader::read(stream));
    auto rows = aria::csv::CsvParser(stream).delimiter(' ');
    table.load_rows(rows);
    EXPECT_TRUE(std::isnan(table.col<double>("tone_amp")(0)));
    EXPECT_TRUE(table.col<bool>("tone_mask")(1));
    EXPECT_THROW((void)reader.index({}, {}, -1), kr::Error);
    EXPECT_THROW((void)reader.index({}, {}, 1), kr::Error);

    kw::SolveConfig job;
    job.input = path;
    job.output = dir / "same.nc";
    job.probe_output = job.output;
    job.model_params_block = 0;
    EXPECT_THROW((void)kw::run(job), kr::Error);
    EXPECT_FALSE(std::filesystem::exists(job.output));
}

TEST_F(ReductionIO, CanonicalChanModelParamsTableAlignsByIdentity) {
    auto legacy = ecsv();
    std::ifstream input(legacy);
    std::string text((std::istreambuf_iterator<char>(input)), {});
    for (auto pos = text.find("channel_id"); pos != std::string::npos;
         pos = text.find("channel_id")) {
        text.replace(pos, 10, "chan");
    }
    auto canonical = dir / "canonical.ecsv";
    {
        std::ofstream output(canonical);
        output << text;
    }
    auto cal = ki::read_model_params_ecsv(canonical);
    EXPECT_EQ(cal.channels, (std::vector<kr::Index>{1, 0}));
    auto prepared = kr::TimeStreamSolver(cal, std::vector<kr::Index>{0, 1});
    EXPECT_EQ(prepared.model_params().channels, (std::vector<kr::Index>{0, 1}));
}

TEST_F(ReductionIO, FitWorkflowPreservesTonesAndExportsReusableModelParamsTable) {
    kw::FitConfig job;
    job.sweep.input = synthetic_tune();
    job.output = dir / "fit.ecsv";
    job.legacy_output = dir / "tune.txt";
    job.processed_output = dir / "sweep.nc";
    job.probe_output = dir / "probe.ecsv";
    const auto result = kw::run(job);
    EXPECT_EQ(result.channels, 2);
    EXPECT_EQ(result.samples, 483);
    auto cal = ki::read_model_params_ecsv(job.output);
    ASSERT_EQ(cal.channels, (std::vector<kr::Index>{0, 1}));
    EXPECT_NEAR(cal.f_out_hz(0), 500e6 + 8 + 4321, 0.1);
    EXPECT_NEAR(cal.parameters(0, 1), 13500, 0.1);
    EXPECT_DOUBLE_EQ(cal.f_in_hz(1), 500e6 + 12);
    EXPECT_DOUBLE_EQ(cal.f_out_hz(1), cal.f_in_hz(1));
    EXPECT_TRUE(cal.fit_flags[1] & kr::fit_unusable);
    EXPECT_EQ(cal.accumlen, 12);
    EXPECT_TRUE(std::isnan(cal.parameters(1, 3)));
    EXPECT_THROW((void)ki::read_model_params_ecsv(*job.legacy_output), kr::Error);
    auto acquisition = ki::read_model_params_ecsv(*job.legacy_output, std::vector<kr::Index>{0, 1});
    EXPECT_TRUE(cal.parameters.row(0).isApprox(acquisition.parameters.row(0), 0));
    std::ifstream input(*job.legacy_output);
    auto header = tula::ecsv::ECSVHeader::read(input);
    tula::ecsv::ECSVTable table(std::move(header));
    auto parser = aria::csv::CsvParser(input).delimiter(' ');
    table.load_rows(parser);
    EXPECT_EQ(table.rows(), 2);
    EXPECT_EQ(table.cols(), 14);
    for (const auto &c : table.header_view().cols())
        EXPECT_EQ(c.datatype, "float64");
    const auto meta = tula::ecsv::meta_to_map<std::string, int>(table.header().meta());
    EXPECT_EQ(meta.at("Header.Toltec.ObsNum"), 42);
    EXPECT_EQ(meta.at("Header.Toltec.SubObsNum"), 0);
    EXPECT_EQ(meta.at("Header.Toltec.ScanNum"), 1);
    EXPECT_THROW((void)kw::run(job), kr::Error);
    job.output = dir / "threaded.txt";
    job.legacy_output = dir / "threaded.ecsv";
    job.processed_output.reset();
    job.probe_output.reset();
    job.execution.mode = "thr";
    job.execution.threads = 2;
    (void)kw::run(job);
    auto threaded = ki::read_model_params_ecsv(job.output);
    EXPECT_EQ(threaded.fit_flags, cal.fit_flags);
    EXPECT_TRUE(threaded.parameters.row(0).isApprox(cal.parameters.row(0), 0));
    job.output = dir / "all.txt";
    job.legacy_output.reset();
    job.sweep.all_blocks = true;
    EXPECT_THROW((void)kw::run(job), kr::Error);
    EXPECT_FALSE(std::filesystem::exists(job.output));
}

#ifdef KIDS_CLI_PATH
namespace {
std::string quote(const std::filesystem::path &p) {
    std::string out = "'";
    for (char c : p.string()) {
        out += c == '\'' ? "'\\''" : std::string(1, c);
    }
    return out + "'";
}
} // namespace
TEST_F(ReductionIO, CliStatusAndRollingYamlRespectCallerCompletion) {
    const auto input = raw(4);
    const auto status_path = dir / "status.yaml";
    const auto command = quote(KIDS_CLI_PATH) + " status " + quote(input);
    ASSERT_EQ(std::system((command + " > " + quote(status_path)).c_str()), 0);
    auto status = YAML::LoadFile(status_path.string());
    EXPECT_EQ(status["schema"].as<std::string>(), "kids.acquisition-status/1");
    EXPECT_EQ(status["sample_end"].as<int>(), 7);
    EXPECT_EQ(status["tone_header_slots"].as<int>(), 2);
    EXPECT_EQ(status["last_complete_block"].as<int>(), 0);
    EXPECT_EQ(status["ongoing_block"].as<int>(), 1);
    EXPECT_EQ(status["completed_sample_end"].as<int>(), 4);
    EXPECT_EQ(status["blocks"][0]["completion_source"].as<std::string>(), "next_block");
    EXPECT_FALSE(status["blocks"][1]["expected_samples_present"].as<bool>());
    EXPECT_FALSE(status["blocks"][1]["sweep_coverage"]["likely_complete"].as<bool>());
    EXPECT_TRUE(status["packet_check"].IsNull());
    ASSERT_EQ(std::system((command + " --accept_sweep_heuristic --sweep_completion_fraction 0.75 > " + quote(status_path)).c_str()), 0);
    status = YAML::LoadFile(status_path.string());
    EXPECT_EQ(status["last_complete_block"].as<int>(), 1);
    EXPECT_EQ(status["blocks"][1]["completion_source"].as<std::string>(), "sample_coverage_heuristic");
    ASSERT_EQ(std::system((command + " --last_block_complete > " + quote(status_path)).c_str()), 0);
    status = YAML::LoadFile(status_path.string());
    EXPECT_EQ(status["last_complete_block"].as<int>(), 1);
    EXPECT_TRUE(status["ongoing_block"].IsNull());
    EXPECT_EQ(status["blocks"][1]["completion_source"].as<std::string>(), "caller");
    ASSERT_EQ(std::system((command + " --completed_through 7 > " + quote(status_path)).c_str()), 0);
    status = YAML::LoadFile(status_path.string());
    EXPECT_EQ(status["completed_sample_end"].as<int>(), 7);
    EXPECT_NE(std::system((command + " --completed_through 6 > " + quote(status_path)).c_str()), 0);

    // The two invocations see the same partial-count tail. Only the second invocation has
    // acquisition-controller evidence that it has finished.
    for (bool confirmed : {false, true}) {
        const auto job_path = dir / "sweep.yaml";
        const auto name = confirmed ? "confirmed.nc" : "rolling.nc";
        {
            std::ofstream job(job_path);
            job << "schema: kids.reduce/1\noperation: sweep\ninput: input.nc\noutput: " << name
                << "\nselection: {rolling: true";
            if (confirmed) job << ", completed_through: 7";
            job << "}\n";
        }
        ASSERT_EQ(std::system((quote(KIDS_CLI_PATH) + " run " + quote(job_path)).c_str()), 0);
        File output;
        nc(nc_open((dir / name).c_str(), NC_NOWRITE, &output.id));
        EXPECT_EQ(output.values("bin_block", 2), (std::vector<double>(2, confirmed ? 1 : 0)));
    }
}
TEST_F(ReductionIO, CliRunsYamlRelativeToConfigAndRejectsUnknownKeys) {
    (void)raw();
    auto job = dir / "job.yaml";
    {
        std::ofstream out(job);
        out << "schema: kids.reduce/1\noperation: solve\ninput: input.nc\noutput: "
               "output.nc\n"
               "model_params: {source: header, block: 0}\nselection: {channels: "
               "[1], blocks: [0], samples: [1, "
               "4]}\n"
               "execution: {mode: thr, threads: 2, chunk_samples: 1}\n";
        out << "tables: {block: block.ecsv, chan: chan.ecsv, probe: probe.ecsv}\n";
    }
    auto command = quote(KIDS_CLI_PATH) + " run " + quote(job);
    EXPECT_EQ(std::system(command.c_str()), 0);
    for (const auto *name : {"block.ecsv", "chan.ecsv", "probe.ecsv"}) {
        EXPECT_TRUE(std::filesystem::exists(dir / name));
    }
    File output;
    nc(nc_open((dir / "output.nc").c_str(), NC_NOWRITE, &output.id));
    EXPECT_EQ(output.values("chan", 1), (std::vector<double>{1}));
    std::ofstream append(job, std::ios::app);
    append << "fitreportdir: /tmp\n";
    append.close();
    EXPECT_NE(std::system(command.c_str()), 0);
}
TEST_F(ReductionIO, ModelParamsYamlAcceptsLegacySpellingButRejectsAmbiguity) {
    (void)raw();
    const auto job = dir / "alias.yaml";
    const auto command = quote(KIDS_CLI_PATH) + " --log_level off run " + quote(job);
    {
        std::ofstream out(job);
        out << "schema: kids.reduce/1\noperation: solve\ninput: input.nc\noutput: alias.nc\n"
               "calibration: {source: header, block: 0}\nselection: {channels: [0], samples: [0, 1]}\n";
    }
    EXPECT_EQ(std::system(command.c_str()), 0);
    EXPECT_TRUE(std::filesystem::exists(dir / "alias.nc"));
    {
        std::ofstream out(job);
        out << "schema: kids.reduce/1\noperation: solve\ninput: input.nc\noutput: ambiguous.nc\n"
               "calibration: {source: header, block: 0}\nmodel_params: {source: header, block: 1}\n";
    }
    EXPECT_NE(std::system(command.c_str()), 0);
    EXPECT_FALSE(std::filesystem::exists(dir / "ambiguous.nc"));
}
TEST_F(ReductionIO, CliFitAndYamlShareSettingsAndCompletionContract) {
    const auto input = synthetic_tune();
    const auto cli = quote(KIDS_CLI_PATH) + " fit " + quote(input) + " -o " +
                     quote(dir / "cli.ecsv") + " --rolling --model gainlintrend --window lorentz" +
                     " --probe_output " + quote(dir / "cli-probes.ecsv");
    ASSERT_EQ(std::system(cli.c_str()), 0);
    EXPECT_TRUE(std::filesystem::exists(dir / "cli-probes.ecsv"));
    const auto first = ki::read_model_params_ecsv(dir / "cli.ecsv");
    EXPECT_NEAR(first.f_out_hz(0), 500e6 + 7 - 3210, 0.1);
    // The standalone default is the input stem in the invocation directory.
    const auto default_command =
        "cd " + quote(dir) + " && " + quote(KIDS_CLI_PATH) + " fit " + quote(input);
    ASSERT_EQ(std::system(default_command.c_str()), 0);
    const auto default_report = ki::read_model_params_ecsv(dir / "input.ecsv");
    EXPECT_EQ(default_report.channels.size(), 2);
    const auto job = dir / "fit.yaml";
    {
        std::ofstream out(job);
        out << "schema: kids.reduce/1\noperation: fit\ninput: input.nc\noutput: "
               "yaml.ecsv\n"
               "legacy_output: yaml.txt\nprocessed_output: yaml.nc\n"
               "selection: {rolling: true, completed_through: 966}\n"
               "fit: {model: gainlintrend, window: lorentz, loss: cauchy, "
               "use_uncertainty: false}\n"
               "execution: {mode: thr, threads: 2}\n"
               "tables: {block: blocks.ecsv, chan: chans.ecsv, probe: "
               "probes.ecsv}\n";
    }
    const auto command = quote(KIDS_CLI_PATH) + " run " + quote(job);
    ASSERT_EQ(std::system(command.c_str()), 0);
    const auto last = ki::read_model_params_ecsv(dir / "yaml.ecsv");
    EXPECT_NEAR(last.f_out_hz(0), 500e6 + 8 + 4321, 0.1);
    EXPECT_EQ(last.channels.size(), 2);
    EXPECT_TRUE(last.fit_flags[1] & kr::fit_unusable);
    EXPECT_TRUE(std::filesystem::exists(dir / "yaml.nc"));
    std::ofstream append(job, std::ios::app);
    append << "fitreportdir: /tmp\n";
    append.close();
    EXPECT_NE(std::system(command.c_str()), 0);
}
TEST_F(ReductionIO, CliUnderscoreOptionsAndHyphenAliasesWriteTheSameTables) {
    const auto input = raw(4);
    for (const auto &separator : {std::string{"_"}, std::string{"-"}}) {
        const auto prefix = separator == "_" ? "canonical" : "alias";
        auto option = [&](const std::string &a, const std::string &b) {
            return " --" + a + separator + b;
        };
        const auto command = quote(KIDS_CLI_PATH) + option("log", "level") + " off sweep " +
            quote(input) + " -o " + quote(dir / (std::string(prefix) + ".nc")) +
            option("all", "blocks") + option("block", "output") +
            " " + quote(dir / (std::string(prefix) + "-blocks.ecsv")) +
            option("chan", "output") + " " + quote(dir / (std::string(prefix) + "-chans.ecsv")) +
            option("probe", "output") + " " + quote(dir / (std::string(prefix) + "-probes.ecsv"));
        ASSERT_EQ(std::system(command.c_str()), 0);
    }
    for (const auto *name : {"blocks", "chans", "probes"}) {
        auto read = [&](const std::string &prefix) {
            std::ifstream file(dir / (prefix + "-" + name + ".ecsv"));
            EXPECT_TRUE(file.good());
            return std::string(std::istreambuf_iterator<char>(file), {});
        };
        EXPECT_EQ(read("canonical"), read("alias"));
    }
}
#endif

TEST_F(ReductionIO, ModelSchemaIsDataAndPreservesUnknownModels) {
    kr::SweepFitResult fit;
    auto &cal = fit.model_params;
    cal.model = {"FutureModel", 7, {{"amplitude", ""}, {"delay", "s"}, {"curvature", "1 / Hz2"}}};
    cal.channels = {0, 1};
    cal.parameters.resize(2, 3);
    cal.parameters << 1, 2, 3, 4, 5, 6;
    cal.f_in_hz = cal.f_out_hz = Eigen::VectorXd::Constant(2, 500e6);
    cal.fit_flags = {0, 8192};
    fit.diagnostics.resize(2);
    ki::AcquisitionInfo info;
    const auto path = dir / "future.ecsv";
    ki::write_fit_ecsv(path, info, fit, {}, {}, false);
    const auto restored = ki::read_model_params_ecsv(path);
    EXPECT_EQ(restored.model, cal.model);
    EXPECT_EQ(restored.parameters, cal.parameters);
    EXPECT_EQ(restored.channels, cal.channels);
    EXPECT_EQ(restored.fit_flags, cal.fit_flags);
    EXPECT_THROW((void)kr::TimeStreamSolver(restored, restored.channels), kr::Error);
    for (int p = 3; p < 17; ++p) cal.model.parameters.push_back({"coefficient_" + std::to_string(p), ""});
    cal.parameters.resize(2, 17);
    cal.parameters.setOnes();
    ki::write_fit_ecsv(dir / "wide.ecsv", info, fit, {}, {}, false);
    const auto wide = ki::read_model_params_ecsv(dir / "wide.ecsv");
    EXPECT_EQ(wide.model, cal.model);
    EXPECT_EQ(wide.parameters, cal.parameters);
    cal.model.parameters[1].name = "amplitude";
    EXPECT_THROW(ki::write_fit_ecsv(dir / "duplicate.ecsv", info, fit, {}, {}, false), kr::Error);
    EXPECT_FALSE(std::filesystem::exists(dir / "duplicate.ecsv"));
    cal.model.parameters[1].name = "iterations";
    EXPECT_THROW(ki::write_fit_ecsv(dir / "collision.ecsv", info, fit, {}, {}, false), kr::Error);
}

TEST_F(ReductionIO, ModelSchemaReorderingIsResolvedAtTheNumericalBoundary) {
    const auto input = raw();
    const auto original = ki::ToltecAcquisition(input).read_model_params_header(0);
    auto reordered = original;
    std::reverse(reordered.model.parameters.begin(), reordered.model.parameters.end());
    for (kr::Index p = 0; p < original.parameters.cols(); ++p)
        reordered.parameters.col(p) = original.parameters.col(original.parameters.cols() - p - 1);
    const auto a = kr::TimeStreamSolver(original, original.channels);
    const auto b = kr::TimeStreamSolver(reordered, reordered.channels);
    EXPECT_EQ(a.coefficients(), b.coefficients());
    EXPECT_EQ(b.model_params().model, reordered.model);
    EXPECT_EQ(b.model_params().parameters, reordered.parameters);
    reordered.model.version = 2;
    EXPECT_THROW((void)kr::TimeStreamSolver(reordered, reordered.channels), kr::Error);
    reordered.model.version = 1;
    reordered.model.parameters.pop_back();
    EXPECT_THROW((void)kr::TimeStreamSolver(reordered, reordered.channels), kr::Error);
}

TEST_F(ReductionIO, NetcdfSlotDescriptorOverridesLegacyModelInference) {
    const auto input = raw();
    {
        File f;
        nc(nc_open(input.c_str(), NC_WRITE, &f.id));
        nc(nc_del_att(f.id,f.var("Header.Toltec.ModelParams"),"ecsv_header_0"));
        model_header(f,1,8,{"FutureModel",7,{{"Qr",""},{"A",""}}});
    }
    ki::ToltecAcquisition reader(input);
    EXPECT_EQ(reader.read_model_params_header(0).model, kr::S21WithGainLinTrend::schema());
    const auto cal = reader.read_model_params_header(1);
    EXPECT_EQ(cal.model.name, "FutureModel");
    EXPECT_EQ(cal.model.version, 7);
    EXPECT_EQ(cal.parameters.cols(), 2);
    EXPECT_DOUBLE_EQ(cal.parameters(0, 0), 2);
    EXPECT_DOUBLE_EQ(cal.parameters(0, 1), 2);
    EXPECT_THROW((void)kr::TimeStreamSolver(cal, cal.channels), kr::Error);
}

TEST_F(ReductionIO, RejectsInconsistentModelDescriptors) {
    for (const std::string mutation : {"report_version", "missing_descriptor", "missing_column", "unit", "duplicate"}) {
        SCOPED_TRACE(mutation);
        YAML::Node header;
        header["delimiter"] = " ";
        header["meta"]["schema"] = mutation == "report_version" ? "kids.fit/99" : "kids.fit/1";
        auto schema = header["meta"]["model_schema"];
        schema["name"] = "FutureModel";
        schema["version"] = 7;
        YAML::Node param;
        param["name"] = mutation == "missing_column" ? "other" : "amplitude";
        param["unit"] = mutation == "unit" ? "s" : "";
        schema["parameters"].push_back(param);
        if (mutation == "duplicate") schema["parameters"].push_back(param);
        if (mutation == "missing_descriptor") header["meta"].remove("model_schema");
        header["datatype"].push_back(tula::ecsv::make_column_node<std::int64_t>("chan"));
        for (const char *name : {"f_in", "amplitude"})
            header["datatype"].push_back(tula::ecsv::make_column_node<double>(name));
        const auto path = dir / (mutation + ".ecsv");
        {
            std::ofstream out(path);
            tula::ecsv::spec::dump_yaml_header(out, header);
            out << "chan f_in amplitude\n0 500000000 1\n";
        }
        EXPECT_THROW((void)ki::read_model_params_ecsv(path), kr::Error);
    }
}

TEST_F(ReductionIO, SweepOutputKeepsEveryIdentifiedProbeAndAlwaysWritesScatter) {
    kw::SweepConfig config;
    config.sweep.input = raw(4);
    config.sweep.indexing.split_resets = false;
    config.output = dir / "probes.nc";
    ASSERT_EQ(kw::run(config).probes, 4);
    File out;
    nc(nc_open(config.output.c_str(), NC_NOWRITE, &out.id));
    EXPECT_EQ(out.values("membership_probe", 4), (std::vector<double>{0, 1, 2, 3}));
    EXPECT_EQ(out.values("acquired", 4), (std::vector<double>{2, 2, 1, 2}));
    EXPECT_EQ(out.values("i", 8), (std::vector<double>{2, 3, 6, 7, 9, 10, 12, 13}));
    EXPECT_EQ(out.values("std_i", 8), (std::vector<double>{1, 1, 1, 1, 0, 0, 1, 1}));
    EXPECT_EQ(out.values("std_q", 8), std::vector<double>(8, 0));
    EXPECT_EQ(out.values("frequency_hz", 8), (std::vector<double>{107, 111, 109, 113, 107, 111, 108, 112}));
}

#ifdef KIDS_CLI_PATH
TEST_F(ReductionIO, RemovedSweepPoliciesCannotSilentlyChangeScientificContract) {
    const auto input = raw(4);
    const auto output = dir / "unwritten.nc";
    for (const auto *option : {"--grouping frequency", "--no-uncertainty"}) {
        const auto command = quote(KIDS_CLI_PATH) + " --log_level off sweep " +
            quote(input) + " -o " + quote(output) + " " + option;
        EXPECT_NE(std::system(command.c_str()), 0);
        EXPECT_FALSE(std::filesystem::exists(output));
    }
    const auto config = dir / "invalid.yaml";
    for (const auto *setting : {"grouping: dwell", "uncertainty: false", "uncertainty: true"}) {
        {
            std::ofstream out(config);
            out << "schema: kids.reduce/1\noperation: sweep\ninput: input.nc\noutput: unwritten.nc\nsweep: {"
                << setting << "}\n";
        }
        EXPECT_NE(std::system((quote(KIDS_CLI_PATH) + " --log_level off run " + quote(config)).c_str()), 0);
        EXPECT_FALSE(std::filesystem::exists(output));
    }
}

#endif

TEST_F(ReductionIO, FitterPrivateOrderLeavesBlockAxesAndDataUnchanged) {
    const auto path = synthetic_tune();
    constexpr kr::Index steps = 161, repeats = 3, block_samples = steps * repeats;
    // Reverse the acquired probe sequence in each synthetic block while keeping
    // each dwell's sample order and frequency/I/Q pairing intact.
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        for (auto [name, cols] : {std::pair{"Data.Toltec.LoFreq", 1},
                                 {"Data.Toltec.Is", 2}, {"Data.Toltec.Qs", 2}}) {
            const auto values = file.values(name, 2 * block_samples * cols);
            auto reordered = values;
            for (kr::Index block = 0; block < 2; ++block)
                for (kr::Index p = 0; p < steps; ++p)
                    for (kr::Index r = 0; r < repeats; ++r)
                        for (int c = 0; c < cols; ++c)
                            reordered[((block * steps + p) * repeats + r) * cols + c] =
                                values[((block * steps + steps - 1 - p) * repeats + r) * cols + c];
            nc(nc_put_var_double(file.id, file.var(name), reordered.data()));
        }
    }
    ki::ToltecAcquisition input(path);
    const auto identified = kr::BlockIdentify({
        .explicit_blocks = {{0, block_samples}, {block_samples, 2 * block_samples}},
        .completion = {.last_block_complete = true}})(input);
    const auto &index = identified.index();
    const auto range = index.block_table[1].samples;
    const auto raw = identified.at(1).read();
    const auto raw_before = raw;
    const auto sweep = kr::SweepReduce{}(raw);
    const auto before = sweep;
    ASSERT_GT(sweep.frequency_hz(0, 0), sweep.frequency_hz(steps - 1, 0));
    const auto fitted = kr::SweepFitter{}(sweep);
    ASSERT_EQ(fitted.model_params.channels, (std::vector<kr::Index>{0, 1}));
    EXPECT_NEAR(fitted.model_params.f_out_hz(0), 500e6 + 8 + 4321, .1);
    EXPECT_TRUE(fitted.model_params.fit_flags[1] & kr::fit_unusable);
    EXPECT_TRUE(raw.i.isApprox(raw_before.i, 0));
    EXPECT_TRUE(raw.q.isApprox(raw_before.q, 0));
    EXPECT_TRUE(sweep.i.isApprox(before.i, 0));
    EXPECT_TRUE(sweep.q.isApprox(before.q, 0));
    EXPECT_TRUE(sweep.frequency_hz.isApprox(before.frequency_hz, 0));
    EXPECT_TRUE(sweep.std_i.isApprox(before.std_i, 0));
    EXPECT_TRUE(sweep.std_q.isApprox(before.std_q, 0));
    EXPECT_TRUE((sweep.index.probe_axis.f_lo == index.probe_axis.f_lo).all());
    EXPECT_TRUE((sweep.index.probe_axis.sample_start == index.probe_axis.sample_start).all());
    for (kr::Index p = 0; p < steps; ++p)
        EXPECT_EQ(sweep.bins[p].probes, (std::vector<kr::Index>{steps + p}));
}

TEST_F(ReductionIO, BlockDataBindsSelectedChannelsAndKeepsIdentifiedAxes) {
    ki::ToltecAcquisition acquisition(raw(4));
    auto index = kr::BlockIdentify({.indexing = {.split_resets = false}})(acquisition).index();
    ASSERT_EQ(index.status.ongoing_block, 0);
    const std::vector<kr::Index> channels{1, 0};
    auto data = acquisition.read_block(index, 0, channels);
    const auto result = kr::SweepReduce{}(data);
    EXPECT_EQ(data.channels, channels);
    EXPECT_EQ(result.channels, channels);
    EXPECT_DOUBLE_EQ(result.i(0, 0), 3);
    EXPECT_DOUBLE_EQ(result.i(0, 1), 2);
    EXPECT_TRUE((data.index.probe_axis.f_lo == index.probe_axis.f_lo).all());
    EXPECT_TRUE((data.index.chan_axis.chan == index.chan_axis.chan).all());
    EXPECT_EQ(result.index.status.ongoing_block, index.status.ongoing_block);
    EXPECT_THROW((void)acquisition.read_blocks(index, std::vector<kr::Index>{0, 0}), kr::Error);
    EXPECT_THROW((void)acquisition.read_block(index, 0, std::vector<kr::Index>{4}), kr::Error);
    auto partial = acquisition.read_block(index, 0, channels, kr::SampleRange{1, data.samples.end});
    EXPECT_THROW((void)kr::SweepReduce{}(partial), kr::Error);
    data.index.block_table.data_kind(0) = 8;
    EXPECT_THROW((void)kr::SweepReduce{}(data), kr::Error);
}

TEST_F(ReductionIO, BlockIndexCannotReadAnotherAcquisitionOrAnEarlierRefresh) {
    const auto path = raw(4);
    ki::ToltecAcquisition acquisition(path), other(path);
    const auto index = kr::BlockIdentify({.indexing = {.split_resets = false}})(acquisition).index();
    const auto raw = acquisition.read_block(index, 0);
    EXPECT_THROW((void)other.read_block(index, 0), kr::Error);
    // Even unchanged extent/path cannot establish index validity after refresh.
    acquisition.refresh();
    EXPECT_THROW((void)acquisition.read_block(index, 0), kr::Error);
    EXPECT_THROW((void)acquisition.status(index), kr::Error);
    const auto current = kr::BlockIdentify({.indexing = {.split_resets = false}})(acquisition).index();
    auto moved = std::move(acquisition);
    EXPECT_NO_THROW((void)moved.read_block(current, 0));
    // Already-read data owns its original axes and remains reducible.
    const auto reduced = kr::SweepReduce{}(raw);
    EXPECT_DOUBLE_EQ(reduced.i(0, 0), 2);
    EXPECT_EQ(reduced.index.samples, index.samples);
}

TEST_F(ReductionIO, TimestreamBlockChecksDataKindAndModelChannelOrder) {
    ki::ToltecAcquisition acquisition(raw(0));
    const auto index = kr::BlockIdentify{}(acquisition).index();
    auto data = acquisition.read_block(index, 0, {}, kr::SampleRange{1, 4});
    auto model = acquisition.model_params_table(index, 0);
    const kr::TimeStreamSolver solver(model, data.channels);
    const auto result = kr::TimestreamReduce{}(data, solver);
    const auto expected = kr::solve_timestream(data.i, data.q, solver);
    EXPECT_TRUE(result.x.isApprox(expected.x, 0));
    std::reverse(data.channels.begin(), data.channels.end());
    EXPECT_THROW((void)kr::TimestreamReduce{}(data, solver), kr::Error);
    std::reverse(data.channels.begin(), data.channels.end());
    data.index.block_table.data_kind(0) = 4;
    EXPECT_THROW((void)kr::TimestreamReduce{}(data, solver), kr::Error);
}

TEST_F(ReductionIO, TimestreamModelsBelongToBlocksEvenWithIdenticalChannelIds) {
    const auto path = raw(4);
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        const double kind = 0;
        nc(nc_put_var_double(file.id, file.var("Header.Toltec.ObsType"), &kind));
        // The second block uses a different gain and normalization length.
        const std::size_t start[]{1, 1 + kr::S21WithGainLinTrend::normI, 0}, count[]{1, 1, 2};
        const double gain[]{2, 2}, accumlen[]{8, 16};
        nc(nc_put_vara_double(file.id, file.var("Header.Toltec.ModelParams"), start, count, gain));
        model_header(file, 0, accumlen[0]);
        model_header(file, 1, accumlen[1]);
    }
    ki::ToltecAcquisition acquisition(path);
    const kr::BlockIdentify identify({.explicit_blocks = {{0, 3}, {3, 7}}});
    const auto index = identify(acquisition).index();
    ASSERT_EQ(index.block_table.size(), 2);
    EXPECT_EQ(index.chan_axis.f_tone(0), 7);
    EXPECT_EQ(index.chan_axis.f_tone(2), 8);
    const auto first = acquisition.model_params_table(index, 0);
    const auto second = acquisition.model_params_table(index, 1);
    EXPECT_EQ(first.channels, second.channels);
    EXPECT_EQ(first.block, 0);
    EXPECT_EQ(second.block, 1);
    EXPECT_EQ(first.accumlen, 8);
    EXPECT_EQ(second.accumlen, 16);
    const kr::TimeStreamSolver a(first, first.channels), b(second, second.channels);
    const auto raw = acquisition.read_block(index, 1);
    const auto result = kr::TimestreamReduce{}(raw, b);
    const auto wrong_model = kr::solve_timestream(raw.i, raw.q, a);
    EXPECT_TRUE(result.x.isApprox(2. * wrong_model.x, 1e-14));
    EXPECT_THROW((void)kr::TimestreamReduce{}(raw, a), kr::Error);
    EXPECT_THROW((void)kr::TimestreamReduce{}(acquisition.read_blocks(index), b), kr::Error);
    // Reuse the block's solver over independent chunks of that block.
    const auto tail = acquisition.read_block(index, 1, {}, kr::SampleRange{5, 7});
    EXPECT_TRUE(kr::TimestreamReduce{}(tail, b).x.isApprox(result.x.bottomRows(2), 0));
    // Externally supplied parameters require the same explicit association.
    const auto ecsv_model = ki::read_model_params_ecsv(ecsv());
    EXPECT_FALSE(ecsv_model.block);
    const kr::TimeStreamSolver external(kr::bind_model_params(ecsv_model, index, 1), raw.channels);
    EXPECT_NO_THROW((void)kr::TimestreamReduce{}(raw, external));
    ki::ToltecAcquisition other(path);
    EXPECT_THROW((void)other.model_params_table(index, 1), kr::Error);
    EXPECT_THROW((void)kr::TimestreamReduce{}(other.read_block(identify(other).index(), 1), b), kr::Error);
    acquisition.refresh();
    EXPECT_THROW((void)acquisition.model_params_table(index, 1), kr::Error);
    EXPECT_THROW((void)kr::TimestreamReduce{}(acquisition.read_block(identify(acquisition).index(), 1), b), kr::Error);
    EXPECT_NO_THROW((void)kr::TimestreamReduce{}(raw, b)); // resident data remains paired
}

TEST_F(ReductionIO, SolveSelectsTheTimestreamBlockAndItsOwnHeaderModel) {
    const auto path = raw(4, false, true, 8);
    {
        File file;
        nc(nc_open(path.c_str(), NC_WRITE, &file.id));
        int sample, type;
        nc(nc_inq_dimid(file.id, "sample", &sample));
        nc(nc_def_var(file.id, "Data.Toltec.SampleType", NC_INT, 1, &sample, &type));
        const int types[]{1, 1, 1, 1, 0, 0, 0, 0};
        nc(nc_put_var_int(file.id, type, types));
    }
    kw::SolveConfig config;
    config.input = path;
    config.output = dir / "stream-block.nc";
    config.execution.chunk_samples = 2;
    EXPECT_EQ(kw::run(config).samples, 4);
    File out;
    nc(nc_open(config.output.c_str(), NC_NOWRITE, &out.id));
    EXPECT_EQ(out.values("sample_index", 4), (std::vector<double>{4, 5, 6, 7}));
    EXPECT_EQ(out.values("fit_flag", 2), (std::vector<double>{256, 256}));
    EXPECT_EQ(out.values("f_out", 2), (std::vector<double>{108, 112}));
    double block;
    nc(nc_get_att_double(out.id, NC_GLOBAL, "model_params_block", &block));
    EXPECT_EQ(block, 1);
    config.output = dir / "cross-block.nc";
    config.samples = kr::SampleRange{2, 6};
    EXPECT_THROW((void)kw::run(config), kr::Error);
    EXPECT_FALSE(std::filesystem::exists(config.output));
    config.samples.reset();
    config.blocks = {0};
    EXPECT_THROW((void)kw::run(config), kr::Error);
    config.blocks = {0, 1};
    EXPECT_THROW((void)kw::run(config), kr::Error);
    config.blocks = {1};
    EXPECT_EQ(kw::run(config).samples, 4);
}

TEST_F(ReductionIO, BoundBlocksKeepSourceAndSelectionTogether) {
    const auto path = raw(4);
    auto blocks = [&] {
        ki::ToltecAcquisition acquisition(path);
        return kr::BlockIdentify{}(acquisition);
    }(); // the original acquisition handle has been destroyed
    ASSERT_EQ(blocks.size(), 2);
    EXPECT_EQ(blocks.last().id(), 1);
    ASSERT_TRUE(blocks.last_complete());
    EXPECT_EQ(blocks.last_complete()->id(), 0);
    ASSERT_TRUE(blocks.ongoing());
    EXPECT_EQ(blocks.ongoing()->id(), 1);
    EXPECT_EQ(blocks.at(-2).id(), 0);
    EXPECT_THROW((void)blocks.at(-3), kr::Error);
    EXPECT_THROW((void)blocks.at(2), kr::Error);
    const auto block = blocks.last();
    const auto data = block.read(std::vector<kr::Index>{1, 0});
    const auto same = blocks.read(-1, std::vector<kr::Index>{1, 0});
    EXPECT_TRUE(data.i.isApprox(same.i, 0));
    EXPECT_EQ(data.samples, block.samples());
    EXPECT_EQ(data.blocks, (std::vector<kr::Index>{1}));
    EXPECT_EQ(block.model_params().block, 1);
    const auto model = block.bind_model_params(ki::read_model_params_ecsv(ecsv()));
    EXPECT_EQ(model.block, 1);
    EXPECT_EQ(model.source_token, blocks.index().source_token);
    EXPECT_EQ(kr::SweepReduce{}(block.read()).bins.size(), 2);
    const auto standalone = [&] {
        ki::ToltecAcquisition acquisition(path);
        return kr::BlockIdentify{}(acquisition).last();
    }(); // both acquisition and collection handles have been destroyed
    EXPECT_TRUE(standalone.read().i.isApprox(block.read().i, 0));
    // The exported index is a const reference; a copied index is independent.
    static_assert(std::is_const_v<std::remove_reference_t<decltype(blocks.index())>>);
    auto detached = blocks.index();
    detached.block_table.sample_end(1) = 999;
    EXPECT_EQ(block.samples().end, 7);
}

TEST_F(ReductionIO, BoundBlocksRejectCloseAndRefreshButRetainLoadedData) {
    ki::ToltecAcquisition acquisition(raw(0));
    const auto blocks = kr::BlockIdentify{}(acquisition);
    const auto block = blocks.last();
    EXPECT_FALSE(blocks.last_complete());
    const auto raw = block.read();
    const auto model = block.model_params();
    const kr::TimeStreamSolver solver(model, raw.channels);
    auto moved = std::move(acquisition);
    EXPECT_FALSE(acquisition.is_open());
    EXPECT_NO_THROW((void)block.read());
    moved.refresh();
    EXPECT_TRUE(moved.is_open());
    EXPECT_THROW((void)block.read(), kr::Error);
    EXPECT_THROW((void)blocks.read_blocks(), kr::Error);
    EXPECT_THROW((void)block.model_params(), kr::Error);
    EXPECT_THROW((void)block.bind_model_params(model), kr::Error);
    EXPECT_EQ(block.samples(), raw.samples);
    EXPECT_EQ(block.info().samples, 7);
    const auto current = kr::BlockIdentify{}(moved).last();
    EXPECT_NO_THROW((void)current.read());
    moved.close();
    moved.close(); // explicit close is idempotent
    EXPECT_FALSE(moved.is_open());
    EXPECT_THROW((void)current.read(), kr::Error);
    EXPECT_THROW((void)current.model_params(), kr::Error);
    EXPECT_THROW((void)moved.refresh(), kr::Error);
    EXPECT_THROW((void)kr::BlockIdentify{}(moved), kr::Error);
    EXPECT_EQ(current.samples(), raw.samples);
    EXPECT_NO_THROW((void)kr::TimestreamReduce{}(raw, solver));
}

TEST_F(ReductionIO, EmptyBoundCollectionHasNoLastOrCompletedBlock) {
    ki::ToltecAcquisition acquisition(raw(0, false, true, 0));
    const auto blocks = kr::BlockIdentify{}(acquisition);
    EXPECT_EQ(blocks.size(), 0);
    EXPECT_FALSE(blocks.last_complete());
    EXPECT_FALSE(blocks.ongoing());
    EXPECT_THROW((void)blocks.last(), kr::Error);
    EXPECT_THROW((void)blocks.read(), kr::Error);
    EXPECT_THROW((void)blocks.at(0), kr::Error);
}


TEST_F(ReductionIO, StubModelGroupsPreserveSlotsNormalizationAndTargetGuards) {
    const auto path = raw(4);
    const auto stub = dir / "input_kids_model_stub.nc";
    const std::vector<std::string> matches{
        "Master", "ObsNum", "SubObsNum", "ScanNum", "RoachIndex",
        "TargSweepObsNum", "TargSweepSubObsNum", "TargSweepScanNum",
        "AccumLen", "LoCenterFreq", "DriveAtten", "SenseAtten",
        "ToneFreq", "ToneAmp", "TonePhase", "ToneMask"};
    {
        File f;
        nc(nc_open(path.c_str(), NC_WRITE, &f.id));
        for (const auto *name : {"Master", "TargSweepObsNum", "TargSweepSubObsNum",
                                 "TargSweepScanNum", "DriveAtten", "SenseAtten"}) {
            int v;
            const double value = 1;
            nc(nc_def_var(f.id, (std::string("Header.Toltec.") + name).c_str(), NC_DOUBLE, 0, nullptr, &v));
            nc(nc_put_var_double(f.id, v, &value));
        }
    }
    ASSERT_EQ(raw(4,false,true,7,false,true),stub);
    {
        File f;
        nc(nc_open(stub.c_str(), NC_WRITE, &f.id));
        YAML::Node target(YAML::NodeType::Sequence);
        for (const auto &name : matches) target.push_back("Header.Toltec." + name);
        const auto names = YAML::Dump(target);
        const std::string fields = "[Header.Toltec.ModelParams, Header.Toltec.ModelParamsHeader]";
        nc(nc_put_att_text(f.id, NC_GLOBAL, "tolteca_stub_match", names.size(), names.data()));
        nc(nc_put_att_text(f.id, NC_GLOBAL, "tolteca_stub_fields", fields.size(), fields.data()));
        const std::size_t start[]{1, 1 + kr::S21WithGainLinTrend::normI, 0}, count[]{1, 1, 2};
        const double gain[]{3, 3}, accumlen[]{8, 16};
        nc(nc_put_vara_double(f.id, f.var("Header.Toltec.ModelParams"), start, count, gain));
        model_header(f, 0, accumlen[0]);
        model_header(f, 1, accumlen[1]);
    }
    // Hypothetical two-timestream acquisition: the existing explicit-boundary
    // API supplies acquired extents; header capacity alone must not create blocks.
    {
        File f;
        nc(nc_open(path.c_str(), NC_WRITE, &f.id));
        const double kind = 0;
        nc(nc_put_var_double(f.id, f.var("Header.Toltec.ObsType"), &kind));
    }
    {
    const kr::BlockIdentify identify({.explicit_blocks = {{0, 3}, {3, 7}}});
    const auto original = identify(ki::ToltecAcquisition(path));
    const auto overridden = identify(ki::ToltecAcquisition(path, {{stub, ki::StubMode::override}}));
    const auto defaulted = identify(ki::ToltecAcquisition(path, {{stub, ki::StubMode::default_}}));
    ASSERT_EQ(overridden.size(), 2);
    for (kr::Index b = 0; b < overridden.size(); ++b) {
        const auto block = overridden.at(b);
        const auto input = block.read();
        const auto model = block.model_params();
        const auto baseline = original.at(b).model_params();
        const kr::TimeStreamSolver solver(model, input.channels);
        const double norm = kr::iq_normalization(*block.info().accumlen, *model.accumlen);
        const auto solved = kr::TimestreamReduce({.normalization = norm})(input, solver);
        // Independent direct-header solve checks that the stub uses its own
        // block slot and its own accumulation length, never slot zero for all.
        const kr::TimeStreamSolver direct(ki::read_model_params_header(stub, b), input.channels);
        const auto expected = kr::solve_timestream(input.i, input.q, direct, norm);
        EXPECT_TRUE(solved.x.isApprox(expected.x, 0));
        EXPECT_TRUE(solved.r.isApprox(expected.r, 0));
        EXPECT_TRUE(input.i.isApprox(original.at(b).read().i, 0));
        EXPECT_EQ(model.block, b);
        EXPECT_EQ(model.accumlen, b == 0 ? 8 : 16);
        EXPECT_TRUE(defaulted.at(b).model_params().parameters.isApprox(baseline.parameters, 0));
        EXPECT_EQ(defaulted.at(b).model_params().accumlen, baseline.accumlen);
        if (b == 0) EXPECT_TRUE(model.parameters.isApprox(baseline.parameters, 0));
        else EXPECT_FALSE(model.parameters.isApprox(baseline.parameters, 0));
        const auto tail = block.read({}, kr::SampleRange{block.samples().end - 1, block.samples().end});
        EXPECT_TRUE(kr::TimestreamReduce({.normalization = norm})(tail, solver).x.isApprox(solved.x.bottomRows(1), 0));
        const kr::TimeStreamSolver wrong(overridden.at(1 - b).model_params(), input.channels);
        EXPECT_THROW((void)kr::TimestreamReduce{}(input, wrong), kr::Error);
    }
    }
    // Blocks retained by the collection keep their own acquisition/model source.
    // They neither require I/Q in the stub nor replace raw sample coordinates.
    const auto builtin = ki::read_model_params_header(path, 1);
    const auto header_only = ki::read_model_params_header(stub, 1);
    const auto effective = ki::ToltecAcquisition(path, {{stub, ki::StubMode::override}}).read_model_params_header(1);
    EXPECT_TRUE(effective.parameters.isApprox(header_only.parameters, 0));
    EXPECT_FALSE(effective.parameters.isApprox(builtin.parameters, 0));
    EXPECT_EQ(effective.accumlen, 16);
    EXPECT_EQ(ki::read_model_params_header(path, 0, {{stub, ki::StubMode::override}}).accumlen, 8);
    EXPECT_TRUE(ki::read_model_params_header(path, 1, {{stub, ki::StubMode::default_}}).parameters.isApprox(builtin.parameters, 0));
    {
        File f;
        nc(nc_open(path.c_str(), NC_WRITE, &f.id));
        nc(nc_rename_var(f.id, f.var("Header.Toltec.ModelParams"), "unused_params"));
    }
    EXPECT_THROW((void)ki::read_model_params_header(path, 1, {{stub, ki::StubMode::default_}}), kr::Error);
    {
        File f;
        nc(nc_open(path.c_str(), NC_WRITE, &f.id));
        nc(nc_rename_var(f.id, f.var("Header.Toltec.ModelParamsHeader"), "unused_header"));
    }
    EXPECT_TRUE(ki::read_model_params_header(path, 1, {{stub, ki::StubMode::default_}}).parameters.isApprox(header_only.parameters, 0));
    {
        File f;
        nc(nc_open(stub.c_str(), NC_WRITE, &f.id));
        const double other = 43;
        nc(nc_put_var_double(f.id, f.var("Header.Toltec.ObsNum"), &other));
    }
    EXPECT_THROW((void)ki::read_model_params_header(path, 1, {{stub, ki::StubMode::override}}), kr::Error);
}

TEST_F(ReductionIO, StubRulesResolveOneOrderedPathWithoutDiscovery) {
    const auto entries = YAML::Load(R"([
        {path: 'model files', name: '{stem}_kids_model_stub.nc', mode: override},
        {filepath: defaults.nc, mode: default}])");
    const auto result = ki::resolve_stubs(entries, dir / "target.nc", dir);
    ASSERT_EQ(result.size(), 2);
    EXPECT_EQ(result[0].filepath, dir / "model files/target_kids_model_stub.nc");
    EXPECT_EQ(result[0].mode, ki::StubMode::override);
    EXPECT_EQ(result[1].filepath, dir / "defaults.nc");
    EXPECT_EQ(result[1].mode, ki::StubMode::default_);
    EXPECT_THROW((void)ki::resolve_stubs(YAML::Load("[{path: x, name: y, filepath: z, mode: override}]"), dir / "target.nc"), kr::Error);
    EXPECT_THROW((void)ki::read_model_params_header(raw(), 0, result), kr::Error);
}
