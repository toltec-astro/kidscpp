#include <gtest/gtest.h>
#include <kids/toltec/timestream.h>
#include <kids/model/flags.h>
#include <yaml-cpp/yaml.h>
#include <cstdlib>
#include <kids/timestream/solver.h>
#include <kids/data/types.h>

#include <Eigen/Core>

#include <filesystem>
#include <random>
#include <string>
#include <vector>

namespace {

auto make_raw_timestream() -> kids::TimeStreamSolver::RawTimeStreamData {
    using kids::internal::RMatrixXd;

    kids::TimeStreamSolver::RawTimeStreamData data;
    Eigen::MatrixXd tone_data(14, 1);
    tone_data.col(0) << 100.0, // f_in
        100.0,                 // fp
        2.0,                   // Qr
        4.0,                   // Qc
        100.0,                 // fr
        2.0,                   // A
        1.0,                   // normI
        0.0,                   // normQ
        0.0,                   // slopeI
        0.0,                   // slopeQ
        0.0,                   // interceptI
        0.0,                   // interceptQ
        100.0,                 // f_out
        256.0;                 // flag: retained even when the inverse is computable
    data.wcs.tone_axis = kids::ToneAxis{std::move(tone_data), std::vector<std::string>{
                                                                  "f_in",
                                                                  "fp",
                                                                  "Qr",
                                                                  "Qc",
                                                                  "fr",
                                                                  "A",
                                                                  "normI",
                                                                  "normQ",
                                                                  "slopeI",
                                                                  "slopeQ",
                                                                  "interceptI",
                                                                  "interceptQ",
                                                                  "f_out",
                                                                  "flag",
                                                              }};
    data.is.data = RMatrixXd::Constant(4, 1, 1.0);
    data.qs.data = RMatrixXd::Zero(4, 1);
    data.meta.set("fsmp", 488.0);
    data.meta.set("accumlen", 1 << 19);
    data.meta.set("obsid", 20'000);
    data.meta.set("master", 0);
    data.meta.set("flo_center", 0.0);
    data.wcs.time_axis.data = kids::internal::RMatrixXi::Zero(4, 6);
    return data;
}

} // namespace

TEST(TimestreamSolver, ConvertsIqToDetuningAndDissipation) {
    const auto data = make_raw_timestream();
    const kids::TimeStreamSolver solver{
        {{"exmode", "seq"}, {"extra_output", false}, {"normalization", 1.0}}};

    auto result = solver(data);
    result.flags(1,0) = kids::reduce::outside_domain;
    result.flags(2,0) = kids::reduce::unstable_response;

    ASSERT_EQ(result.data_out.xs.data.rows(), 4);
    ASSERT_EQ(result.data_out.xs.data.cols(), 1);
    EXPECT_TRUE(result.data_out.xs.data.isConstant(0.25));
    EXPECT_TRUE(result.data_out.rs.data.isConstant(0.125));
    EXPECT_FALSE(result.extra_output);
    EXPECT_EQ(result.data_out.meta.get_str("modelspec"), "S21WithGainLinTrend");
    EXPECT_EQ(result.data_out.meta.get_str("kind"), "SolvedTimeStream");
    struct Temporary {
        std::filesystem::path path =
            std::filesystem::temp_directory_path() /
            ("kidscpp-legacy-" + std::to_string(std::random_device{}()) + ".nc");
        ~Temporary() {
            std::error_code error;
            std::filesystem::remove(path, error);
        }
    } file;
    {
        kids::TimeStreamSolverResult::NcFileIO output(file.path.string());
        result.save_to_nc(output);
    }
    netCDF::NcFile output(file.path.string(), netCDF::NcFile::read);
    std::array<char, 1024> kind{};
    output.getVar("kind").getVar(kind.data());
    EXPECT_EQ(std::string(kind.data()), "SolvedTimeStream");
    EXPECT_EQ(kind.back(), '\0');
    std::array<unsigned short, 4> flags{};
    output.getVar("Data.Kids.flags").getVar(flags.data());
    EXPECT_EQ(flags, (std::array<unsigned short, 4>{0, 256, 2048, 0}));
    double fit_flag = 0;
    output.getVar("Header.Kids.fit_flag").getVar(&fit_flag);
    EXPECT_EQ(fit_flag, 256);
}

TEST(TimestreamSolver, BadModelRemainsInItsOriginalChannelSlot) {
    auto data = make_raw_timestream();
    const kids::TimeStreamSolver solver{{{"normalization", 1.0}}};
    data.wcs.tone_axis.data(2, 0) = -2; // Qr
    auto result = solver(data);
    EXPECT_EQ(result.calibration.fit_flags, (std::vector<std::uint32_t>{256}));
    EXPECT_EQ(result.calibration_flags(0), kids::reduce::nonphysical_model);
    EXPECT_TRUE(result.data_out.xs.data.isConstant(0.25));
    data.wcs.tone_axis.data(6, 0) = 0; // zero complex gain
    result = solver(data);
    EXPECT_EQ(result.data_out.xs.data.cols(), 1);
    EXPECT_TRUE(result.data_out.xs.data.array().isNaN().all());
    EXPECT_TRUE((result.flags.array() == kids::reduce::invalid_model).all());
}

TEST(TimestreamSolver, RejectsDiscoveryAndNeverFallsBackFromAnExplicitFile) {
    const auto data = make_raw_timestream();
    const kids::TimeStreamSolver solver{{{"normalization", 1.0}}};
    EXPECT_THROW((void)solver(data, {{"fitreportdir", std::string("/tmp")}}),
                 kids::reduce::Error);
    EXPECT_THROW(
        (void)solver(data, {{"fitreportfile", std::string("/missing-kidscpp-calibration.ecsv")}}),
        kids::reduce::Error);
    const kids::TimeStreamSolver no_normalization{{}};
    EXPECT_THROW((void)no_normalization(data), kids::reduce::Error);
}

TEST(TimestreamSolver, OwnsContextAndHandlesEmptyAndFractionalNormalization) {
    const kids::TimeStreamSolver solver{{{"calibration_accumlen", double(1 << 20)}}};
    auto result = solver(make_raw_timestream());
    EXPECT_TRUE(result.data_out.xs.data.isConstant(0.125));
    EXPECT_EQ(result.data.meta.get_typed<int>("obsid"), 20000);
    auto data = make_raw_timestream();
    data.is.data.resize(0, 1);
    data.qs.data.resize(0, 1);
    auto empty = solver(data);
    EXPECT_EQ(empty.data_out.xs.data.rows(), 0);
    EXPECT_EQ(empty.flags.cols(), 1);
    EXPECT_EQ(empty.its.size(), 0);
    EXPECT_EQ(data.wcs.array_n_dim(), 2);
    auto column = data.wcs.tone_axis.array_index_to_world_values(0);
    EXPECT_DOUBLE_EQ(column(0), 100);
    const auto diagnostic = solver(make_raw_timestream(), {{"extra_output", true}});
    EXPECT_EQ(diagnostic.its.rows(), 4);
    EXPECT_TRUE(diagnostic.xs_psd.allFinite());
    EXPECT_EQ(diagnostic.psd_fbins.size(), 3);
}

TEST(TimestreamSolver, NeverInterpretsAnUnknownHeaderSchemaAsGainLinTrend) {
    auto data = make_raw_timestream();
    data.meta.set("model_schema", std::string("{name: FutureModel, version: 1, parameters: [{name: Qr, unit: ''}]}"));
    kids::TimeStreamSolver solver({});
    EXPECT_THROW((void)solver(data), kids::reduce::Error);
}

TEST(TimestreamSolver, OmittingJointOutputsPreservesRealChannelResultsAndCalibration) {
    const auto *path = std::getenv("KIDS_OUTPUT_SCOPE_MANIFEST");
    if (!path) GTEST_SKIP() << "Set KIDS_OUTPUT_SCOPE_MANIFEST to the all-network comparison input config";
    const auto config = YAML::LoadFile(path);
    for (const auto &item : config["inputs"][0]["data_items"]) {
        if (!item["stubs"]) continue;
        const auto source = item["filepath"].as<std::string>();
        SCOPED_TRACE(source);
        auto raw = kids::toltec::read_raw_timestream_slice(source, {0, 8, 1});
        kids::TimeStreamSolver solver({{"model_params_nc",source},
                                      {"stubs",YAML::Dump(item["stubs"])}});
        const auto all = solver(raw);
        const auto channels = solver(raw, {{"joint_output",false}});
        ASSERT_FALSE(all.joint.empty());
        auto full=std::find_if(all.joint.begin(),all.joint.end(),[](auto &g){return g.calibration.resonator_ids.size()>1;});
        ASSERT_NE(full,all.joint.end());
        auto gid=full->calibration.group_id;
        YAML::Node requested(YAML::NodeType::Sequence); requested.push_back(gid);
        auto selected=solver(raw,{{"joint_groups",YAML::Dump(requested)}});
        ASSERT_EQ(selected.joint.size(),1);
        EXPECT_EQ(selected.joint.front().calibration.group_id,gid);
        EXPECT_TRUE((selected.joint.front().flags==full->flags).all());
        auto compare=[](const auto &left,const auto &right) {
            ASSERT_EQ(left.rows(),right.rows()); ASSERT_EQ(left.cols(),right.cols());
            for(Eigen::Index r=0;r<left.rows();++r) for(Eigen::Index c=0;c<left.cols();++c)
                EXPECT_TRUE(left(r,c)==right(r,c) || (std::isnan(left(r,c))&&std::isnan(right(r,c))));
        };
        compare(selected.joint.front().r,full->r);
        compare(selected.joint.front().fr,full->fr);
        compare(selected.joint.front().x,full->x);
        EXPECT_THROW(solver(raw,{{"joint_groups",std::string("[]")}}),kids::reduce::Error);
        requested.push_back(gid);
        EXPECT_THROW(solver(raw,{{"joint_groups",YAML::Dump(requested)}}),kids::reduce::Error);
        EXPECT_EQ(selected.calibration.joint_models.size(),all.calibration.joint_models.size());
        EXPECT_EQ(selected.flags,all.flags);
        EXPECT_THROW(solver(raw,{{"joint_groups",std::string("[missing-group]")}}),kids::reduce::Error);

        EXPECT_TRUE(channels.joint.empty());
        EXPECT_EQ(all.calibration.joint_models.size(), channels.calibration.joint_models.size());
        EXPECT_EQ(all.calibration.fit_flags, channels.calibration.fit_flags);
        EXPECT_EQ(all.calibration.channels, channels.calibration.channels);
        EXPECT_TRUE((all.calibration_flags == channels.calibration_flags).all());
        EXPECT_EQ(all.flags, channels.flags);
        for (Eigen::Index j=0;j<all.flags.cols();++j)
            for (Eigen::Index i=0;i<all.flags.rows();++i) {
                auto eq=[](double a,double b) {return a==b || (std::isnan(a)&&std::isnan(b));};
                EXPECT_TRUE(eq(all.data_out.rs.data(i,j),channels.data_out.rs.data(i,j)));
                EXPECT_TRUE(eq(all.data_out.xs.data(i,j),channels.data_out.xs.data(i,j)));
                if (all.calibration.fit_flags[j] & kids::reduce::fit_joint_required)
                    EXPECT_NE(channels.flags(i,j), 0);
            }
    }
}
