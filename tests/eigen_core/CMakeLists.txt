cmake_minimum_required(VERSION 3.25)
project(kidscpp_eigen_core_tests LANGUAGES CXX)

# An independent scientific-core gate. Eigen3_DIR chooses either the deployment
# version or a newer Eigen without pulling an incompatible full Tula/Ceres DAG.
find_package(Eigen3 CONFIG REQUIRED)
find_package(GTest CONFIG REQUIRED)
enable_testing()
get_filename_component(KIDS_SOURCE "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
add_executable(kids_eigen_core
    "${KIDS_SOURCE}/src/kids/reduction/acquisition.cpp"
    "${KIDS_SOURCE}/src/kids/reduction/sweep.cpp"
    "${KIDS_SOURCE}/src/kids/reduction/timestream.cpp"
    "${KIDS_SOURCE}/tests/test_reduction.cpp")
target_include_directories(kids_eigen_core PRIVATE "${KIDS_SOURCE}/include")
target_compile_features(kids_eigen_core PRIVATE cxx_std_23)
target_link_libraries(kids_eigen_core PRIVATE Eigen3::Eigen GTest::gtest_main)
include(GoogleTest)
gtest_discover_tests(kids_eigen_core)
