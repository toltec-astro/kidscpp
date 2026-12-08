cmake_minimum_required(VERSION 3.20)
project(kidscpp
    DESCRIPTION
        "KIDs data processing for TolTEC"
    HOMEPAGE_URL
        "https://toltec-astro.github.io/kidscpp"
    LANGUAGES CXX
    )

# Every dependency is an installed package. The compile settings are those
# that tula_cmake 6af2fe2 gave this line (common_settings, perflibs, logging
# and the Grppi module).
include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if (CMAKE_CXX_COMPILER_ID STREQUAL GNU)
    add_compile_options(-Wno-deprecated-declarations -faligned-new)
endif()

set(default_loglevel "Trace")
if (CMAKE_BUILD_TYPE MATCHES "^(Release|MinSizeRel)$")
    set(default_loglevel "Debug")
endif()
set(LOGLEVEL "${default_loglevel}" CACHE STRING "Choose the minimum log level to enable.")
set_property(CACHE LOGLEVEL PROPERTY STRINGS "Trace" "Debug" "Info" "Warning" "Error")

set(KIDSCPP_VERSION "unknown" CACHE STRING "Version that kids --version prints.")

find_package(OpenMP)
find_package(Threads REQUIRED)
find_package(tula REQUIRED CONFIG)
find_package(fmt 8.0 REQUIRED CONFIG)
find_package(spdlog 1.9 REQUIRED CONFIG)
find_package(TulaMetaEnum REQUIRED CONFIG)
find_package(TulaBitmask REQUIRED CONFIG)
find_package(clipp REQUIRED CONFIG)
find_package(yaml-cpp REQUIRED CONFIG)
# netcdf-cxx4 installs its package configuration in lib/cmake/netCDF.
find_package(netCDFCxx REQUIRED CONFIG PATH_SUFFIXES lib/cmake/netCDF)
find_package(Eigen3 3.4 REQUIRED CONFIG)
find_package(Ceres REQUIRED CONFIG)
find_package(TulaGrppi REQUIRED CONFIG)
find_package(TulaCsvParser REQUIRED CONFIG)
find_package(re2 REQUIRED CONFIG)
find_package(gram_savitzky_golay REQUIRED CONFIG)

add_library(kids STATIC)
target_sources(kids
    PRIVATE
        # "src/kids/proc/proc.cpp"
        "src/kids/core/io.cpp"
        "src/kids/toltec/ncfile.cpp"
        "src/kids/sweep/finder.cpp"
        "src/kids/sweep/finderresult.cpp"
        "src/kids/sweep/fitter.cpp"
        "src/kids/sweep/fitresult.cpp"
        "src/kids/timestream/solver.cpp"
        "src/kids/timestream/solverresult.cpp"
        )
target_include_directories(kids PUBLIC "include")
target_link_libraries(kids
    PUBLIC
        tula::headers
        Threads::Threads
        $<$<BOOL:${OpenMP_CXX_FOUND}>:OpenMP::OpenMP_CXX>
        spdlog::spdlog
        fmt::fmt
        tula_deps::meta_enum
        tula_deps::bitmask
        clipp::clipp
        yaml-cpp
        netCDF::netcdf-cxx4
        Eigen3::Eigen
        Ceres::ceres
        tula_deps::grppi
        tula_deps::csv_parser
        re2::re2
        gram_savitzky_golay::gram_savitzky_golay
        )
target_compile_definitions(kids
    PUBLIC
        LOGLEVEL=${LOGLEVEL}
        USE_OPENMP_LIB=gnu
        USE_INTEL_ONEAPI=OFF
        USE_MKL_THREAD=sequential
        HAS_OPENMP=$<BOOL:${OpenMP_CXX_FOUND}>
        HAS_MKL=0
        HAS_THREADS=1
        $<$<BOOL:${OpenMP_CXX_FOUND}>:GRPPI_OMP>
        )
add_library(kids::kids ALIAS kids)

# The kids program.
set(config_header_dir "${CMAKE_CURRENT_BINARY_DIR}/config_header")
string(TIMESTAMP KIDSCPP_BUILD_TIMESTAMP)
configure_file(cmake/config.h.in "${config_header_dir}/kidscpp_config/config.h" @ONLY)
configure_file(cmake/gitversion.h.in "${config_header_dir}/kidscpp_config/gitversion.h" @ONLY)

add_executable(kids_cli)
target_sources(kids_cli
    PRIVATE
        "src/kids/cli/main.cpp"
        )
target_link_libraries(kids_cli PRIVATE kids::kids)
target_include_directories(kids_cli PRIVATE "${config_header_dir}")
set_property(TARGET kids_cli PROPERTY RULE_LAUNCH_COMPILE "\"${CMAKE_COMMAND}\" -E time")
set_property(TARGET kids_cli PROPERTY OUTPUT_NAME kids)

install(TARGETS kids_cli RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
