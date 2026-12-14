cmake_minimum_required(VERSION 3.25)
project(kidscpp
    DESCRIPTION
        "KIDs data processing for TolTEC"
    HOMEPAGE_URL
        "https://toltec-astro.github.io/kidscpp"
    LANGUAGES CXX
    )

# Every dependency is an installed package, found as Kidscpp 3.x and
# Citlali 4.2 find them: TulaCMake, the Tula components, and the libraries
# Tula does not provide.
include(GNUInstallDirs)

find_package(TulaCMake 3 CONFIG REQUIRED)
find_package(
    tula 3.1 CONFIG REQUIRED
    COMPONENTS
        core
        logging
        yaml
        ecsv
        eigen
        netcdf
        enum
        cli
        perflibs
        grppi
        fitting
)
find_package(re2 CONFIG REQUIRED)
find_package(gram_savitzky_golay CONFIG REQUIRED)

set(KIDSCPP_VERSION "unknown" CACHE STRING "Version that kids --version prints.")

add_library(kids STATIC)
tula_cmake_target_defaults(TARGET kids)
target_sources(kids
    PRIVATE
        # "src/kids/proc/proc.cpp"
        "src/kids/core/io.cpp"
        "src/kids/toltec/ncfile.cpp"
        "src/kids/sweep/finder.cpp"
        "src/kids/sweep/finderresult.cpp"
        "src/kids/sweep/fitter.cpp"
        "src/kids/sweep/fitter_tonelist.cpp"
        "src/kids/sweep/fitresult.cpp"
        "src/kids/timestream/solver.cpp"
        "src/kids/timestream/solverresult.cpp"
        )
target_include_directories(kids PUBLIC "include")
target_link_libraries(kids
    PUBLIC
        tula::core
        tula::logging
        tula::yaml
        tula::ecsv
        tula::eigen
        tula::netcdf
        tula::enum
        tula::cli
        tula::perflibs
        tula::grppi
        tula::fitting
        re2::re2
        gram_savitzky_golay::gram_savitzky_golay
        )
# The level of the tula_cmake logging module for Release builds.
target_compile_definitions(kids PUBLIC LOGLEVEL=Debug)
add_library(kids::kids ALIAS kids)

# The kids program.
set(config_header_dir "${CMAKE_CURRENT_BINARY_DIR}/config_header")
string(TIMESTAMP KIDSCPP_BUILD_TIMESTAMP)
configure_file(cmake/config.h.in "${config_header_dir}/kidscpp_config/config.h" @ONLY)
configure_file(cmake/gitversion.h.in "${config_header_dir}/kidscpp_config/gitversion.h" @ONLY)

add_executable(kids_cli)
tula_cmake_target_defaults(TARGET kids_cli)
target_sources(kids_cli
    PRIVATE
        "src/kids/cli/main.cpp"
        )
target_link_libraries(kids_cli PRIVATE kids::kids)
target_include_directories(kids_cli PRIVATE "${config_header_dir}")
set_property(TARGET kids_cli PROPERTY RULE_LAUNCH_COMPILE "\"${CMAKE_COMMAND}\" -E time")
set_property(TARGET kids_cli PROPERTY OUTPUT_NAME kids)

install(TARGETS kids_cli RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
