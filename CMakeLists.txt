cmake_minimum_required(VERSION 3.25)

project(
    kidscpp
    VERSION 3.1.0
    DESCRIPTION "KIDs timestream processing for TolTEC"
    HOMEPAGE_URL "https://github.com/toltec-astro/kidscpp"
    LANGUAGES CXX
)

include(CTest)
include(GNUInstallDirs)

option(KIDS_BUILD_DOCS "Enable the Doxygen API documentation target" OFF)

find_package(TulaCMake 3 CONFIG REQUIRED)
find_package(Eigen3 3.4 CONFIG REQUIRED)
find_package(netCDF CONFIG REQUIRED)
# NetCDF 4.9 static exports can reference the HL target without requesting it.
if(netCDF_HAS_HDF5 AND NOT TARGET hdf5::hdf5_hl)
    find_package(HDF5 REQUIRED COMPONENTS C HL)
endif()
find_package(
    tula 3.1 CONFIG REQUIRED
    COMPONENTS
        core
        logging
        ecsv
        eigen
        netcdf
        enum
        grppi
        fitting
)

add_library(kids_reduction STATIC
    src/kids/reduce/acquisition.cpp
    src/kids/reduce/sweep.cpp
    src/kids/reduce/timestream.cpp
    src/kids/reduce/joint.cpp
)
add_library(kids::reduce ALIAS kids_reduction)
set_target_properties(kids_reduction PROPERTIES EXPORT_NAME reduce POSITION_INDEPENDENT_CODE ON)
target_compile_features(kids_reduction PUBLIC cxx_std_23)
target_include_directories(kids_reduction PUBLIC
    "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
)
target_link_libraries(kids_reduction PUBLIC Eigen3::Eigen)

add_library(kids_fitting STATIC src/kids/reduce/fit.cpp)
add_library(kids::fitting ALIAS kids_fitting)
set_target_properties(kids_fitting PROPERTIES EXPORT_NAME fitting POSITION_INDEPENDENT_CODE ON)
target_link_libraries(kids_fitting PUBLIC kids::reduce PRIVATE tula::fitting)

add_library(kids_io STATIC src/kids/io/reader.cpp src/kids/io/writer.cpp src/kids/io/joint_writer.cpp)
add_library(kids::io ALIAS kids_io)
set_target_properties(kids_io PROPERTIES EXPORT_NAME io POSITION_INDEPENDENT_CODE ON)
target_link_libraries(kids_io PUBLIC kids::reduce PRIVATE netCDF::netcdf tula::ecsv)

add_library(kids_workflow STATIC src/kids/reduce/workflow.cpp)
add_library(kids::workflow ALIAS kids_workflow)
set_target_properties(kids_workflow PROPERTIES EXPORT_NAME workflow POSITION_INDEPENDENT_CODE ON)
target_link_libraries(kids_workflow PUBLIC kids::io kids::fitting PRIVATE tula::grppi tula::logging)

add_library(kidscpp_config INTERFACE)
add_library(kids::config ALIAS kidscpp_config)
set_target_properties(kidscpp_config PROPERTIES EXPORT_NAME config)
tula_cmake_generate_config_header(
    TARGET kidscpp_config
    INPUT "${CMAKE_CURRENT_SOURCE_DIR}/include/kids/config.h.in"
    OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/generated/kids/config.h"
    BUILD_INCLUDE_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated"
)

add_library(kids STATIC)
add_library(kids::kids ALIAS kids)
set_target_properties(kids PROPERTIES EXPORT_NAME kids)
tula_cmake_target_defaults(TARGET kids)
set(KIDSCPP_PACKAGE_SPEC "" CACHE STRING "Concrete Spack package spec")
set(KIDSCPP_DAG_HASH "" CACHE STRING "Concrete Spack dependency DAG hash")
tula_cmake_generate_version_header(
    TARGET kids
    OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/generated/kids/version.h"
    BUILD_INCLUDE_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated"
    NAMESPACE "kids::build"
    VERSION "${PROJECT_VERSION}"
    SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}"
    PACKAGE_SPEC "${KIDSCPP_PACKAGE_SPEC}"
    DAG_HASH "${KIDSCPP_DAG_HASH}"
)
target_sources(
    kids
    PRIVATE
        src/kids/toltec/timestream.cpp
        src/kids/timestream/solver.cpp
        src/kids/timestream/solverresult.cpp
        src/kids/io/joint_writer_cxx.cpp
)
target_include_directories(
    kids
    PUBLIC
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
)
target_link_libraries(
    kids
    PUBLIC
        tula::core
        tula::logging
        tula::ecsv
        tula::eigen
        tula::netcdf
        tula::enum
        tula::grppi
        kids::config
        kids::reduce
        kids::io
        netCDF::netcdf
)

install(
    DIRECTORY include/
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    PATTERN "config.h.in" EXCLUDE
)
install(
    FILES
        "${CMAKE_CURRENT_BINARY_DIR}/generated/kids/config.h"
        "${CMAKE_CURRENT_BINARY_DIR}/generated/kids/version.h"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/kids"
)
tula_cmake_install_package(
    PACKAGE kidscpp
    EXPORT kidscppTargets
    NAMESPACE kids::
    VERSION "${PROJECT_VERSION}"
    TARGETS kids kids_reduction kids_fitting kids_io kids_workflow kidscpp_config
    CONFIG_TEMPLATE "${CMAKE_CURRENT_SOURCE_DIR}/cmake/kidscppConfig.cmake.in"
)

option(KIDS_BUILD_CLI "Build the standalone Kidscpp command" ON)
if(KIDS_BUILD_CLI)
    find_package(CLI11 2.4 CONFIG REQUIRED)
    add_executable(kidscpp src/kids/main.cpp)
    set_target_properties(kidscpp PROPERTIES INSTALL_RPATH_USE_LINK_PATH TRUE)
    target_link_libraries(kidscpp PRIVATE kids::workflow kids::config CLI11::CLI11 tula::ecsv tula::logging)
    install(TARGETS kidscpp RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
endif()

option(
    KIDS_BUILD_TESTS
    "Build and run Kidscpp behavior tests"
    "${PROJECT_IS_TOP_LEVEL}"
)
option(KIDS_BUILD_PYTHON "Build optional Python interfaces to the native libraries" OFF)
if(KIDS_BUILD_PYTHON)
    add_subdirectory(python)
endif()
if(KIDS_BUILD_TESTS)
    set(
        TOLTECA_TEST_DATA_ROOT
        ""
        CACHE PATH
        "Path to the tolteca_test_data checkout used by real NetCDF tests"
    )
    if(NOT TOLTECA_TEST_DATA_ROOT)
        set(_tolteca_test_data_candidate
            "${CMAKE_CURRENT_SOURCE_DIR}/../tolteca_test_data")
        if(IS_DIRECTORY "${_tolteca_test_data_candidate}")
            cmake_path(
                ABSOLUTE_PATH _tolteca_test_data_candidate
                NORMALIZE
                OUTPUT_VARIABLE TOLTECA_TEST_DATA_ROOT
            )
        endif()
    endif()
    string(
        CONCAT _kids_real_fixture
        "${TOLTECA_TEST_DATA_ROOT}/data_lmt/toltec/ics/toltec0/"
        "toltec0_018230_111_0000_2024_05_20_13_40_08_timestream.nc"
    )
    if(EXISTS "${_kids_real_fixture}")
        set(KIDS_HAS_REAL_TEST_DATA 1)
    else()
        set(KIDS_HAS_REAL_TEST_DATA 0)
        message(
            STATUS
            "(kidscpp) real NetCDF test disabled: fixture not found"
        )
    endif()
    add_subdirectory(tests)
endif()

if(KIDS_BUILD_DOCS)
    add_subdirectory(docs)
endif()
