cmake_minimum_required(VERSION 3.25)
project(kidscpp_legacy_model_consumer LANGUAGES CXX)
find_package(kidscpp CONFIG REQUIRED COMPONENTS fitting)
find_package(tula CONFIG REQUIRED COMPONENTS fitting enum)
if(NOT EXISTS "${LEGACY_KIDS_SOURCE}/include/kids/sweep/model.h")
    message(FATAL_ERROR "Set LEGACY_KIDS_SOURCE to a read-only v1 checkout")
endif()
add_executable(legacy_model_consumer main.cpp)
target_compile_definitions(legacy_model_consumer PRIVATE
    LEGACY_MODEL_HEADER="${LEGACY_KIDS_SOURCE}/include/kids/sweep/model.h"
    FIT_FIXTURE="${CMAKE_CURRENT_SOURCE_DIR}/../conformance/fitting-v1.txt")
target_link_libraries(legacy_model_consumer PRIVATE kids::fitting tula::fitting tula::enum)
enable_testing()
add_test(NAME legacy_model_consumer COMMAND legacy_model_consumer)
