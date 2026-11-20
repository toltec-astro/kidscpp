find_package(GTest CONFIG REQUIRED)

include(GoogleTest)

foreach(_name toltec_timestream welch solver reduction reduction_io conformance physical_solver)
    add_executable("kids_test_${_name}" "test_${_name}.cpp")
    target_link_libraries(
        "kids_test_${_name}"
        PRIVATE kids::kids GTest::gtest_main
    )
    target_compile_features("kids_test_${_name}" PRIVATE cxx_std_23)
    gtest_discover_tests(
        "kids_test_${_name}"
        TEST_PREFIX "kidscpp::"
        DISCOVERY_TIMEOUT 30
        PROPERTIES
            ENVIRONMENT
                "TOLTECA_TEST_DATA_ROOT=${TOLTECA_TEST_DATA_ROOT}"
    )
endforeach()
target_compile_definitions(kids_test_conformance PRIVATE KIDS_CONFORMANCE_FILE="${CMAKE_CURRENT_SOURCE_DIR}/conformance/v1.yaml")
target_compile_definitions(kids_test_conformance PRIVATE KIDS_ACQUISITION_CONFORMANCE_FILE="${CMAKE_CURRENT_SOURCE_DIR}/conformance/acquisition-v1.yaml")

target_link_libraries(kids_test_reduction_io PRIVATE kids::workflow)
if(KIDS_BUILD_CLI)
    add_dependencies(kids_test_reduction_io kidscpp)
    target_compile_definitions(kids_test_reduction_io PRIVATE KIDS_CLI_PATH="$<TARGET_FILE:kidscpp>")
endif()

target_compile_definitions(
    kids_test_toltec_timestream
    PRIVATE KIDS_HAS_REAL_TEST_DATA=${KIDS_HAS_REAL_TEST_DATA}
)

add_executable(kids_test_fit test_fit.cpp)
target_compile_definitions(kids_test_fit PRIVATE KIDS_FIT_FIXTURE="${CMAKE_CURRENT_SOURCE_DIR}/conformance/fitting-v1.txt")
target_link_libraries(kids_test_fit PRIVATE kids::fitting GTest::gtest_main)
gtest_discover_tests(kids_test_fit TEST_PREFIX "kidscpp::" DISCOVERY_TIMEOUT 30)

add_executable(kids_joint_recovery joint_recovery.cpp)
target_link_libraries(kids_joint_recovery PRIVATE kids::kids tula::yaml)

add_executable(kids_model_report model_report.cpp)
target_link_libraries(kids_model_report PRIVATE kids::kids tula::yaml)
