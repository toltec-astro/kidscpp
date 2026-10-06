find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(nanobind CONFIG QUIET)
if(NOT nanobind_FOUND)
    execute_process(COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
        OUTPUT_VARIABLE _nanobind_dir OUTPUT_STRIP_TRAILING_WHITESPACE
        RESULT_VARIABLE _nanobind_discovery)
    if(_nanobind_discovery EQUAL 0)
        list(APPEND CMAKE_PREFIX_PATH "${_nanobind_dir}")
    endif()
    find_package(nanobind CONFIG REQUIRED)
endif()
if(nanobind_VERSION VERSION_LESS "2.12")
    message(FATAL_ERROR "Kidscpp Python bindings require nanobind >= 2.12")
endif()

# Bind the production targets. No numerical implementation lives in this directory.
nanobind_add_module(_core NB_STATIC bindings/core.cpp bindings/records.cpp)
target_link_libraries(_core PRIVATE kids::reduce kids::config)
nanobind_add_module(_native NB_STATIC bindings/native.cpp)
target_link_libraries(_native PRIVATE kids::workflow kids::config)
foreach(_module _core _native)
    set_target_properties(${_module} PROPERTIES
        LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/kidscpp"
        INSTALL_RPATH_USE_LINK_PATH TRUE)
endforeach()

set(KIDS_PYTHON_INSTALL_DIR
    "${CMAKE_INSTALL_LIBDIR}/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages"
    CACHE STRING "Python package destination, relative to the Kidscpp installation prefix")
foreach(_file __init__.py reduce.py reduction.py workflow.py io.py fitting.py)
    configure_file("kidscpp/${_file}" "kidscpp/${_file}" COPYONLY)
    install(FILES "kidscpp/${_file}" DESTINATION "${KIDS_PYTHON_INSTALL_DIR}/kidscpp")
endforeach()
install(TARGETS _core _native LIBRARY DESTINATION "${KIDS_PYTHON_INSTALL_DIR}/kidscpp")
configure_file(kidscpp.dist-info/METADATA.in kidscpp-${PROJECT_VERSION}.dist-info/METADATA @ONLY)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/kidscpp-${PROJECT_VERSION}.dist-info/METADATA"
    DESTINATION "${KIDS_PYTHON_INSTALL_DIR}/kidscpp-${PROJECT_VERSION}.dist-info")

if(KIDS_BUILD_TESTS)
    execute_process(COMMAND "${Python_EXECUTABLE}" -c "import numpy, pytest, yaml"
        RESULT_VARIABLE _python_test_dependencies)
    if(NOT _python_test_dependencies EQUAL 0)
        message(FATAL_ERROR "Python binding tests require numpy, pytest and PyYAML in Python_EXECUTABLE")
    endif()
    add_test(NAME kidscpp::python
        COMMAND "${CMAKE_COMMAND}" -E env
            "PYTHONPATH=${CMAKE_CURRENT_BINARY_DIR}"
            "${Python_EXECUTABLE}" -m pytest -q -p no:cacheprovider
            "${CMAKE_CURRENT_SOURCE_DIR}/tests")
endif()
