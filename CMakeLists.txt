# Copyright 2026 NWChemEx-Project
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

cmake_minimum_required(VERSION 3.14)

# Downloads common CMake modules used throughout NWChemEx. Included before
# project() so nwx_set_version() is available to compute the version.
include(cmake/get_nwx_cmake.cmake)

# Version from scikit-build-core (wheels/sdists) or the latest git tag.
include(nwx_set_version)
nwx_set_version(chemcache_version "${CMAKE_CURRENT_LIST_DIR}")
project(chemcache VERSION "${chemcache_version}" LANGUAGES CXX)

include(disable_in_source_builds)
include(set_default_nwx_options)

# Documentation target (no-op unless BUILD_DOCS is on)
include(nwx_cxx_api_docs)
nwx_cxx_api_docs("cxx/include" "cxx/src")

### Dependencies ###
include(get_dependencies)
get_dependencies(simde)

### Embedded data ###
# utils/data_management/pack_data.py writes the reference data as header-free
# C++ source at configure time (see docs/source/design/embedded_data.rst).
# Editing the data or the script re-runs it.
find_package(Python REQUIRED COMPONENTS Interpreter)
set(CHEMCACHE_REF_DIR "${CMAKE_CURRENT_LIST_DIR}/reference_data")
set(CHEMCACHE_PACKER
    "${CMAKE_CURRENT_LIST_DIR}/utils/data_management/pack_data.py"
)
set(CHEMCACHE_BASIS_LIST "${CHEMCACHE_REF_DIR}/basis_sets.txt")
set(CHEMCACHE_DATA_DIR "${CMAKE_CURRENT_BINARY_DIR}/chemcache_data")
file(GLOB_RECURSE CHEMCACHE_MOLECULE_FILES CONFIGURE_DEPENDS
    "${CHEMCACHE_REF_DIR}/molecules/*.xyz"
)
file(GLOB_RECURSE CHEMCACHE_DENSITY_FILES CONFIGURE_DEPENDS
    "${CHEMCACHE_REF_DIR}/atomic_densities/*.dat"
)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    "${CHEMCACHE_PACKER}"
    "${CHEMCACHE_BASIS_LIST}"
    ${CHEMCACHE_MOLECULE_FILES}
    ${CHEMCACHE_DENSITY_FILES}
)

function(chemcache_pack_data kind)
    execute_process(
        COMMAND "${Python_EXECUTABLE}" "${CHEMCACHE_PACKER}" ${kind} ${ARGN}
        RESULT_VARIABLE _cpd_result
        ERROR_VARIABLE _cpd_error
    )
    if(NOT _cpd_result EQUAL 0)
        message(FATAL_ERROR "pack_data.py ${kind} failed:\n${_cpd_error}")
    endif()
endfunction()

chemcache_pack_data(bases
    "${CHEMCACHE_BASIS_LIST}" "${CHEMCACHE_DATA_DIR}/bases_data.cpp"
)
chemcache_pack_data(molecules
    "${CHEMCACHE_REF_DIR}/molecules" "${CHEMCACHE_DATA_DIR}/molecules_data.cpp"
)
chemcache_pack_data(densities
    "${CHEMCACHE_REF_DIR}/atomic_densities" "${CHEMCACHE_BASIS_LIST}"
    "${CHEMCACHE_DATA_DIR}/densities_data.cpp"
)

### Library ###
include(nwx_library)
nwx_library(${PROJECT_NAME} "cxx/include" "cxx/src" simde)
target_sources(${PROJECT_NAME} PRIVATE
    "${CHEMCACHE_DATA_DIR}/bases_data.cpp"
    "${CHEMCACHE_DATA_DIR}/molecules_data.cpp"
    "${CHEMCACHE_DATA_DIR}/densities_data.cpp"
)

### Python bindings (no-op unless BUILD_PYBIND11_BINDINGS is on) ###
include(nwx_python_module)
nwx_python_module(${PROJECT_NAME} "cxx/src")

### Tests ###
include(catch2_tests_from_dir)
catch2_tests_from_dir(
    "test_unit_${PROJECT_NAME}"
    "tests/cxx/unit_tests"
    ${PROJECT_NAME}
    PRIVATE_INCLUDES "cxx/src"
)

include(nwx_python_test)
nwx_python_test(
    py_unit_test_${PROJECT_NAME}
    "${CMAKE_CURRENT_LIST_DIR}/tests/python/unit_tests/test_chemcache.py"
)
nwx_python_test(
    py_utils_test_${PROJECT_NAME}
    "${CMAKE_CURRENT_LIST_DIR}/tests/python/utils_tests/test_utils.py"
)
