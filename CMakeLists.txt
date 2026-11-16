cmake_minimum_required(VERSION 3.16)
project(kron VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# KLU (SuiteSparse): the sparse LU. Its own CMake package where there is one, else by hand.
find_package(KLU CONFIG QUIET)
if(TARGET SuiteSparse::KLU)
  set(KLU_TARGET SuiteSparse::KLU)
else()
  find_path(KLU_INCLUDE_DIR klu.h PATH_SUFFIXES suitesparse REQUIRED)
  find_library(KLU_LIBRARY klu REQUIRED)
  add_library(kron_klu INTERFACE)
  target_include_directories(kron_klu INTERFACE ${KLU_INCLUDE_DIR})
  target_link_libraries(kron_klu INTERFACE ${KLU_LIBRARY})
  set(KLU_TARGET kron_klu)
endif()
find_package(Threads REQUIRED)

add_library(kronlib STATIC
  cpp/src/reader.cpp cpp/src/network.cpp cpp/src/lu.cpp cpp/src/engine.cpp)
target_include_directories(kronlib PUBLIC cpp/include)
target_link_libraries(kronlib PUBLIC ${KLU_TARGET} Threads::Threads)
target_compile_definitions(kronlib PUBLIC KRON_VERSION="${PROJECT_VERSION}")
if(NOT MSVC)
  # -fcx-limited-range: plain complex multiplication and division, without the C99 checks
  # for infinities that make every product a library call. The engine tests for non-finite
  # mismatches itself.
  target_compile_options(kronlib PRIVATE -Wall -Wextra -fcx-limited-range)
endif()

# The HTML report's page (cpp/app/report.html) is built into the program as a string.
set(KRON_REPORT_HTML_FILE ${CMAKE_CURRENT_SOURCE_DIR}/cpp/app/report.html)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${KRON_REPORT_HTML_FILE})
file(READ ${KRON_REPORT_HTML_FILE} KRON_REPORT_HTML)
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/generated/report_template.hpp
     "// Generated from cpp/app/report.html by CMake. Do not edit.\nstatic const char kReportTemplate[] = R\"KRONRPT(${KRON_REPORT_HTML})KRONRPT\";\n")

add_executable(kron cpp/app/kron.cpp)
target_include_directories(kron PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/generated)
target_link_libraries(kron PRIVATE kronlib)

enable_testing()
add_executable(kron_tests cpp/tests/test_kron.cpp)
target_link_libraries(kron_tests PRIVATE kronlib)
add_test(NAME unit COMMAND kron_tests ${CMAKE_SOURCE_DIR}/tests/data)
