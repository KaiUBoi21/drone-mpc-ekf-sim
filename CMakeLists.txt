cmake_minimum_required(VERSION 3.20)
project(drone_mpc_ekf_sim LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(sim_core INTERFACE)
target_include_directories(sim_core INTERFACE include)
target_compile_options(sim_core INTERFACE -Wall -Wextra -Wpedantic)

if(EMSCRIPTEN)
  add_executable(sim src/wasm.cpp)
  target_link_libraries(sim PRIVATE sim_core)
  target_link_options(sim PRIVATE
    -sMODULARIZE -sEXPORT_ES6 -sENVIRONMENT=web,node -sALLOW_MEMORY_GROWTH
    -sEXPORTED_FUNCTIONS=_sim_run,_sim_stride
    -sEXPORTED_RUNTIME_METHODS=HEAPF64)
  set_target_properties(sim PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/web/public)
else()
  add_executable(simulate src/main.cpp)
  target_link_libraries(simulate PRIVATE sim_core)

  add_executable(validate src/validate.cpp)
  target_link_libraries(validate PRIVATE sim_core)

  include(FetchContent)
  FetchContent_Declare(googletest
    URL https://github.com/google/googletest/archive/refs/tags/v1.15.2.tar.gz
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
  FetchContent_MakeAvailable(googletest)
  enable_testing()
  add_executable(sim_tests tests/test_math.cpp tests/test_ekf.cpp tests/test_closed_loop.cpp)
  target_link_libraries(sim_tests PRIVATE sim_core GTest::gtest_main)
  include(GoogleTest)
  gtest_discover_tests(sim_tests)
endif()
