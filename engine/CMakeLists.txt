cmake_minimum_required(VERSION 3.16)
project(hybrid_engine C)

set(CMAKE_C_STANDARD 11)              # C11: the language version
set(CMAKE_C_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)       # optimised build by default
endif()
add_compile_options(-Wall -Wextra -Wpedantic)   # the compiler reports anything suspicious

add_library(engine src/model.c)       # our code becomes a small library...
target_include_directories(engine PUBLIC include)
target_link_libraries(engine PUBLIC m)          # ...linked with the C math library

enable_testing()
add_executable(test_model tests/test_model.c)   # each test is a tiny program
target_link_libraries(test_model PRIVATE engine)
add_test(NAME model COMMAND test_model)
