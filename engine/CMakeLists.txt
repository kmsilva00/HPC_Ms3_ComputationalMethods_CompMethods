cmake_minimum_required(VERSION 3.16)
project(hybrid_engine C CXX)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)       # optimised build by default
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

add_library(engine src/model.c src/integrator.c src/events.c src/simulate.c src/smc.c)
target_include_directories(engine PUBLIC include)
target_link_libraries(engine PUBLIC m)

enable_testing()
add_executable(test_model tests/test_model.c)   # each test is a tiny program
target_link_libraries(test_model PRIVATE engine)
add_test(NAME model COMMAND test_model)

add_executable(test_rk4 tests/test_rk4.c)
target_link_libraries(test_rk4 PRIVATE engine)
add_test(NAME rk4 COMMAND test_rk4)


add_executable(test_growth tests/test_growth.c)
target_link_libraries(test_growth PRIVATE engine)
add_test(NAME growth COMMAND test_growth)

add_executable(test_switched tests/test_switched.c)
target_link_libraries(test_switched PRIVATE engine)
add_test(NAME switched COMMAND test_switched)

add_executable(test_shooting tests/test_shooting.c)
target_link_libraries(test_shooting PRIVATE engine)
add_test(NAME shooting COMMAND test_shooting)

add_executable(explore tests/explore.c)
target_link_libraries(explore PRIVATE engine)

add_executable(test_event tests/test_event.c)
target_link_libraries(test_event PRIVATE engine)
add_test(NAME event COMMAND test_event)

add_executable(test_hysteresis tests/test_hysteresis.c)
target_link_libraries(test_hysteresis PRIVATE engine)
add_test(NAME hysteresis COMMAND test_hysteresis)


add_executable(test_utkin_current tests/test_utkin_current.c)
target_link_libraries(test_utkin_current PRIVATE engine)
add_test(NAME utkin_current COMMAND test_utkin_current)

add_executable(test_droop_sliding tests/test_droop_sliding.c)
target_link_libraries(test_droop_sliding PRIVATE engine)
add_test(NAME droop_sliding COMMAND test_droop_sliding)

add_executable(test_integral_sliding tests/test_integral_sliding.c)
target_link_libraries(test_integral_sliding PRIVATE engine)
add_test(NAME integral_sliding COMMAND test_integral_sliding)

find_package(GSL REQUIRED)
add_executable(test_vs_gsl tests/test_vs_gsl.c)
target_link_libraries(test_vs_gsl PRIVATE engine GSL::gsl)
add_test(NAME vs_gsl COMMAND test_vs_gsl)

add_executable(test_cpp_interop tests/test_cpp_interop.cpp)
target_link_libraries(test_cpp_interop PRIVATE engine)
add_test(NAME cpp_interop COMMAND test_cpp_interop)

add_executable(test_smc_variants tests/test_smc_variants.c)
target_link_libraries(test_smc_variants PRIVATE engine)
add_test(NAME smc_variants COMMAND test_smc_variants)
