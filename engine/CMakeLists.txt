cmake_minimum_required(VERSION 3.16)
project(hybrid_engine C CXX)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(ENGINE_BUILD_TESTS "Build the test programs" ON)
option(ENGINE_NATIVE "Optimise for the CPU of the build machine (-march=native)" OFF)

add_compile_options(-Wall -Wextra -Wpedantic)
if(ENGINE_NATIVE)
  add_compile_options(-march=native)
endif()

add_library(engine
  src/model.c src/integrator.c src/events.c src/simulate.c src/smc.c
  src/config.c src/output.c src/pwm.c src/shooting.c)
target_include_directories(engine PUBLIC include)
target_link_libraries(engine PUBLIC m)

find_package(Git QUIET)
set(ENGINE_GIT_COMMIT "unknown")
if(GIT_FOUND)
  execute_process(COMMAND ${GIT_EXECUTABLE} describe --always --dirty
                  WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
                  OUTPUT_VARIABLE ENGINE_GIT_COMMIT
                  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
endif()
if(NOT ENGINE_GIT_COMMIT)
  set(ENGINE_GIT_COMMIT "unknown")
endif()

add_executable(sim_boost apps/sim_boost.c)
target_link_libraries(sim_boost PRIVATE engine)
target_compile_definitions(sim_boost PRIVATE ENGINE_GIT_COMMIT="${ENGINE_GIT_COMMIT}")
install(TARGETS sim_boost RUNTIME DESTINATION bin)

message(STATUS "engine: build type ${CMAKE_BUILD_TYPE}, native ${ENGINE_NATIVE}, tests ${ENGINE_BUILD_TESTS}, commit ${ENGINE_GIT_COMMIT}")

if(ENGINE_BUILD_TESTS)
  enable_testing()

  function(engine_test name source)
    add_executable(test_${name} tests/${source})
    target_link_libraries(test_${name} PRIVATE engine ${ARGN})
    add_test(NAME ${name} COMMAND test_${name})
  endfunction()

  engine_test(model            test_model.c)
  engine_test(rk4              test_rk4.c)
  engine_test(growth           test_growth.c)
  engine_test(switched         test_switched.c)
  engine_test(shooting         test_shooting.c)
  engine_test(event            test_event.c)
  engine_test(hysteresis       test_hysteresis.c)
  engine_test(utkin_current    test_utkin_current.c)
  engine_test(droop_sliding    test_droop_sliding.c)
  engine_test(integral_sliding test_integral_sliding.c)
  engine_test(smc_variants     test_smc_variants.c)
  engine_test(cpp_interop      test_cpp_interop.cpp)

  find_package(GSL QUIET)
  if(GSL_FOUND)
    engine_test(vs_gsl test_vs_gsl.c GSL::gsl)
  else()
    message(STATUS "engine: GSL not found, skipping test vs_gsl")
  endif()

  add_executable(explore tests/explore.c)
  target_link_libraries(explore PRIVATE engine)

  set(DEFAULT_CFG ${CMAKE_CURRENT_SOURCE_DIR}/configs/default.cfg)
  set(AT_48 "final SLIDE i = 6.250000000 A, v = 48.000000000 V")
  add_test(NAME sim_boost_default COMMAND sim_boost ${DEFAULT_CFG} out=sim_boost_default.csv)
  set_tests_properties(sim_boost_default PROPERTIES PASS_REGULAR_EXPRESSION "${AT_48}")
  add_test(NAME sim_boost_from_zero COMMAND sim_boost ${DEFAULT_CFG} i0=0 v0=0 t_end=0.1 out=sim_boost_zero.csv)
  set_tests_properties(sim_boost_from_zero PROPERTIES PASS_REGULAR_EXPRESSION "${AT_48}")
  add_test(NAME sim_boost_rejects_typo COMMAND sim_boost Gdd=1)
  set_tests_properties(sim_boost_rejects_typo PROPERTIES WILL_FAIL TRUE)
endif()
