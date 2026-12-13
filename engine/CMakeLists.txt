cmake_minimum_required(VERSION 3.16)
project(hybrid_engine C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)       # optimised build by default
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

add_library(engine src/model.c src/integrator.c src/simulation.c)
target_include_directories(engine PUBLIC include)
target_link_libraries(engine PUBLIC m)

enable_testing()
add_executable(test_droop tests/test_droop.c)
target_link_libraries(test_droop PRIVATE engine)
add_test(NAME droop COMMAND test_droop)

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


add_executable(droop_controller tests/droop_controller.cpp)
target_link_libraries(droop_controller PRIVATE engine)

add_executable(simulate_serial examples/simulate_serial.c)
target_link_libraries(simulate_serial PRIVATE engine)


find_package(GSL REQUIRED)
add_executable(test_vs_gsl tests/test_vs_gsl.c)
target_link_libraries(test_vs_gsl PRIVATE engine GSL::gsl)
add_test(NAME vs_gsl COMMAND test_vs_gsl)

add_executable(test_switched_vs_gsl tests/test_switched_vs_gsl.c)
target_link_libraries(test_switched_vs_gsl PRIVATE engine GSL::gsl)
add_test(NAME switched_vs_gsl COMMAND test_switched_vs_gsl)

option(ENGINE_WITH_ROSS "Build the ROSS shared-bus example" OFF)
if(ENGINE_WITH_ROSS)
  find_package(ROSS CONFIG REQUIRED)
  find_package(MPI REQUIRED COMPONENTS C)
  add_executable(simulate_ross_equivalent examples/simulate_ross_equivalent.c)
  target_link_libraries(simulate_ross_equivalent PRIVATE engine ROSS::ROSS)

  add_executable(test_ross_output tests/test_ross_output.c)
  foreach(case zero single full diverse scaled minimum large wide)
    if(case STREQUAL "zero")
      set(ranks 1)
      set(duration 0)
      set(samples 1)
    elseif(case STREQUAL "single" OR case STREQUAL "minimum")
      set(ranks 1)
      set(duration 0.001)
      set(samples 201)
    elseif(case STREQUAL "wide")
      set(ranks 3)
      set(duration 0.000154)
      set(samples 32)
    elseif(case STREQUAL "full")
      set(ranks 2)
      set(duration 0.04)
      set(samples 8001)
    else()
      set(ranks 3)
      set(duration 0.001)
      set(samples 201)
    endif()
    if(ranks EQUAL 1)
      set(synch 1)
    else()
      set(synch 2)
    endif()
    if(case STREQUAL "diverse" OR case STREQUAL "scaled" OR case STREQUAL "minimum"
       OR case STREQUAL "large" OR case STREQUAL "wide")
      set(heterogeneous ON)
      set(load_step ON)
    else()
      set(heterogeneous OFF)
      set(load_step OFF)
    endif()
    if(case STREQUAL "scaled")
      set(converters 6)
    elseif(case STREQUAL "minimum")
      set(converters 1)
    elseif(case STREQUAL "large")
      set(converters 32)
    elseif(case STREQUAL "wide")
      set(converters 256)
    else()
      set(converters 16)
    endif()
    add_test(NAME ross_equivalent_${case}
      COMMAND ${CMAKE_COMMAND}
        -DROSS_EXE=$<TARGET_FILE:simulate_ross_equivalent>
        -DSERIAL_EXE=$<TARGET_FILE:simulate_serial>
        -DCOMPARE_EXE=$<TARGET_FILE:test_ross_output>
        -DMPIEXEC=${MPIEXEC_EXECUTABLE}
        -DNP_FLAG=${MPIEXEC_NUMPROC_FLAG}
        -DRANKS=${ranks} -DSYNCH=${synch}
        -DDURATION=${duration} -DSAMPLES=${samples}
        -DCONVERTERS=${converters}
        -DHETEROGENEOUS=${heterogeneous} -DLOAD_STEP=${load_step}
        -DOUTPUT_NAME=buck_boost_ross_equivalent.csv
        -DTEST_DIR=${CMAKE_CURRENT_BINARY_DIR}/ross-equivalent-test-${case}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_ross.cmake)
    set_tests_properties(ross_equivalent_${case} PROPERTIES TIMEOUT 120)
  endforeach()
endif()
