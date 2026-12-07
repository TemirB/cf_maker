cmake_minimum_required(VERSION 3.20)
project(cf_maker LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include(CTest)
option(CF_MAKER_SANITIZE "Build all C++ targets with Address/Undefined sanitizers" OFF)
option(CF_MAKER_BUILD_TOOLS "Build the Gaussian fixture generator" ON)

find_program(CCACHE_PROGRAM ccache)
if(CCACHE_PROGRAM AND NOT CMAKE_CXX_COMPILER_LAUNCHER)
    set(CMAKE_CXX_COMPILER_LAUNCHER "${CCACHE_PROGRAM}")
endif()
find_package(ROOT REQUIRED COMPONENTS
    Core RIO Hist Graf Graf3d Gpad Tree TreePlayer Physics MathCore)
find_package(OpenSSL REQUIRED)
find_package(Threads REQUIRED)
if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/external/nlohmann_json/CMakeLists.txt")
    message(FATAL_ERROR "Missing nlohmann/json: run git submodule update --init --recursive")
endif()
set(JSON_BuildTests OFF CACHE INTERNAL "")
set(JSON_Install OFF CACHE INTERNAL "")
add_subdirectory(external/nlohmann_json EXCLUDE_FROM_ALL)

add_library(project_options INTERFACE)
target_compile_options(project_options INTERFACE
    -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wno-sign-conversion
    -Wnon-virtual-dtor -Wnull-dereference -Wformat=2
    $<$<CXX_COMPILER_ID:Clang,AppleClang>:-Wold-style-cast>)
if(CF_MAKER_SANITIZE)
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        message(FATAL_ERROR "CF_MAKER_SANITIZE requires Clang or GCC")
    endif()
    target_compile_options(project_options INTERFACE
        -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(project_options INTERFACE -fsanitize=address,undefined)
endif()

# Compile the shared implementation once for the application, tools and tests.
add_library(cf_maker_core STATIC
    src/analysis/cf3d.cpp
    src/analysis/dependency.cpp
    src/analysis/graphs.cpp
    src/analysis/pipeline.cpp
    src/analysis/projections1d.cpp
    src/analysis/projections2d.cpp
    src/analysis/ratio.cpp
    src/config/config.cpp
    src/core/correlation.cpp
    src/core/fs.cpp
    src/core/lcms.cpp
    src/core/log.cpp
    src/draw/draw.cpp
    src/fit/initial_parameters.cpp
    src/fit/model.cpp
    src/fit/result.cpp
    src/io/fit_results.cpp
    src/io/input.cpp
    src/io/output.cpp
    src/io/run_manifest.cpp)
target_include_directories(cf_maker_core PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
target_include_directories(cf_maker_core SYSTEM PUBLIC ${ROOT_INCLUDE_DIRS})
get_target_property(JSON_INCLUDE_DIRS nlohmann_json::nlohmann_json INTERFACE_INCLUDE_DIRECTORIES)
target_include_directories(cf_maker_core SYSTEM PUBLIC ${JSON_INCLUDE_DIRS})
target_compile_definitions(cf_maker_core PUBLIC ROOT_STRICT_OWNERSHIP)
target_link_libraries(cf_maker_core PUBLIC project_options
    ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Graf3d ROOT::Gpad
    ROOT::Tree ROOT::TreePlayer ROOT::Physics ROOT::MathCore
    OpenSSL::Crypto Threads::Threads nlohmann_json::nlohmann_json)

add_executable(main src/main.cpp)
target_link_libraries(main PRIVATE cf_maker_core)
install(TARGETS main RUNTIME DESTINATION bin)

if(CF_MAKER_BUILD_TOOLS OR BUILD_TESTING)
    add_executable(generate_gaussian tools/generate_gaussian.cpp)
    target_link_libraries(generate_gaussian PRIVATE cf_maker_core)
endif()
add_executable(statistics_diff EXCLUDE_FROM_ALL proof/statistics_diff.cpp)
target_link_libraries(statistics_diff PRIVATE cf_maker_core)

if(BUILD_TESTING)
    foreach(name IN ITEMS core config run_manifest fit projections input correlation
                          ratios graphs minuit_threads parallel resume failures generated)
        add_executable(test_${name} tests/test_${name}.cpp)
        target_link_libraries(test_${name} PRIVATE cf_maker_core)
        if(name STREQUAL "resume" OR name STREQUAL "failures")
            add_dependencies(test_${name} main)
            add_test(NAME ${name} COMMAND test_${name} $<TARGET_FILE:main>)
        elseif(NOT name STREQUAL "generated")
            add_test(NAME ${name} COMMAND test_${name})
        endif()
    endforeach()

    add_test(NAME generate_fixture COMMAND ${CMAKE_COMMAND}
        -DGENERATOR=$<TARGET_FILE:generate_gaussian>
        -DOUTPUT_DIR=${CMAKE_CURRENT_BINARY_DIR}/gaussian_test_data
        -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/generate_fixture.cmake)
    set_tests_properties(generate_fixture PROPERTIES FIXTURES_SETUP gaussian_data)
    add_test(NAME generated_fit COMMAND test_generated
        ${CMAKE_CURRENT_BINARY_DIR}/gaussian_test_data/input.root)
    add_test(NAME generated_pipeline COMMAND main
        ${CMAKE_CURRENT_BINARY_DIR}/gaussian_test_data/config.json)
    set_tests_properties(generated_fit generated_pipeline PROPERTIES FIXTURES_REQUIRED gaussian_data)

    find_package(Python3 3.9 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME lab_automation COMMAND ${Python3_EXECUTABLE} -B -m unittest
            discover -s tests -p "test_lab_*.py")
        set_tests_properties(lab_automation PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" ENVIRONMENT "PYTHONDONTWRITEBYTECODE=1")
    else()
        message(STATUS "Python >= 3.9 not found: lab automation tests disabled")
    endif()
    find_program(GO_EXECUTABLE go)
    if(GO_EXECUTABLE)
        add_test(NAME presentation_builder COMMAND ${GO_EXECUTABLE} test
            main.go main_test.go)
        set_tests_properties(presentation_builder PROPERTIES
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/tools/presentation_builder")
    else()
        message(STATUS "Go not found: presentation builder tests disabled")
    endif()
endif()
