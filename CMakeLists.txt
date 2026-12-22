cmake_minimum_required(VERSION 3.21)
project(pcph VERSION 0.1.0 LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(PCPH_NATIVE "Optimise for the processor of this machine" ON)
option(PCPH_STATIC "Link the programs statically" ${MINGW})
option(PCPH_BUILD_TESTS "Build the tests and the checked builds they need" ${PROJECT_IS_TOP_LEVEL})
option(PCPH_BUILD_EXAMPLES "Build the examples" ${PROJECT_IS_TOP_LEVEL})

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)
include(GNUInstallDirs)

if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 13)
    message(WARNING "PCPH is tested with GCC 13 and later")
endif()

add_library(pcph_flags INTERFACE)
target_compile_options(pcph_flags INTERFACE
    $<$<CONFIG:Release>:-O3>
    $<$<AND:$<CONFIG:Release>,$<BOOL:${PCPH_NATIVE}>>:-march=native>
    # g++ stops inlining once a large file has grown by 40%, which takes calls in hot loops out of line
    $<$<AND:$<CONFIG:Release>,$<CXX_COMPILER_ID:GNU>>:--param=inline-unit-growth=1000>)
if(PCPH_STATIC)
    target_link_options(pcph_flags INTERFACE -static)
endif()

# the command line is the engine itself
add_executable(ph_cli src/homology.cpp)
target_link_libraries(ph_cli PRIVATE pcph_flags)

add_library(pcph STATIC src/pcph.cpp)
add_library(pcph::pcph ALIAS pcph)
target_include_directories(pcph PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_features(pcph PUBLIC cxx_std_20)
target_link_libraries(pcph PRIVATE $<BUILD_INTERFACE:pcph_flags>)

if(PCPH_BUILD_EXAMPLES)
    add_executable(example_circle examples/circle.cpp)
    target_link_libraries(example_circle PRIVATE pcph pcph_flags)
endif()

if(PCPH_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

include(CMakePackageConfigHelpers)
install(TARGETS pcph EXPORT pcph-targets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(TARGETS ph_cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/pcph DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT pcph-targets NAMESPACE pcph:: FILE pcph-config.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pcph)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/pcph-config-version.cmake
    VERSION ${PROJECT_VERSION} COMPATIBILITY SameMinorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/pcph-config-version.cmake DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/pcph)
