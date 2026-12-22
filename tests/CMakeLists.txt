find_package(Python3 3.11 REQUIRED COMPONENTS Interpreter)

# undefined behaviour traps and container bounds are checked in every build below; a float converted to an
# integer it cannot hold is not in -fsanitize=undefined, so it is named
add_library(pcph_checks INTERFACE)
target_compile_options(pcph_checks INTERFACE -O1 -fsanitize=undefined,float-cast-overflow
    $<$<CXX_COMPILER_ID:GNU>:-fsanitize-undefined-trap-on-error>
    "$<$<NOT:$<CXX_COMPILER_ID:GNU>>:-fsanitize-trap=undefined,float-cast-overflow>")
target_compile_definitions(pcph_checks INTERFACE _GLIBCXX_ASSERTIONS)
if(PCPH_STATIC)
    target_link_options(pcph_checks INTERFACE -static)
endif()

function(add_checked name source)
    add_executable(${name} ${source})
    # the engine's own assertions stay on whatever the build type
    target_compile_options(${name} PRIVATE -UNDEBUG)
    target_compile_definitions(${name} PRIVATE ${ARGN})
    target_link_libraries(${name} PRIVATE pcph_checks)
endfunction()

set(ENGINE ${PROJECT_SOURCE_DIR}/src/homology.cpp)

# slabs of a few edges, so that every test input streams its h1 pass through many of them
add_checked(ph_cli_check ${ENGINE} HOMOLOGY_SLAB_EDGES=64 HOMOLOGY_H1_LISTS HOMOLOGY_STAR_MIN=1)
# a whole stream limited to 2,000 edges, so that small clouds start a trial past the rank limit, and a landmark
# radius allowed one candidate, so that it falls back to the pass over all pairs
add_checked(ph_cli_check_ranks ${ENGINE} HOMOLOGY_SLAB_EDGES=64 HOMOLOGY_H1_LISTS HOMOLOGY_STREAM_EDGES=2000
    HOMOLOGY_RADIUS_ROUNDS=1)
# masked simplices and skipped stars processed after all, each checked to change nothing, on whole graphs
add_checked(ph_cli_check_shadow ${ENGINE} HOMOLOGY_SHADOW_SKIP HOMOLOGY_STAR_MIN=1 HOMOLOGY_NO_WITHHOLD)
# every pass from h2 on on neighbour rows instead of bit planes, with no star skipped
add_checked(ph_cli_check_rows ${ENGINE} HOMOLOGY_ACTIVE_ROWS HOMOLOGY_NO_STARS HOMOLOGY_NO_WITHHOLD)
# h1 too through the general pass, its masks checked; then with whole stars of any size; then on neighbour rows
add_checked(ph_cli_check_general ${ENGINE} HOMOLOGY_GENERAL_ALL HOMOLOGY_SHADOW_SKIP HOMOLOGY_NO_WITHHOLD
    HOMOLOGY_NO_STARS)
add_checked(ph_cli_check_general_stars ${ENGINE} HOMOLOGY_GENERAL_ALL HOMOLOGY_SHADOW_SKIP HOMOLOGY_NO_WITHHOLD
    HOMOLOGY_STAR_MIN=1)
add_checked(ph_cli_check_general_rows ${ENGINE} HOMOLOGY_GENERAL_ALL HOMOLOGY_ACTIVE_ROWS HOMOLOGY_SHADOW_SKIP
    HOMOLOGY_NO_WITHHOLD HOMOLOGY_STAR_MIN=1)
# every h1 edge on the class planes, and with two planes at most, so that the pass goes back to its sets
add_checked(ph_cli_check_planes ${ENGINE} HOMOLOGY_FORCE_PLANES HOMOLOGY_SLAB_EDGES=1000 HOMOLOGY_ALL_BANDS)
add_checked(ph_cli_check_planes_few ${ENGINE} HOMOLOGY_FORCE_PLANES HOMOLOGY_MAX_PLANES=2 HOMOLOGY_SLAB_EDGES=64
    HOMOLOGY_STREAM_EDGES=2000 HOMOLOGY_ALL_BANDS)
# every band of a packed stream asked for its safe edges
add_checked(ph_cli_check_bands ${ENGINE} HOMOLOGY_ALL_BANDS HOMOLOGY_SLAB_EDGES=1000)
# clouds of whole numbers over 1 or 255 in every dimension
add_checked(ph_cli_check_whole ${ENGINE} HOMOLOGY_WHOLE_DIMENSION=1 HOMOLOGY_SLAB_EDGES=500)
# cohomology on inputs that the default build sends to homology
add_checked(ph_cli_check_sparse ${ENGINE} HOMOLOGY_FORCE_SPARSE HOMOLOGY_NO_ACTIVE)
add_checked(ph_cli_check_dense ${ENGINE} HOMOLOGY_FORCE_DENSE HOMOLOGY_NO_ACTIVE HOMOLOGY_NO_WITHHOLD)

# the slabs, grid, cutoff and radius against plain computations
add_checked(test_slabs slabs.cpp)
add_test(NAME slabs COMMAND test_slabs)

find_package(Threads REQUIRED)
add_executable(test_library library.cpp)
target_link_libraries(test_library PRIVATE pcph Threads::Threads)
if(PCPH_STATIC)
    target_link_options(test_library PRIVATE -static)
endif()
add_test(NAME library COMMAND test_library)

add_test(NAME cli COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/cli.py --bin $<TARGET_FILE_DIR:ph_cli>)
add_test(NAME theory COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/theory.py 300 1)
add_test(NAME differential COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/differential.py 60 1
    --bin $<TARGET_FILE_DIR:ph_cli> --jobs 2)
set_tests_properties(differential theory PROPERTIES TIMEOUT 3600)
