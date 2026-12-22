# /// script
# requires-python = ">=3.11"
# ///
"""Builds every binary the tests and benchmarks use into build/.

Usage: uv run bench/build.py
Needs MSYS2 g++ (C:/msys64/ucrt64/bin) on PATH. Binaries are linked statically so that a run does
not depend on which MSYS2 DLLs are found first.
"""
import os, shutil, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'build')
SOURCE = os.path.join(ROOT, 'src', 'homology.cpp')
REDZED = os.path.join(ROOT, 'external', 'competitors', 'redzed', 'python', 'cpp', 'redzed.cpp')
# optional: Koyama, Memoli, Robins and Turner's H1-only code, built when its header libraries are present
PERSEUS = os.path.join(ROOT, 'external', 'competitors', 'perseus')
# g++ stops inlining once a large file has grown by 40%, so code added anywhere can take a call in a hot loop out of line
# so the cap is lifted for every engine, as perseus and redzed gain from it too
INLINE = ['--param', 'inline-unit-growth=1000']
FAST = ['-O3', '-march=native', '-DNDEBUG', '-static', *INLINE]
# MinGW GCC has no AddressSanitizer: trap on undefined behaviour and check container bounds instead; a float
# converted to an integer it cannot hold is not in -fsanitize=undefined, so it is named
CHECK = ['-O1', '-g', '-fsanitize=undefined,float-cast-overflow', '-fsanitize-undefined-trap-on-error', '-D_GLIBCXX_ASSERTIONS', '-static']


def compile(standard, flags, source, name, libraries=()):
    target = os.path.join(OUT, name + '.exe')
    command = [COMPILER, f'-std={standard}', *flags, source, '-o', target, *libraries]
    print(' '.join(command[1:]), flush=True)
    subprocess.run(command, check=True)


COMPILER = shutil.which('g++') or r'C:\msys64\ucrt64\bin\g++.exe'
if not os.path.exists(COMPILER):
    sys.exit('g++ not found: install MSYS2 ucrt64 g++ or add C:/msys64/ucrt64/bin to PATH')
for source, repository in ((REDZED, 'nkershaw01/RedZeD as redzed'),):
    if not os.path.exists(source):
        sys.exit(f'missing {source}: clone {repository} into external/competitors')

os.makedirs(OUT, exist_ok=True)
compile('c++20', FAST, SOURCE, 'ph_cli')
# slabs of a few edges, so that every test input streams its h1 pass through many of them
compile('c++20', CHECK + ['-DHOMOLOGY_SLAB_EDGES=64', '-DHOMOLOGY_H1_LISTS', '-DHOMOLOGY_STAR_MIN=1'], SOURCE,
        'ph_cli_check')
# the same with a whole stream limited to 2,000 edges, so that small clouds start a trial past the rank limit, and
# a landmark radius allowed one candidate, so that it falls back to the pass over all pairs
compile('c++20', CHECK + ['-DHOMOLOGY_SLAB_EDGES=64', '-DHOMOLOGY_H1_LISTS', '-DHOMOLOGY_STREAM_EDGES=2000',
                          '-DHOMOLOGY_RADIUS_ROUNDS=1'], SOURCE, 'ph_cli_check_ranks')
# the masked h2 triangles and skipped h2 stars processed after all, each checked to change nothing,
# with stars of any size; no edge withheld, so that the passes see whole graphs
compile('c++20', CHECK + ['-DHOMOLOGY_SHADOW_SKIP', '-DHOMOLOGY_STAR_MIN=1', '-DHOMOLOGY_NO_WITHHOLD'], SOURCE,
        'ph_cli_check_shadow')
# every homology pass from h2 on on neighbour rows instead of bit planes, and no star skipped, so that
# the tests see its ordinary path and its masks
compile('c++20', CHECK + ['-DHOMOLOGY_ACTIVE_ROWS', '-DHOMOLOGY_NO_STARS', '-DHOMOLOGY_NO_WITHHOLD'], SOURCE,
        'ph_cli_check_rows')
# every homology pass, h1 to h3 included, through the general one, its masked simplices processed after all and
# each checked to change nothing, on whole graphs, as ph_cli_check runs it on withheld ones from h4 up
compile('c++20', CHECK + ['-DHOMOLOGY_GENERAL_ALL', '-DHOMOLOGY_SHADOW_SKIP', '-DHOMOLOGY_NO_WITHHOLD', '-DHOMOLOGY_NO_STARS'],
        SOURCE, 'ph_cli_check_general')
# the same with whole stars of any size, skipped or written down, each checked against its boundaries
compile('c++20', CHECK + ['-DHOMOLOGY_GENERAL_ALL', '-DHOMOLOGY_SHADOW_SKIP', '-DHOMOLOGY_NO_WITHHOLD', '-DHOMOLOGY_STAR_MIN=1'],
        SOURCE, 'ph_cli_check_general_stars')
# the same again on neighbour rows, each star on planes of its own
compile('c++20', CHECK + ['-DHOMOLOGY_GENERAL_ALL', '-DHOMOLOGY_ACTIVE_ROWS', '-DHOMOLOGY_SHADOW_SKIP',
                          '-DHOMOLOGY_NO_WITHHOLD', '-DHOMOLOGY_STAR_MIN=1'], SOURCE, 'ph_cli_check_general_rows')
# every h1 edge on the class planes, in slabs that end a few times a run, and with two planes at most in
# slabs of a few edges, so that the pass goes back to its sets again and again, and a whole stream of 2,000 edges at most
compile('c++20', CHECK + ['-DHOMOLOGY_FORCE_PLANES', '-DHOMOLOGY_SLAB_EDGES=1000', '-DHOMOLOGY_ALL_BANDS'], SOURCE,
        'ph_cli_check_planes')
compile('c++20', CHECK + ['-DHOMOLOGY_FORCE_PLANES', '-DHOMOLOGY_MAX_PLANES=2', '-DHOMOLOGY_SLAB_EDGES=64',
                          '-DHOMOLOGY_STREAM_EDGES=2000', '-DHOMOLOGY_ALL_BANDS'], SOURCE, 'ph_cli_check_planes_few')
# every band of a packed stream asked for its safe edges, on the sets until the pass moves by its own rule;
# the two builds above ask on the planes
compile('c++20', CHECK + ['-DHOMOLOGY_ALL_BANDS', '-DHOMOLOGY_SLAB_EDGES=1000'], SOURCE, 'ph_cli_check_bands')
# clouds of whole numbers over 1 or 255 in every dimension, in slabs of 500 edges
compile('c++20', CHECK + ['-DHOMOLOGY_WHOLE_DIMENSION=1', '-DHOMOLOGY_SLAB_EDGES=500'], SOURCE, 'ph_cli_check_whole')
# the h1 slabs against a plain sort, for every cap
compile('c++20', CHECK, os.path.join(ROOT, 'tests', 'slabs.cpp'), 'test_slabs')
# the forced builds keep testing cohomology on inputs the default build sends to the active passes; the sparse one
# withholds edges, the dense one, whose matrix would read the old lengths, does not
compile('c++20', CHECK + ['-DHOMOLOGY_FORCE_SPARSE', '-DHOMOLOGY_NO_ACTIVE'], SOURCE, 'ph_cli_check_sparse')
compile('c++20', CHECK + ['-DHOMOLOGY_FORCE_DENSE', '-DHOMOLOGY_NO_ACTIVE', '-DHOMOLOGY_NO_WITHHOLD'], SOURCE,
        'ph_cli_check_dense')
# the tests compare with build/ripser.exe if it is there; it must print whole float32 values and, on windows, open
# binary matrices in binary mode
# psapi is only for redzed's own --timing report
compile('c++17', FAST, REDZED, 'redzed', ['-lpsapi'])
perseusSource = os.path.join(PERSEUS, 'src', 'perseus.cpp')
if os.path.exists(perseusSource):
    # its Makefile's flags, static and without the cap; two and a half minutes, so only when its sources or this
    # script are newer than the binary
    target = os.path.join(OUT, 'perseus.exe')
    sources = [perseusSource, os.path.abspath(__file__)] + [os.path.join(PERSEUS, 'include', 'perseus', name)
                                 for name in os.listdir(os.path.join(PERSEUS, 'include', 'perseus'))]
    if not os.path.exists(target) or max(map(os.path.getmtime, sources)) > os.path.getmtime(target):
        compile('c++17', ['-O3', '-march=native', '-static', *INLINE, '-pthread', f'-I{os.path.join(PERSEUS, "include")}'],
                perseusSource, 'perseus')
else:
    print('skipped perseus: clone viditnanda/perseus into external/competitors/perseus')
print(f'built into {OUT}')
