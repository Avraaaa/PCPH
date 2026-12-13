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
RIPSER = os.path.join(ROOT, 'external', 'competitors', 'ripser', 'ripser.cpp')
REDZED = os.path.join(ROOT, 'external', 'competitors', 'redzed', 'python', 'cpp', 'redzed.cpp')
# optional: Koyama, Memoli, Robins and Turner's H1-only code, built when its header libraries are present
FAST = ['-O3', '-march=native', '-DNDEBUG', '-static']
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
for source, repository in ((RIPSER, 'Ripser/ripser as ripser'), (REDZED, 'nkershaw01/RedZeD as redzed')):
    if not os.path.exists(source):
        sys.exit(f'missing {source}: clone {repository} into external/competitors')

os.makedirs(OUT, exist_ok=True)
compile('c++20', FAST, SOURCE, 'ph_cli')
# slabs of a few edges, so that every test input streams its h1 pass through many of them
compile('c++20', CHECK + ['-DHOMOLOGY_SLAB_EDGES=64', '-DHOMOLOGY_H1_LISTS'], SOURCE, 'ph_cli_check')
# the same with a whole stream limited to 2,000 edges, so that small clouds start a trial past the rank limit, and
# a landmark radius allowed one candidate, so that it falls back to the pass over all pairs
compile('c++20', CHECK + ['-DHOMOLOGY_SLAB_EDGES=64', '-DHOMOLOGY_H1_LISTS', '-DHOMOLOGY_STREAM_EDGES=2000',
                          '-DHOMOLOGY_RADIUS_ROUNDS=1'], SOURCE, 'ph_cli_check_ranks')
# the masked h2 triangles processed after all, each checked to change nothing
compile('c++20', CHECK + ['-DHOMOLOGY_SHADOW_SKIP'], SOURCE, 'ph_cli_check_shadow')
# every h2 homology pass on the neighbour rows instead of the bit planes
compile('c++20', CHECK + ['-DHOMOLOGY_ACTIVE_ROWS'], SOURCE, 'ph_cli_check_rows')
# the h1 slabs against a plain sort, for every cap
compile('c++20', CHECK, os.path.join(ROOT, 'tests', 'slabs.cpp'), 'test_slabs')
# the forced builds keep testing cohomology on inputs the default build sends to the active passes
compile('c++20', CHECK + ['-DHOMOLOGY_FORCE_SPARSE', '-DHOMOLOGY_NO_ACTIVE'], SOURCE, 'ph_cli_check_sparse')
compile('c++20', CHECK + ['-DHOMOLOGY_FORCE_DENSE', '-DHOMOLOGY_NO_ACTIVE'], SOURCE, 'ph_cli_check_dense')
compile('c++11', FAST, RIPSER, 'ripser')
# psapi is only for redzed's own --timing report
compile('c++17', FAST, REDZED, 'redzed', ['-lpsapi'])
print(f'built into {OUT}')
