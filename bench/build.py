# /// script
# requires-python = ">=3.11"
# ///
"""Builds the other libraries of the benchmark into build/bin, beside the ph_cli that CMake builds there.

Usage: uv run bench/build.py [ripser] [redzed] [perseus] [--jobs N]
Builds those named, or every one whose source is present. None of them is part of this repository: clone each into
external/competitors, as docs/benchmarks.md says, at the commit it names. Needs g++ and gcc on PATH (MSYS2 ucrt64 on
Windows). Programs are linked statically, so that a run does not depend on which DLLs are found first.
"""
import argparse, concurrent.futures, os, shutil, subprocess, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'build', 'bin')
OTHERS = os.path.join(ROOT, 'external', 'competitors')
RIPSER = os.path.join(OTHERS, 'ripser', 'ripser.cpp')
REDZED = os.path.join(OTHERS, 'redzed', 'python', 'cpp', 'redzed.cpp')
PERSEUS = os.path.join(OTHERS, 'perseus')
# the flags ph_cli is built with; the cap on inlining is lifted for every engine, as perseus and redzed gain from it
INLINE = ['--param', 'inline-unit-growth=1000']
FAST = ['-O3', '-march=native', '-DNDEBUG', '-static', *INLINE]
SUFFIX = '.exe' if os.name == 'nt' else ''


def run(command):
    print(' '.join(command), flush=True)
    subprocess.run(command, check=True)


def compile(standard, flags, source, name, libraries=()):
    run(['g++', f'-std={standard}', *flags, source, '-o', os.path.join(OUT, name + SUFFIX), *libraries])


def buildRipser():
    compile('c++11', FAST, RIPSER, 'ripser')


def buildRedzed():
    # psapi is only for redzed's own --timing report
    compile('c++17', FAST, REDZED, 'redzed', ['-lpsapi'] if os.name == 'nt' else [])


def buildPerseus():
    # its Makefile's flags, static and with more inlining; this takes minutes
    compile('c++17', ['-O3', '-march=native', '-static', *INLINE, '-pthread', f'-I{os.path.join(PERSEUS, "include")}'],
            os.path.join(PERSEUS, 'src', 'perseus.cpp'), 'perseus')


BUILDS = {'ripser': (buildRipser, [RIPSER]), 'redzed': (buildRedzed, [REDZED]),
          'perseus': (buildPerseus, [os.path.join(PERSEUS, 'src', 'perseus.cpp')])}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('names', nargs='*', help=', '.join(BUILDS))
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    if not set(args.names) <= set(BUILDS):
        parser.error('choose from ' + ', '.join(BUILDS))
    if not shutil.which('g++'):
        sys.exit('g++ is not on PATH')
    os.makedirs(OUT, exist_ok=True)
    chosen = []
    for name in args.names or BUILDS:
        missing = [path for path in BUILDS[name][1] if not os.path.exists(path)]
        if not missing:
            chosen.append(name)
        elif args.names:
            sys.exit(f'{name}: missing {missing[0]}')
        else:
            print(f'skipped {name}: missing {missing[0]}')
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for built in [pool.submit(BUILDS[name][0]) for name in chosen]:
            built.result()
    print(f'built {", ".join(chosen) or "nothing"} into {OUT}')


if __name__ == '__main__':
    main()
