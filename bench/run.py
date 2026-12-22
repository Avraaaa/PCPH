# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy"]
# ///
"""Benchmark: median wall time and peak memory of fresh processes, plus a barcode check.

Usage: uv run bench/run.py [--large | --real | --stress | --ml] [--matrix] [--reps N] [--only SUBSTRING]
       [--engines ours,ours:base,ripser,redzed,redzed:prep,perseus,euclideanph1,gudhi,giotto,dory]
Windows only, as it reads peak memory from the Windows API. ph_cli comes from the CMake build, the other programs
from bench/build.py, both in build/bin. --large runs the large tier instead, three repetitions by default; --real the real point clouds
that bench/real.py downloads (Otter et al.'s benchmark and the Stanford scans), three by default; --stress other
shapes, higher dimensions and degrees, and edge cases, three by default; --ml the machine-learning clouds that
bench/ml.py makes (digits, MNIST, Fashion-MNIST, CIFAR-10, hidden-layer activations, natural image patches), three
by default. Perseus runs on one thread over Z/2.
Times are end to end for the command line: parsing, computing and writing results.
Every engine's bars are compared, endpoints included, with the first engine's.
Time is the median over the repetitions; peak memory is the highest peak working set
(GetProcessMemoryInfo, read after the process exits) over the repetitions.
Datasets and run output go to out/bench, which git ignores.
GUDHI and giotto-ph run in a Python environment made once in out/bench/pyenv (bench/python_engines.py), with
the enclosing radius, computed here and not timed, as their threshold, as Ripser and this engine use it;
their time includes starting Python and the imports (the call alone is shown as 'call'). EuclideanPH1
computes H1 only, so only its H1 bars are compared.
RedZeD's program reads only distances, so it is handed the float32 lower triangle of a point cloud computed here,
not timed; redzed:prep times on its own what a RedZeD user runs first, the formula of the README's
rz.pairwise_distances on one thread, below the diagonal only (half its work), and writing the file, which it then
deletes; its call time leaves out starting Python and reading the points. Adding it to RedZeD's row estimates RedZeD
from the points: the formula's values can differ in the last bits from those of the file RedZeD is timed on. --matrix gives every engine that reads
it the same file instead of the points: the raw float32 lower triangle, which this engine (--format binary), Ripser
(binary), RedZeD (--lower) and Perseus (bin32) all read.
"""
import argparse, bisect, collections, ctypes, math, os, re, shutil, statistics, subprocess, sys, time
from ctypes import wintypes
import numpy as np

# a crashing engine (Ripser segfaults on an empty input) ends with an exit code, not a Windows dialog that
# waits for a click; child processes inherit the mode
if os.name != 'nt':
    sys.exit('bench/run.py runs on Windows only')
ctypes.windll.kernel32.SetErrorMode(0x0001 | 0x0002)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# every engine on one core: dory and giotto-ph use OpenMP
os.environ['OMP_NUM_THREADS'] = '1'
BIN = os.path.join(ROOT, 'build', 'bin')
EXAMPLES = os.path.join(ROOT, 'external', 'competitors', 'ripser', 'examples')
WORK = os.path.join(ROOT, 'out', 'bench')
# the bar matching recurses along augmenting paths
sys.setrecursionlimit(100000)


def converted(source, name):
    path = os.path.join(WORK, name + '.txt')
    if not os.path.exists(path):
        rows = open(os.path.join(EXAMPLES, source)).read().replace(',', ' ').splitlines()
        open(path, 'w').write('\n'.join(row.strip() for row in rows) + '\n')
    return path


def generated(name, make, fmt='%.9g'):
    path = os.path.join(WORK, name + '.txt')
    if not os.path.exists(path):
        np.savetxt(path, make(np.random.default_rng(7)), fmt=fmt)
    return path


def generatedMatrix(name, make):
    # a lower triangular distance matrix, row by row, as Ripser reads it
    path = os.path.join(WORK, name + '.txt')
    if not os.path.exists(path):
        matrix = make(np.random.default_rng(7))
        # spaces, as every engine's reader takes them
        open(path, 'w').write('\n'.join(' '.join(repr(float(x)) for x in matrix[i, :i]) for i in range(len(matrix)))
                              + '\n')
    return path


def torus(rng, n):
    angles = rng.uniform(0, 2 * np.pi, (n, 2))
    return np.hstack([np.cos(angles), np.sin(angles)])


def sphere(rng, n, dim=2):
    points = rng.normal(size=(n, dim + 1))
    return points / np.linalg.norm(points, axis=1, keepdims=True)


def flatTorus(rng, n, dim):
    angles = rng.uniform(0, 2 * np.pi, (n, dim))
    return np.hstack([np.cos(angles), np.sin(angles)])


def clusters(rng, n):
    # five gaussian clusters of different spreads, at random centres
    centres = rng.uniform(-10, 10, (5, 3))
    spreads = np.array([0.1, 0.3, 1.0, 0.05, 2.0])
    which = rng.integers(0, 5, n)
    return centres[which] + rng.normal(size=(n, 3)) * spreads[which, None]


def swissRoll(rng, n):
    turn = 1.5 * np.pi * (1 + 2 * rng.uniform(size=n))
    return np.column_stack([turn * np.cos(turn), 20 * rng.uniform(size=n), turn * np.sin(turn)])


def noisyCircle(rng, n, dim):
    # a unit circle in a random plane of R^dim, with gaussian noise of 0.05 in every coordinate
    basis, _ = np.linalg.qr(rng.normal(size=(dim, 2)))
    angles = rng.uniform(0, 2 * np.pi, n)
    return np.column_stack([np.cos(angles), np.sin(angles)]) @ basis.T + rng.normal(size=(n, dim)) * 0.05


def grid(side, dim):
    return np.array(np.meshgrid(*[np.arange(side)] * dim)).reshape(dim, -1).T.astype(float)


# name, input, points or distance, max dimension, threshold
DATASETS = [
    ('sphere3_192 d2', lambda: converted('sphere_3_192.lower_distance_matrix', 'sphere3'), 'distance', 2, None),
    ('rp2_600 d2', lambda: converted('rp2_600.lower_distance_matrix.csv', 'rp2'), 'distance', 2, None),
    ('o3_1024 d3 t1.8', lambda: converted('o3_1024.txt', 'o3_1024'), 'points', 3, 1.8),
    ('o3_4096 d2 t1.4', lambda: converted('o3_4096.txt', 'o3_4096'), 'points', 2, 1.4),
    ('random R16 50 d7', lambda: generated('r16', lambda rng: rng.uniform(size=(50, 16))), 'points', 7, None),
    ('torus4 500 d2', lambda: generated('torus4', lambda rng: torus(rng, 500)), 'points', 2, None),
    ('cube R3 1000 d1', lambda: generated('cube1000', lambda rng: rng.uniform(size=(1000, 3))), 'points', 1, None),
    ('cube R3 4000 d1', lambda: generated('cube4000', lambda rng: rng.uniform(size=(4000, 3))), 'points', 1, None),
    ('cube R3 8000 d1', lambda: generated('cube8000', lambda rng: rng.uniform(size=(8000, 3))), 'points', 1, None),
]

# where the homology passes reach their limits; the last field lists engines left out because their estimated
# peak (a float distance matrix and every edge sorted) would pass about 8 GB and page on this 16 GB machine
LARGE = [
    # gudhi and giotto-ph peaked at about 3.6 GB on cube 8,000 and grow as n^2: about 14 GB here, which ran this
    # 16 GB machine out of memory
    ('cube R3 16000 d1', lambda: generated('cube16000', lambda rng: rng.uniform(size=(16000, 3))), 'points', 1, None,
     ('gudhi', 'giotto')),
    # gudhi and giotto-ph hold every edge up to the radius, about 380 million here: several GB
    # dory too holds every edge up to the radius, 16 bytes each at least: past 8 GB from here
    # perseus took 1.2 GB on cube 8,000 and grows as n^2: about 19 GB here
    ('cube R3 32000 d1', lambda: generated('cube32000', lambda rng: rng.uniform(size=(32000, 3))), 'points', 1, None,
     ('ripser', 'gudhi', 'giotto', 'dory', 'perseus')),
    # redzed's matrix and edges would take about 26 GB
    ('cube R3 64000 d1', lambda: generated('cube64000', lambda rng: rng.uniform(size=(64000, 3))), 'points', 1, None,
     ('ripser', 'redzed', 'gudhi', 'giotto', 'dory', 'perseus')),
    ('cube R3 128000 d1', lambda: generated('cube128000', lambda rng: rng.uniform(size=(128000, 3))), 'points', 1,
     None, ('ripser', 'redzed', 'gudhi', 'giotto', 'dory', 'perseus')),
    ('cube R3 256000 d1', lambda: generated('cube256000', lambda rng: rng.uniform(size=(256000, 3))), 'points', 1,
     None, ('ripser', 'redzed', 'gudhi', 'giotto', 'dory', 'perseus')),
    # past the certified end of h2 and h3; ripser, gudhi, giotto-ph and dory hold every triangle up to
    # the radius, billions here
    ('cube R3 4000 d2', lambda: generated('cube4000', lambda rng: rng.uniform(size=(4000, 3))), 'points', 2, None,
     ('ripser', 'gudhi', 'giotto', 'dory')),
    ('cube R3 8000 d2', lambda: generated('cube8000', lambda rng: rng.uniform(size=(8000, 3))), 'points', 2, None,
     ('ripser', 'redzed', 'gudhi', 'giotto', 'dory')),
    ('cube R3 16000 d2', lambda: generated('cube16000', lambda rng: rng.uniform(size=(16000, 3))), 'points', 2, None,
     ('ripser', 'redzed', 'gudhi', 'giotto', 'dory')),
    # dory computes h1 and h2 only, which its adapter reports
    ('cube R3 2000 d3', lambda: generated('cube2000', lambda rng: rng.uniform(size=(2000, 3))), 'points', 3, None,
     ('ripser', 'redzed', 'gudhi', 'giotto')),
    ('cube R3 4000 d3', lambda: generated('cube4000', lambda rng: rng.uniform(size=(4000, 3))), 'points', 3, None,
     ('ripser', 'redzed', 'gudhi', 'giotto')),
    ('torus4 1000 d2', lambda: generated('torus4_1000', lambda rng: torus(rng, 1000)), 'points', 2, None, ()),
    # ripser's h2 memory grows with the triangles: 267 MB at 500 points, so about 17 GB here; perseus took 3.1 GB at
    # 1,000 points, and its run here was stopped with the machine short of memory
    ('torus4 2000 d2', lambda: generated('torus4_2000', lambda rng: torus(rng, 2000)), 'points', 2, None,
     ('ripser', 'perseus')),
    # the same sphere either side of the rule that sends a sparse graph to cohomology: mean degree 40 and 150
    ('sphere 8000 d2 t0.141', lambda: generated('sphere8000', lambda rng: sphere(rng, 8000)), 'points', 2, 0.141, ()),
    ('sphere 8000 d2 t0.274', lambda: generated('sphere8000', lambda rng: sphere(rng, 8000)), 'points', 2, 0.274, ()),
    ('sphere 16000 d2 t0.1', lambda: generated('sphere16000', lambda rng: sphere(rng, 16000)), 'points', 2, 0.1, ()),
]


# made by bench/real.py; the dimensions follow Otter et al.'s, H2 where it is quick, H1 on the large ones
def real(name):
    path = os.path.join(WORK, 'real', name + '.txt')
    if not os.path.exists(path):
        sys.exit(f'missing {path}: run uv run bench/real.py first')
    return path


# the stress tier: other shapes, higher ambient dimensions and homology degrees, and
# edge cases; every engine runs every row, under the time limit and the 8 GB stop
STRESS = [
    ('gauss clusters R3 3000 d2', lambda: generated('clusters3000', lambda rng: clusters(rng, 3000)), 'points', 2, None),
    ('swiss roll 2000 d2', lambda: generated('swiss2000', lambda rng: swissRoll(rng, 2000)), 'points', 2, None),
    ('noisy circle R10 2000 d1', lambda: generated('circle10_2000', lambda rng: noisyCircle(rng, 2000, 10)), 'points',
     1, None),
    ('sphere S2 2000 d2', lambda: generated('sphere2000', lambda rng: sphere(rng, 2000)), 'points', 2, None),
    ('uniform R8 1000 d2', lambda: generated('r8_1000', lambda rng: rng.uniform(size=(1000, 8))), 'points', 2, None),
    ('uniform R32 500 d2', lambda: generated('r32_500', lambda rng: rng.uniform(size=(500, 32))), 'points', 2, None),
    ('uniform R64 200 d3', lambda: generated('r64_200', lambda rng: rng.uniform(size=(200, 64))), 'points', 3, None),
    ('uniform R16 100 d4', lambda: generated('r16_100', lambda rng: rng.uniform(size=(100, 16))), 'points', 4, None),
    # classes in degree 3 and 4: the 3-sphere, the flat 3-torus (b3 = 1) and the 4-sphere
    ('sphere S3 R4 600 d3', lambda: generated('s3_600', lambda rng: sphere(rng, 600, 3)), 'points', 3, None),
    ('torus T3 R6 600 d3', lambda: generated('t3_600', lambda rng: flatTorus(rng, 600, 3)), 'points', 3, None),
    ('sphere S4 R5 300 d4', lambda: generated('s4_300', lambda rng: sphere(rng, 300, 4)), 'points', 4, None),
    ('cube R3 1000 d3', lambda: generated('cube1000', lambda rng: rng.uniform(size=(1000, 3))), 'points', 3, None),
    # edge cases
    ('copies 1000 d2', lambda: generated('copies1000', lambda rng: np.zeros((1000, 3))), 'points', 2, None),
    ('copies 4x400 d2', lambda: generated('copies400', lambda rng: np.repeat(rng.uniform(size=(400, 3)), 4, axis=0)),
     'points', 2, None),
    ('line 2000 d2', lambda: generated('line2000', lambda rng: np.column_stack([rng.uniform(size=2000),
                                                                               np.zeros((2000, 2))])), 'points', 2, None),
    ('grid 10^3 d2', lambda: generated('grid10_3', lambda rng: grid(10, 3)), 'points', 2, None),
    ('grid 6^4 d3', lambda: generated('grid6_4', lambda rng: grid(6, 4)), 'points', 3, None),
    ('one point d3', lambda: generated('one', lambda rng: np.zeros((1, 3))), 'points', 3, None),
    ('two points d3', lambda: generated('two', lambda rng: np.array([[0.0, 0, 0], [1, 2, 3]])), 'points', 3, None),
    ('cube offset 1e4 2000 d1', lambda: generated('offset2000', lambda rng: rng.uniform(size=(2000, 3)) + 1e4, '%.17g'),
     'points', 1, None),
    ('cube scaled 1e-9 2000 d2', lambda: generated('tiny2000', lambda rng: rng.uniform(size=(2000, 3)) * 1e-9, '%.17g'),
     'points', 2, None),
    ('cube and outlier 2000 d2', lambda: generated('outlier2000', lambda rng: np.vstack([rng.uniform(size=(1999, 3)),
                                                                                        [[100.0, 100, 100]]])),
     'points', 2, None),
    ('equal distances 60 d3', lambda: generatedMatrix('equal60', lambda rng: np.ones((60, 60))), 'distance', 3, None),
]

REAL = [
    ('otter dragon 2000 d1', lambda: real('otter_dragon2000'), 'points', 1, None, ()),
    ('otter dragon 2000 d2', lambda: real('otter_dragon2000'), 'points', 2, None, ()),
    ('otter klein 900 d2', lambda: real('otter_klein900'), 'points', 2, None, ()),
    ('otter celegans d2', lambda: real('otter_celegans'), 'points', 2, None, ()),
    ('otter fractal d2', lambda: real('otter_fractal'), 'points', 2, None, ()),
    ('otter house d2', lambda: real('otter_house'), 'points', 2, None, ()),
    ('otter senate d2', lambda: real('otter_senate'), 'points', 2, None, ()),
    ('otter network d2', lambda: real('otter_network'), 'points', 2, None, ()),
    ('otter hiv d1', lambda: real('otter_hiv'), 'points', 1, None, ()),
    ('otter genome d1', lambda: real('otter_genome'), 'points', 1, None, ()),
    ('bunny 8171 d1', lambda: real('bunny8171'), 'points', 1, None, ()),
    # perseus took 1.2 GB on cube 8,000 and grows as n^2: about 10 GB here
    ('dragon 22998 d1', lambda: real('dragon22998'), 'points', 1, None, ('perseus',)),
    # a float matrix of 2.6 GB, and every edge (about 450 million) for the others: past 8 GB
    # euclideanph1 took 3.7 GB on the dragon of 22,998 points and grows faster than the points
    ('bunny 35947 d1', lambda: real('bunny35947'), 'points', 1, None,
     ('ripser', 'redzed', 'gudhi', 'giotto', 'euclideanph1', 'dory', 'perseus')),
    # 3.5 billion edges under the radius
    ('dragon 100250 d1', lambda: real('dragon100250'), 'points', 1, None,
     ('ripser', 'redzed', 'gudhi', 'giotto', 'euclideanph1', 'dory', 'perseus')),
]


# made by bench/ml.py; H1 at the full radius, H2 and above at a low quantile of the pairwise distances (from
# 400,000 random pairs, printed by uv run bench/ml.py --quantiles): the 10% quantile for 2,000 points, 5% for 5,000
# points at H2 and for digits 300 to H4, written into each row's name
def ml(name):
    # None when bench/ml.py skipped it (CIFAR-10 is optional), and the row is skipped
    path = os.path.join(WORK, 'ml', name + '.txt')
    if not os.path.exists(path):
        if name.startswith('cifar'):
            return None
        sys.exit(f'missing {path}: run uv run bench/ml.py first')
    return path


ML = [
    ('digits 1797 R64 d1', lambda: ml('digits1797'), 'points', 1, None),
    ('digits 1797 R64 d2 t38.05', lambda: ml('digits1797'), 'points', 2, 38.05),
    ('digits 300 R64 d4 t33.47', lambda: ml('digits300'), 'points', 4, 33.47),
    ('mnist 1000 R784 d1', lambda: ml('mnist1000'), 'points', 1, None),
    ('mnist 5000 R784 d1', lambda: ml('mnist5000'), 'points', 1, None),
    ('mnist 10000 R784 d1', lambda: ml('mnist10000'), 'points', 1, None),
    ('mnist pca50 10000 d1', lambda: ml('mnist10000_pca50'), 'points', 1, None),
    ('mnist ones 2000 R784 d2 t4.063', lambda: ml('mnist1_2000'), 'points', 2, 4.063),
    ('mnist eights 2000 R784 d2 t7.697', lambda: ml('mnist8_2000'), 'points', 2, 7.697),
    ('mnist pca50 2000 d2 t7.387', lambda: ml('mnist2000_pca50'), 'points', 2, 7.387),
    ('fashion 5000 R784 d1', lambda: ml('fashion5000'), 'points', 1, None),
    ('fashion pca50 2000 d2 t6.652', lambda: ml('fashion2000_pca50'), 'points', 2, 6.652),
    ('cifar 2000 R3072 d1', lambda: ml('cifar2000'), 'points', 1, None),
    ('cifar pca100 5000 d1', lambda: ml('cifar5000_pca100'), 'points', 1, None),
    ('mlp layer256 2000 d1', lambda: ml('act7_2000_l256'), 'points', 1, None),
    ('mlp layer256 2000 d2 t6.924', lambda: ml('act7_2000_l256'), 'points', 2, 6.924),
    ('mlp layer128 2000 d1', lambda: ml('act7_2000_l128'), 'points', 1, None),
    ('mlp layer128 2000 d2 t8.267', lambda: ml('act7_2000_l128'), 'points', 2, 8.267),
    ('mlp layer64 2000 d1', lambda: ml('act7_2000_l64'), 'points', 1, None),
    ('mlp layer64 2000 d2 t10.44', lambda: ml('act7_2000_l64'), 'points', 2, 10.44),
    ('mlp layer64 10000 d1', lambda: ml('act10000_l64'), 'points', 1, None),
    ('patches 5000 R8 d1', lambda: ml('patches5000'), 'points', 1, None),
    ('patches 5000 R8 d2 t0.5144', lambda: ml('patches5000'), 'points', 2, 0.5144),
]


class MemoryCounters(ctypes.Structure):
    _fields_ = [('cb', wintypes.DWORD), ('PageFaultCount', wintypes.DWORD),
                ('PeakWorkingSetSize', ctypes.c_size_t), ('WorkingSetSize', ctypes.c_size_t),
                ('QuotaPeakPagedPoolUsage', ctypes.c_size_t), ('QuotaPagedPoolUsage', ctypes.c_size_t),
                ('QuotaPeakNonPagedPoolUsage', ctypes.c_size_t), ('QuotaNonPagedPoolUsage', ctypes.c_size_t),
                ('PagefileUsage', ctypes.c_size_t), ('PeakPagefileUsage', ctypes.c_size_t)]


def peakMegabytes(process):
    counters = MemoryCounters()
    counters.cb = ctypes.sizeof(counters)
    # the handle stays valid after exit until Popen releases it
    if not ctypes.windll.kernel32.K32GetProcessMemoryInfo(wintypes.HANDLE(int(process._handle)),
                                                         ctypes.byref(counters), counters.cb):
        raise OSError('GetProcessMemoryInfo failed')
    return counters.PeakWorkingSetSize / 2**20


# 8 GB: with 10 GB a run of Ripser left this 16 GB machine short of memory; the lists of engines left out in advance are drawn against 8 GB
MEMORY_LIMIT_MB = 8192


def measure(command, cwd, limit):
    # something outside the process (likely the virus scanner reading the files a run just wrote) can hold
    # the directory for about 140 ms after a run exits, and the next run would pay for it
    time.sleep(0.25)
    with open(os.path.join(cwd, 'stdout'), 'w') as out:
        start = time.perf_counter()
        process = subprocess.Popen(command, stdout=out, stderr=subprocess.DEVNULL, cwd=cwd)
        # a run past 8 GB would page this 16 GB machine: it is stopped and reported, not waited out
        status = None
        while status is None:
            try:
                status = process.wait(timeout=0.5)
            except subprocess.TimeoutExpired:
                if time.perf_counter() - start > limit:
                    process.kill()
                    process.wait()
                    return None, None, 'timeout'
                if peakMegabytes(process) > MEMORY_LIMIT_MB:
                    process.kill()
                    process.wait()
                    return None, None, 'stopped past 8 GB'
        elapsed = time.perf_counter() - start
        peak = peakMegabytes(process)
    # a run can pass the limit and end between two polls
    if peak > MEMORY_LIMIT_MB:
        return None, None, 'past 8 GB'
    return elapsed, peak, 'ok' if status == 0 else f'exit {status:#x}'


def oursBars(cwd):
    found = collections.defaultdict(list)
    for line in open(os.path.join(cwd, 'all_intervals')):
        m = re.match(r'H(\d+) : \((\S+), (\S+)\)', line)
        if float(m[3]) > float(m[2]):
            found[int(m[1])].append((float(m[2]), float(m[3])))
    return found


def ripserBars(cwd):
    found, dim = collections.defaultdict(list), None
    for line in open(os.path.join(cwd, 'stdout')):
        m = re.match(r'persistence intervals in dim (\d+)', line)
        if m:
            dim = int(m[1])
            continue
        m = re.match(r' \[([^,]+),\s*([^)]*)\)', line)
        if m:
            death = float(m[2]) if m[2].strip() else math.inf
            # its distances are float32, which can split ends that are equal in double; the copy built here
            # prints them whole, so [x, x) is a bar of no length, which the other parsers drop too
            if death > float(m[1]):
                found[dim].append((float(m[1]), death))
    return found


def pointWidth(path, kind):
    # the coordinates of a point, from the first line; 1 for a distance matrix or binary input
    if kind != 'points' or path.endswith('.bin'):
        return 1
    with open(path) as lines:
        return max(1, len(lines.readline().replace(',', ' ').split()))


def scale(path, kind):
    # the largest coordinate or distance in the first 10,000 lines, the largest of a float32 matrix, 1 for none
    if kind == 'binary':
        values = np.fromfile(path, dtype=np.float32)
        return float(values.max()) if len(values) and values.max() > 0 else 1.0
    if kind not in ('points', 'distance') or path.endswith('.bin'):
        return 1.0
    largest = 0.0
    with open(path) as lines:
        for _, line in zip(range(10000), lines):
            for token in line.replace(',', ' ').split():
                try:
                    largest = max(largest, abs(float(token)))
                except ValueError:
                    pass
    return largest if largest > 0 and math.isfinite(largest) else 1.0


def close(p, q, absolute=1e-9):
    return p == q or math.isclose(p, q, rel_tol=2e-5, abs_tol=absolute)


def same(a, b, exact, absolute=1e-9, slack=0.0):
    """Two builds of this engine must agree exactly. Ripser and RedZeD round
    distances to float32, which can merge nearly equal births, so their bars are
    matched one to one within tolerance by augmenting paths rather than by sorting. Ripser also
    computes point distances in float32, about 1e-7 absolute for coordinates near 1, which is far
    more than 2e-5 relative for the shortest edges of a dense cloud, hence `absolute`. With slack > 0
    (a float32 engine on either side), a bar left unmatched may be rounding if it is shorter than
    slack times its birth plus `absolute`: Ripser's float32 sum over the 784 coordinates of MNIST
    10,000 gives an H1 bar [6.08242369, 6.08242559) of length 0 in double precision. Returns
    (agree, how many short bars were let go)."""
    a = {dim: bars for dim, bars in a.items() if bars}
    b = {dim: bars for dim, bars in b.items() if bars}
    if exact:
        return {dim: sorted(bars) for dim, bars in a.items()} == {dim: sorted(bars) for dim, bars in b.items()}, 0

    def short(bar):
        return slack > 0 and bar[1] - bar[0] <= abs(bar[0]) * slack + absolute

    forgiven = 0
    for dim in set(a) | set(b):
        left, right = a.get(dim, []), sorted(b.get(dim, []))
        births = [birth for birth, _ in right]
        options = []
        for birth, death in left:
            low = bisect.bisect_left(births, birth - abs(birth) * 2e-5 - absolute)
            high = bisect.bisect_right(births, birth + abs(birth) * 2e-5 + absolute)
            # bars that rounding cannot excuse are offered first, so that a short one does not take their match
            options.append(sorted((k for k in range(low, high) if close(death, right[k][1], absolute)),
                                  key=lambda k: short(right[k])))
        owner = [-1] * len(right)

        def assign(i, seen):
            for k in options[i]:
                if k not in seen:
                    seen.add(k)
                    if owner[k] == -1 or assign(owner[k], seen):
                        owner[k] = i
                        return True
            return False

        # a maximum matching of the full lists first, so that a short bar still meets its counterpart
        matched = [False] * len(left)
        for i in sorted(range(len(left)), key=lambda i: short(left[i])):
            matched[i] = assign(i, set())
        unmatched = [left[i] for i in range(len(left)) if not matched[i]]
        unmatched += [right[k] for k in range(len(right)) if owner[k] == -1]
        if not all(short(bar) for bar in unmatched):
            return False, 0
        forgiven += len(unmatched)
    return True, forgiven


def redzedInput(path, kind):
    # redzed reads a raw float32 lower triangle, row by row, with no header
    if kind == 'binary':
        return path
    binary = path[:-len('.txt')] + '.lower.bin'
    if not os.path.exists(binary) or os.path.getmtime(binary) < os.path.getmtime(path):
        if kind == 'points':
            # a row at a time: the whole triangle in float64 would not fit in memory for the large tier
            points = np.loadtxt(path, ndmin=2)
            with open(binary, 'wb') as out:
                for i in range(len(points)):
                    np.sqrt(((points[:i] - points[i]) ** 2).sum(axis=1)).astype(np.float32).tofile(out)
            return binary
        else:
            # the same rule as DistanceMatrix::loadFromFile: a diagonal only if every row ends in 0
            # and the first line is not empty; otherwise the rows start at vertex 1
            lines = open(path).read().splitlines()
            rows = [np.array(line.split(), dtype=float) for line in lines if line.strip()]
            diagonal = bool(lines[0].strip()) and all(row[-1] == 0.0 for row in rows)
            rows = [row[:-1] for row in rows] if diagonal else [np.zeros(0)] + rows
        np.concatenate([row for row in rows]).astype(np.float32).tofile(binary)
    return binary


def redzedBars(cwd):
    found = collections.defaultdict(list)
    for line in open(os.path.join(cwd, 'stdout')):
        if line.startswith('BAR '):
            _, dim, birth, death = line.split()
            birth, death = float(birth), float(death)
            if death > birth:
                found[int(dim)].append((birth, death))
    return found


PYENV = os.path.join(WORK, 'pyenv')
PYTHON = os.path.join(PYENV, 'Scripts', 'python.exe')
PACKAGES = ['numpy', 'scikit-learn', 'gudhi==3.13.0', 'giotto-ph==0.2.4']


def pythonEngines():
    # marked only once the packages are in, so a failed install is retried
    ready = os.path.join(PYENV, 'installed')
    if not os.path.exists(ready):
        subprocess.run(['uv', 'venv', '--allow-existing', PYENV], check=True)
        subprocess.run(['uv', 'pip', 'install', '--python', PYTHON] + PACKAGES, check=True)
        open(ready, 'w').write(' '.join(PACKAGES))
    # the environment's python.exe is a launcher that starts the real interpreter as a child, whose memory the
    # peak would miss: run the base interpreter on the environment's packages instead
    home = next(line.split('=', 1)[1].strip() for line in open(os.path.join(PYENV, 'pyvenv.cfg'))
                if line.startswith('home'))
    os.environ['PYTHONPATH'] = os.path.join(PYENV, 'Lib', 'site-packages')
    return os.path.join(home, 'python.exe')


def enclosingRadius(path):
    # the smallest row maximum, from coordinate differences (the expanded square cancels on short
    # edges), a block of rows at a time; cached beside the input
    cached = path[:-len('.txt')] + '.enclosing'
    if os.path.exists(cached) and os.path.getmtime(cached) >= os.path.getmtime(path):
        return float(open(cached).read())
    points = np.loadtxt(path, ndmin=2)
    best = math.inf
    # about 20 million coordinates a block, as 64 rows of MNIST 10,000 in R^784 would take 4 GB
    rows = max(1, min(64, 20_000_000 // (len(points) * points.shape[1])))
    for start in range(0, len(points), rows):
        block = points[start:start + rows]
        squared = ((block[:, None, :] - points[None, :, :]) ** 2).sum(axis=2)
        best = min(best, float(np.sqrt(squared.max(axis=1)).min()))
    open(cached, 'w').write(repr(best))
    return best


def euclideanInput(path):
    csv = path[:-len('.txt')] + '.csv'
    if not os.path.exists(csv) or os.path.getmtime(csv) < os.path.getmtime(path):
        np.savetxt(csv, np.loadtxt(path, ndmin=2), fmt='%.17g', delimiter=',')
    return csv


def euclideanBars(cwd):
    found = collections.defaultdict(list)
    for line in open(os.path.join(cwd, 'out.txt')):
        birth, death = map(float, line.split(','))
        if death > birth:
            found[1].append((birth, death))
    return found


def doryBars(cwd, maxDim):
    found = collections.defaultdict(list)
    # h0 is a line of deaths, each born at 0; the components left have no line
    deaths = [float(x) for x in open(os.path.join(cwd, 'dory_H0_pers_data.txt')).read().split(',') if x.strip()]
    found[0] = [(0.0, death) for death in deaths if death > 0.0]
    points = sum(1 for line in open(os.path.join(cwd, 'dory_points')) if line.strip())
    found[0] += [(0.0, math.inf)] * (points - len(deaths))
    for dim in range(1, maxDim + 1):
        name = os.path.join(cwd, f'dory_H{dim}_pers_data.txt')
        if os.path.exists(name):
            for line in open(name):
                if line.strip():
                    birth, death = (float(x) for x in line.split(','))
                    death = math.inf if death < 0 else death
                    if death > birth:
                        found[dim].append((birth, death))
    return found


def perseusBars(cwd, maxDim):
    found = collections.defaultdict(list)
    for dim in range(maxDim + 1):
        name = os.path.join(cwd, f'p_{dim}.txt')
        if os.path.exists(name):
            for line in open(name):
                if line.strip():
                    birth, death = (float(x) for x in line.split())
                    # -1 marks a class that never dies
                    death = math.inf if death == -1 else death
                    if death > birth:
                        found[dim].append((birth, death))
    return found


def h1Only(bars):
    return {1: bars.get(1, [])}


def callTime(cwd):
    for line in open(os.path.join(cwd, 'stdout')):
        if line.startswith('CALL '):
            return float(line.split()[1])
    return None


ENGINES = ('ours', 'ripser', 'redzed', 'redzed:prep', 'perseus', 'gudhi', 'giotto', 'dory', 'euclideanph1')


def commands(engine, path, kind, maxDim, threshold):
    if kind == 'binary' and threshold is not None:
        # the largest float32 not past it, so that every engine, whichever precision it parses in, keeps the same
        # edges
        rounded = np.float32(threshold)
        if float(rounded) > threshold:
            rounded = np.nextafter(rounded, np.float32(0))
        threshold = float(rounded)
    limit = ['--threshold', str(threshold)] if threshold is not None else []
    if engine == 'redzed:prep':
        if kind != 'points':
            return None, 'point clouds only'
        script = os.path.join(ROOT, 'bench', 'python_engines.py')
        return [pythonEngines(), script, 'redzed-prep', path, str(maxDim), '0'], lambda cwd: None
    if engine.startswith('ours'):
        # ours:name runs build/bin/ph_cli_name.exe, to compare two builds of this engine
        binary = 'ph_cli' + engine[4:].replace(':', '_') + '.exe'
        return [os.path.join(BIN, binary), path, '--format', kind, '--maxdim', str(maxDim)] + limit, oursBars
    if engine in ('gudhi', 'giotto'):
        if kind != 'points':
            return None, 'reads point clouds only'
        # rounded outward: the square of a rounded radius can fall below the longest edge it must keep
        radius = threshold if threshold is not None else enclosingRadius(path) * (1 + 1e-12)
        script = os.path.join(ROOT, 'bench', 'python_engines.py')
        return [pythonEngines(), script, engine, path, str(maxDim), repr(radius)], redzedBars
    if engine == 'dory':
        # point clouds in h1 or h2, as its scripts run it: with no h1 it opens an output it never named; the
        # copy built here keeps the edges whose squared length is at most the threshold's square, so the radius
        # is rounded outward as for gudhi, where the edges past it change nothing; it sums the squares in its own
        # order, which gcc may fuse, so an edge within a rounding of a given threshold can fall either side
        # whatever the test: that would show as a barcode mismatch, not pass unseen
        if kind != 'points' or maxDim not in (1, 2):
            return None, 'H1 or H2 of point clouds only'
        if not os.path.exists(os.path.join(BIN, 'dory.exe')):
            return None, 'not built: clone nihcompmed/Dory into external/competitors/Dory'
        radius = threshold if threshold is not None else enclosingRadius(path) * (1 + 1e-12)
        csv = euclideanInput(path)
        cwd = os.path.join(WORK, 'run-dory')
        # an earlier run's bars must not be read as this one's
        shutil.rmtree(cwd, ignore_errors=True)
        os.makedirs(cwd)
        # the parser counts the points for the components that never die
        open(os.path.join(cwd, 'dory_points'), 'w').write(open(csv).read())
        # one thread, as every engine here
        return [os.path.join(BIN, 'dory.exe'), csv, repr(radius), '1', '1', 'dory_', str(maxDim), '0', '0', '1'], \
            lambda cwd: doryBars(cwd, maxDim)
    if engine == 'euclideanph1':
        # 3D point clouds and the full H1 filtration only: its predicates read three coordinates
        if kind != 'points' or threshold is not None or maxDim < 1 or np.loadtxt(path, ndmin=2).shape[1] != 3:
            return None, 'H1 of 3D point clouds only'
        # its second argument is the neighbours per point it starts from; 0 takes its default, the root of n
        return [os.path.join(BIN, 'euclideanph1.exe'), euclideanInput(path), '0'], euclideanBars
    if engine == 'perseus':
        # Perseus 6 (Nanda), over Z/2 as the others, on one thread; its other defaults, edge collapse included, are
        # kept
        if not os.path.exists(os.path.join(BIN, 'perseus.exe')):
            return None, 'not built: clone viditnanda/perseus into external/competitors/perseus'
        cwd = os.path.join(WORK, 'run-perseus')
        # an earlier run's bars must not be read as this one's
        shutil.rmtree(cwd, ignore_errors=True)
        os.makedirs(cwd)
        fmt = {'points': 'points', 'binary': 'bin32'}.get(kind, 'lower-distance')
        return [os.path.join(BIN, 'perseus.exe'), fmt, path, 'p', '--maxdim', str(maxDim), '--coeff', '2',
                '--threads', '1', '--print', 'none'] + limit, lambda cwd: perseusBars(cwd, maxDim)
    if engine == 'redzed':
        # the time includes reading the binary matrix but not computing distances from points
        return [os.path.join(BIN, 'redzed.exe'), redzedInput(path, kind), str(maxDim), '--lower', '--barcode'] + limit, redzedBars
    fmt = {'points': 'point-cloud', 'binary': 'binary'}.get(kind, 'lower-distance')
    return [os.path.join(BIN, 'ripser.exe'), '--format', fmt, '--dim', str(maxDim)] + limit + [path], ripserBars


def main():
    parser = argparse.ArgumentParser()
    # one tier at a time
    tiers = parser.add_mutually_exclusive_group()
    tiers.add_argument('--large', action='store_true')
    tiers.add_argument('--real', action='store_true')
    tiers.add_argument('--stress', action='store_true')
    tiers.add_argument('--ml', action='store_true')
    parser.add_argument('--matrix', action='store_true')
    parser.add_argument('--reps', type=int, default=None)
    parser.add_argument('--only', default='')
    parser.add_argument('--engines', default='ours,ripser,redzed')
    parser.add_argument('--limit', type=float, default=600)
    args = parser.parse_args()
    wrong = [name for name in args.engines.split(',') if name not in ENGINES and not re.fullmatch(r'ours:\w+', name)]
    if wrong:
        parser.error(f'no engine {wrong[0]}: choose from {", ".join(ENGINES)} or ours:build')
    if args.matrix and args.large:
        # the float32 triangle of 64,000 points or more would not fit on disk or in memory
        sys.exit('--matrix is not for the large tier')
    reps = args.reps or (3 if args.large or args.real or args.stress or args.ml else 5)
    os.makedirs(WORK, exist_ok=True)
    print(f'{"dataset":18} {"engine":8} {"median s":>9} {"spread s":>9} {"peak MB":>9}  bars')
    tier = LARGE if args.large else REAL if args.real else STRESS if args.stress else ML if args.ml else DATASETS
    differ = 0
    for name, make, kind, maxDim, threshold, *rest in tier:
        if args.only not in name:
            continue
        path = make()
        if path is None:
            print(f'{name:18} skipped: no data, see bench/ml.py', flush=True)
            continue
        if args.matrix and kind in ('points', 'distance'):
            path, kind = redzedInput(path, kind), 'binary'
        reference = None
        size = scale(path, kind)
        width = pointWidth(path, kind)
        for engine in args.engines.split(','):
            if rest and engine.replace(':prep', '') in rest[0]:
                print(f'{name:18} {engine:8} skipped: estimated peak over 8 GB', flush=True)
                continue
            command, count = commands(engine, path, kind, maxDim, threshold)
            if command is None:
                print(f'{name:18} {engine:8} skipped: {count}', flush=True)
                continue
            cwd = os.path.join(WORK, 'run-' + engine.replace(':', '-'))
            os.makedirs(cwd, exist_ok=True)
            times, calls, peak, status = [], [], 0.0, 'ok'
            for _ in range(reps):
                elapsed, memory, status = measure(command, cwd, args.limit)
                if status != 'ok':
                    break
                times.append(elapsed)
                peak = max(peak, memory)
                call = callTime(cwd)
                if call is not None:
                    calls.append(call)
            if status != 'ok':
                print(f'{name:18} {engine:8} {status}', flush=True)
                continue
            spread = max(times) - min(times)
            found = count(cwd)
            if found is None:
                note = f' call {statistics.median(calls):.3f} s' if calls else ''
                print(f'{name:18} {engine:8} {statistics.median(times):9.3f} {spread:9.3f} {peak:9.1f}  distances only'
                      f'{note}', flush=True)
                continue
            # the first full barcode is the reference; euclideanph1's h1 alone is only compared with it
            if reference is None and engine != 'euclideanph1':
                reference, referenceEngine = found, engine
            if reference is None:
                print(f'{name:18} {engine:8} {statistics.median(times):9.3f} {max(times) - min(times):9.3f} '
                      f'{peak:9.1f}  h1 only, put a full engine first to compare', flush=True)
                continue
            exact = engine.startswith('ours') and referenceEngine.startswith('ours')
            # ripser and giotto-ph compute point distances in float32
            loose = {'ripser', 'giotto', 'gudhi', 'dory'} & {engine, referenceEngine}
            # in units of the input's size, so that a cloud scaled by 1e-9 is not compared at 1e-9
            absolute = (1e-6 if loose and kind == 'points' else 1e-9) * size
            # euclideanph1 gives h1 alone: compare h1 on both sides, whichever ran first
            pair = (found, reference)
            if 'euclideanph1' in (engine, referenceEngine):
                pair = (h1Only(found), h1Only(reference))
            # float32 rounding of a distance: about 2^-24 relative per coordinate term, so 4 * 2^-24 * sqrt(d)
            # one float32 matrix for every engine: nothing is rounding, so no bar is let go
            slack = 4 * 2.0 ** -24 * math.sqrt(width) if loose and kind != 'binary' else 0.0
            agree, forgiven = same(*pair, exact, absolute, slack)
            check = 'same bars' if agree else 'BARS DIFFER'
            differ += not agree
            if agree and forgiven:
                check += f' ({forgiven} below float32 precision let go)'
            sizes = {dim: len(bars) for dim, bars in sorted(found.items())}
            note = f' call {statistics.median(calls):.3f} s' if calls else ''
            print(f'{name:18} {engine:8} {statistics.median(times):9.3f} {spread:9.3f} {peak:9.1f}  {check} {sizes}'
                  f'{note}', flush=True)
    if differ:
        sys.exit(f'{differ} rows with other bars')


main()
