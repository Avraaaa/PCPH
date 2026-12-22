# /// script
# requires-python = ">=3.11"
# ///
"""Differential test: every path of the engine against the boundary reduction, and against Ripser if it is given.

Usage: python tests/differential.py [cases] [seed] [--bin DIR] [--ripser PROGRAM] [--jobs N] [--case K] [--only PART]
--bin names the folder of the programs that CMake built (build/bin). A failing random case prints its seed and
number, and --case runs that one alone. Integer distances keep the comparison with Ripser's float values exact and
produce many ties, which is where pairing bugs hide.
"""
import argparse, collections, concurrent.futures, ctypes, itertools, math, os, random, re, struct, subprocess, sys, \
    tempfile, threading

# a crash ends with an exit code, not a Windows dialog that waits for a click; child processes inherit the mode
if os.name == 'nt':
    ctypes.windll.kernel32.SetErrorMode(0x0001 | 0x0002)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
parser = argparse.ArgumentParser(description='every path of the engine against the boundary reduction')
parser.add_argument('cases', nargs='?', type=int, default=500)
parser.add_argument('seed', nargs='?', type=int, default=1)
parser.add_argument('--bin', default=os.path.join(ROOT, 'build', 'bin'))
parser.add_argument('--ripser', help='a Ripser that prints its values whole, as bench/build.py makes it')
parser.add_argument('--jobs', type=int, default=4, help='programs run at once')
parser.add_argument('--case', type=int, help='run this random case alone')
parser.add_argument('--only', help='run one part: cases, or a check such as budget or masks')
ARGS = parser.parse_args()


def program(name):
    return os.path.join(os.path.abspath(ARGS.bin), name + ('.exe' if os.name == 'nt' else ''))


# the checked builds of tests/CMakeLists.txt, each forced onto one path
OURS = CAPPED = program('ph_cli_check')
SPARSE = program('ph_cli_check_sparse')
DENSE = program('ph_cli_check_dense')
ROWS = program('ph_cli_check_rows')
SHADOW = program('ph_cli_check_shadow')
GENERAL = program('ph_cli_check_general')
STARS = program('ph_cli_check_general_stars')
STAR_ROWS = program('ph_cli_check_general_rows')
PLANES = program('ph_cli_check_planes')
FEW = program('ph_cli_check_planes_few')
BANDS = program('ph_cli_check_bands')
WHOLE = program('ph_cli_check_whole')
RANKS = program('ph_cli_check_ranks')
# the fast build, for the certified end of the h1 pass on cells of the default size
FAST = program('ph_cli')
RIPSER = os.path.abspath(ARGS.ripser) if ARGS.ripser else ''
if os.name == 'nt' and RIPSER and not RIPSER.endswith('.exe'):
    RIPSER += '.exe'
if RIPSER and not os.path.isfile(RIPSER):
    parser.error(f'no program {RIPSER}')
# how many programs run at once, whichever checks start them
PROGRAMS = threading.Semaphore(ARGS.jobs)
# temporary folders beside the programs, not on the system drive
SCRATCH = os.path.join(os.path.dirname(os.path.abspath(ARGS.bin)), 'scratch')


def bars(path):
    found = collections.Counter()
    for line in open(path):
        m = re.match(r'H(\d+) : \((\S+), (\S+)\)', line)
        dim, birth, death = int(m[1]), float(m[2]), float(m[3])
        if math.isnan(birth) or math.isnan(death) or death < birth:
            raise ValueError(f'impossible bar: {line.strip()}')
        if death > birth:
            found[(dim, birth, death)] += 1
    return found


def checkCycles(path):
    # a Z/2 cycle meets every vertex an even number of times
    for line in open(path):
        degree = collections.Counter()
        for edge in line.split('| edges:')[1].split():
            u, v = edge.split('-')
            degree[u] += 1
            degree[v] += 1
        if any(count % 2 for count in degree.values()):
            return f'not a cycle: {line.strip()}'
    return None


def ripserBars(text, maxDim):
    found, dim = collections.Counter(), None
    for line in text.splitlines():
        m = re.match(r'persistence intervals in dim (\d+)', line)
        if m:
            dim = int(m[1])
            continue
        m = re.match(r' \[([^,]+),\s*([^)]*)\)', line)
        if m and dim <= maxDim:
            death = float(m[2]) if m[2].strip() else float('inf')
            found[(dim, float(m[1]), death)] += 1
    return found


def run(args, cwd):
    with PROGRAMS:
        result = subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=900)
    if result.returncode != 0:
        # a trapped undefined behaviour or failed bounds check also ends here
        raise RuntimeError(f'{args} failed with {result.returncode:#x}:\n{result.stdout}\n{result.stderr}')
    return result.stdout


def makeCase(rng):
    n = rng.randint(3, 22)
    maxDim = rng.randint(1, 3)
    # a quarter to h4, h5 or h6, the general pass, on few enough points for the oracle
    if rng.random() < 0.25:
        maxDim = rng.randint(4, 6)
        n = min(n, 14)
        # past h8 the general pass runs without a degree fixed in the code
        if rng.random() < 0.2:
            maxDim = rng.randint(7, 10)
            n = min(n, 12)
    kind = rng.choice(['points', 'distance', 'distance'])
    if kind == 'points':
        dim = rng.randint(1, 4)
        # a small span puts many points on top of each other: long runs of equal lengths, zero included
        span = rng.choice([1, 6, 6])
        rows = [[rng.randint(0, span) for _ in range(dim)] for _ in range(n)]
        text = '\n'.join(' '.join(map(str, r)) for r in rows) + '\n'
    else:
        top = rng.choice([3, 10, 1000])
        rows = [[rng.randint(1, top) for _ in range(i)] for i in range(n)]
        text = '\n'.join(','.join(map(str, r)) for r in rows) + '\n'
    options = ['--format', kind, '--maxdim', str(maxDim)]
    if rng.random() < 0.3:
        options += ['--threshold', str(rng.randint(1, 8 if kind == 'points' else 600))]
    weights = None
    if rng.random() < 0.2:
        weights = [rng.choice([0, 0, 1, 2]) for _ in range(n)]
    return text, options, weights, kind, maxDim


def writeBinary(path, values):
    # the raw float32 lower triangle of ripser's binary format and redzed's --lower
    open(path, 'wb').write(struct.pack(f'<{len(values)}f', *values))


def checkBinary(rng):
    # --format binary against the text of the same float32 values, which reads to the same doubles, and the
    # files it must refuse
    problems = []
    cases = 0
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data, text = os.path.join(work, 'input.bin'), os.path.join(work, 'input.txt')
        for case in range(60):
            n = rng.randint(1, 18)
            maxDim = rng.randint(1, 3)
            values = [struct.unpack('<f', struct.pack('<f', rng.choice([rng.random() * 10, float(rng.randint(0, 4))])))[0]
                      for _ in range(n * (n - 1) // 2)]
            writeBinary(data, values)
            rows = [values[i * (i - 1) // 2:i * (i + 1) // 2] for i in range(n)]
            open(text, 'w').write('\n'.join(' '.join(map(repr, r)) for r in rows) + '\n')
            # a threshold that is an edge exactly, and weights, whose lengths are no floats
            limit = repr(values[case % len(values)]) if case % 2 and values else '5'
            options = ['--maxdim', str(maxDim)] + (['--threshold', limit] if case % 3 == 0 else [])
            if case % 4 == 1:
                weights = os.path.join(work, 'weights.txt')
                open(weights, 'w').write('\n'.join(repr(0.1 * (i % 3) / 3) for i in range(n)) + '\n')
                options += ['--weights', weights]
            run([OURS, text, '--format', 'distance'] + options + ['--engine', 'boundary'], work)
            expected = bars(os.path.join(work, 'all_intervals'))
            for engine in (OURS, SPARSE, DENSE, BANDS):
                run([engine, data, '--format', 'binary'] + options, work)
                cases += 1
                if expected != bars(os.path.join(work, 'all_intervals')):
                    problems.append(f'n = {n}, {options}: {os.path.basename(engine)} on binary and the oracle on text differ')
        # more than the 65,536 lengths read at once, whole and in the slabs of a budget, against the text
        n = 400
        values = [struct.unpack('<f', struct.pack('<f', 1 + rng.random()))[0] for _ in range(n * (n - 1) // 2)]
        writeBinary(data, values)
        open(text, 'w').write('\n'.join(' '.join(map(repr, values[i * (i - 1) // 2:i * (i + 1) // 2])) for i in range(n)) + '\n')
        run([FAST, text, '--format', 'distance', '--maxdim', '1'], work)
        expected = bars(os.path.join(work, 'all_intervals'))
        for engine, options in ((OURS, []), (OURS, ['--memory', '1']), (FAST, []), (FAST, ['--memory', '1']), (BANDS, []), (BANDS, ['--memory', '1'])):
            run([engine, data, '--format', 'binary', '--maxdim', '1'] + options, work)
            cases += 1
            if not expected or expected != bars(os.path.join(work, 'all_intervals')):
                problems.append(f'{n} vertices, {os.path.basename(engine)} {options}: binary and text differ')
        # a budget must count the matrix at 4 bytes a pair: with it, the plane, the sort's buffers and 256 bytes a vertex
        # paid, the rest of 10 MiB is the slab, 8 bytes an edge (getSlabLimit)
        paid = 4 * len(values) + 8 * n * ((n + 63) // 64) + 2 ** 20 * 8 + (2 ** 20 // 8 + 1) * 8 + 256 * n
        out = run([FAST, data, '--format', 'binary', '--maxdim', '1', '--memory', '10'], work)
        found = re.search(r'slabs of at most (\d+) edges', out)
        cases += 1
        if not found or int(found[1]) != (10 * 2 ** 20 - paid) // 8 or expected != bars(os.path.join(work, 'all_intervals')):
            problems.append(f'a budget of 10 MiB: {found[0] if found else "no stream"}, expected {(10 * 2 ** 20 - paid) // 8}')
        # a pentagon whose two chords share a band: 02 has an old witness and 03 has none, so the mark that 03 puts on 0
        # must also hold back 02, which comes before it (math.md M66)
        chord = struct.unpack('<f', struct.pack('<f', 2.0004))[0]
        writeBinary(data, [1, chord, 1, 2, 5, 1, 1, 5, 5, 1])
        # on planes 03, held back with one end at the class, must hold back its other end 0 too (math.md M68)
        for engine in (BANDS, PLANES):
            run([engine, data, '--format', 'binary', '--maxdim', '1', '--threshold', '4'], work)
            cases += 1
            if bars(os.path.join(work, 'all_intervals'))[(1, 1.0, chord)] != 1:
                problems.append(f'two chords of a pentagon in one band: {os.path.basename(engine)} did not end the class at the longer one')
        # the threshold 0.1 lies below the float nearest to it, so the edge stays out (math.md M63)
        writeBinary(data, [0.1])
        run([OURS, data, '--format', 'binary', '--maxdim', '1', '--threshold', '0.1'], work)
        cases += 1
        if bars(os.path.join(work, 'all_intervals')) != collections.Counter({(0, 0.0, math.inf): 2}):
            problems.append('an edge just past the threshold was taken')
        # a square and a hub whose weight makes the spokes 1 + 2^-30 long, which is no float (math.md M63)
        writeBinary(data, [1, 2, 1, 1, 2, 1, 1, 1, 1, 1])
        weights = os.path.join(work, 'weights.txt')
        open(weights, 'w').write('0\n' * 4 + repr(2.0 ** -30) + '\n')
        for engine in (OURS, FAST, DENSE):
            run([engine, data, '--format', 'binary', '--maxdim', '1', '--weights', weights], work)
            cases += 1
            if (1, 1.0, 1 + 2.0 ** -30) not in bars(os.path.join(work, 'all_intervals')):
                problems.append(f'{os.path.basename(engine)}: a weighted length was rounded to a float')
        # a first byte of 0x1a, which ends a file read in text mode on Windows, against ripser's binary reader
        values = [struct.unpack('<f', bytes.fromhex('1a00003f'))[0], 1.0, 2.0]
        writeBinary(data, values)
        run([OURS, data, '--format', 'binary', '--maxdim', '1'], work)
        float32 = lambda found: collections.Counter({(d, struct.unpack('<f', struct.pack('<f', b))[0],
                                                       struct.unpack('<f', struct.pack('<f', e))[0] if e != math.inf else e): c
                                                      for (d, b, e), c in found.items()})
        cases += 1
        if RIPSER and float32(bars(os.path.join(work, 'all_intervals'))) != float32(
                ripserBars(run([RIPSER, '--format', 'binary', '--dim', '1', data], work), 1)):
            problems.append('a 0x1a byte: ripser and this engine differ')
        # an empty file is one vertex, as for ripser and redzed
        open(data, 'wb').close()
        run([OURS, data, '--format', 'binary', '--maxdim', '1'], work)
        cases += 1
        if open(os.path.join(work, 'all_intervals')).read().count('H0') != 1:
            problems.append('an empty file is not one vertex')
        refused = [(b'\0' * 5, 'expected a lower triangular'), (struct.pack('<2f', 1, 1), 'expected a lower triangular'),
                   (struct.pack('<3f', 1, float('nan'), 1), 'invalid number'),
                   (struct.pack('<3f', 1, float('inf'), 1), 'invalid number'),
                   (struct.pack('<3f', 1, -1, 1), 'invalid distance')]
        for content, message in refused:
            open(data, 'wb').write(content)
            result = subprocess.run([OURS, data, '--format', 'binary', '--maxdim', '1'], cwd=work, capture_output=True,
                                    text=True, timeout=900)
            cases += 1
            if message not in result.stdout + result.stderr:
                problems.append(f'{content!r}: expected {message}, got {(result.stdout + result.stderr).strip()}')
    return f'{cases} binary cases, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def checkBudget():
    # --memory must reach the slab cap: 13 coincident points make 78 edges, which the checked build's cap of 64
    # splits (into two or three slabs: the radix split may take one more), as does a budget below the fixed
    # cost, which takes the floor; a large budget raises the cap and takes them in one slab
    split = lambda slabs, cap: slabs > 1 and cap == 64
    whole = lambda slabs, cap: slabs == 1 and cap > 78
    expected = {(): split, ('--memory', '1'): split, ('--memory', '4096'): whole}
    problems = []
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')
        open(data, 'w').write('0 0\n' * 13)
        options = ['--format', 'points', '--maxdim', '1']
        run([CAPPED, data] + options + ['--engine', 'boundary'], work)
        oracle = bars(os.path.join(work, 'all_intervals'))
        for memory, check in expected.items():
            out = run([CAPPED, data] + options + list(memory), work)
            found = re.search(r'Streamed in (\d+) slabs of at most (\d+) edges', out)
            if not found or not check(int(found[1]), int(found[2])):
                problems.append(f'{memory}: got {found[0] if found else "no stream"}')
            elif bars(os.path.join(work, 'all_intervals')) != oracle:
                problems.append(f'{memory}: bars differ from the oracle')
    return f'{len(expected)} budget cases, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def checkCutoff(rng):
    # the streamed h1 pass may end at a certified length once no class is alive: clouds where it
    # must, against the boundary oracle in the checked build (cells of 2 points) and against the dense path in the
    # fast build (cells of 16, from 1,024 points); the fast build fuses multiply and add and the checked ones do
    # not, so its cloud has integer coordinates, whose keys both compute exactly
    uniform = lambda n, dim: [[rng.random() for _ in range(dim)] for _ in range(n)]
    # a cloud known to take a path, whatever the seed
    fixed = random.Random(250)
    # two clusters under a threshold shorter than the gap: the certificate fails, the grid stays for the slabs,
    # and nothing past the threshold may be taken (it would join the clusters)
    apart = [[x + 10 * (i % 2) for x in p] for i, p in enumerate(uniform(120, 2))]
    # points on a sphere never certify, as the cover of their box fails, so the threshold ends the witness
    # argument instead
    def sphere(r, n, radius):
        rows = []
        while len(rows) < n:
            p = [r.gauss(0, 1) for _ in range(3)]
            norm = math.sqrt(sum(x * x for x in p))
            rows.append([round(radius * x / norm, 6) for x in p])
        return rows
    hole = random.Random(38)
    unitBox = [[round(hole.random(), 6) for _ in range(3)] for _ in range(150)]
    bridge = [[x] for x in list(range(64)) + list(range(126, 190))]
    clouds = [('cube', uniform(120, 3), CAPPED, 'boundary'),
              ('lattice with repeats', [[rng.randint(0, 4) for _ in range(3)] for _ in range(150)], CAPPED, 'boundary'),
              ('square', uniform(150, 2), CAPPED, 'boundary'),
              ('line', [[rng.randint(0, 30)] for _ in range(100)], CAPPED, 'boundary'),
              ('two clusters', [[x + 5 * (i % 2) for x in p] for i, p in enumerate(uniform(120, 2))], CAPPED, 'boundary'),
              ('cube, fast build', [[rng.randint(0, 50) for _ in range(3)] for _ in range(1500)], FAST, 'dense'),
              # a trial shorter than the certified end: on this square every longer pair has a
              # witness, so the pass stops there; on a line of reals some lack one in the lists, and the stream
              # resumes to the longest of them
              ('square of 250', [[fixed.random(), fixed.random()] for _ in range(250)], CAPPED, 'boundary'),
              ('line of reals', uniform(200, 1), CAPPED, 'boundary'),
              # no class is alive at the trial, but one is after the stream resumes to the longest pair without a
              # witness (5), so the pass must go on (a mutant that stops there is caught here)
              ('lattice alive after the resume', [[10, 0], [1, 8], [1, 5], [9, 0], [8, 3], [0, 1], [6, 6], [1, 3],
                                                  [1, 8], [6, 0], [9, 1], [3, 10], [10, 9], [0, 9], [9, 6], [0, 3],
                                                  [0, 8], [2, 4], [6, 2], [8, 1], [9, 4], [8, 10], [2, 1], [9, 9],
                                                  [10, 3], [5, 1], [8, 11], [1, 9]], CAPPED, 'boundary'),
              ('two clusters under a threshold', apart, CAPPED, 'boundary', ['--threshold', '0.6']),
              # with no certified end: this sphere has pairs whose witness is past the candidates,
              # and some left without one, so it resumes to the longest and stops; in the unit box under a threshold
              # a class is alive at every trial, so the stream goes on to the end; the fast build's sphere of 1,500
              # integer points (over 2^20 edges) has a witness for every pair past its first trial, and stops there
              ('sphere with rescues', sphere(random.Random(40), 200, 1), CAPPED, 'boundary'),
              ('unit box alive at every trial', unitBox, CAPPED, 'boundary', ['--threshold', '0.6']),
              ('sphere, fast build', [[round(x) for x in p] for p in sphere(random.Random(250), 1500, 1000)], FAST,
               'dense'),
              # the bridge between two runs of a line is as long as the threshold, has no witness, and joins
              # them, so the check must take pairs as long as the threshold; one step below, it never enters
              ('bridge at the threshold', bridge, CAPPED, 'boundary', ['--threshold', '63']),
              ('bridge past the threshold', bridge, CAPPED, 'boundary',
               ['--threshold', repr(math.nextafter(63.0, 0.0))]),
              # past the edges a whole stream may rank (the build is limited to 2,000): the bridge
              # below the threshold stops at its trial, so it needs no more; in the unit box a class is alive at
              # every trial, so the cloud goes to the passes that do not stream, as before
              ('bridge stopping past the rank limit', bridge, RANKS, 'boundary',
               ['--threshold', repr(math.nextafter(63.0, 0.0))]),
              ('unit box past the rank limit', unitBox, RANKS, 'boundary',
               ['--threshold', '0.6']),
              # the bridge's resume to its longest pair without a witness would pass the limit, so the cloud
              # leaves the stream there; 70 copies of a point fill a first trial past the limit, so none starts
              ('bridge past the rank limit', bridge, RANKS, 'boundary', ['--threshold', '63']),
              ('copies past the rank limit', [[0]] * 70 + [[x] for x in range(1, 131)], RANKS, 'boundary',
               ['--threshold', '130']),
              # no threshold, so the radius is computed; the build allows the landmark search one candidate,
              # which settles only a cloud of copies, so it falls back to the pass over all pairs and must print
              # what the default checked build prints
              ('radius past one candidate', sphere(random.Random(40), 200, 1), RANKS, 'boundary')]
    problems = []
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')
        options = ['--format', 'points', '--maxdim', '1']
        for name, rows, engine, oracle, *extra in clouds:
            open(data, 'w').write(''.join(' '.join(map(str, r)) + '\n' for r in rows))
            given = options + (extra[0] if extra else [])
            if oracle == 'boundary':
                run([CAPPED, data] + given + ['--engine', 'boundary'], work)
            else:
                run([DENSE, data] + given, work)
            expected = bars(os.path.join(work, 'all_intervals'))
            out = run([engine, data] + given, work)
            tried = sum(map(int, re.findall(r', (\d+) more edges', out)))
            if 'Stopped after' not in out and not name.startswith(('two clusters', 'unit box')) and \
                    name not in ('bridge past the rank limit', 'copies past the rank limit', 'radius past one candidate'):
                problems.append(f'{name}: the pass did not stop early')
            elif name.startswith(('sphere', 'bridge')) and ('Certified end' in out or 'Checked' not in out):
                problems.append(f'{name}: certified, or never checked, so it does not test the trial without one')
            elif name == 'sphere with rescues' and not re.search(r'Checked .*, [1-9]\d* with a witness past the '
                                                                  r'candidates, [1-9]', out):
                problems.append(f'{name}: no pair found a witness past the candidates, or none was left without one')
            elif name == 'unit box alive at every trial' and ('Trial prefix' not in out or 'Checked' in out or
                                                          'Resumed past the prefix' not in out):
                problems.append(f'{name}: expected a class alive at every trial, and the stream to go on')
            elif name in ('unit box past the rank limit', 'bridge past the rank limit') and (
                    'Trial prefix' not in out or 'The trial did not stop' not in out or 'Resumed' in out or
                    ('Checked' in out) != name.startswith('bridge')):
                problems.append(f'{name}: expected the trial to fail and the cloud to leave the stream')
            elif name == 'bridge stopping past the rank limit' and (
                    int(re.search(r'took (\d+) edges', out)[1]) <= 2000 or 'did not stop' in out or
                    'Stopped after' not in out):
                problems.append(f'{name}: expected a trial past the rank limit to stop')
            elif name == 'copies past the rank limit' and 'Trial prefix' in out:
                problems.append(f'{name}: a first trial past the limit was started')
            elif name == 'radius past one candidate':
                found = bars(os.path.join(work, 'all_intervals'))
                radius = lambda text: (re.findall(r'Enclosing radius .*', text) or [None])[0]
                if radius(out) is None or radius(out) != radius(run([CAPPED, data] + given, work)):
                    problems.append(f'{name}: no radius, or not the one the default checked build prints')
                elif found != expected:
                    problems.append(f'{name}: bars differ from the {oracle} path')
            elif name == 'sphere, fast build' and ('without a witness to -inf' not in out or 'Resumed' in out or
                                                   f'Stopped after {tried} edges' not in out):
                problems.append(f'{name}: the trial did not end the pass')
            elif name == 'square of 250' and ('without a witness to -inf' not in out or 'Resumed' in out or
                                              f'Stopped after {tried} edges' not in out):
                # every pair past the trial has a witness, so the stream ends with the edges the trials took
                problems.append(f'{name}: the trial did not end the pass')
            elif name.startswith('cube') and (name == 'cube, fast build') == ('Enclosing radius' in out):
                # 1,500 points certify before half the cube's side, a bound of the radius, so no radius is
                # computed; 120 certify only against the radius itself, which is then computed
                problems.append(f'{name}: the enclosing radius was computed, or not, unexpectedly')
            elif bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: bars differ from the {oracle} path')
            if oracle == 'boundary':
                # the same streams, trials and resumes with every edge on the class planes
                for planes in (PLANES, FEW):
                    out = run([planes, data] + given, work)
                    if bars(os.path.join(work, 'all_intervals')) != expected:
                        problems.append(f'{name}: {os.path.basename(planes)} differs from the {oracle} path')
                    elif planes == FEW and name in ('unit box past the rank limit', 'bridge past the rank limit') and (
                            'The trial did not stop' not in out or 'Moved to class planes' not in out):
                        problems.append(f'{name}: {os.path.basename(planes)} did not take its planes past the rank limit')
        # five copies each of 0, 1 and 2 under threshold 2 hold 105 edges and stop after the 80
        # up to length 1; the 12 zero-length merges must still be printed, so compare every h0 line
        open(data, 'w').write('0\n1\n2\n' * 5)
        fixture = options + ['--threshold', '2']
        run([CAPPED, data] + fixture + ['--engine', 'boundary'], work)
        h0 = lambda: sorted(line for line in open(os.path.join(work, 'all_intervals')) if line.startswith('H0'))
        expected = h0()
        out = run([CAPPED, data] + fixture, work)
        # a trial prefix stops it after the edges up to length 1, the longest pair without a witness, without
        # counting every edge
        if 'edges in all' in out or 'Stopped after 80 edges' not in out:
            problems.append('fixture: expected to stop after 80 edges, without counting all 105')
        elif h0() != expected:
            problems.append('fixture: h0 lines differ from the oracle')
        # clouds whose squared lengths overflow: a certified cloud skips the passes that check every distance,
        # so it must still refuse them, in both builds
        overflowing = {'huge': '-1e308\n' * 512 + '1e308\n' * 512,
                       'wide': ''.join(f'{2e154 * i / 2047!r}\n' for i in range(2048))}
        for name, text in overflowing.items():
            open(data, 'w').write(text)
            for engine in (CAPPED, FAST):
                result = subprocess.run([engine, data] + options, cwd=work, capture_output=True, text=True, timeout=900)
                if 'invalid distance' not in result.stdout + result.stderr:
                    problems.append(f'{name}: {os.path.basename(engine)} did not refuse it')
        # the landmark radius reads a few rows only, so it runs only on clouds whose squares are all
        # finite; this one's rows from O = (0, 0), then P and C, settle it at 1e154 in two rounds without the
        # pair of A and B, whose square overflows: refused before any radius is printed; padded with copies of
        # O to the fast build's grid size
        gate = [(0.0, 0.0), (0.0, 1e154), (0.0, -3.3e153), (8e153, 0.0), (-8e153, 0.0)] + [(0.0, 0.0)] * 1100
        open(data, 'w').write(''.join(f'{x!r} {y!r}\n' for x, y in gate))
        for engine in (CAPPED, FAST):
            result = subprocess.run([engine, data] + options, cwd=work, capture_output=True, text=True, timeout=900)
            if 'invalid distance' not in result.stdout + result.stderr or 'Enclosing radius' in result.stdout:
                problems.append(f'gate: {os.path.basename(engine)} printed a radius or did not refuse the cloud')
    count = len(clouds) + 1 + 2 + 1
    return f'{count} cutoff clouds, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def checkPlanes(rng):
    # the class planes of the h1 pass on loops that live long together, against the boundary oracle
    def circles(r, n, loops, dim, noise, scale):
        rows = []
        for _ in range(n):
            angle, loop = r.uniform(0, 2 * math.pi), r.randrange(loops)
            p = [math.cos(angle) + 2.2 * (loop % 2), math.sin(angle) + 2.2 * (loop // 2)] + [0.0] * (dim - 2)
            rows.append([round(scale * (x + r.gauss(0, noise))) for x in p])
        return rows
    problems = []
    moved = {PLANES: 0, FEW: 0}
    again = dict(moved)
    # moves on packed edges of inputs with classes in h1, by build and budget, and moves with classes alive in all;
    # the build that forces planes moves at the first edge, before any class is born
    packed = {(engine, budget): 0 for engine in (PLANES, FEW) for budget in (False, True)}
    carried = 0
    # packed runs that took edges unsorted: on the sets, on the planes, and after going back to the sets
    unsorted = planar = returned = 0
    cases = 60
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')
        for case in range(cases):
            # a coarse scale gives many equal lengths, and a threshold leaves classes alive at the end
            scale = rng.choice([3, 10, 1000])
            rows = circles(rng, rng.randint(8, 45), rng.randint(1, 4), rng.choice([2, 3, 6]), rng.choice([0, 0.02, 0.15]), scale)
            open(data, 'w').write(''.join(' '.join(map(str, r)) + '\n' for r in rows))
            given = ['--format', 'points', '--maxdim', '1']
            if rng.random() < 0.4:
                given += ['--threshold', str(rng.choice([0.8, 1.2, 1.7]) * scale)]
            run([CAPPED, data] + given + ['--engine', 'boundary'], work)
            expected = bars(os.path.join(work, 'all_intervals'))
            for engine in (PLANES, FEW):
                moves = run([engine, data] + given, work).count('Moved to class planes')
                moved[engine] += moves > 0
                again[engine] += moves > 1
                if bars(os.path.join(work, 'all_intervals')) != expected:
                    problems.append(f'case {case}, {" ".join(given)}: {os.path.basename(engine)} differs from the oracle on\n{rows}')
            # the same cloud as a float32 matrix, whose slab holds edges of 8 bytes, every second time under a budget
            singles = [struct.unpack('<f', struct.pack('<f', math.dist(rows[i], rows[j])))[0] for i in range(len(rows)) for j in range(i)]
            writeBinary(data, singles)
            text = os.path.join(work, 'text.txt')
            open(text, 'w').write('\n'.join(' '.join(map(repr, singles[i * (i - 1) // 2:i * (i + 1) // 2])) for i in range(len(rows))) + '\n')
            given = ['--maxdim', '1'] + given[4:]
            run([CAPPED, text, '--format', 'distance'] + given + ['--engine', 'boundary'], work)
            expected = bars(os.path.join(work, 'all_intervals'))
            for engine in (PLANES, FEW, BANDS, FAST):
                out = run([engine, data, '--format', 'binary'] + given + (['--memory', '1'] if case % 2 else []), work)
                if engine in (PLANES, FEW):
                    packed[engine, bool(case % 2)] += 'Moved to class planes' in out and any(dim == 1 for dim, _, _ in expected)
                    carried += re.search(r'Moved to class planes, [1-9]\d* classes alive', out) is not None
                total, onPlanes = map(int, re.search(r'Took (\d+) edges without sorting them, (\d+) on', out).groups())
                unsorted += engine == BANDS and total > onPlanes
                planar += engine == PLANES and onPlanes > 0
                returned += engine == FEW and 'Back to sets' in out and total > onPlanes
                if bars(os.path.join(work, 'all_intervals')) != expected:
                    problems.append(f'case {case}, {" ".join(given)}: {os.path.basename(engine)} on packed edges differs from the oracle on\n{rows}')
        # a fifth of the lengths in a few buckets near 1, the rest in one near 2: bands of many edges with several classes
        # alive on planes in the slab, where the sort's spare buffer must lie past the planes; and lengths in
        # five groups, whose later bands do have room for that buffer beside live planes
        beside = 0
        for case in range(48):
            n, r = 30 if case < 24 else 36, random.Random(case)
            values = [1 + 0.002 * r.random() if r.random() < 0.2 else 1.999 + 0.001 * r.random() for _ in range(n * (n - 1) // 2)]
            if case >= 24:
                values = [r.choices([1, 1.15, 1.3, 1.45, 1.999], [2, 1, 1, 1, 5])[0] + 0.0004 * r.random() for _ in values]
            singles = [struct.unpack('<f', struct.pack('<f', v))[0] for v in values]
            writeBinary(data, singles)
            text = os.path.join(work, 'text.txt')
            open(text, 'w').write('\n'.join(' '.join(map(repr, singles[i * (i - 1) // 2:i * (i + 1) // 2])) for i in range(n)) + '\n')
            run([CAPPED, text, '--format', 'distance', '--maxdim', '1', '--engine', 'boundary'], work)
            expected = bars(os.path.join(work, 'all_intervals'))
            for engine in (PLANES, FEW, BANDS, FAST):
                out = run([engine, data, '--format', 'binary', '--maxdim', '1'], work)
                beside += engine == PLANES and int(re.search(r'sorted (\d+) bands beside planes', out)[1]) > 0
                if bars(os.path.join(work, 'all_intervals')) != expected:
                    problems.append(f'crowded bands {case}: {os.path.basename(engine)} differs from the oracle')
        if beside < 10:
            problems.append(f'a band was sorted beside planes in the slab in {beside} of 48 crowded runs')
        print(f'crowded bands: {beside} of 48 runs sorted one beside planes in the slab')
        if unsorted < cases // 2:
            problems.append(f'edges were taken unsorted on the sets in {unsorted} of {cases} runs')
        if planar < cases // 2:
            problems.append(f'edges were taken unsorted on the planes in {planar} of {cases} runs')
        if returned < cases // 8:
            problems.append(f'the pass went back to sets and took edges unsorted in {returned} of {cases} runs')
        if min(packed.values()) < cases // 6 or carried < cases // 2:
            problems.append(f'the planes were reached on packed edges of inputs with h1 classes in {list(packed.values())} of {cases // 2} runs each, '
                            f'and with classes alive in {carried} of {2 * cases}')
        if min(moved.values()) < cases // 2 or min(again.values()) < cases // 4:
            problems.append(f'the planes were reached by {list(moved.values())} and reached again by {list(again.values())} of {cases}')
        # two hubs with four leaves in common and nothing else up to the threshold: the third of the three loops finds no
        # plane with two at most, so the pass goes back to its sets with two classes alive
        open(data, 'w').write('\n'.join(' '.join('1' if j < 2 <= i else '2' for j in range(i)) for i in range(6)) + '\n')
        for engine, alive in ((PLANES, 3), (FEW, 2)):
            out = run([engine, data, '--format', 'distance', '--maxdim', '1', '--threshold', '1'], work)
            found = bars(os.path.join(work, 'all_intervals'))
            if found[(1, 1.0, math.inf)] != 3 or f'Back to sets, {alive} classes alive' not in out:
                problems.append(f'two hubs: {os.path.basename(engine)} gave {sorted(found.items())}, or went back elsewhere')
        writeBinary(data, [1 if j < 2 <= i else 2 for i in range(6) for j in range(i)])
        for engine, alive in ((PLANES, 3), (FEW, 2)):
            for budget in ([], ['--memory', '1']):
                out = run([engine, data, '--format', 'binary', '--maxdim', '1', '--threshold', '1'] + budget, work)
                found = bars(os.path.join(work, 'all_intervals'))
                if (found[(1, 1.0, math.inf)] != 3 or not re.search(r'Moved to class planes, [1-9]\d* classes alive', out) or
                        f'Back to sets, {alive} classes alive' not in out):
                    problems.append(f'two hubs, packed: {os.path.basename(engine)} {budget} gave {sorted(found.items())}, or kept its sets')
        # the same and a path 6 7 8 whose ends are 1.5 apart: with two planes the pass goes back to its sets inside the band
        # at 1 and stays there with three classes alive, and takes the edge 68 unsorted from the next band
        writeBinary(data, [1 if j < 2 <= i < 6 or (i, j) in ((7, 6), (8, 7)) else 1.5 if (i, j) == (8, 6) else 2 for i in range(9) for j in range(i)])
        for engine, alive, taken in ((PLANES, 3, 1), (FEW, 2, 0)):
            out = run([engine, data, '--format', 'binary', '--maxdim', '1', '--threshold', '1.5'], work)
            found = bars(os.path.join(work, 'all_intervals'))
            if (found[(1, 1.0, math.inf)] != 3 or f'Back to sets, {alive} classes alive' not in out or
                    f'Took 1 edges without sorting them, {taken} on class planes' not in out):
                problems.append(f'two hubs and a path: {os.path.basename(engine)} gave {sorted(found.items())}, or took other edges')
        # the fast build takes the planes by its own rule here, with one class and with several; integer coordinates,
        # as it fuses multiply and add
        for name, loops, given in (('one loop', 1, []), ('four loops', 4, []), ('four loops, alive at the end', 4, ['--threshold', '1400'])):
            rows = circles(random.Random(65), 700, loops, 6, 0.05, 1000)
            open(data, 'w').write(''.join(' '.join(map(str, r)) + '\n' for r in rows))
            given = ['--format', 'points', '--maxdim', '1'] + given
            run([CAPPED, data] + given, work)
            expected = bars(os.path.join(work, 'all_intervals'))
            out = run([FAST, data] + given, work)
            if 'Moved to class planes' not in out:
                problems.append(f'{name}: the fast build kept its sets')
            elif bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: the fast build differs from the checked one, which keeps its sets')
            elif 'alive' in name and not any(dim == 1 and math.isinf(death) for dim, _, death in expected):
                problems.append(f'{name}: no class is alive at the end')
            # the same as a float32 matrix, by the rules of the fast build: when to ask a band, and when to move
            singles = [struct.unpack('<f', struct.pack('<f', math.dist(rows[i], rows[j])))[0] for i in range(len(rows)) for j in range(i)]
            writeBinary(data, singles)
            open(text, 'w').write('\n'.join(' '.join(map(repr, singles[i * (i - 1) // 2:i * (i + 1) // 2])) for i in range(len(rows))) + '\n')
            given = ['--maxdim', '1'] + given[4:]
            run([CAPPED, text, '--format', 'distance'] + given, work)
            expected = bars(os.path.join(work, 'all_intervals'))
            for budget in ([], ['--memory', '1']):
                out = run([FAST, data, '--format', 'binary'] + given + budget, work)
                if bars(os.path.join(work, 'all_intervals')) != expected:
                    problems.append(f'{name}, packed {budget}: the fast build differs from the checked one on text')
                elif not re.search(r'Took [1-9]\d* edges without sorting them, [1-9]', out):
                    problems.append(f'{name}, packed {budget}: no edge was taken unsorted on planes')
    return f'{2 * cases + 33} inputs on class planes, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def checkWhole(rng):
    # clouds of whole numbers over 1 or 255, whose lengths come from ranges, against the boundary oracle; and
    # wide ones on the fast build against itself with one more coordinate, which is the same for all and no whole number:
    # every length keeps its bits, but the cloud is read as doubles
    problems = []
    taken = several = budgets = partly = ties = 0
    cases = 150
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')

        def getLength(a, b):
            # axis after axis, as the engine adds
            total = 0.0
            for x, y in zip(a, b):
                total += (float(x) - float(y)) ** 2
            return math.sqrt(total)

        betti = lambda: open(os.path.join(work, 'betti_numbers')).read().split('betti numbers')[1]

        def compare(rows, engine, given, name):
            open(data, 'w').write(''.join(' '.join(r) + '\n' for r in rows))
            if engine == FAST:
                other = os.path.join(work, 'other.txt')
                open(other, 'w').write(''.join(' '.join(r) + ' 0.1234567\n' for r in rows))
                if 'between whole numbers' in run([FAST, other] + given, work):
                    problems.append(f'{name}: the coordinate that is no whole number was not seen')
            else:
                run([CAPPED, data] + given + ['--engine', 'boundary'], work)
            expected = bars(os.path.join(work, 'all_intervals')), betti()
            out = run([engine, data] + given + (['--memory', '1'] if name[1] else []), work)
            if (bars(os.path.join(work, 'all_intervals')), betti()) != expected:
                problems.append(f'{name}, {" ".join(given)}: {os.path.basename(engine)} differs on\n{rows if len(rows) < 50 else ""}')
            return out

        for case in range(cases):
            # loops with noise on a grid of 0 to 255 or a coarse one, each coordinate written in one of four ways
            scale, top = rng.choice([(1, 9), (1, 255), (255, 255), (255, 255), (255, 12)])
            write = rng.choice([lambda x: repr(x), lambda x: f'{x:.7f}', lambda x: repr(struct.unpack('<f', struct.pack('<f', x))[0]),
                                lambda x: repr(x + rng.uniform(-1, 1) * 2.0 ** -13 / scale)])
            dim, loops, rows = rng.choice([1, 2, 3, 17, 40]), rng.randint(1, 3), []
            for _ in range(rng.randint(3, 45)):
                angle, loop = rng.uniform(0, 2 * math.pi), rng.randrange(loops)
                p = [0.5 + 0.2 * math.cos(angle) + 0.25 * (loop % 2), 0.5 + 0.2 * math.sin(angle) - 0.25 * (loop // 2)] + [0.02] * dim
                rows.append([write(min(top, max(0, round(top * (x + rng.gauss(0, 0.01))))) / scale) for x in p[:dim]])
            given = ['--format', 'points', '--maxdim', '1']
            if case % 3 == 0:
                # a loop on a coarse grid, its points moved by whole numbers up to 2 in three more axes and by a hair in all:
                # clusters of lengths closer than their ranges are wide, one ending at the threshold and one at the edge of
                # two buckets, half as long
                scale, off, rows = rng.choice([1, 255]), rng.choice([2.0 ** -13, 2.0 ** -12.01]), []
                for _ in range(rng.randint(12, 45)):
                    angle = rng.uniform(0, 2 * math.pi)
                    p = [1000 * round(4.5 + 3 * math.cos(angle)), 1000 * round(4.5 + 3 * math.sin(angle))] + [rng.randrange(3) for _ in range(3)]
                    rows.append([repr((x + rng.uniform(-off, off)) / scale) for x in p])
                lengths = [getLength(a, b) for a, b in itertools.combinations(rows, 2)]
                given += ['--threshold', repr(sorted(lengths)[int(len(lengths) * rng.uniform(0.1, 0.6))])]
            elif rng.random() < 0.4:
                given += ['--threshold', rng.choice(['1e9', str(0.3 * top / scale), str(0.5 * top / scale)])]
            budget = rng.random() < 0.25
            out = compare(rows, WHOLE, given, (case, budget))
            found = re.search(r'Measured (\d+) of (\d+) edges', out)
            taken += found is not None
            partly += found is not None and int(found[1]) < int(found[2])
            several += found is not None and re.search(r'Streamed in ([2-9]|\d\d+) slabs', out) is not None
            budgets += found is not None and budget
        # equal points at 0 and one a hair away, the same at each length and at the doubles next to it; two points
        for rows in ([['0.0'], ['0.0'], [repr(2.0 ** -20)], ['1']], [['3', '4'], ['0', '0']],
                     [['0', '0'], ['0', '1'], ['1.0001', '1'], ['1', '-0.0001']]):
            exact = {getLength(a, b) for a, b in itertools.combinations(rows, 2)}
            # stod takes no subnormal number
            for length in sorted(v for v in exact | {math.nextafter(v, w) for v in exact for w in (0, 9)} if v == 0 or v > 1e-300):
                whole = 'between whole numbers' in compare(rows, WHOLE, ['--format', 'points', '--maxdim', '1', '--threshold', repr(length)], ('ties', False))
                ties += whole
                # three components and no loop, as only the equal points are joined
                if length == 0.0 and not whole:
                    problems.append('the threshold 0 went past the whole numbers')
        # a budget pays for one sort buffer, of pairs (16.5 MiB), and 10 bytes an edge; one far too small takes the floor
        rows = [[str(rng.randrange(256)) for _ in range(3)] for _ in range(60)]
        limits = []
        for memory in ('1', '20', '21'):
            open(data, 'w').write(''.join(' '.join(r) + '\n' for r in rows))
            out = run([WHOLE, data, '--format', 'points', '--maxdim', '1', '--memory', memory], work)
            found = re.search(r'Streamed in \d+ slabs of at most (\d+) edges', out)
            limits.append(int(found[1]) if found and 'between whole numbers' in out else -1)
        fixed = 20 - 10 * limits[1] / 2 ** 20
        if limits[0] != 500 or abs(limits[2] - limits[1] - 2 ** 20 / 10) > 1 or not 16.5 < fixed < 17.5:
            problems.append(f'budgets of 1, 20 and 21 MiB gave slabs of {limits} edges')
        # nothing to tell apart: doubles at once
        if 'between whole numbers' in compare([['3', '4']] * 40, WHOLE, ['--format', 'points', '--maxdim', '1'], ('equal', False)):
            problems.append('equal points were taken as whole numbers')
        for case, dim in enumerate((16, 100, 784)):
            # sparse pixels around a few pictures, on the fast build by its own rule
            r = random.Random(case)
            pictures = [[r.randrange(256) if r.random() < 0.2 else 0 for _ in range(dim)] for _ in range(6)]
            rows = []
            for _ in range(150):
                a, b, t = r.choice(pictures), r.choice(pictures), r.random()
                rows.append([f'{min(255, max(0, round(x * t + y * (1 - t) + r.gauss(0, 3)))) / 255:.7f}' for x, y in zip(a, b)])
            for budget in (False, True):
                if 'between whole numbers' not in compare(rows, FAST, ['--format', 'points', '--maxdim', '1'], (f'wide {dim}', budget)):
                    problems.append(f'wide {dim}: not taken as whole numbers')
    # each count is about half of what the seed gives
    for name, count, least in (('of three or four points taken', ties, 3), ('taken as whole numbers', taken, 60), ('with edges never measured', partly, 60), ('in several slabs', several, 5), ('under a budget', budgets, 8)):
        if count < least:
            problems.append(f'only {count} clouds {name}')
    for problem in problems[:5]:
        print(problem)
    return f'{cases + 6} clouds of whole numbers, {taken} taken, {len(problems)} failures'


def octahedronInBox(m=8, coarse=4, shell=2):
    # the sharp case of math.md M31 and M32: the octahedron +-m e_i, whose face F = {m e_1, m e_2, m e_3} no point coned
    # within L = m sqrt 2 of all three, and the box [-m, m]^3 sampled at integers outside that lens, finely next to
    # it and on a coarse grid elsewhere; its h2 bar is born at L and dies just past it, while 2 delta falls short
    face = [(m, 0, 0), (0, m, 0), (0, 0, m)]
    rows = list(face)
    for p in itertools.product(range(-m, m + 1), repeat=3):
        far = max(sum((a - b) ** 2 for a, b in zip(p, f)) for f in face)
        if far > 2 * m * m and (math.sqrt(far) <= math.sqrt(2) * m + shell or
                                all(x % coarse == 0 for x in p) or sum(abs(x) == m for x in p) >= 2):
            rows.append(p)
    return sorted(rows)


def checkHigherEnd():
    # the end of h2 and h3: small clouds against the boundary oracle in the checked build (cells of
    # 2 points), and the sharp octahedron, whose bar [L, 11.36) a cut at 2 delta (11.0 in the checked build's
    # cover) loses, against the same build under a threshold of 12, below its end (13.01) and past every death
    # jittered grids cover their box closely enough to end before the radius, whatever the seed
    rng = random.Random(44)
    jitter = lambda side, dim: [[round((i + rng.random() / 2) / side, 6) for i in p]
                                for p in itertools.product(range(side), repeat=dim)]
    clouds = [('cube at h2', jitter(4, 3), ['--maxdim', '2'], 'boundary'),
              ('square at h3', jitter(7, 2), ['--maxdim', '3'], 'boundary'),
              ('lattice with repeats at h2', [[rng.randint(0, 2) for _ in range(3)] for _ in range(60)],
               ['--maxdim', '2', '--threshold', '3'], 'boundary'),
              ('octahedron in a box', octahedronInBox(), ['--maxdim', '2'], ['--threshold', '12']),
              # a threshold past the cutoff through the forced builds, which skip the matrix shortcut only then
              # the forced builds, whose grid needs 1,024 points, against the checked build's active passes;
              # with no threshold the dense one must skip the matrix shortcut to end at all
              ('cube of 1,331 at h2, sparse', jitter(11, 3), ['--maxdim', '2', '--threshold', '20'], 'checked', SPARSE),
              ('cube of 1,331 at h2, dense', jitter(11, 3), ['--maxdim', '2'], 'checked', DENSE)]
    problems = []
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')
        # the boundary oracle counts intervals of length zero too, so only the betti numbers compare
        betti = lambda: open(os.path.join(work, 'betti_numbers')).read().split('betti numbers')[1]
        for name, rows, given, oracle, *engine in clouds:
            engine = engine[0] if engine else CAPPED
            open(data, 'w').write(''.join(' '.join(map(str, r)) + '\n' for r in rows))
            given = ['--format', 'points'] + given
            if oracle in ('boundary', 'checked'):
                run([CAPPED, data] + given + (['--engine', 'boundary'] if oracle == 'boundary' else []), work)
                expected = bars(os.path.join(work, 'all_intervals'))
                reference = ''
            else:
                # every cloud's options start with its --maxdim; the reference takes its own threshold
                reference = run([CAPPED, data] + given[:4] + oracle, work)
                expected = bars(os.path.join(work, 'all_intervals'))
            counted = betti()
            out = run([engine, data] + given, work)
            if 'Certified end' not in out or 'Certified end' in reference:
                problems.append(f'{name}: no certified end, or one under the reference threshold')
            elif bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: bars differ from the {oracle} run')
            elif betti() != counted:
                problems.append(f'{name}: the betti numbers differ from the {oracle} run')
            elif oracle not in ('boundary', 'checked') and (any(dim > 0 and math.isinf(death) for dim, _, death in expected) or
                                           (2, math.sqrt(128), 11.357816691600547) not in expected):
                problems.append(f'{name}: the reference left a class open or lost the octahedron')
        # under a threshold where the octahedron is alive no end is certified and its class stays open; a run
        # with cycles keeps out of the end, as for h1
        # also at the octahedron's birth itself, where the threshold ties it, and with its betti number
        alive = (2, math.sqrt(128), math.inf)
        for rows, given, open_ in ((octahedronInBox(), ['--threshold', '11.32'], alive),
                                   (octahedronInBox(), ['--threshold', repr(math.sqrt(128))], alive),
                                   (clouds[0][1], ['--cycles', '--short-rings', '1'], None)):
            open(data, 'w').write(''.join(' '.join(map(str, r)) + '\n' for r in rows))
            out = run([CAPPED, data, '--format', 'points', '--maxdim', '2'] + given, work)
            # b2 counts exactly the h2 bars left open at the threshold
            two = re.search(r'B2 : (\d+)', betti())
            found = bars(os.path.join(work, 'all_intervals'))
            live = sum(count for (dim, _, death), count in found.items() if dim == 2 and math.isinf(death))
            if 'Certified end' in out or (open_ and (open_ not in found or not two or int(two[1]) != live)):
                problems.append(f'{" ".join(given)}: certified, or the class is not open')
    return f'{len(clouds) + 3} higher end clouds, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def checkMasks():
    # the h2 pass masks, a word at a time, the triangles that change nothing: fixtures where a side
    # is listed in h2, where the first common neighbour fails and another vertex is the leftover, an h3 pass that
    # must see every triangle, and complete graphs of equal lengths across the word boundaries, against the dense
    # cohomology build (no homology pass, so no mask); the shadow build checks each masked triangle on the way
    def matrix(n, length):
        return '\n'.join(','.join(repr(length(i, j)) for j in range(i)) for i in range(n)) + '\n'
    # z, z', w, w', u, u' an octahedron, its opposite pairs long; uw at 2, so the triangles on it come last; then v
    # joined to z and w at 3 and to u at 4: the triangle (u, w, v) has a listed side
    z, w, u, v = 0, 2, 4, 6
    opposite = lambda i, j: {i, j} in ({0, 1}, {2, 3}, {4, 5})
    def octahedron(i, j, attach):
        if i == v or j == v:
            other = j if i == v else i
            return {z: 3, w: 3, u: 4}.get(other, 10) if attach else 10
        return 10 if opposite(i, j) else (2 if {i, j} == {u, w} else 1)
    # vertices 3 and 4 joined to 0, 1, 2 and 01, 12 at 1, 34 at 2, 02 at 3: at 34 the anchor 0 fails for 2,
    # and 1 is the leftover; with 12 also at 3 there is none
    def anchor(i, j, far):
        pair = {i, j}
        if pair == {3, 4}:
            return 2
        if pair == {0, 2} or (far and pair == {1, 2}):
            return 3
        return 1
    cases = [('octahedron with v', matrix(7, lambda i, j: octahedron(i, j, True)), ['--maxdim', '2', '--threshold', '4']),
             ('octahedron, opposite pairs later', matrix(6, lambda i, j: 5 if opposite(i, j) else 1), ['--maxdim', '2']),
             ('anchor fails, another succeeds', matrix(5, lambda i, j: anchor(i, j, False)), ['--maxdim', '2']),
             ('anchor fails, none succeeds', matrix(5, lambda i, j: anchor(i, j, True)), ['--maxdim', '2']),
             ('cross-polytope, h3', matrix(8, lambda i, j: 2 if i // 2 == j // 2 else 1), ['--maxdim', '3'])]
    # at 34 the anchor 0 is processed, 2 is masked, but the ordinary 1 between them lists a triangle on 34, so
    # 2 must be looked at again (and the tetrahedron 1234 kills it); dropping every masked bit at once leaves a
    # spurious H2 class
    def relisted(i, j):
        pair = {i, j}
        return 2 if pair == {3, 4} else (3 if pair == {0, 1} else 1)
    cases.append(('an ordinary triangle lists a side', matrix(5, relisted), ['--maxdim', '2', '--threshold', '2']))
    for n in (4, 5, 63, 64, 65, 127, 128, 129):
        cases.append((f'equal lengths, {n}', matrix(n, lambda i, j: 1), ['--maxdim', '2']))
    # a clique of four whose anchor and masked third vertex sit on either side of a word boundary: exactly one
    # triangle masked, in the build of the general pass on planes without stars, as the others skip the stars whole;
    # the vertices below are joined odd to even, which has no triangle but enough edges to keep the planes
    for low in (63, 127):
        clique = {low, low + 1, low + 2, low + 3}
        joined = lambda i, j, clique=clique, low=low: {i, j} <= clique or (i < low and j < low and (i - j) % 2 == 1)
        cases.append((f'masked across the word at {low + 1}', matrix(low + 4, lambda i, j, joined=joined: 1 if joined(i, j) else 10),
                      ['--maxdim', '2', '--threshold', '1']))
    # the h3 pass masks tetrahedra through two opposite edges: K5, where 3421 is
    # masked; a cross-polytope on 1 to 8 coned from 0, where at 18 the tetrahedron 1678 has no active tetrahedron
    # on 18 but one on 67, which carries the class [1, 1.5) and must not be masked; an octahedron on 1 to 6 whose
    # last face holds a live h2 class below the masked 4567; and complete graphs across the word boundary
    def crossCone(i, j):
        pair = {i, j}
        if 0 in pair:
            return 1.25 if pair - {0} <= {1, 2, 6, 7, 8} else 2
        if pair == {1, 8}:
            return 1.5
        return 2 if pair in ({2, 5}, {3, 6}, {4, 7}) else 1
    def octahedronCone(i, j):
        pair = {i, j}
        if pair in ({0, 4}, {0, 5}, {0, 6}, {0, 7}, {4, 7}, {5, 7}):
            return 1.25
        if pair == {6, 7}:
            return 1.5
        if pair <= {1, 2, 3, 4, 5, 6}:
            return 2 if pair in ({1, 6}, {2, 5}, {3, 4}) else 1
        return 2
    cases.append(('K5 at h3', matrix(5, lambda i, j: 1), ['--maxdim', '3']))
    # whole h2 stars skipped, each run with stars of any size in the checked builds:
    # the earlier link of uv (vertices 0, 1) is the path 2 - 4 - 3, so the triangle on 3 is born with no earlier
    # witness and dies within the star; the same link in two components, joined only by its last vertex 5 (never
    # coverable, so not skipped); and a live h2 class (an octahedron on 2 to 7) outside the link of a later edge
    def pathLink(i, j):
        pair = {i, j}
        if pair == {0, 1}:
            return 1.5
        if pair == {2, 3}:
            return 2
        return 1 if pair & {0, 1} or pair in ({2, 4}, {3, 4}) else 3
    def twoParts(i, j):
        pair = {i, j}
        if pair == {0, 1}:
            return 2
        if pair & {0, 1}:
            return 1
        return 1.5 if pair in ({2, 3}, {4, 5}, {3, 5}) else 3
    def liveOutside(i, j):
        pair = {i, j}
        if pair <= {2, 3, 4, 5, 6, 7}:
            return 3 if pair in ({2, 3}, {4, 5}, {6, 7}) else 1
        if pair == {0, 1}:
            return 2
        return 1 if pair - {0, 1} <= {8, 9, 10} else 4
    cases.append(('a path link, h2', matrix(5, pathLink), ['--maxdim', '2', '--threshold', '1.5']))
    cases.append(('a link joined by its last vertex, h2', matrix(6, twoParts), ['--maxdim', '2', '--threshold', '2']))
    cases.append(('a live class outside the link, h2', matrix(11, liveOutside), ['--maxdim', '2', '--threshold', '2']))
    for n in (63, 65, 129):
        cases.append((f'equal lengths, stars, {n}', matrix(n, lambda i, j: 1), ['--maxdim', '2']))
    cases.append(('cross-polytope coned, h3', matrix(9, crossCone), ['--maxdim', '3', '--threshold', '1.5']))
    cases.append(('octahedron coned, h3', matrix(8, octahedronCone), ['--maxdim', '3']))
    # in K68 the edge (66, 67) with w = 65 masks z = 64, in the second word; the build without stars must mask
    # exactly as many as when this was written, so a mask lost past the first word shows (the others skip its stars)
    for n in (6, 68):
        cases.append((f'equal lengths at h3, {n}', matrix(n, lambda i, j: 1), ['--maxdim', '3']))
    # whole h3 stars: the path link 0 - 2 - 1 of uv at h3 (skipped); a wheel, the
    # 4-cycle 0..3 coned by 4, as the link of 56 (a cone: skipped); a coned octahedron (rim 0..5, apex 6) as the link
    # of 78, whose star has temporary h4 work; links that must not be skipped and kill a bar: a 4-cycle (an h2 bar)
    # and an octahedron (an h3 bar); a closed flag 2-sphere with a pendant vertex, where the guard on live h2 sets
    # fails, but the star has one triangle and so nothing to write; and complete graphs with stars across the word boundary
    def wheel(i, j):
        pair = {i, j}
        if pair == {5, 6}:
            return 1.5
        if pair & {5, 6}:
            return 1
        return 1 if 4 in pair or pair in ({0, 1}, {1, 2}, {2, 3}, {0, 3}) else 3
    def conedOctahedron(i, j):
        pair = {i, j}
        if pair == {7, 8}:
            return 1.5
        if pair & {7, 8} or 6 in pair:
            return 1
        return 3 if pair in ({0, 1}, {2, 3}, {4, 5}) else 1
    def suspended(i, j, rim):
        # the link rim on 0 .. rim - 1 (a 4-cycle or an octahedron), with u = rim and v = rim + 1 joined to all of it
        pair = {i, j}
        if pair == {rim, rim + 1}:
            return 1.5
        if pair & {rim, rim + 1}:
            return 1
        if rim == 4:
            return 1 if pair in ({0, 1}, {1, 2}, {2, 3}, {0, 3}) else 3
        return 3 if pair in ({0, 1}, {2, 3}, {4, 5}) else 1
    def pendantSphere(i, j):
        # an octahedron 0..5 (opposite pairs long) closed by its last edge 04 at 1.1; 6 joined to 0 at 1.2, 6 and 4
        # at 1.5, so at edge 46 the link is {0} and the side 04 lies on the live h2 class
        pair = {i, j}
        if pair in ({0, 1}, {2, 3}, {4, 5}):
            return 3
        if pair == {0, 4}:
            return 1.1
        if pair == {0, 6}:
            return 1.2
        if pair == {4, 6}:
            return 1.5
        return 3 if 6 in pair else 1
    cases.append(('a path link, h3 stars', matrix(5, pathLink), ['--maxdim', '3', '--threshold', '1.5']))
    cases.append(('a wheel link, h3 stars', matrix(7, wheel), ['--maxdim', '3', '--threshold', '1.5']))
    cases.append(('a coned octahedron link, h3 stars', matrix(9, conedOctahedron), ['--maxdim', '3', '--threshold', '1.5']))
    cases.append(('a 4-cycle link, h3', matrix(6, lambda i, j: suspended(i, j, 4)), ['--maxdim', '3', '--threshold', '1.5']))
    cases.append(('an octahedron link, h3', matrix(8, lambda i, j: suspended(i, j, 6)), ['--maxdim', '3', '--threshold', '1.5']))
    cases.append(('a pendant on a sphere, h3', matrix(7, pendantSphere), ['--maxdim', '3', '--threshold', '1.5']))
    for n in (20, 70):
        cases.append((f'complete graph, h3 stars, {n}', matrix(n, lambda i, j: 1), ['--maxdim', '3']))
    # withheld edges: a = 0, b = 1, c = 2, d = 3, e = 4 with ac, bc, ad, be, de, ab, bd
    # at 1 to 7; ab is withheld at 6 (its link is c) and must come back at 7, when bd makes its link c, d, or the
    # cycle a c b d a would outlive [5, 7); then ab and bd tied at 6
    def cascade(tied):
        lengths = {(0, 2): 1, (1, 2): 2, (0, 3): 3, (1, 4): 4, (3, 4): 5, (0, 1): 6, (1, 3): 6 if tied else 7}
        return lambda i, j: lengths.get((min(i, j), max(i, j)), 9)
    cases.append(("withheld, cascade", matrix(5, cascade(False)), ['--maxdim', '3', '--threshold', '8']))
    cases.append(("withheld, cascade tied", matrix(5, cascade(True)), ['--maxdim', '3', '--threshold', '8']))
    # integer grids, all ties: 3^5 comes back more than it withholds and gives up at 4,096 candidates, after some
    # edges came back, which must go back to their own lengths; 5^3 keeps withholding
    for m, d in ((3, 5), (5, 3)):
        lattice = list(itertools.product(range(m), repeat=d))
        cases.append((f'withheld, grid {m}^{d}', matrix(len(lattice), lambda i, j: math.dist(lattice[i], lattice[j])),
                      ['--maxdim', '3']))
    # a cloud that gives up at 8,192 candidates after edges came back at later lengths, which giving up must put
    # back (the grid's edges come back at their own length, so it cannot tell)
    far = random.Random(48)
    cloud = [[far.gauss(0, 1) for _ in range(64)] for _ in range(200)]
    cases.append(('withheld, 200 points in R64', matrix(200, lambda i, j: math.dist(cloud[i], cloud[j])),
                  ['--maxdim', '3']))
    # the general pass past h3: the boundary of a cross-polytope of dimension m + 1 is an m-sphere,
    # [1, 2) in degree m, with vertices i and i + m + 1 opposite; coned from 0 at 1.25 over part of it, with one
    # opposite pair at 1.5, as the h3 fixture above, so that live top classes seed the steps and masks
    def cross(m, coned):
        k = m + 1
        def length(i, j):
            if coned and 0 in (i, j):
                return 1.25 if max(i, j) in {1, 1 + k, 2, 3, 3 + k} else 2
            a, b = sorted((i - coned, j - coned))
            if b - a == k:
                return 1.5 if a == 0 and coned else 2
            return 1
        return matrix(2 * k + coned, length)
    for m in (4, 5):
        cases.append((f'general, cross-polytope S{m}', cross(m, 0), ['--maxdim', str(m)]))
        cases.append((f'general, cross-polytope S{m} coned', cross(m, 1), ['--maxdim', str(m), '--threshold', '1.5']))
    # at 1 the opposite pairs are absent, so there is no 6-simplex at all and nothing to mask (at the default
    # threshold of 2 every pair is joined)
    cases.append(('general, cross-polytope S4 to h6, no masks', cross(4, 0), ['--maxdim', '6', '--threshold', '1']))
    # an octahedron on 0 to 5 (opposite pairs 02, 13, 45), 01 late; 6 joined to 0 and 1, then 56: its link is the edge
    # 01 and the triangle 015 holds a set, so the star of 56 must be written down; then 02 kills the sphere
    def written(i, j, far):
        pair = (min(i, j), max(i, j))
        given = {(0, 1): 1.1, (0, 2): 1.4, (1, 3): far, (4, 5): far, (0, 6): 1.2, (1, 6): 1.2, (5, 6): 1.3}
        return given.get(pair, far if 6 in pair else 1)
    for top in (2, 3, 4):
        cases.append((f'written star to h{top}', matrix(7, lambda i, j: written(i, j, 5)), ['--maxdim', str(top)]))
    # the same past one word of the rows; the strip on the other points gives it edges enough for the homology pass
    def strip(i, j):
        if min(i, j) >= 70:
            return written(i - 70, j - 70, 5)
        return 2 if max(i, j) < 70 and abs(i - j) <= 2 else 6
    cases.append(('written star to h3, past a word', matrix(77, strip), ['--maxdim', '3', '--threshold', '5']))
    # past h8, where no degree is fixed in the code
    cases.append(('general, complete graph 13 to h10', matrix(13, lambda i, j: 1), ['--maxdim', '10']))
    cases.append(('general, complete graph 12 to h5', matrix(12, lambda i, j: 1), ['--maxdim', '5']))
    # clouds to h4 and h5, where every degree runs through cohomology on the withheld graph
    spread = random.Random(48)
    for n, dim, top in ((14, 6, 5), (18, 4, 4), (24, 16, 4)):
        points = [[spread.gauss(0, 1) for _ in range(dim)] for _ in range(n)]
        cases.append((f'withheld, {n} points in R{dim} to h{top}',
                      matrix(n, lambda i, j: math.dist(points[i], points[j])), ['--maxdim', str(top)]))
    # stars skipped by the checked build and its shadow at 1.5, and by the checked build at 1.4: the skips take the
    # edge at 1.5, the refusals (a cycle, a sphere) do not; the pendant's star has one triangle, so with a live h2
    # set on a side the general pass skips it with nothing to write
    # (the shadow, which withholds no edge, at 1.5 and at 1.4)
    starsAtH3 = {'a path link, h3 stars': [1, 0], 'a wheel link, h3 stars': [7, 6],
                 'a coned octahedron link, h3 stars': [1, 0], 'a 4-cycle link, h3': [4, 4],
                 'an octahedron link, h3': [0, 0], 'a pendant on a sphere, h3': [3, 2]}
    # at h2 the star of an edge is skipped whole if no live set holds a side and the search of STAR_ANCHORS anchors
    # finds its link connected: in a complete graph that is every edge not in
    # the tree; on the path link only 01's; the two parts are joined only by their last vertex, so none
    starsAtH2 = {'a path link, h2': 1, 'a link joined by its last vertex, h2': 0, 'a live class outside the link, h2': 2}
    for n in (4, 5, 63, 64, 65, 127, 128, 129):
        starsAtH2[f'equal lengths, {n}'] = starsAtH2[f'equal lengths, stars, {n}'] = (n - 1) * (n - 2) // 2
    def starCount(text):
        found = re.search(r'Skipped (\d+) stars', text)
        return int(found.group(1)) if found else 0
    def check(name, text, given):
        problems = []
        with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
            data = os.path.join(work, 'input.txt')
            open(data, 'w').write(text)
            given = ['--format', 'distance'] + given
            run([DENSE, data] + given, work)
            expected = bars(os.path.join(work, 'all_intervals'))
            out = run([OURS, data] + given, work)
            found = bars(os.path.join(work, 'all_intervals'))
            shadow = run([SHADOW, data] + given, work)
            if found != expected or bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: bars differ from the dense path')
                return problems
            starred = run([STARS, data] + given, work)
            if bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: the general pass with stars differs from the dense path')
                return problems
            inRows = run([STAR_ROWS, data] + given, work)
            if bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: the general pass on rows differs from the dense path')
                return problems
            if starCount(inRows) != starCount(starred):
                problems.append(f'{name}: the general pass skipped {starCount(inRows)} stars on rows, {starCount(starred)} on planes')
            general = run([GENERAL, data] + given, work)
            if bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: the general pass differs from the dense path')
            elif name.startswith('general') and ('Masked' in general) != ('no masks' not in name):
                problems.append(f'{name}: the general pass masked {"something" if "Masked" in general else "nothing"}')
            elif name.startswith('written star') and not re.search(r'[1-9]\d* of them with sets written down', starred):
                problems.append(f'{name}: no star was written down')
            elif name.startswith('general, complete graph') and 'stars' not in starred:
                problems.append(f'{name}: the general pass skipped no star')
            elif name.endswith('to h10') and 'simplices of dimension 10' not in general:
                problems.append(f'{name}: the pass did not run at h10')
            elif name.startswith('equal lengths, ') and 'Masked' not in general:
                problems.append(f'{name}: nothing was masked')
            elif name in starsAtH2 and (starCount(out), starCount(shadow)) != (starsAtH2[name], starsAtH2[name]):
                problems.append(f'{name}: stars skipped {starCount(out)} and {starCount(shadow)}, not {starsAtH2[name]}')
            elif name.startswith('masked across') and 'Masked 1 simplices of dimension 2' not in general:
                problems.append(f'{name}: expected exactly one masked triangle')
            elif name == 'cross-polytope coned, h3' and (3, 1.0, 1.5) not in found:
                problems.append(f'{name}: the class [1, 1.5) at h3 is missing')
            elif name.startswith(('K5', 'equal lengths at h3')) and \
                    'simplices of dimension 3' not in run([ROWS, data] + given, work):
                # the build without stars: the others skip these stars whole
                problems.append(f'{name}: no tetrahedron was masked')
            elif name.endswith('h3, 68') and 'Masked 766480 simplices of dimension 3' not in run([ROWS, data] + given, work):
                problems.append(f'{name}: not the 766,480 masked tetrahedra of K68 without stars')
            elif name in starsAtH3:
                # the stars skipped at 1.5 and at 1.4, so that the edge at 1.5 is skipped or refused itself
                low = [x if x != '1.5' else '1.4' for x in given]
                counts = [starCount(text) for text in (shadow, run([SHADOW, data] + low, work))]
                if name.startswith('a pendant') and 'Skipped 3 stars, 0 of them' not in shadow:
                    problems.append(f'{name}: sets were written down, or a star was not skipped')
                if counts != starsAtH3[name]:
                    problems.append(f'{name}: stars skipped {counts}, not {starsAtH3[name]}')
                elif 'link, h3' in name and not name.endswith('stars') and \
                        not any(death == 1.5 for (dim, _, death) in found):
                    problems.append(f'{name}: the edge at 1.5 killed no bar')
            elif name.startswith("withheld, cascade") and 'Withheld 0 of 7 edges, 1 came back later' not in out:
                # ab withheld at 6 and back at 7, or at 6 when tied: the bars alone would pass with nothing withheld
                problems.append(f'{name}: ab was not withheld and brought back')
            elif name == 'withheld, 200 points in R64' and 'gave up after 8192' not in out:
                problems.append(f'{name}: withholding did not give up')
            elif name == 'withheld, grid 3^5' and 'gave up after 4096' not in out:
                problems.append(f'{name}: withholding did not give up')
            elif name == 'withheld, grid 5^3' and 'Withheld' not in out:
                problems.append(f'{name}: withholding gave up')
            elif name.startswith('withheld') and 'Withheld' not in out and 'gave up' not in out:
                problems.append(f'{name}: no edge was considered for withholding')
            elif name.startswith('complete graph, h3 stars') and 'stars' not in shadow:
                problems.append(f'{name}: no h3 star was skipped')
        return problems
    with concurrent.futures.ThreadPoolExecutor(ARGS.jobs) as pool:
        problems = sum(pool.map(lambda case: check(*case), cases), [])
    return f'{len(cases)} mask cases, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def checkFar():
    # sparse graphs as the checked build routes them itself: from h2 on they are walked on neighbour rows, also past
    # 8,192 vertices, and compared with sparse cohomology; a cross-polytope on far vertices bears a class of
    # degree top at 1, which its first opposite pair kills at 2; and two hubs with long rows over the same 600 vertices,
    # in pairs, whose links have two vertices: 599 loops at 1, of which 300 end at 2
    cases = []
    for top, first in ((2, 40000), (3, 8200), (3, 300), (4, 700)):
        far = [first + 3 * i for i in range(2 * top + 2)]
        edges = [(far[j], far[i], 1 if i // 2 != j // 2 else (2 if i < 2 else 9)) for i in range(len(far)) for j in range(i)]
        cases.append((f'a sphere to h{top} from vertex {first}', edges, top, {(top, 1.0, 2.0)}))
    hubs = [(h, i, 1) for h in (0, 1) for i in range(2, 602)] + [(i, i + 1, 2) for i in range(2, 602, 2)]
    for top in (2, 3):
        cases.append((f'two hubs to h{top}', hubs, top, {(1, 1.0, 2.0), (1, 1.0, math.inf)}))
    # two joined hubs with 7,000 leaves each, none shared: their degrees alone would refuse the rows; and a 2-sphere
    leaves = [(0, 1, 0.5)] + [(i % 2, i, 0.5) for i in range(2, 14002)]
    sphere = [(14002 + i, 14002 + j, 1 if i // 2 != j // 2 else 2) for j in range(6) for i in range(j)]
    cases.append(('joined hubs that share no leaf', leaves + sphere, 2, {(2, 1.0, 2.0)}))
    problems = []
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')
        for name, edges, top, expected in cases:
            open(data, 'w').write(''.join(f'{a} {b} {x}\n' for a, b, x in edges))
            given = [data, '--format', 'edges', '--maxdim', str(top)]
            out = run([OURS] + given, work)
            found = bars(os.path.join(work, 'all_intervals'))
            run([SPARSE] + given, work)
            if found != bars(os.path.join(work, 'all_intervals')):
                problems.append(f'{name}: bars differ from sparse cohomology')
            elif {bar for bar in found if bar[0] > 0} != expected or \
                    name.startswith('two hubs') and (found[(1, 1.0, 2.0)], found[(1, 1.0, math.inf)]) != (300, 299):
                problems.append(f'{name}: not the bars {expected}')
            elif 'Walked on neighbour rows' not in out:
                problems.append(f'{name}: not walked on neighbour rows')
    return f'{len(cases)} sparse graphs, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def runCase(case):
    # each case has a generator of its own, so that it can be run alone
    rng = random.Random(f'{ARGS.seed}/{case}')
    checkedRipser = 0
    text, options, weights, kind, maxDim = makeCase(rng)
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')
        open(data, 'w').write(text)
        extra = []
        if weights:
            open(os.path.join(work, 'weights'), 'w').write('\n'.join(map(str, weights)) + '\n')
            extra = ['--weights', 'weights']
        cycles = ['--cycles', '--short-rings', '1'] if rng.random() < 0.3 else []
        # a budget below the fixed cost takes the floor (the checked build's 64 edges), a large one one slab
        memory = rng.choice([[], [], [], ['--memory', '1'], ['--memory', '4096']])
        out = run([OURS, data] + options + extra + cycles + memory, work)
        ended = maxDim >= 2 and 'Certified end' in out
        fast = bars(os.path.join(work, 'all_intervals'))
        problem = checkCycles(os.path.join(work, 'cycles')) if cycles else None
        run([ROWS, data] + options + extra, work)
        rows = bars(os.path.join(work, 'all_intervals'))
        run([SHADOW, data] + options + extra, work)
        shadow = bars(os.path.join(work, 'all_intervals'))
        run([GENERAL, data] + options + extra, work)
        general = bars(os.path.join(work, 'all_intervals'))
        run([STARS, data] + options + extra, work)
        stars = bars(os.path.join(work, 'all_intervals'))
        run([STAR_ROWS, data] + options + extra, work)
        starRows = bars(os.path.join(work, 'all_intervals'))
        run([PLANES, data] + options + extra, work)
        planes = bars(os.path.join(work, 'all_intervals'))
        run([FEW, data] + options + extra, work)
        few = bars(os.path.join(work, 'all_intervals'))
        # the default build may take either path, so compare cycles from builds forced each way
        run([DENSE, data] + options + extra + cycles, work)
        dense = bars(os.path.join(work, 'all_intervals'))
        denseCycles = open(os.path.join(work, 'cycles')).read() if cycles else ''
        run([SPARSE, data] + options + extra + cycles, work)
        sparse = bars(os.path.join(work, 'all_intervals'))
        sparseCycles = open(os.path.join(work, 'cycles')).read() if cycles else ''
        problem = problem or (checkCycles(os.path.join(work, 'cycles')) if cycles else None)
        run([OURS, data] + options + extra + ['--engine', 'boundary'], work)
        oracle = bars(os.path.join(work, 'all_intervals'))
        if problem:
            pass
        elif fast != oracle:
            problem = f'cohomology and boundary differ: {sorted((fast - oracle).items())} vs {sorted((oracle - fast).items())}'
        elif rows != oracle:
            problem = f'rows and boundary differ: {sorted((rows - oracle).items())} vs {sorted((oracle - rows).items())}'
        elif shadow != oracle:
            problem = f'shadow and boundary differ: {sorted((shadow - oracle).items())} vs {sorted((oracle - shadow).items())}'
        elif general != oracle:
            problem = f'general and boundary differ: {sorted((general - oracle).items())} vs {sorted((oracle - general).items())}'
        elif stars != oracle:
            problem = f'general with stars and boundary differ: {sorted((stars - oracle).items())} vs {sorted((oracle - stars).items())}'
        elif starRows != oracle:
            problem = f'general on rows and boundary differ: {sorted((starRows - oracle).items())} vs {sorted((oracle - starRows).items())}'
        elif planes != oracle or few != oracle:
            problem = f'class planes and boundary differ: {sorted((planes - oracle).items())} and {sorted((few - oracle).items())} ' \
                      f'vs {sorted((oracle - planes).items())} and {sorted((oracle - few).items())}'
        elif dense != oracle:
            problem = f'dense and boundary differ: {sorted((dense - oracle).items())} vs {sorted((oracle - dense).items())}'
        elif sparse != oracle:
            problem = f'sparse and boundary differ: {sorted((sparse - oracle).items())} vs {sorted((oracle - sparse).items())}'
        elif denseCycles != sparseCycles:
            problem = f'dense and sparse cycles differ:\n{denseCycles}---\n{sparseCycles}'
        elif kind == 'distance' and not weights and '--threshold' not in options:
            # the same matrix in the binary layout: integers are exact in float32
            values = [float(x) for x in re.split(r'[\s,]+', text) if x]
            writeBinary(os.path.join(work, 'input.bin'), values)
            run([OURS, os.path.join(work, 'input.bin'), '--format', 'binary', '--maxdim', str(maxDim)] + memory, work)
            if bars(os.path.join(work, 'all_intervals')) != fast:
                problem = 'binary and text input differ'
            if RIPSER:
                # ripser prints six significant digits, so only integer distances compare exactly
                checkedRipser = 1
                ripser = ripserBars(run([RIPSER, '--format', 'lower-distance', '--dim', str(maxDim), data], work), maxDim)
                if ripser != fast:
                    problem = f'ripser differs: {sorted((ripser - fast).items())} vs {sorted((fast - ripser).items())}'
                ripserBinary = ripserBars(run([RIPSER, '--format', 'binary', '--dim', str(maxDim),
                                               os.path.join(work, 'input.bin')], work), maxDim)
                if not problem and ripserBinary != fast:
                    problem = f'ripser on the binary file differs: {sorted((ripserBinary - fast).items())}'
    if problem:
        problem = f'seed {ARGS.seed}, case {case}: {" ".join(options + extra + memory)}\n{text}{weights or ""}\n{problem}\n'
    return problem, ended, checkedRipser


def main():
    os.makedirs(SCRATCH, exist_ok=True)
    generator = lambda name: random.Random(f'{ARGS.seed}/{name}')
    # the fixtures of planes and whole were picked under these seeds, and count what they reach
    checks = {'binary': lambda: checkBinary(generator('binary')), 'budget': checkBudget,
              'cutoff': lambda: checkCutoff(generator('cutoff')), 'planes': lambda: checkPlanes(random.Random(65)),
              'whole': lambda: checkWhole(random.Random(69)), 'far': checkFar, 'higher': checkHigherEnd,
              'masks': checkMasks}
    if ARGS.only and ARGS.only != 'cases' and ARGS.only not in checks:
        sys.exit(f'--only takes cases, {", ".join(checks)}')
    if ARGS.case is not None:
        checks = {}
        cases = [ARGS.case]
    else:
        cases = range(ARGS.cases) if ARGS.only in (None, 'cases') else []
        checks = {name: check for name, check in checks.items() if ARGS.only in (None, name)}
    failures = 0
    with concurrent.futures.ThreadPoolExecutor(ARGS.jobs) as pool:
        running = {name: pool.submit(check) for name, check in checks.items()}
        results = [pool.submit(runCase, case) for case in cases]
        for name, check in running.items():
            report = check.result()
            print(f'{name}: {report}', flush=True)
            failures += not report.endswith(' 0 failures')
        wrong = ended = checkedRipser = 0
        for result in results:
            problem, end, checked = result.result()
            ended += end
            checkedRipser += checked
            if problem:
                wrong += 1
                if wrong <= 5:
                    print(problem, flush=True)
    print(f'seed {ARGS.seed}: {len(cases)} cases, {ended} ended at h2 or h3, {checkedRipser} also checked against '
          f'ripser, {wrong} failures')
    sys.exit(1 if failures or wrong else 0)


if __name__ == '__main__':
    main()
