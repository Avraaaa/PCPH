# /// script
# requires-python = ">=3.11"
# ///
"""Differential test: the cohomology engine against the boundary oracle and Ripser, after
build/test_slabs.exe checks the h1 slabs against a plain sort.

Usage: uv run tests/differential.py [cases] [seed]   (after uv run bench/build.py)
Runs in a temporary directory. Integer distances keep the comparison with Ripser's
float values exact and produce many ties, which is where pairing bugs hide.
"""
import collections, itertools, math, os, random, re, subprocess, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILD = os.path.join(ROOT, 'build')
# the default build and one forced onto the sparse coface path must both match the oracle
OURS = os.environ.get('PH_CLI', os.path.join(BUILD, 'ph_cli_check.exe'))
SPARSE = os.environ.get('PH_CLI_SPARSE', os.path.join(BUILD, 'ph_cli_check_sparse.exe'))
DENSE = os.environ.get('PH_CLI_DENSE', os.path.join(BUILD, 'ph_cli_check_dense.exe'))
# every h2 homology pass on the neighbour rows
ROWS = os.environ.get('PH_CLI_ROWS', os.path.join(BUILD, 'ph_cli_check_rows.exe'))
# processes the triangles the h2 pass masks, and stops if one of them changes the reduction
SHADOW = os.environ.get('PH_CLI_SHADOW', os.path.join(BUILD, 'ph_cli_check_shadow.exe'))
# the budget check needs the checked build's slab cap of 64 edges, whatever PH_CLI names
CAPPED = os.environ.get('PH_CLI_CAPPED', os.path.join(BUILD, 'ph_cli_check.exe'))
# the capped build with a whole stream limited to 2,000 edges
RANKS = os.environ.get('PH_CLI_RANKS', os.path.join(BUILD, 'ph_cli_check_ranks.exe'))
# the fast build, for the certified end of the h1 pass on cells of the default size
FAST = os.environ.get('PH_CLI_FAST', os.path.join(BUILD, 'ph_cli.exe'))
RIPSER = os.path.join(BUILD, 'ripser.exe')
# temporary folders on this drive: the system drive is nearly full
SCRATCH = os.path.join(ROOT, 'out', 'scratch')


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
    result = subprocess.run(args, cwd=cwd, capture_output=True, text=True, timeout=120)
    if result.returncode != 0:
        # a trapped undefined behaviour or failed bounds check also ends here
        raise RuntimeError(f'{args} failed with {result.returncode:#x}:\n{result.stdout}\n{result.stderr}')
    return result.stdout


def makeCase(rng):
    n = rng.randint(3, 22)
    maxDim = rng.randint(1, 3)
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
                result = subprocess.run([engine, data] + options, cwd=work, capture_output=True, text=True, timeout=120)
                if 'invalid distance' not in result.stdout + result.stderr:
                    problems.append(f'{name}: {os.path.basename(engine)} did not refuse it')
        # the landmark radius reads a few rows only, so it runs only on clouds whose squares are all
        # finite; this one's rows from O = (0, 0), then P and C, settle it at 1e154 in two rounds without the
        # pair of A and B, whose square overflows: refused before any radius is printed; padded with copies of
        # O to the fast build's grid size
        gate = [(0.0, 0.0), (0.0, 1e154), (0.0, -3.3e153), (8e153, 0.0), (-8e153, 0.0)] + [(0.0, 0.0)] * 1100
        open(data, 'w').write(''.join(f'{x!r} {y!r}\n' for x, y in gate))
        for engine in (CAPPED, FAST):
            result = subprocess.run([engine, data] + options, cwd=work, capture_output=True, text=True, timeout=120)
            if 'invalid distance' not in result.stdout + result.stderr or 'Enclosing radius' in result.stdout:
                problems.append(f'gate: {os.path.basename(engine)} printed a radius or did not refuse the cloud')
    count = len(clouds) + 1 + 2 + 1
    return f'{count} cutoff clouds, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def octahedronInBox(m=8, coarse=4, shell=2):
    # the sharp case of section 1.21: the octahedron +-m e_i, whose face F = {m e_1, m e_2, m e_3} no point coned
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
    # triangle masked; the vertices below it are joined odd to even, which has no triangle but enough edges that
    # the h2 pass keeps bit planes rather than rows
    for low in (63, 127):
        clique = {low, low + 1, low + 2, low + 3}
        joined = lambda i, j, clique=clique, low=low: {i, j} <= clique or (i < low and j < low and (i - j) % 2 == 1)
        cases.append((f'masked across the word at {low + 1}', matrix(low + 4, lambda i, j, joined=joined: 1 if joined(i, j) else 10),
                      ['--maxdim', '2', '--threshold', '1']))
    problems = []
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        data = os.path.join(work, 'input.txt')
        for name, text, given in cases:
            open(data, 'w').write(text)
            given = ['--format', 'distance'] + given
            run([DENSE, data] + given, work)
            expected = bars(os.path.join(work, 'all_intervals'))
            out = run([OURS, data] + given, work)
            found = bars(os.path.join(work, 'all_intervals'))
            shadow = run([SHADOW, data] + given, work)
            if found != expected or bars(os.path.join(work, 'all_intervals')) != expected:
                problems.append(f'{name}: bars differ from the dense path')
            elif name.startswith('equal') and ('Masked' not in out or 'Masked' not in shadow):
                problems.append(f'{name}: nothing was masked')
            elif name.startswith('masked across') and ('Masked 1 triangles' not in out or
                                                       'Masked 1 triangles' not in shadow):
                problems.append(f'{name}: expected exactly one masked triangle')
            elif name.startswith('cross') and 'Masked' in out:
                problems.append(f'{name}: the h3 pass masked a triangle')
    return f'{len(cases)} mask cases, {len(problems)} failures' + ''.join('\n  ' + p for p in problems)


def main():
    cases = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    failures = 0
    checkedRipser = 0
    ended = 0
    os.makedirs(SCRATCH, exist_ok=True)
    # the slab plan first: a lost or repeated edge there shows as a wrong bar only on rare inputs
    print(run([os.path.join(BUILD, 'test_slabs.exe')], ROOT).strip())
    budget = checkBudget()
    print(budget)
    failures += not budget.endswith(' 0 failures')
    cutoff = checkCutoff(rng)
    print(cutoff)
    failures += not cutoff.endswith(' 0 failures')
    higher = checkHigherEnd()
    print(higher)
    failures += not higher.endswith(' 0 failures')
    masks = checkMasks()
    print(masks)
    failures += not masks.endswith(' 0 failures')
    with tempfile.TemporaryDirectory(dir=SCRATCH) as work:
        for case in range(cases):
            text, options, weights, kind, maxDim = makeCase(rng)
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
            ended += maxDim >= 2 and 'Certified end' in out
            fast = bars(os.path.join(work, 'all_intervals'))
            problem = checkCycles(os.path.join(work, 'cycles')) if cycles else None
            run([ROWS, data] + options + extra, work)
            rows = bars(os.path.join(work, 'all_intervals'))
            run([SHADOW, data] + options + extra, work)
            shadow = bars(os.path.join(work, 'all_intervals'))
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
            elif dense != oracle:
                problem = f'dense and boundary differ: {sorted((dense - oracle).items())} vs {sorted((oracle - dense).items())}'
            elif sparse != oracle:
                problem = f'sparse and boundary differ: {sorted((sparse - oracle).items())} vs {sorted((oracle - sparse).items())}'
            elif denseCycles != sparseCycles:
                problem = f'dense and sparse cycles differ:\n{denseCycles}---\n{sparseCycles}'
            elif kind == 'distance' and not weights and os.path.exists(RIPSER) and '--threshold' not in options:
                # ripser prints six significant digits, so only integer distances compare exactly
                checkedRipser += 1
                ripser = ripserBars(run([RIPSER, '--format', 'lower-distance', '--dim', str(maxDim), data], work), maxDim)
                if ripser != fast:
                    problem = f'ripser differs: {sorted((ripser - fast).items())} vs {sorted((fast - ripser).items())}'
            if problem:
                failures += 1
                print(f'case {case}: {" ".join(options + extra + memory)}\n{text}{weights or ""}\n{problem}\n')
                if failures >= 5:
                    break
    print(f'{cases} cases, {ended} ended at h2 or h3, {checkedRipser} also checked against ripser, {failures} failures')
    sys.exit(1 if failures else 0)


main()
