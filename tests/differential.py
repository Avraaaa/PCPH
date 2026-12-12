# /// script
# requires-python = ">=3.11"
# ///
"""Differential test: the cohomology engine against the boundary oracle and Ripser, after
build/test_slabs.exe checks the h1 slabs against a plain sort.

Usage: uv run tests/differential.py [cases] [seed]   (after uv run bench/build.py)
Runs in a temporary directory. Integer distances keep the comparison with Ripser's
float values exact and produce many ties, which is where pairing bugs hide.
"""
import collections, math, os, random, re, subprocess, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILD = os.path.join(ROOT, 'build')
# the default build and one forced onto the sparse coface path must both match the oracle
OURS = os.environ.get('PH_CLI', os.path.join(BUILD, 'ph_cli_check.exe'))
SPARSE = os.environ.get('PH_CLI_SPARSE', os.path.join(BUILD, 'ph_cli_check_sparse.exe'))
DENSE = os.environ.get('PH_CLI_DENSE', os.path.join(BUILD, 'ph_cli_check_dense.exe'))
RIPSER = os.path.join(BUILD, 'ripser.exe')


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


def main():
    cases = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    failures = 0
    checkedRipser = 0
    # the slab plan first: a lost or repeated edge there shows as a wrong bar only on rare inputs
    print(run([os.path.join(BUILD, 'test_slabs.exe')], ROOT).strip())
    with tempfile.TemporaryDirectory() as work:
        for case in range(cases):
            text, options, weights, kind, maxDim = makeCase(rng)
            data = os.path.join(work, 'input.txt')
            open(data, 'w').write(text)
            extra = []
            if weights:
                open(os.path.join(work, 'weights'), 'w').write('\n'.join(map(str, weights)) + '\n')
                extra = ['--weights', 'weights']
            cycles = ['--cycles', '--short-rings', '1'] if rng.random() < 0.3 else []
            run([OURS, data] + options + extra + cycles, work)
            fast = bars(os.path.join(work, 'all_intervals'))
            problem = checkCycles(os.path.join(work, 'cycles')) if cycles else None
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
                print(f'case {case}: {" ".join(options + extra)}\n{text}{weights or ""}\n{problem}\n')
                if failures >= 5:
                    break
    print(f'{cases} cases, {checkedRipser} also checked against ripser, {failures} failures')
    sys.exit(1 if failures else 0)


main()
