"""The command line: formats, options, output files and refusals.

Usage: python tests/cli.py [--bin DIR]
"""
import argparse, ctypes, math, os, re, struct, subprocess, sys, tempfile

if os.name == 'nt':
    ctypes.windll.kernel32.SetErrorMode(0x0001 | 0x0002)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
parser = argparse.ArgumentParser(description='the command line of ph_cli')
parser.add_argument('--bin', default=os.path.join(ROOT, 'build', 'bin'))
PROGRAM = os.path.join(os.path.abspath(parser.parse_args().bin), 'ph_cli' + ('.exe' if os.name == 'nt' else ''))

# the corners of a unit square, in every format; the diagonal is the enclosing radius
SQUARE = '0 0\n1 0\n1 1\n0 1\n'
R = math.sqrt(2)
LOWER = [1.0, R, 1.0, 1.0, R, 1.0]
failures = []


def run(text, *options, name='input.txt', weights=None):
    """exit code, output, the bars of positive length, or None if no file was written, and every file by name"""
    with tempfile.TemporaryDirectory() as work:
        open(os.path.join(work, name), 'wb').write(text if isinstance(text, bytes) else text.encode())
        if weights is not None:
            open(os.path.join(work, 'weights'), 'w').write(weights)
        result = subprocess.run([PROGRAM, name, *options], cwd=work, capture_output=True, text=True, timeout=60)
        path = os.path.join(work, 'all_intervals')
        found = None
        if os.path.exists(path):
            found = sorted((int(d), float(b), float(e)) for d, b, e in
                           re.findall(r'H(\d+) : \((\S+), (\S+)\)', open(path).read()) if float(b) < float(e))
        files = {entry: open(os.path.join(work, entry), errors='replace').read() for entry in os.listdir(work)}
        return result.returncode, result.stdout, found, files


def check(name, passed, detail=''):
    if not passed:
        failures.append(name)
        print(f'FAILED {name}: {detail}')


def expect(name, bars, text, *options, **more):
    """the files written, once the program has succeeded with these bars"""
    code, out, found, files = run(text, *options, **more)
    same = found is not None and len(found) == len(bars) and all(
        a[0] == b[0] and a[1] == b[1] and math.isclose(a[2], b[2], rel_tol=1e-6) for a, b in zip(found, sorted(bars)))
    check(name, code == 0 and same, f'exit {code}, {found}\n{out}')
    return files


def refuse(name, message, text, *options, **more):
    code, out, _, _ = run(text, *options, **more)
    check(name, code == 1 and message in out and 'Usage' in out, f'exit {code}\n{out}')


INF = math.inf
square = [(0, 0, 1)] * 3 + [(0, 0, INF), (1, 1, R)]
lower = '\n'.join(' '.join(map(repr, LOWER[i * (i - 1) // 2:i * (i + 1) // 2])) for i in range(1, 4)) + '\n'
diagonal = '0\n' + '\n'.join(row + ' 0' for row in lower.splitlines()) + '\n'
edges = '# u v length\n' + ''.join(f'{u} {v} {R if v - u == 2 else 1.0!r}\n' for v in range(4) for u in range(v))
for engine in ([], ['--engine', 'boundary']):
    label = ' '.join(engine)
    expect(f'points {label}', square, SQUARE, *engine)
    expect(f'distance {label}', square, lower, '--format', 'distance', *engine)
    expect(f'distance with a diagonal {label}', square, diagonal, '--format', 'distance', *engine)
    expect(f'binary {label}', square, struct.pack('<6f', *LOWER), '--format', 'binary', *engine)
    expect(f'edges {label}', square, edges, '--format', 'edges', *engine)
    # a threshold keeps the edges at it, and a class alive there is infinite
    expect(f'threshold at an edge {label}', [(0, 0, 1)] * 3 + [(0, 0, INF), (1, 1, INF)], SQUARE, '--threshold', '1', *engine)
    expect(f'threshold below every edge {label}', [(0, 0, INF)] * 4, SQUARE, '--threshold', '0.5', *engine)
    expect(f'threshold zero {label}', [(0, 0, INF)] * 4, SQUARE, '--threshold', '0', *engine)
    expect(f'degree 0 {label}', [(0, 0, 1)] * 3 + [(0, 0, INF)], SQUARE, '--maxdim', '0', *engine)
    expect(f'one point {label}', [(0, 0, INF)], '3 4\n', '--maxdim', '2', *engine)
    expect(f'copies of a point {label}', [(0, 0, INF)], '1 1\n' * 6, '--maxdim', '2', *engine)
    # an octahedron: one bar in degree 2, from the edges to the diagonals
    octahedron = '1 0 0\n-1 0 0\n0 1 0\n0 -1 0\n0 0 1\n0 0 -1\n'
    expect(f'octahedron {label}', [(0, 0, R)] * 5 + [(0, 0, INF), (2, R, 2)], octahedron, '--maxdim', '3', *engine)
expect('memory budget', square, SQUARE, '--memory', '1')

files = expect('cycles', square, SQUARE, '--cycles')
check('output files', {'all_intervals', 'useful_intervals', 'betti_numbers', 'timings', 'cycles'} <= set(files), set(files))
sides = {frozenset(edge.split('-')) for edge in files.get('cycles', '').partition('| edges:')[2].split()}
check('the cycle of the square', sides == {frozenset(side) for side in ('01', '12', '23', '03')}, files.get('cycles'))
expect('zero weights change nothing', square, SQUARE, '--weights', 'weights', weights='0\n0\n0\n0\n')
# births at 2w, and an edge at d + w(u) + w(v) but not before its ends: here 1 + 0 + 2 = 3 is raised to 4
expect('weights', [(0, 0, INF)], '0\n1\n', '--weights', 'weights', weights='0\n2\n')
expect('small weights', [(0, 0, INF), (0, 1, 1.5)], '0\n1\n', '--weights', 'weights', weights='0\n0.5\n')
# a square of edges whose diagonals are not listed is never filled
expect('an open graph', [(0, 0, 1)] * 3 + [(0, 0, INF), (1, 1, INF)], '0 1 1\n1 2 1\n2 3 1\n0 3 1\n', '--format', 'edges')

refuse('no such option', 'invalid option', SQUARE, '--nonsense', '1')
refuse('a missing value', 'missing option value', SQUARE, '--maxdim')
refuse('a negative degree', 'invalid maxdim', SQUARE, '--maxdim', '-1')
refuse('a negative threshold', 'invalid threshold', SQUARE, '--threshold', '-1')
refuse('a threshold that is no number', 'invalid threshold', SQUARE, '--threshold', 'nan')
refuse('a budget of nothing', 'invalid memory', SQUARE, '--memory', '0')
refuse('no points', 'no points', '\n')
refuse('rows of two sizes', 'dimension mismatch', '0 0\n1\n')
refuse('no number', 'invalid number', '0 zero\n')
refuse('an infinite coordinate', 'invalid number', '0 inf\n')
refuse('a negative distance', 'invalid', '1\n-1 1\n', '--format', 'distance')
refuse('an edge from a vertex to itself', 'invalid edge', '1 1 2\n', '--format', 'edges')
refuse('a matrix that is not triangular', 'lower triangular', struct.pack('<2f', 1, 1), '--format', 'binary')
refuse('weights for edges', '--weights requires', edges, '--format', 'edges', '--weights', 'weights', weights='0\n')
result = subprocess.run([PROGRAM], capture_output=True, text=True)
check('no input', result.returncode == 1 and 'missing input file' in result.stdout, result.stdout)
print(f'command line: {len(failures)} failures')
sys.exit(1 if failures else 0)
