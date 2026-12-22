"""Runs GUDHI or giotto-ph on a point cloud for bench/run.py, single threaded, and prints each bar as
'BAR dim birth death', the format bench/run.py already reads for RedZeD.

Usage: PYTHON bench/python_engines.py gudhi|giotto|redzed-prep POINTS MAXDIM THRESHOLD
(bench/run.py makes PYTHON, a virtual environment in out/bench/pyenv). Both run over Z/2 up to THRESHOLD, the
enclosing radius unless the dataset gives one, as Ripser and this engine do. The time bench/run.py reports
includes starting Python and importing the library; this script also prints the time of the call alone.
redzed-prep computes no bars: it times the distances RedZeD is handed (see bench/run.py).
"""
import os, sys, time

import numpy as np


# idea from: RedZeD's pairwise_distances (python/src/redzed_tda/__init__.py), which its README has users call first
# the same formula, |a|^2 - 2 a.b + |b|^2 clipped at 0, a block of rows at a time and only below the diagonal (less
# work than its whole matrix, which would not fit for the large tier), then the float32 file its program reads
def prepareRedzed(points):
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        started = time.perf_counter()
        squares = np.einsum('ij,ij->i', points, points)
        rows = max(1, 2**25 // max(1, len(points)))
        with open('matrix.bin', 'wb') as out:
            for start in range(0, len(points), rows):
                block = points[start:start + rows]
                end = start + len(block)
                squared = squares[start:end, None] - 2.0 * (block @ points[:end].T) + squares[None, :end]
                np.maximum(squared, 0.0, out=squared)
                lengths = np.sqrt(squared).astype(np.float32)
                for k in range(len(block)):
                    lengths[k, :start + k].tofile(out)
        elapsed = time.perf_counter() - started
    os.remove('matrix.bin')
    print(f'CALL {elapsed:.3f} s')


def main():
    engine, path, maxDim, threshold = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4])
    points = np.loadtxt(path, ndmin=2)
    if engine == 'redzed-prep':
        prepareRedzed(points)
        return
    if engine == 'gudhi':
        from gudhi.sklearn import RipsPersistence
        model = RipsPersistence(homology_dimensions=list(range(maxDim + 1)), threshold=threshold,
                                homology_coeff_field=2, n_jobs=1)
        run = lambda: model.fit_transform([points])[0]
    elif engine == 'giotto':
        from gph import ripser_parallel
        run = lambda: ripser_parallel(points, maxdim=maxDim, thresh=threshold, metric='euclidean', coeff=2,
                                      n_threads=1)['dgms']
    else:
        raise ValueError(f'unknown engine {engine}')
    # the neighbour searches of scikit-learn and the BLAS behind numpy pick their own thread counts
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        started = time.perf_counter()
        diagrams = run()
        elapsed = time.perf_counter() - started
    for dim, diagram in enumerate(diagrams):
        for birth, death in diagram:
            print(f'BAR {dim} {float(birth)!r} {float(death)!r}')
    print(f'CALL {elapsed:.3f} s')


main()
