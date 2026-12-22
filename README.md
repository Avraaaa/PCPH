# PCPH

PCPH computes Vietoris–Rips persistent homology of point clouds over ℤ₂. It is a single-threaded C++20 program and library that uses
only the standard library. Given points, a distance matrix or a weighted graph, it returns the exact barcode of the flag filtration, up to
the rounding of the distances, in every degree up to a chosen one.

It joins known methods, mainly cohomology with clearing and apparent pairs (Ripser) and active enumeration in homology (RedZeD), with a
bounded stream of edges and several tests that skip simplices which cannot change the result. `docs/math.md` states and proves these tests,
and `docs/reference.md` says which parts come from other work.

## Scope

- Vietoris–Rips filtrations only. No alpha, Čech, cubical or witness complexes.
- Coefficients in ℤ₂ only.
- One thread.
- Distances from points are Euclidean, in double precision. Other metrics go in as a distance matrix or an edge list.
- Without a threshold, points and matrices end at the enclosing radius. Past it the complex is a cone, so no bar is lost. A graph keeps every edge
  given, and pairs that are not listed never join.

## Build

PCPH needs CMake 3.21 and GCC with C++20. The tests also need Python 3.11, without any packages. It has been developed with GCC 15.2 (MSYS2
UCRT64) on Windows 11, and the workflow in `.github/workflows/ci.yml` builds and tests it with GCC on Linux and Windows. Clang has not been tried, and
MSVC does not take the options used.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

On Windows add `-G Ninja` or `-G "MinGW Makefiles"` to the first command, with `g++` on the path. One compiler process can take 1 GB, so choose the
number of parallel jobs to fit the memory. `-DPCPH_BUILD_TESTS=OFF` builds only the program, library and example. The default build is tuned for the
processor it runs on; `-DPCPH_NATIVE=OFF` leaves that out. The source compiles only where numbers are little-endian and `float` is a 32-bit IEEE 754
number.

## Command line

```sh
build/bin/ph_cli points.txt --maxdim 2
```

| Option | Meaning |
| --- | --- |
| `--format points` | one point a line, coordinates separated by spaces or commas (default) |
| `--format distance` | a lower triangular matrix, row by row, with or without the diagonal |
| `--format binary` | the lower triangle without the diagonal as raw little-endian float32 |
| `--format edges` | lines `u v length`, vertices numbered from 0 up to the largest named; pairs not listed are never joined |
| `--maxdim N` | largest homology degree, 1 by default |
| `--threshold T` | largest edge length |
| `--weights FILE` | one weight ≥ 0 a line for each vertex: births move to 2w, edges to max(d + w(u) + w(v), 2w(u), 2w(v)); not for edge lists |
| `--cycles` | also write a representative cycle for each H1 bar longer than 10⁻⁶ |
| `--short-rings K` | with `--cycles`, for up to K infinite H1 bars, those born first, a cycle of fewest edges among the birth edge and the edges before it; the boundary engine ignores it |
| `--memory MiB` | target for the working memory of the H1 pass of a point cloud, not a hard limit |
| `--engine boundary` | plain boundary reduction, slow, used as a reference by the tests |

The results go to the current directory: `all_intervals`, `useful_intervals` (without bars of length up to 10⁻⁶), `betti_numbers` at the threshold,
`timings`, and `cycles` if asked for. An interval is written `H1 : (birth, death)` and is half open, with `inf` for a class that does not die.

## Library

```cpp
#include <iostream>
#include <pcph/pcph.hpp>

int main()
{
    pcph::Options options;
    options.max_dim = 1;
    for (const pcph::Interval &bar : pcph::fromPoints({{0, 0}, {1, 0}, {1, 1}, {0, 1}}, options))
    {
        std::cout << bar.dimension << " " << bar.birth << " " << bar.death << "\n";
    }
}
```

`pcph::fromPoints`, `pcph::fromDistances` and `pcph::fromEdges` return the bars of positive length, sorted by degree, birth and death. The header
`include/pcph/pcph.hpp` documents their inputs and errors. With CMake, use `add_subdirectory(PCPH)` or an installed copy with `find_package(pcph)`,
and link `pcph::pcph`. The interface is experimental in 0.1.0 and is to be stabilised for 0.2.0. It does not return cycles yet.

## Tests

`ctest` runs five suites:

- `library` and `cli`: the interfaces, their errors, and small results known by hand or from a plain reduction.
- `slabs`: the edge stream, the spatial grid, the cutoff and the number reader against direct computations.
- `theory`: the statements of `docs/math.md` on random small filtrations.
- `differential`: builds that are each forced onto one path of the engine, all against the plain boundary reduction. Inputs include ties, duplicate
  points, degenerate clouds, thresholds at an edge length, sparse and dense graphs, and degrees up to 12.

All use fixed seeds. A random case that fails prints its seed and number. Longer runs, and a comparison with Ripser built by `bench/build.py`:

```sh
python tests/differential.py 500 2 --jobs 4 --ripser build/bin/ripser
python tests/theory.py 4000 2
```

Agreement with the plain reduction is evidence on the inputs tried, not a proof that the program is correct.

## Benchmarks

One session of 22 December 2026 on this version: Ryzen 7 5700X, Windows 11, g++ 15.2, medians of three or five runs of a whole process, stopped past 8 GiB.
Seconds, then peak memory in MiB:

| Input | PCPH | Perseus | RedZeD | Ripser |
| --- | --- | --- | --- | --- |
| 4,000 points in a cube, H1 | 0.050, 14.6 | 0.581, 304 | 0.579, 109 | 8.56, 640 |
| RP², 600 points, H≤2 | 0.130, 18.8 | 7.08, 782 | 3.22, 66.7 | 17.2, 2,064 |
| 1,024 points of O(3), H≤3, t = 1.8 | 0.037, 8.7 | 0.047, 18.2 | 0.485, 81.2 | 1.24, 16.8 |
| Otter dragon, 2,000 points, H≤2 | 0.277, 30.0 | 0.675, 88.8 | 48.7, 281 | not run |
| 10,000 MNIST images, H1 | 3.80, 224 | 57.6, 2,341 | 4.57, 775 | not run |
| 2,000 CIFAR-10 images, H1 | 0.334, 86.0 | 6.11, 138 | 0.148, 34.1 | not run |
| HIV sequences, 1,088 points, H1 | 0.120, 29.4 | 0.637, 36.5 | 0.047, 13.9 | not run |

RedZeD reads distances only and got them computed in advance, not timed. Of the 44 inputs in this session PCPH was fastest on 35, level with
Perseus on 3, and slower than RedZeD on 6, all in H1. With one distance matrix for every program it was fastest on 22 of 23 and level on one.
`docs/benchmarks.md` has every row, earlier sessions with GUDHI and giotto-ph, the timeouts and memory failures, and how to repeat them.

## Limitations

- The number of edges under the threshold decides the cost. From H2 up at the full radius, clouds on spheres or tori can take minutes and gigabytes.
- `--memory` sizes the edge stream only. The state of the reduction is not bounded.
- The certified early end uses coordinates and works in up to three dimensions. Elsewhere the H1 pass tries a shorter prefix or reads the
  whole filtration.
- Lengths from points are square roots of sums taken in double. Where a square falls below the smallest normal double, for differences under about
  1.5·10⁻¹⁵⁴, digits are lost or the difference counts as zero. A length whose square overflows, past about 1.3·10¹⁵⁴, is refused.
- Simplex indices are 64-bit. Inputs whose degree and size need more are refused.
- The proofs in `docs/math.md` have not been peer reviewed.

## Documentation

- `docs/math.md`: definitions, theorems and proofs, with their status.
- `docs/learning.md`: decisions, lessons and rejected approaches.
- `docs/reference.md`: sources and overlaps with other work.
- `docs/benchmarks.md`: full tables, method and reproduction.

The commit history was condensed from an earlier private repository. Its commits are snapshots of real stages with their original dates.

## Contributing

Bug reports and reproducible benchmark findings are welcome through GitHub Issues. External code pull requests are paused while the implementation is
audited and the interface stabilised for 0.2.0. Contribution guidelines will follow when they open.

## License

PCPH is released under the [MIT License](LICENSE).

Copyright (c) 2026 Arithro Choudhury

## Citation

If you use PCPH in research, please cite it. If you cite benchmark results from this repository, please cite the software as well. GitHub's "Cite this
repository" gives the entry from `CITATION.cff`. This is a request and adds no condition to the license.

```bibtex
@software{choudhury2026pcph,
  author  = {Choudhury, Arithro},
  title   = {{PCPH}: Single-threaded {Z/2} {Vietoris-Rips} persistent homology},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/Avraaaa/PCPH}
}
```
