# PCPH: Persistent Homology of Point Clouds

PCPH computes Vietoris–Rips persistent homology of point clouds over ℤ₂. It is a single-threaded C++20 program and library that uses only the standard library. It takes points, a distance matrix or a weighted graph. It returns the exact barcode of the flag filtration in every degree up to the one you choose, subject to rounding of the distances.

PCPH mainly uses cohomology with clearing and apparent pairs (Ripser) and active enumeration in homology (RedZeD). It combines these methods with a bounded edge stream and tests that skip simplices that cannot change the result. `docs/math.md` states and proves the tests. `docs/reference.md` says which parts come from other work.

## Scope

- PCPH supports only Vietoris–Rips filtrations. It does not support alpha, Čech, cubical or witness complexes.
- It uses only ℤ₂ coefficients.
- It runs on one thread.
- It computes Euclidean distances from points in double precision. For other metrics, supply a distance matrix or an edge list.
- Without a threshold, the filtration for points or a distance matrix ends at the enclosing radius. The complex is a cone beyond that radius, so stopping there loses no bars. A graph keeps every edge you give it. Pairs you leave out never join.

## Build

You build PCPH from source. The steps below take you from an empty machine to a first result.

### 1. Install the tools

You need Git, CMake (3.21 or newer) and GCC with C++20 support. I recommend GCC 13 or newer, because PCPH is not tested with older versions. The tests also need Python (3.11 or newer), without any extra packages.

**Linux (Ubuntu 24.04).** Open a terminal and run:

```sh
sudo apt update
sudo apt install git build-essential cmake python3
```

**Windows.** Install [MSYS2](https://www.msys2.org). Then open **MSYS2 UCRT64** from the Start menu and run:

```sh
pacman -S --needed git mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja mingw-w64-ucrt-x86_64-python
```

Use this same window for all the steps below.

### 2. Download and build PCPH

```sh
git clone https://github.com/Avraaaa/PCPH.git
cd PCPH
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPCPH_BUILD_TESTS=OFF
cmake --build build --parallel 2
```

On Windows, add `-G Ninja` to the end of the first `cmake` command. The finished program is `build/bin/ph_cli` (`ph_cli.exe` on Windows).

### 3. Try it

Make a small file with the four corners of a square, and run PCPH on it:

```sh
printf '0 0\n1 0\n1 1\n0 1\n' > square.txt
build/bin/ph_cli square.txt
cat all_intervals
```

The last line should be:

```text
H1 : (1, 1.4142135623730951)
```

This is the loop around the square. It appears at length 1, when the four sides join up. It is filled in at length √2, when the diagonals arrive.

### 4. Run the tests (optional)

```sh
cmake -S . -B build -DPCPH_BUILD_TESTS=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

The tests take about 6 minutes on my PC.

### If something goes wrong

- **The computer runs out of memory while building.** One compiler process can take 1 GB. Use a smaller number after `--parallel`.
- **The program does not start on another computer.** By default, the build tunes PCPH for the processor it runs on. Add `-DPCPH_NATIVE=OFF` to the first `cmake` command and build again.
- **You use another compiler.** I develop PCPH with GCC 15.2 on Windows 11, and `.github/workflows/ci.yml` tests it with GCC on Linux and Windows. Clang has not been tried. MSVC does not accept the options the build uses.
- **You use an unusual system.** The source compiles only on little-endian systems where `float` is a 32-bit IEEE 754 number.

## Command line

```sh
build/bin/ph_cli points.txt --maxdim 2
```

| Option | Meaning |
| --- | --- |
| `--format points` | Use one point per line and separate coordinates with spaces or commas. This is the default. |
| `--format distance` | Give the lower triangle row by row. The diagonal is optional. |
| `--format binary` | Give the lower triangle without the diagonal as raw little-endian float32. |
| `--format edges` | Give lines of the form `u v length`. Vertex numbers run from 0 to the largest one named. Pairs you leave out never join. |
| `--maxdim N` | Set the largest homology degree. The default is 1. |
| `--threshold T` | Set the largest edge length. |
| `--weights FILE` | Give one weight ≥ 0 per line, one for each vertex. Births move to 2w. Edges move to max(d + w(u) + w(v), 2w(u), 2w(v)). This option does not apply to edge lists. |
| `--cycles` | Also write a representative cycle for each H1 bar longer than 10⁻⁶. |
| `--short-rings K` | With `--cycles`, take up to K infinite H1 bars in birth order, earliest first. For each, find a cycle with the fewest edges using the birth edge and the edges before it. The boundary engine ignores this option. |
| `--memory MiB` | Set a working memory target for the H1 pass on a point cloud. The pass can exceed it. |
| `--engine boundary` | Use plain boundary reduction. It is slow, and the tests use it as a reference. |

PCPH writes `all_intervals`, `useful_intervals`, `betti_numbers` and `timings` to the current directory. It leaves bars of length up to 10⁻⁶ out of `useful_intervals` and records Betti numbers at the threshold. It also writes `cycles` when you use `--cycles`. Each interval is half open and uses the form `H1 : (birth, death)`. A class that never dies has death `inf`.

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

`pcph::fromPoints`, `pcph::fromDistances` and `pcph::fromEdges` return bars of positive length, sorted by degree, birth and death. See `include/pcph/pcph.hpp` for their inputs and errors. With CMake, use `add_subdirectory(PCPH)` or use `find_package(pcph)` with an installed copy. Then link `pcph::pcph`. The interface is experimental and may change. It does not return cycles yet.

## Tests

I wrote five test suites, and `ctest` runs them all.

- `library` and `cli` check the interfaces and their errors. They also check small results that I worked out by hand or that come from plain reduction.
- `slabs` checks the edge stream, spatial grid, cutoff and number reader against direct computations.
- `theory` checks the statements in `docs/math.md` on small random filtrations.
- `differential` compares the normal build with plain boundary reduction. It does the same for special builds that I force onto one path through the engine. I included ties, duplicate points, degenerate clouds, thresholds at an edge length, sparse and dense graphs, and degrees up to 12.

I use fixed seeds in all the suites. If random cases fail, the test prints the seed and number of the first few so you can run them again. For longer runs and a comparison with Ripser, I use the commands below. You need to build Ripser first, with the changes I describe in `docs/benchmarks.md`.

```sh
python tests/differential.py 500 2 --jobs 4 --ripser path/to/ripser
python tests/theory.py 4000 2
```

PCPH agrees with plain boundary reduction on every input in these test suites. However, testing cannot cover every possible input, so some edge cases may remain undetected.

## Benchmarks

I ran these benchmarks on my PC in one session on 22 December 2026, with this version of PCPH. It has a Ryzen 7 5700X and Windows 11, and I used g++ 15.2. I timed the whole run of each program three or five times and took the median. I set a memory limit of 8 GiB and stopped any run that went over it. In each cell, the first number is the time in seconds and the second is the peak memory in MiB.

| Input | PCPH | Perseus | RedZeD | Ripser |
| --- | --- | --- | --- | --- |
| 4,000 points in a cube, H1 | 0.050, 14.6 | 0.581, 304 | 0.579, 109 | 8.56, 640 |
| RP², 600 points, H≤2 | 0.130, 18.8 | 7.08, 782 | 3.22, 66.7 | 17.2, 2,064 |
| 1,024 points of O(3), H≤3, t = 1.8 | 0.037, 8.7 | 0.047, 18.2 | 0.485, 81.2 | 1.24, 16.8 |
| Otter dragon, 2,000 points, H≤2 | 0.277, 30.0 | 0.675, 88.8 | 48.7, 281 | not run |
| 10,000 MNIST images, H1 | 3.80, 224 | 57.6, 2,341 | 4.57, 775 | not run |
| 2,000 CIFAR-10 images, H1 | 0.334, 86.0 | 6.11, 138 | 0.148, 34.1 | not run |
| HIV sequences, 1,088 points, H1 | 0.120, 29.4 | 0.637, 36.5 | 0.047, 13.9 | not run |

RedZeD can only read distances, so I computed them for it first and did not count that time. I tested 44 inputs in this session. PCPH was fastest on 35 of them and level with Perseus on 3. RedZeD beat it on the other 6, all in H1. On 23 inputs I also gave PCPH, RedZeD and Perseus the same distance matrix. There PCPH was fastest on 22 and level on one. You can find every row in `docs/benchmarks.md`, including the timeouts and memory failures. I also put my earlier sessions with GUDHI and giotto-ph there, and the steps to repeat the benchmarks.

## Limitations

- The number of edges under the threshold determines the cost. At the full radius, clouds on spheres or tori can take minutes and gigabytes from H2 up.
- `--memory` controls only the size of the edge stream. It sets no limit on the state of the reduction.
- The certified early stop uses coordinates and works in up to three dimensions. In other cases, the H1 pass tries a shorter prefix or reads the whole filtration.
- PCPH computes lengths from points by taking square roots of sums computed in double precision. When a squared difference falls below the smallest normal double, for differences under about 1.5·10⁻¹⁵⁴, the calculation can lose digits or treat the difference as zero. PCPH rejects a length if its square overflows, past about 1.3·10¹⁵⁴.
- Simplex indices are 64-bit. PCPH rejects inputs whose degree and size require more bits.
- The proofs in `docs/math.md` have not been peer reviewed.

## Documentation

- `docs/math.md` gives the definitions, theorems and proofs, with their status.
- `docs/learning.md` records decisions, lessons and approaches I ruled out.
- `docs/reference.md` lists sources and explains where PCPH overlaps with other work.
- `docs/benchmarks.md` gives the full tables, explains the method and shows how to repeat the benchmarks.

## Contributing

Use GitHub Issues to report bugs or share reproducible benchmark findings. External code pull requests are paused while the implementation is audited and the interface settles. Contribution guidelines will follow when external code pull requests open.

## License

PCPH is released under the [MIT License](LICENSE).

Copyright (c) 2026 Arithro Choudhury

## Citation

If you use PCPH in research, please cite it. If you cite benchmark results from this repository, please cite the software as well. GitHub's "Cite this repository" gives the entry from `CITATION.cff`. This is a request and adds no condition to the license.

```bibtex
@software{choudhury2026pcph,
  author  = {Choudhury, Arithro},
  title   = {{PCPH}: Single-threaded {Z/2} {Vietoris-Rips} persistent homology},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/Avraaaa/PCPH}
}
```
