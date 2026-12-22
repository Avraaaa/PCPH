# Benchmarks

Four sessions, kept apart. They differ in the version of this engine, the inputs and the memory limit, so rows of different sessions must not be
compared or joined. Session D is the one that describes version 0.1.0.

| Session | Date | Engine | Compared with | Memory limit | Time limit |
| --- | --- | --- | --- | --- | --- |
| A | 14 December 2026 | commit `8cba82b` | five programs | 10 GiB | 1,800 s |
| B | 14 December 2026 | commit `8cba82b` | five programs | 8 GiB | 1,800 s |
| C | 15 December 2026 | commit `8cba82b`; `ef24447` for the distance step and the matrix tables | five programs | 8 GiB | 1,800 s |
| D | 22 December 2026 | version 0.1.0 | Ripser, RedZeD and Perseus | 8 GiB | 600 s |

The commits are those of this repository. Sessions A to C ran the same engine source before it entered this repository; `ef24447` differs from
`8cba82b` in the reader of binary matrices only.

## Method

- **Machine.** AMD Ryzen 7 5700X, 16 GB of memory, Windows 11, one benchmark process at a time.
- **Compiler.** MSYS2 UCRT64 g++ 15.2, `-O3 -march=native -DNDEBUG -static`. Session D adds `--param inline-unit-growth=1000` for every program g++ compiles.
- **Time** is the wall time of a fresh process from start to exit: reading the input, computing and writing the bars. Each figure is a median, of
  five runs for the main suite and three for the rest unless a table says otherwise.
- **Memory** is the highest peak working set of the runs, in MiB (written MB in the output of the script).
- **Limits.** A run past the memory limit is stopped by the benchmark and written *memory*, one past the time limit *timeout*. *Not run* means that
  the peak was estimated past the limit from smaller inputs; it is no measurement.
- **Same task.** Every program computes the same degrees over ℤ₂ with one thread. Every input is a point cloud or a distance matrix.
  Without a threshold in the name of the input, all stop at the enclosing radius. GUDHI and giotto-ph are given that radius, computed beforehand and not timed.
- **Same bars.** The script matches the bars of every program one to one with those of this engine. Two builds of this engine must agree exactly. For the
  others the ends may differ by 2·10⁻⁵ of their value and a small absolute amount, also when all read one matrix.
  From points, where some programs compute in float32, a bar shorter than that rounding may be missing on one side. A program is
  run several times for its time, and the bars of its last run are compared. "Same bars" below means that this passed for every program and input that
  finished. It says nothing about the others.
- **Python.** GUDHI and giotto-ph are Python modules. Their time includes starting Python; the time of their own call follows a slash.
- **RedZeD reads distances only.** It is handed a float32 matrix that was computed beforehand and not timed, while the others start from the points. This
  favours RedZeD. The tables of its distance step and of one common matrix in session C correct for it.

In the tables, H1 means degrees 0 and 1, H≤2 all degrees up to 2. Each cell gives seconds, then MiB. t is the threshold. Bold marks the best of a row.

### Versions

| Program | Version |
| --- | --- |
| Ripser | 1.2.1, `01add51`; a copy that prints float32 values in full and reads binary files correctly on Windows |
| RedZeD | `22ef1bf` |
| Perseus | `9f853f6`: 6.1.0 with later changes |
| GUDHI | 3.13.0, Python package |
| giotto-ph | 0.2.4, Python package |

holos was not run.

## Session D: version 0.1.0

Commit `e151100`; the release changes only comments of the engine after it. Compared with Ripser, RedZeD and Perseus on the main suite, and with RedZeD and
Perseus on the rest. The names are those `bench/run.py` prints. The seconds of RedZeD leave out the distances it was handed.

Every program gave the same bars on every input it finished, compared as said above. "Level" is a difference of at most 5% or 1 ms.

| Inputs | Rows | PCPH fastest | Level | Lost |
| --- | --- | --- | --- | --- |
| Main suite | 9 | 7 | 2, with Perseus | 0 |
| Machine learning data, from the points | 23 | 18 | 1, with Perseus | 4, to RedZeD |
| The same, one float32 matrix for all | 23 | 22 | 1, with Perseus | 0 |
| Real point clouds | 12 | 10 | 0 | 2, to RedZeD |

The six losses are all in H1, on inputs of 1,000 to 2,000 points or, for otter hiv and genome, about 1,100 to 1,400: mnist 1000 (1.18 times slower), cifar 2000 (2.3), mlp layer256 2000 (1.5), mlp layer128 2000
(1.05), otter hiv (2.6) and otter genome (2.3). On the four from machine learning PCPH needs 0.020 to 0.050 s when it reads the matrix, so there
most of its time goes into distances. The other two were not run from a matrix. RedZeD also used less memory on these six, on fashion 5000, cifar pca100 5000 and mlp layer64 2000, and slightly less on otter senate.

This session has no rows of the stress and large tiers of the script, and none for the scans of 35,947 and 100,250 points. The clouds on spheres and tori that took
minutes in session B belong to the stress tier, and nothing here says how the release does on them.

**Main suite**, medians of five

| Input | PCPH | Perseus | RedZeD | Ripser |
| --- | --- | --- | --- | --- |
| sphere3_192, H≤2 | **0.019**, **7.4** | 0.274, 54.0 | 0.169, 16.5 | 0.419, 70.3 |
| rp2_600, H≤2 | **0.130**, **18.8** | 7.08, 782 | 3.22, 66.7 | 17.2, 2,064 |
| o3_1024, H≤3 t1.8 | **0.037**, **8.7** | 0.047, 18.2 | 0.485, 81.2 | 1.24, 16.8 |
| o3_4096, H≤2 t1.4 | **0.203**, **27.0** | 0.328, 61.9 | 1.72, 237 | 3.15, 32.3 |
| random R16 50, H≤7 | **0.008**, **5.5** | 0.009, **5.5** | 1.82, 373 | 1.25, 46.8 |
| torus4 500, H≤2 | **0.039**, **10.6** | 3.46, 203 | 1.57, 39.0 | 4.13, 267 |
| cube R3 1000, H1 | **0.028**, **11.4** | 0.029, 23.7 | 0.036, 11.9 | 0.244, 28.8 |
| cube R3 4000, H1 | **0.050**, **14.6** | 0.581, 304 | 0.579, 109 | 8.56, 640 |
| cube R3 8000, H1 | **0.110**, **29.8** | 2.4, 1,217 | 2.41, 420 | 37.7, 1,014 |

**Machine learning data, from the points**, medians of three

| Input | PCPH | Perseus | RedZeD |
| --- | --- | --- | --- |
| digits 1797 R64, H1 | **0.047**, **23.1** | 0.130, 70.2 | 0.104, 27.0 |
| digits 1797 R64, H≤2 t38.05 | **0.094**, **11.5** | 0.800, 47.9 | 1.02, 66.4 |
| digits 300 R64, H≤4 t33.47 | **0.010**, **5.6** | 0.011, 6.2 | 0.043, 45.5 |
| mnist 1000 R784, H1 | 0.052, 18.7 | 0.444, 33.6 | **0.044**, **13.1** |
| mnist 5000 R784, H1 | **0.506**, **189** | 14, 604 | 1.11, 198 |
| mnist 10000 R784, H1 | **3.8**, **224** | 57.6, 2,341 | 4.57, 775 |
| mnist pca50 10000, H1 | **3.74**, **278** | 6.09, 2,259 | 4.35, 766 |
| mnist ones 2000 R784, H≤2 t4.063 | **0.262**, **48.1** | 1.43, 69.3 | 1.16, 76.9 |
| mnist eights 2000 R784, H≤2 t7.697 | **0.315**, **48.2** | 4.8, 69.1 | 1.28, 77.4 |
| mnist pca50 2000, H≤2 t7.387 | **0.143**, **12.4** | 2.79, 57.8 | 1.45, 77.8 |
| fashion 5000 R784, H1 | **0.471**, 167 | 13.7, 505 | 0.869, **164** |
| fashion pca50 2000, H≤2 t6.652 | **0.086**, **11.9** | 0.294, 58.0 | 1.21, 76.7 |
| cifar 2000 R3072, H1 | 0.334, 86.0 | 6.11, 138 | **0.148**, **34.1** |
| cifar pca100 5000, H1 | **0.947**, 195 | 2.1, 556 | 1.04, **190** |
| mlp layer256 2000, H1 | 0.262, 44.5 | 0.609, 100 | **0.172**, **36.1** |
| mlp layer256 2000, H≤2 t6.924 | **0.196**, **18.6** | 1.17, 61.0 | 1.21, 77.2 |
| mlp layer128 2000, H1 | 0.179, 40.8 | 0.336, 98.4 | **0.170**, **36.1** |
| mlp layer128 2000, H≤2 t8.267 | **0.142**, **14.6** | 1.07, 59.1 | 1.35, 77.0 |
| mlp layer64 2000, H1 | **0.139**, 38.0 | 0.231, 96.2 | 0.168, **35.7** |
| mlp layer64 2000, H≤2 t10.44 | **0.112**, **12.5** | 0.848, 58.0 | 1.38, 77.1 |
| mlp layer64 10000, H1 | **4**, **276** | 7.18, 2,239 | 4.33, 758 |
| patches 5000 R8, H1 | **1.19**, **187** | 7.9, 523 | 2.52, 222 |
| patches 5000 R8, H≤2 t0.5144 | **0.289**, **26.6** | 0.732, 322 | 9.35, 360 |

**The same data, one float32 matrix for every program**, medians of three

| Input | PCPH | Perseus | RedZeD |
| --- | --- | --- | --- |
| digits 1797 R64, H1 | **0.041**, **22.2** | 0.065, 59.2 | 0.104, 27.0 |
| digits 1797 R64, H≤2 t38.05 | **0.072**, **13.6** | 0.747, 46.9 | 1, 66.5 |
| digits 300 R64, H≤4 t33.47 | **0.009**, **5.5** | **0.009**, 6.1 | 0.044, 45.6 |
| mnist 1000 R784, H1 | **0.020**, **11.1** | 0.027, 23.8 | 0.044, 13.1 |
| mnist 5000 R784, H1 | **0.249**, **151** | 0.685, 480 | 1.11, 198 |
| mnist 10000 R784, H1 | **0.964**, **337** | 2.94, 1,905 | 4.64, 775 |
| mnist pca50 10000, H1 | **0.957**, **335** | 3.28, 1,885 | 4.46, 766 |
| mnist ones 2000 R784, H≤2 t4.063 | **0.074**, **15.8** | 0.384, 57.2 | 1.17, 76.9 |
| mnist eights 2000 R784, H≤2 t7.697 | **0.123**, **15.8** | 3.71, 57.0 | 1.29, 77.5 |
| mnist pca50 2000, H≤2 t7.387 | **0.122**, **15.8** | 2.72, 57.0 | 1.45, 77.7 |
| fashion 5000 R784, H1 | **0.219**, **129** | 0.614, 403 | 0.862, 164 |
| fashion pca50 2000, H≤2 t6.652 | **0.065**, **15.8** | 0.227, 57.2 | 1.22, 76.2 |
| cifar 2000 R3072, H1 | **0.043**, **27.2** | 0.081, 76.8 | 0.150, 34.1 |
| cifar pca100 5000, H1 | **0.225**, **146** | 0.652, 463 | 1.03, 190 |
| mlp layer256 2000, H1 | **0.049**, **28.8** | 0.092, 81.2 | 0.167, 36.1 |
| mlp layer256 2000, H≤2 t6.924 | **0.082**, **15.8** | 0.799, 57.1 | 1.19, 76.7 |
| mlp layer128 2000, H1 | **0.050**, **28.9** | 0.093, 81.3 | 0.169, 36.1 |
| mlp layer128 2000, H≤2 t8.267 | **0.087**, **15.8** | 0.893, 57.0 | 1.34, 77.0 |
| mlp layer64 2000, H1 | **0.049**, **28.6** | 0.090, 80.3 | 0.167, 35.7 |
| mlp layer64 2000, H≤2 t10.44 | **0.085**, **15.8** | 0.768, 57.0 | 1.27, 77.1 |
| mlp layer64 10000, H1 | **0.900**, **333** | 2.86, 1,868 | 4.48, 758 |
| patches 5000 R8, H1 | **0.378**, **172** | 7.62, 440 | 2.52, 222 |
| patches 5000 R8, H≤2 t0.5144 | **0.281**, **62.7** | 0.708, 322 | 9.28, 360 |

**Real point clouds**, medians of three

| Input | PCPH | Perseus | RedZeD |
| --- | --- | --- | --- |
| otter dragon 2000, H1 | **0.068**, **10.4** | 0.105, 76.2 | 0.125, 29.6 |
| otter dragon 2000, H≤2 | **0.277**, **30.0** | 0.675, 88.8 | 48.7, 281 |
| otter klein 900, H≤2 | **0.052**, **12.9** | 0.154, 23.5 | 5.58, 75.7 |
| otter celegans, H≤2 | **0.015**, **7.0** | 0.044, 7.9 | 0.266, 13.9 |
| otter fractal, H≤2 | **0.031**, **10.3** | 0.108, 12.5 | 1.32, 30.8 |
| otter house, H≤2 | **0.022**, **8.7** | 0.080, 10.4 | 0.311, 18.4 |
| otter senate, H≤2 | **0.008**, 5.4 | 0.011, 5.5 | 0.010, **5.3** |
| otter network, H≤2 | **0.021**, **8.5** | 0.082, 10.4 | 0.588, 20.0 |
| otter hiv, H1 | 0.120, 29.4 | 0.637, 36.5 | **0.047**, **13.9** |
| otter genome, H1 | 0.176, 42.9 | 1.32, 57.0 | **0.075**, **20.4** |
| bunny 8171, H1 | **0.590**, **28.5** | 2.37, 1,194 | 2.39, 412 |
| dragon 22998, H1 | **6.73**, **220** | not run | 28.6, 3,231 |

The file of the dragon was missing when the tier first ran, so its row was measured in a second run right after, with the same programs and limits.
Perseus was left out of that row because its estimated peak is past the limit. The real tier as published also holds the two larger scans, so the last
command below runs longer than this session did.

## Sessions A and B: 14 December 2026

These and session C describe an engine that is no longer current. They are kept because they are the only comparison with all five programs. Not every program ran or finished on
every input.

Session A stopped after the rows below, when a run of Ripser grew towards the 10 GiB limit and left the machine short of memory. The log
records that run as stopped at the limit, but the session was ended at the same time, so its cell is no clean failure of Ripser. Session B continued with 8 GiB.
Results of up to 20% apart mean little in these sessions, as repeated runs of one program varied by that much.

**Session A, main suite**

| Input | PCPH | Perseus | RedZeD | Ripser | GUDHI | giotto-ph |
| --- | --- | --- | --- | --- | --- | --- |
| sphere3 192, H≤2 | **0.067, 10.5** | 0.277, 54.2 | 0.169, 16.5 | 0.457, 69.9 | points only | points only |
| rp2 600, H≤2 | **0.400, 26.1** | 7.41, 781 | 3.22, 66.8 | 18.7, 2,064 | points only | points only |
| o3 1,024, H≤3, t1.8 | **0.037, 8.8** | 0.047, 18.3 | 0.492, 81.4 | 1.24, 16.0 | 1.34 / 0.103, 110 | 2.73 / 1.40, 128 |
| o3 4,096, H≤2, t1.4 | 0.360, **31.1** | **0.325**, 61.9 | 1.71, 237 | 3.19, 32.4 | 1.90 / 0.642, 154 | 4.87 / 3.51, 157 |
| R16 50, H≤7 | **0.009, 5.5** | 0.010, 5.6 | 1.66, 373 | 1.32, 47.2 | 1.24 / 0.008, 102 | 4.65 / 3.32, 163 |
| torus4 500, H≤2 | **0.072, 12.8** | 3.63, 203 | 1.61, 39.1 | 4.58, 267 | 7.04 / 5.79, 490 | 7.85 / 6.50, 375 |
| cube 1,000, H1 | **0.029, 11.5** | 0.030, 23.8 | 0.038, 11.9 | 0.282, 29.8 | 1.50 / 0.260, 163 | 1.69 / 0.353, 172 |
| cube 4,000, H1 | **0.051, 14.7** | 0.569, 304 | 0.583, 109 | 9.71, 641 | 9.11 / 7.83, 1,327 | 12.8 / 11.5, 1,284 |
| cube 8,000, H1 | **0.115, 29.9** | 2.36, 1,217 | 2.41, 420 | 45.5, 1,015 | 32.5 / 31.2, 3,645 | 48.7 / 47.3, 3,457 |

**Session A, other shapes**

| Input | PCPH | Perseus | RedZeD | Ripser | GUDHI | giotto-ph |
| --- | --- | --- | --- | --- | --- | --- |
| clusters R3 3,000, H≤2 | **0.501, 38.3** | 0.710, 161 | 75.5, 447 | 152, 63.7 | 14.6 / 13.3, 312 | 217 / 215, 332 |
| swiss roll 2,000, H≤2 | **0.432, 59.3** | 11.9, 91.1 | 65.7, 300 | 152, 4,135 | 44.9 / 43.7, 280 | 227 / 225, 4,427 |
| noisy circle R10 2,000, H1 | 2.39, **56.6** | 6.12, 87.0 | **0.810**, 66.7 | 36.2, 2,089 | 32.5 / 31.2, 3,075 | 34.2 / 32.8, 3,069 |
| sphere S2 2,000, H≤2 | 1,762, 4,996 | not run | not run | stopped near 10 GiB | not run | not run |

**Session B, other shapes and degenerate inputs**

| Input | PCPH | Perseus | RedZeD | Ripser | GUDHI | giotto-ph |
| --- | --- | --- | --- | --- | --- | --- |
| uniform R8 1,000, H≤2 | **0.237**, **15.1** | 1.71, 27.6 | 6.65, 80.5 | 19.5, 41.0 | 9.07 / 7.82, 181 | 31.2 / 29.8, 194 |
| uniform R32 500, H≤2 | **0.102**, **9.3** | 2.42, 24.5 | 0.954, 27.5 | 3.14, 28.9 | 4.17 / 2.92, 179 | 5.92 / 4.57, 147 |
| uniform R64 200, H≤3 | **0.262**, **9.3** | 1.34, 37.3 | 3.18, 182 | 4.75, 43.9 | 3.4 / 2.17, 132 | 10.9 / 9.53, 149 |
| uniform R16 100, H≤4 | **0.012**, **5.6** | 0.014, **5.6** | 2.69, 321 | 3.11, 41.2 | 1.28 / 0.037, 104 | 8 / 6.66, 158 |
| sphere S2 2,000, H≤2 | **1,762, 4,996** (session A) | memory | memory | stopped near 10 GiB (session A) | memory | memory |
| sphere S3 R4 600, H≤3 | 338, 2,719 | memory | memory | memory | memory | memory |
| torus T3 R6 600, H≤3 | 92.8, 897 | memory | memory | memory | memory | memory |
| sphere S4 R5 300, H≤4 | 532, 136 | timeout | memory | memory | timeout | memory |
| cube 1,000, H≤3 | **0.104**, 45.9 | 0.114, **26.8** | memory | 1,782, 2,063 | 3.15 / 1.9, 150 | timeout |
| copies 1,000, H≤2 | **0.049**, **15.3** | **0.051**, 30.1 | 14.3, 4,214 | 8.77, **15.4** | 2.08 / 0.831, 158 | 30.3 / 28.9, 164 |
| copies 4 × 400, H≤2 | **0.096**, **15.1** | 0.191, 61.1 | 32.9, 216 | 223, 404 | 5.23 / 3.98, 212 | 300 / 299, 845 |
| line 2,000, H≤2 | **0.022**, **7.5** | 0.344, 91.9 | 54.3, 289 | 111, 45.2 | 11.6 / 10.4, 266 | 206 / 204, 271 |
| grid 10³, H≤2 | **0.059**, **14.3** | 0.11, 27.3 | 10.2, 206 | 92.8, 81.5 | 7.26 / 5.98, 149 | 91.6 / 90.3, 316 |
| grid 6⁴, H≤3 | **0.299**, **20.7** | 0.414, 43.4 | memory | timeout | 25.3 / 24, 187 | timeout |
| one point, H≤3 | 0.008, 5.4 | 0.008, 5.4 | **0.007**, **5.0** | crashed | 1.27 / 0, 101 | 1.35 / 0.012, 112 |
| two points, H≤3 | 0.008, 5.4 | **0.007**, 5.5 | **0.007**, **5.0** | **0.007**, 5.3 | 1.24 / 0, 102 | 1.35 / 0.012, 112 |
| cube offset 1e4 2,000, H1 | **0.026**, **8.9** | 0.114, 79.9 | 0.141, 31.1 | 1.21, 68.8 | 2.38 / 1.12, 323 | 2.84 / 1.48, 321 |
| cube scaled 1e-9 2,000, H≤2 | **0.082**, **11.1** | 0.524, 91.8 | 59.6, 289 | 111, 99.9 | 15 / 13.7, 273 | 208 / 202, 320 |
| cube and outlier 2,000, H≤2 | **0.472**, **46.0** | 0.645, 105 | 115, 411 | 192, 110 | 20.9 / 19.6, 320 | 367 / 366, 392 |
| equal distances 60, H≤3 | **0.008**, **5.5** | **0.008**, **5.5** | 0.063, 25.4 | 0.052, 6.0 | points only | points only |

**Session B, real point clouds**

| Input | PCPH | Perseus | RedZeD | Ripser | GUDHI | giotto-ph |
| --- | --- | --- | --- | --- | --- | --- |
| Otter dragon 2,000, H1 | **0.071**, **10.4** | 0.106, 76.2 | 0.129, 29.7 | 1.29, 98.2 | 2.27 / 1.02, 310 | 2.72 / 1.36, 308 |
| Otter dragon 2,000, H≤2 | **0.337**, **38.9** | 0.677, 89.1 | 50.1, 281 | 101, 302 | 12.9 / 11.6, 262 | 175 / 174, 631 |
| Otter Klein 900, H≤2 | **0.064**, **14.9** | 0.155, 23.6 | 5.81, 75.8 | 50.5, 140 | 4 / 2.75, 141 | 57.6 / 56.3, 314 |
| Otter C. elegans, H≤2 | **0.015**, 7.2 | 0.044, 8.0 | 0.273, 13.8 | 0.688, **7.0** | 1.37 / 0.109, 301 | 2.23 / 0.893, 118 |
| Otter fractal, H≤2 | **0.038**, 10.4 | 0.108, 12.6 | 1.36, 30.9 | 3.35, **8.8** | 1.86 / 0.561, 856 | 6.16 / 4.8, 132 |
| Otter house, H≤2 | **0.024**, 8.8 | 0.081, 10.5 | 0.321, 18.4 | 1.21, **7.0** | 1.48 / 0.187, 453 | 2.62 / 1.27, 121 |
| Otter senate, H≤2 | **0.009**, 5.6 | 0.011, 5.7 | 0.011, **5.4** | 0.033, **5.4** | 1.24 / 0.003, 105 | 1.36 / 0.025, 112 |
| Otter network, H≤2 | **0.023**, **8.5** | 0.085, 10.5 | 0.617, 20.0 | 2.43, 16.5 | 1.5 / 0.217, 571 | 5.12 / 3.77, 143 |
| Otter HIV (R^673), H1 | 0.123, 29.6 | 0.641, 36.8 | **0.048**, **13.9** | 2.55, 32.3 | 5.15 / 3.32, 8,134 | 2.01 / 0.48, 200 |
| Otter genome (R^688), H1 | 0.176, 43.0 | 1.33, 57.1 | **0.077**, **20.5** | 3.11, 25.6 | memory | 2.1 / 0.518, 221 |
| Stanford bunny 8,171, H1 | **0.646**, **28.7** | 2.42, 1,194 | 2.42, 412 | 346, 1,514 | 61.4 / 60, 3,932 | 71 / 69.6, 3,752 |
| Stanford dragon 22,998, H1 | **7.29**, **220** | not run | 27.1, 3,231 | timeout | memory | memory |
| Stanford bunny 35,947, H1 | 10.9, 262 | not run | not run | not run | not run | not run |
| Stanford dragon 100,250, H1 | 262, 2,358 (session C) | not run | not run | not run | not run | not run |

Some cells of Ripser, GUDHI and giotto-ph in the two tables of session B were measured the next night, with the same engine, limits and machine.

## Session C: 15 December 2026

**Machine learning data and large clouds**

| Input | PCPH | Perseus | RedZeD | Ripser | GUDHI | giotto-ph | RedZeD + its distance step |
| --- | --- | --- | --- | --- | --- | --- | --- |
| digits 1,797 R^64, H1 | **0.117**, 28.3 | 0.137, 70.3 | **0.112**, **27.1** | 1.13, 48.7 | 2.75 / 1.49, 2,059 | 2.45 / 1.1, 277 | 0.168 |
| digits 1,797 R^64, H≤2 t38.05 | **0.12**, **11.9** | 0.802, 48.0 | 1.14, 66.6 | 2.84, 19.6 | 2.9 / 1.65, 340 | 4.16 / 2.81, 139 | 1.19 |
| digits 300 R^64, H≤4 t33.47 | **0.01**, **5.6** | 0.012, 6.3 | 0.044, 46.1 | 0.102, 6.4 | 1.24 / 0.005, 105 | 1.41 / 0.08, 114 | 0.048 |
| MNIST 1,000 R^784, H1 | 0.094, 29.2 | 0.446, 33.7 | **0.046**, **13.2** | 2.07, 17.7 | memory | 1.85 / 0.39, 175 | 0.078 |
| MNIST 5,000 R^784, H1 | 4.89, 260 | 14.1, 604 | **1.15**, **198** | 26.9, 310 | failed | 17 / 15.4, 1,433 | 1.78 |
| MNIST 10,000 R^784, H1 | 39, **396** | 56.8, 2,341 | **4.57**, 775 | 118, 1,463 | failed | 83.9 / 81.9, 5,757 | 6.75 |
| MNIST PCA-50 10,000, H1 | **4.12**, **278** | 6.56, 2,259 | 4.5, 766 | 79, 1,221 | failed | 83.1 / 81.6, 5,171 | 5.35 |
| MNIST ones 2,000 R^784, H≤2 t4.063 | **0.298**, 48.4 | 1.44, 69.3 | 1.22, 76.8 | 8.87, **24.0** | 4.46 / 3.13, 3,695 | 5.73 / 4.3, 157 | 1.33 |
| MNIST eights 2,000 R^784, H≤2 t7.697 | **0.386**, 48.3 | 4.82, 69.1 | 1.33, 77.5 | 9.83, **27.4** | 7.6 / 6.23, 3,718 | 6.8 / 5.36, 165 | 1.44 |
| MNIST PCA-50 2,000, H≤2 t7.387 | **0.209**, **12.8** | 2.79, 57.9 | 1.47, 77.7 | 4.74, 26.9 | 5.65 / 4.39, 334 | 6.21 / 4.87, 152 | 1.54 |
| Fashion-MNIST 5,000 R^784, H1 | 4.3, 215 | 13.7, 505 | **0.896**, **165** | 21.8, 310 | failed | 11.6 / 9.92, 1,158 | 1.53 |
| Fashion-MNIST PCA-50 2,000, H≤2 t6.652 | **0.108**, **11.9** | 0.296, 58.0 | 1.25, 76.2 | 4.03, 21.3 | 2.18 / 0.917, 335 | 5.42 / 4.07, 141 | 1.31 |
| CIFAR-10 2,000 R^3072, H1 | 1.65, 143 | 6.16, 138 | **0.154**, **34.1** | 17.4, 45.4 | failed | 3.38 / 1.47, 356 | 0.406 |
| CIFAR-10 PCA-100 5,000, H1 | **1.07**, 195 | 2.12, 556 | **1.05**, **190** | 8.73, 310 | memory | 11.9 / 10.5, 1,317 | 1.42 |
| MLP layer 256 2,000, H1 | 0.276, 44.6 | 0.61, 100 | **0.174**, **36.1** | 2.5, 60.3 | memory | 3.12 / 1.72, 345 | 0.254 |
| MLP layer 256 2,000, H≤2 t6.924 | **0.237**, **18.7** | 1.16, 61.1 | 1.23, 76.8 | 6.11, 24.6 | 4.2 / 2.91, 1,284 | 6.35 / 4.97, 149 | 1.31 |
| MLP layer 128 2,000, H1 | 0.191, 40.8 | 0.345, 98.5 | **0.174**, **36.2** | 1.82, 60.4 | 4.43 / 3.15, 5,938 | 3.07 / 1.69, 337 | 0.247 |
| MLP layer 128 2,000, H≤2 t8.267 | **0.198**, **14.8** | 1.05, 59.1 | 1.38, 77.1 | 5.38, 27.9 | 4.19 / 2.89, 693 | 6.44 / 5.08, 151 | 1.45 |
| MLP layer 64 2,000, H1 | **0.145**, 38.1 | 0.229, 96.3 | 0.172, **35.8** | 1.46, 51.8 | 3.45 / 2.19, 2,981 | 3.03 / 1.65, 328 | 0.239 |
| MLP layer 64 2,000, H≤2 t10.44 | **0.156**, **12.7** | 0.837, 58.1 | 1.31, 77.2 | 4.92, 25.5 | 3.71 / 2.44, 398 | 6.32 / 4.97, 148 | 1.38 |
| MLP layer 64 10,000, H1 | **4.42**, **276** | 7.43, 2,239 | **4.53**, 758 | 73.6, 1,222 | failed | 74.2 / 72.6, 5,402 | 5.4 |
| image patches 5,000 R^8, H1 | 3.5, **203** | 8.71, 523 | **2.57**, 222 | memory | memory | memory | 2.92 |
| image patches 5,000 R^8, H≤2 t0.5144 | **0.349**, **26.8** | 0.739, 322 | 9.72, 360 | 16.1, 52.0 | 3.24 / 1.98, 228 | 18.3 / 16.9, 200 | 10.1 |
| cube 16,000, H1 | **0.329**, **77.2** | 13.5, 4,800 | 10.8, 1,636 | 247, 4,012 | not run | not run | 12.4 |
| cube 32,000, H1 | **0.544**, **62.9** | not run | 51.9, 6,614 | not run | not run | not run | 59.3 |
| cube 64,000, H1 | 1.29, 119 | not run | not run | not run | not run | not run | not run |
| cube 128,000, H1 | 3.56, 279 | not run | not run | not run | not run | not run | not run |
| cube 256,000, H1 | 8.7, 488 | not run | not run | not run | not run | not run | not run |
| cube 4,000, H≤2 | **0.251**, **20.8** | 3.22, 358 | 899, 1,098 | not run | not run | not run | 899 |
| cube 8,000, H≤2 | **0.985**, **52.5** | 18, 1,405 | not run | not run | not run | not run | not run |
| cube 16,000, H≤2 | **5.18**, **156** | 119, 5,562 | not run | not run | not run | not run | not run |
| cube 2,000, H≤3 | **0.168**, **30.3** | 0.557, 91.8 | not run | not run | not run | not run | not run |
| cube 4,000, H≤3 | **0.523**, **57.7** | 3.19, 352 | not run | not run | not run | not run | not run |
| torus4 1,000, H≤2 | **1.18**, **58.8** | 33.1, 3,100 | 15.1, 169 | 42.7, 4,126 | 60.1 / 58.8, 4,338 | 61.3 / 60, 4,335 | 15.1 |
| torus4 2,000, H≤2 | **15.7**, **221** | not run | 289, 706 | not run | memory | memory | 289 |
| sphere 8,000, H≤2 t0.141 | **0.434**, **12.7** | 0.456, 758 | 0.523, 175 | 0.942, 18.3 | 1.39 / 0.123, 126 | 2.16 / 0.811, 136 | 1.11 |
| sphere 8,000, H≤2 t0.274 | **0.463**, **40.6** | 0.69, 769 | 4.31, 267 | 7.66, 55.6 | 2.04 / 0.792, 185 | 9.12 / 7.76, 197 | 4.9 |
| sphere 16,000, H≤2 t0.1 | **1.17**, **20.6** | 1.68, 3,005 | 1.78, 620 | 2.32, 30.7 | 1.53 / 0.254, 149 | 3.08 / 1.71, 159 | 3.44 |

*Failed*: GUDHI's Python interface could not allocate an array of all edges.

**RedZeD with its own distance step.** The step is the formula of RedZeD's `pairwise_distances` on one thread. Only rows where it changes the order, or
where RedZeD stays ahead, are shown. Seconds.

| Input | PCPH | RedZeD (handed distances) | its distance step (call / process) | RedZeD + call | Faster |
| --- | --- | --- | --- | --- | --- |
| noisy circle R10 2000 d1 | 2.39 | 0.81 | 0.065 / 0.249 | 0.875 | RedZeD |
| otter hiv d1 | 0.123 | 0.048 | 0.036 / 0.397 | 0.084 | RedZeD |
| otter genome d1 | 0.176 | 0.077 | 0.057 / 0.474 | 0.134 | RedZeD |
| digits 1797 R64 d1 | 0.117 | 0.112 | 0.056 / 0.241 | 0.168 | PCPH (was level) |
| mnist 1000 R784 d1 | 0.094 | 0.046 | 0.032 / 0.258 | 0.078 | RedZeD |
| mnist 5000 R784 d1 | 4.89 | 1.15 | 0.631 / 1.07 | 1.78 | RedZeD |
| mnist 10000 R784 d1 | 39 | 4.57 | 2.17 / 2.85 | 6.75 | RedZeD |
| fashion 5000 R784 d1 | 4.3 | 0.896 | 0.631 / 1.12 | 1.53 | RedZeD |
| cifar 2000 R3072 d1 | 1.65 | 0.154 | 0.252 / 0.984 | 0.406 | RedZeD |
| cifar pca100 5000 d1 | 1.07 | 1.05 | 0.371 / 0.615 | 1.42 | PCPH (was level) |
| mlp layer256 2000 d1 | 0.276 | 0.174 | 0.08 / 0.299 | 0.254 | RedZeD |
| mlp layer128 2000 d1 | 0.191 | 0.174 | 0.073 / 0.271 | 0.247 | PCPH (was RedZeD) |
| mlp layer64 10000 d1 | 4.42 | 4.53 | 0.872 / 1.12 | 5.4 | PCPH (was level) |
| patches 5000 R8 d1 | 3.5 | 2.57 | 0.345 / 0.54 | 2.92 | RedZeD |

**One float32 matrix for every program.** Reading and persistence only, no distances.

| Input | PCPH | Perseus | RedZeD | Ripser | PCPH from the points |
| --- | --- | --- | --- | --- | --- |
| digits 1797 R64 d1 | **0.07, 38.5** | **0.068, 59.2** | 0.111, 27.1 | 0.962, 48.5 | 0.117, 28.3 |
| digits 1797 R64 d2 t38.05 | **0.095, 19.9** | 0.76, 47.1 | 1.08, 66.5 | 2.52, 25.2 | 0.12, 11.9 |
| digits 300 R64 d4 t33.47 | **0.009, 5.6** | 0.01, 6.2 | 0.044, 46.0 | 0.061, 7.0 | 0.01, 5.6 |
| mnist 1000 R784 d1 | 0.031, 16.8 | **0.028, 23.9** | 0.046, 13.2 | 0.272, 17.6 | 0.094, 29.2 |
| mnist 5000 R784 d1 | 0.956, 293 | **0.893, 480** | 1.32, 198 | 13.2, 310 | 4.89, 260 |
| mnist 10000 R784 d1 | 3.8, 654 | **3.02, 1,905** | 5.61, 775 | 89.2, 1,463 | 39, 396 |
| mnist pca50 10000 d1 | **2.45, 650** | 3, 1,885 | 4.49, 766 | 75.4, 1,221 | 4.12, 278 |
| mnist ones 2000 R784 d2 t4.063 | **0.108, 23.4** | 0.381, 57.1 | 1.25, 76.8 | 3.83, 31.0 | 0.298, 48.4 |
| mnist eights 2000 R784 d2 t7.697 | **0.201, 23.4** | 3.72, 57.1 | 1.34, 77.5 | 4.77, 35.3 | 0.386, 48.3 |
| mnist pca50 2000 d2 t7.387 | **0.188, 23.4** | 2.72, 57.1 | 1.52, 77.8 | 4.44, 34.5 | 0.209, 12.8 |
| fashion 5000 R784 d1 | **0.537, 248** | 0.615, 403 | 0.895, 165 | 7.63, 309 | 4.3, 215 |
| fashion pca50 2000 d2 t6.652 | **0.09, 23.4** | 0.228, 57.2 | 1.26, 76.5 | 3.74, 28.7 | 0.108, 11.9 |
| cifar 2000 R3072 d1 | 0.092, 48.7 | **0.081, 76.9** | 0.154, 34.1 | 0.663, 45.7 | 1.65, 143 |
| cifar pca100 5000 d1 | **0.618, 282** | 0.66, 463 | 1.05, 190 | 7.19, 309 | 1.07, 195 |
| mlp layer256 2000 d1 | 0.103, 51.6 | **0.094, 81.2** | 0.172, 36.1 | 1.19, 60.3 | 0.276, 44.6 |
| mlp layer256 2000 d2 t6.924 | **0.127, 23.4** | 0.795, 57.1 | 1.23, 77.4 | 4.5, 31.7 | 0.237, 18.7 |
| mlp layer128 2000 d1 | 0.103, 51.7 | **0.092, 81.4** | 0.173, 36.1 | 1.17, 60.3 | 0.191, 40.8 |
| mlp layer128 2000 d2 t8.267 | **0.142, 23.4** | 0.89, 57.1 | 1.38, 77.3 | 4.62, 34.8 | 0.198, 14.8 |
| mlp layer64 2000 d1 | 0.101, 51.1 | **0.094, 80.4** | 0.172, 35.8 | 1.14, 51.7 | 0.145, 38.1 |
| mlp layer64 2000 d2 t10.44 | **0.13, 23.4** | 0.761, 57.1 | 1.34, 77.2 | 4.53, 32.8 | 0.156, 12.7 |
| mlp layer64 10000 d1 | **3.43, 646** | **3.35, 1,868** | 5.29, 758 | 70.2, 1,221 | 4.42, 276 |
| patches 5000 R8 d1 | 3.42, 296 | 8.64, 440 | **2.57, 222** | memory | 3.5, 203 |
| patches 5000 R8 d2 t0.5144 | **0.354, 110** | 0.723, 322 | 10.2, 360 | 16, 99.7 | 0.349, 26.8 |
| otter hiv d1 | 0.034, 18.0 | **0.031, 25.9** | 0.048, 13.9 | 0.449, 31.3 | 0.123, 29.6 |
| otter genome d1 | 0.049, 27.7 | **0.042, 42.3** | 0.078, 20.5 | 0.274, 25.2 | 0.176, 43.0 |

Seen together, sessions A to C show where that engine lost. RedZeD was ahead on H1 of wide clouds (MNIST, Fashion-MNIST, CIFAR-10, one layer of activations,
two sets of Otter et al.), on image patches and on the noisy circle, also with its distance step added. From one matrix Perseus was 1.07 to 1.26 times faster on
nine H1 rows and RedZeD on one. Perseus was 1.11 times faster on o3 4,096. Ripser and RedZeD used less memory on several small inputs, and Perseus on the cube of
1,000 points at H≤3.

## Reproducing

The benchmark script reads peak memory through the Windows API, so it runs on Windows only.

```sh
cmake -G Ninja -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel 4
uv run bench/ml.py
uv run bench/real.py
uv run bench/run.py --engines ours,ripser,redzed,perseus
uv run bench/run.py --ml --engines ours,redzed,perseus
uv run bench/run.py --ml --matrix --engines ours,redzed,perseus
uv run bench/run.py --real --engines ours,redzed,perseus
```

`uv` installs the Python packages that each script names. Other tiers are `--stress`, `--real` and `--large`; `--only` picks rows and `--reps` sets the number
of runs. GUDHI and giotto-ph are installed by the script when asked for.

**Other programs** are not part of this repository. Clone each into `external/competitors` and check out the version above:

```sh
git clone https://github.com/Ripser/ripser external/competitors/ripser
git clone https://github.com/nkershaw01/RedZeD external/competitors/redzed
git clone https://github.com/viditnanda/perseus external/competitors/perseus
```

They were built with the flags of this engine, into the folder of `ph_cli`:

```sh
FLAGS="-O3 -march=native -DNDEBUG -static --param inline-unit-growth=1000"
g++ -std=c++11 $FLAGS external/competitors/ripser/ripser.cpp -o build/bin/ripser
g++ -std=c++17 $FLAGS external/competitors/redzed/python/cpp/redzed.cpp -o build/bin/redzed -lpsapi
g++ -std=c++17 -O3 -march=native -static --param inline-unit-growth=1000 -pthread -Iexternal/competitors/perseus/include external/competitors/perseus/src/perseus.cpp -o build/bin/perseus
```

The copy of Ripser had two changes that do not touch its algorithm. It printed values with all digits of a float32, as six digits can turn a short bar
into an empty one. On Windows it opened binary matrices in binary mode and stopped at the last whole value. Without the first change the comparison
of bars can report short ones as missing; without the second Ripser cannot read binary matrices on Windows.

**Data.** Generated clouds come from fixed seeds. Three inputs of the main suite are example files of Ripser, read from its clone. `uv run bench/real.py`
downloads the Stanford scans (Stanford Computer Graphics Laboratory, for research use with credit) and the point clouds of Otter et al. (2017).
`uv run bench/ml.py` downloads MNIST, Fashion-MNIST and CIFAR-10 from OpenML and prepares the other sets, whose sources and terms it lists. No dataset is
stored in this repository.
