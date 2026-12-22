# Development notes

What was decided while this engine was built, why, and what was tried and dropped. The proofs are in `docs/math.md`, sources in
`docs/reference.md`, complete benchmark tables in `docs/benchmarks.md`. Times below were measured when each change was made, on the
machine described there, mostly as medians of a few runs. They compare one version of this engine with the next and are not results
of the released version.

## Checks before speed

The first engine was correct on small inputs and 1.3 to 6.5 times slower than Ripser. Before changing it I kept its plain boundary
reduction as an oracle (`--engine boundary`) and wrote a random differential test against it. A speedup counts only if the bars stay
the same.

1. Integer distances give many ties, and most pairing bugs need a tie. Random real numbers almost never show them.
2. A test has to be tested. For each rule of a proof one bug is planted, and the suite must fail. Several fixtures turned out to test
   nothing: a cluster at a threshold with no length on both sides of it, a cover whose bound was too loose to be sharp.
3. A path that is rarely taken needs a build that always takes it. Hence the checked builds of `tests/CMakeLists.txt`, each forced onto
   one path, and counts that prove the path was reached.
4. A stale mask that skips too little gives the right bars, so no comparison of bars finds it. The checked builds count what is skipped.
5. Bars cannot show everything: `-0` and `0` give the same bar. The number reader is compared bit for bit instead.

## From cohomology to homology

Ripser's techniques came first: a sparse search under a threshold, an open-addressing pivot map in place of `unordered_map`, apparent
pairs computed again instead of stored (910 to 141 MB on a torus of 500 points).

On full-radius inputs RedZeD was 6 to 18 times faster than Ripser, so tuning the cohomology path had a ceiling. Active enumeration
took H1 on 4,000 points in a cube from 11.5 s to 1.33 s. For H2 I first tried to improve the cohomology heap. A cheaper comparator changed
nothing, and removing duplicates made it slower (12.7 against 7.3 s), because the columns held tens of millions of distinct entries.
Replacing it with a homology pass took RP² with 600 points from 7.3 to 3.4 s and from 1,038 to 28 MB.

Separate passes for H1, H2 and H3 were later joined. A pass for any degree existed early, but was 1.2 to 62 times slower than the special
ones on H1 and H2. It replaced them only after it had their tools: a version compiled for each degree, whole stars, masks and
neighbour rows. The special passes for H2 and H3, 1,874 lines, could then be deleted with no benchmark row slower than the noise. H1 kept
its own pass, because the general one was slower on three rows and used more memory on most.

Cohomology remains for cycle representatives, for very sparse graphs, and for degrees whose simplex indices do not fit 64 bits in the
homology pass.

## Memory

A list of all edges, or a distance matrix, grows with the square of the points. The H1 pass of a point cloud therefore takes its
edges in sorted slabs of bounded size and generates each when it is needed.

1. Generating a slab from all pairs was slow because of one branch. Rows list pairs by index and not by length, so the test of the
   lower bound was unpredictable. Without the branch a pass took 0.59 instead of 1.7 s.
2. A grid of cells avoids reading most pairs, but only for narrow bands of lengths. Each slab estimates its share and picks grid or rows.
3. A larger default slab gained nothing at 8,000 points and cost up to 2.8 times the memory at 32,000. The default stays, and `--memory`
   gives the choice to the user. The option is a target for the slabs. The live sets have no useful bound in advance, so it is not a
   hard limit on the program.
4. Neighbour lists replace the bit matrix only when they save a third of it. On a clique the lists were 1.7 times slower, so a guard
   returns to the matrix.

## Stopping early

On points in a cube the last H1 class dies long before the enclosing radius. Past twice the covering radius of the bounding box every edge
has a third point closer to both its ends, so nothing changes in H1 (M7, M31, M83). With the rounding of every length included this became a
certified end: 64,000 points went from 323.9 to 20 s, and to 1.96 s once only that prefix was planned, the count of all edges left out and
earlier edges tested by their lengths.

The last class often dies well before that end. So the pass first tries a shorter prefix and checks that each longer edge has a witness
(M29), which took the same input to 1.34 s. The trial also serves where the cover certifies nothing below the threshold or the radius, as on
scanned surfaces and clouds with a hole. On the Stanford dragon with 22,998 points a search among the 32 nearest neighbours left 73 of 176.8 million pairs
undecided, the longest near the end, which would have cost nearly the full stream. The few that miss are now searched among all points.

For H2 and above the end lies at the covering radius over 1 − J, with J a constant of the degree (M31). The bound is sharp (M32), so there
is nothing left to gain in it without using more than the covering radius.

## Skipping work that changes nothing

On the 2,000-point dragon 99.65% of the triangles of the H2 pass changed nothing. Three tools came out of that.

1. **Masks** (M20 to M26). Siblings are tested 64 at a time against the planes of live sets.
2. **Whole stars** (M5 to M14). If the earlier link of an edge folds up and no live set touches its sides, its star is skipped. The choice of the
   first vertex matters: starting from the lowest vertex refused 121,324 of 254,421 links on one input, starting from the vertex of most neighbours
   726.
3. **Stars written down** (M15 to M19). If a guard fails but the link folds up, the sets are computed from old ones and nothing is reduced.

Edges whose link folds up can also be withheld and returned later (M85). This pays from H3 up. At H2 it was slower on most inputs. On regular
grids most edges come back, so the pass measures that and gives up.

## H1 in many dimensions

In December RedZeD was faster on the H1 rows of images and network activations. Giving four engines the same distance matrix showed where the
time went: on 10,000 MNIST images 39 s from the points and 3.8 s from the matrix.

1. Live classes were kept as sorted sets. A bit matrix for each class tests 64 triangles at once (M59 to M62). It costs time when there is
   little work on live classes, so the pass measures that work before it switches.
2. An edge fits into 8 bytes with a float32 length and 16-bit end points (M64).
3. Most edges of a band change nothing and need no sorting (M65 to M68).
4. Pixels are whole numbers over 1 or 255. Integer squares bound the rounded length from both sides, and a length in double is computed only
   where the bound does not decide (M69 to M73). The bars are the same to the bit.

## Approaches that were dropped

| Tried | What happened | Instead |
| --- | --- | --- |
| Sparse cofacet search without an early stop | 13 times slower on 1,000 points: it collected every cofacet before testing the first | stop at the first match |
| American flag sort for the edges | sort 245 to 484 ms: each swap waits for the element just loaded | counting sort into a spare buffer |
| Swapping a merge buffer into the set after each update | 12 GB on RP²: 20,335 sets of one element held room for 193 million | copy into the set |
| Keeping every point cloud free of a distance matrix | 26% slower on 4,000 points to save 9 MB | a matrix at the full radius, later a faster row pass |
| Grid cells of 4 points | 15.3 against 13.7 s: short runs cost more than the pairs saved | cells of 16 points |
| A certificate for each pair of cells | its estimated cutoff kept about 7.5% of the edges against 1.1% | one covering radius for the cloud |
| Distance kernels blocked over pairs | slower on 673 coordinates (54.9 against 37.0 ms): each block walks hundreds of arrays | keep the squares of small wide clouds |
| The K nearest earlier neighbours in place of whole lists | a miss is proved only by reading everything, and misses were most of what was left | whole lists, nearest first |
| Vertices renumbered in spatial order | 7 to 8% on H1, less after later changes; it touches ties, keys and output | dropped |
| Withholding edges at H2 | faster on 2 of 16 inputs, up to 40 times slower on others; no rule told them apart | from H3 up only |
| A weaker guard for H2 stars | 16,030 more stars passed, and the pass was slower: they were small or failed the next test | dropped |
| A filter for live sets with one bit a key | 13% of the look-ups passed and 4% had a set | two bits a key |
| The same filter sized by the live sets | rebuilt all the time, 13.1 to 24.8 s | a rebuild only after enough insertions |
| H1 through the general pass | faster on 16 of 19 inputs, slower on three, with a higher peak on most | H1 keeps its own pass |
| Class matrices in memory of their own | the fastest version, with a 6% higher peak that the input does not bound | matrices laid over the used part of the slab |
| The vertex a link folds onto as the first triangle of its star | wrong bars on 2,000 points in a cube | the first triangle keeps its place in the order; that vertex serves only the certificate |
| Counts of live simplices for each edge in 32 bits | they overflow: a graph of 18 parts puts 2³² live simplices on one edge at H17 | 64 bits |
| Asking at each edge whether to switch to class matrices | 1 to 4% slower on inputs that never switch | asked once in 4,096 edges |
| Rows of a float32 matrix widened into doubles | up to 8% slower: a row of 5,000 doubles fills the L1 cache | loops compiled for each type |
| Looking for safe edges in every band | up to 11% slower where few are safe | a pause where a band keeps over half |
| Squares of all pairs before knowing whether a cloud suits integers | up to 47% slower on clouds that do not | a sample of rows first |

Two results came from the compiler and not from the algorithm. g++ stops inlining once a file has grown by a fixed share, so new code anywhere took
calls in hot loops out of line, and unrelated inputs became 4% slower. The build lifts that cap. The same loop inside a lambda compiled to slower
code than written out for each type.

## What the literature search changed

A late search of papers and other programs corrected several notes that had said "possibly new". The radius search is an algorithm of Dragan, Habib and
Viennot. The rule that writes a star down is in Bertrand and Najman's *Morse frames*. Class matrices for H1, up to 64 points, were in holos before this
engine had them. `docs/reference.md` has the details. Looking earlier would have saved some derivations.

## Open

1. Wide clouds that are not whole numbers still spend most of their time on distances.
2. H2 and H3 on spheres and tori at the full radius take minutes, because nearly every pair is an edge and few stars can be skipped.
3. A certificate that adapts to local density would help clouds with holes or distant clusters.
4. The proofs of `math.md` have not been peer reviewed.
