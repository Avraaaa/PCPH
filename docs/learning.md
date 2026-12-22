# Development notes

These notes explain what I chose while building the engine and why. They also cover what I tried and dropped. The proofs are in `docs/math.md`. The sources are in `docs/reference.md`. The complete benchmark tables are in `docs/benchmarks.md`. I took the times below when I made each change, on the machine described there. Most are medians of a few runs. They compare successive versions of the engine. They do not describe the released version.

## Checks before speed

The first engine gave correct results on small inputs and was 1.3 to 6.5 times slower than Ripser. Before changing it, I kept its plain boundary reduction as an oracle (`--engine boundary`) and wrote a random differential test against it. I count a speedup only if the bars stay the same.

1. Integer distances produce many ties. Most pairing bugs need a tie, so random real numbers almost never expose them.
2. A test has to be tested too. For each rule in a proof, I plant one bug, and the suite must fail. Several fixtures turned out to test nothing. One had a cluster at a threshold without lengths on both sides. Another used a cover whose bound was too loose to be sharp.
3. A rarely used path needs a build that always takes it. Each checked build in `tests/CMakeLists.txt` forces one path. Counts prove that the path was reached.
4. A stale mask can skip too little and still give the right bars. Comparing bars cannot catch this, so the checked builds count what they skip.
5. `-0` and `0` give the same bar. The tests compare the number reader's results bit for bit.

## From cohomology to homology

I started with Ripser's techniques. I used a sparse search under a threshold and replaced `unordered_map` with an open-addressing pivot map. I also recomputed apparent pairs instead of storing them. That cut memory use from 910 to 141 MB on a torus of 500 points.

At full radius, RedZeD was 6 to 18 times faster than Ripser. There was only so much room to tune the cohomology path. Active enumeration cut H1 time from 11.5 to 1.33 s on 4,000 points in a cube. For H2, I first tried to improve the cohomology heap. A cheaper comparator made no difference. Removing duplicates slowed it down to 12.7 s from 7.3 s because the columns held tens of millions of distinct entries. Switching to a homology pass on RP² with 600 points cut the time from 7.3 to 3.4 s and memory use from 1,038 to 28 MB.

H1, H2 and H3 first had separate passes. A pass for any degree existed early on. On H1 and H2 it was 1.2 to 62 times slower than the special passes. It replaced the H2 and H3 passes once it had their tools: a version compiled for each degree, whole stars, masks and neighbour rows. I then deleted the special passes for H2 and H3, 1,874 lines in all. Any slowdown was within the noise on every benchmark row. H1 kept its own pass because the general pass was slower on three rows and used more memory on most.

The engine still uses cohomology for cycle representatives and very sparse graphs. It also uses it for degrees whose simplex indices do not fit in 64 bits in the homology pass.

## Memory

A full edge list or distance matrix grows with the square of the number of points. For a point cloud, the H1 pass generates sorted slabs of edges as it needs them. Each slab has a size bound.

1. One branch made it slow to generate a slab from all pairs. Rows list pairs in index order, which made the lower-bound test on length hard to predict. Removing the branch cut one pass from 1.7 to 0.59 s.
2. A grid of cells avoids reading most pairs, but only in narrow bands of lengths. For each slab, the pass estimates its share of pairs and chooses the grid or the rows.
3. A larger default slab gained nothing at 8,000 points and used up to 2.8 times as much memory at 32,000. I kept the default and let users choose with `--memory`. This sets a target for the slabs. There is no useful way to bound the live sets in advance, so the program can exceed the target.
4. The pass uses neighbour lists only if they save a third of the bit matrix's memory. The lists were 1.7 times slower on a clique, so a guard switches back to the matrix.

## Stopping early

For points in a cube, the last H1 class dies well before the enclosing radius. Past twice the covering radius of the bounding box, every edge has a third point closer to both ends, so H1 stays the same (M7, M31, M83). Accounting for the rounding of every length gave a certified end. On 64,000 points the time fell from 323.9 to 20 s. It fell to 1.96 s when the pass planned only that prefix, skipped the count of all edges and tested earlier edges by length.

The last class often dies well before the certified end. The pass first tries a shorter prefix and checks for a witness for each longer edge (M29). That brought the same input down to 1.34 s. This trial also helps when the cover certifies nothing below the threshold or radius, as with scanned surfaces and clouds with a hole. On the Stanford dragon with 22,998 points, searching among the 32 nearest neighbours left 73 of 176.8 million pairs undecided. The longest of those pairs was near the end, which would have cost nearly the full stream. The pass now searches all points for the few pairs that miss.

For H2 and above, the end is the covering radius divided by 1 − J, where J is a constant for the degree (M31). The bound is sharp (M32). Improving it requires more information than the covering radius alone.

## Skipping work that changes nothing

On the 2,000-point dragon, 99.65% of the triangles in the H2 pass changed nothing. That led to three ways to skip work.

1. **Masks** (M20 to M26). The pass tests siblings 64 at a time against the planes of live sets.
2. **Whole stars** (M5 to M14). The pass skips an edge's star if its earlier link folds up and no live set touches its sides. On one input, starting from the lowest vertex rejected 121,324 of 254,421 links. Starting from the vertex with the most neighbours rejected 726.
3. **Stars written down** (M15 to M19). If a guard fails but the link folds up, the pass computes the sets from old ones and skips reduction.

The pass can also hold back edges whose links fold up and bring them back later (M85). This pays off from H3 up. At H2 it was slower on most inputs. On regular grids, most edges come back. The pass measures how many return and stops holding them back.

## H1 in many dimensions

In December, RedZeD was faster on the H1 rows for images and network activations. I gave four engines the same distance matrix to see where the time went. On 10,000 MNIST images, the run from points took 39 s and the run from the matrix took 3.8 s.

1. The pass starts with live classes in sorted sets. With a bit matrix for each class, it can test 64 triangles at once (M59 to M62). The matrix costs time when there is little work on live classes, so the pass measures that work before it switches.
2. An edge fits in 8 bytes with a float32 length and 16-bit endpoints (M64).
3. Most edges in a band change nothing and can skip sorting (M65 to M68).
4. Pixel values are whole numbers divided by 1 or 255. Integer squares bound the rounded length on both sides. The pass computes the length in double only when the bounds leave it undecided (M69 to M73). The bars match bit for bit.

## Approaches that were dropped

| Tried | What happened | Instead |
| --- | --- | --- |
| Sparse cofacet search without an early stop | It was 13 times slower on 1,000 points because it collected every cofacet before testing the first. | Stop at the first match. |
| American flag sort for the edges | Sorting went from 245 to 484 ms. Each swap waits for the element just loaded. | Use counting sort into a spare buffer. |
| Swapping a merge buffer into the set after each update | It used 12 GB on RP². The 20,335 sets of one element held room for 193 million. | Copy into the set. |
| Keeping every point cloud free of a distance matrix | It was 26% slower on 4,000 points and saved 9 MB. | Use a matrix at the full radius. A faster row pass came later. |
| Grid cells of 4 points | It took 15.3 s against 13.7 s. Short runs cost more than skipping those pairs saved. | Use cells of 16 points. |
| A certificate for each pair of cells | Its estimated cutoff kept about 7.5% of the edges against 1.1%. | Use one covering radius for the cloud. |
| Distance kernels blocked over pairs | It was slower on 673 coordinates (54.9 against 37.0 ms). Each block walks hundreds of arrays. | Keep the squares of small wide clouds. |
| The K nearest earlier neighbours in place of whole lists | Proving a miss took a full search, and most of the remaining cases were misses. | Use whole lists, nearest first. |
| Vertices renumbered in spatial order | The gain was 7 to 8% on H1 and fell after later changes. Renumbering affects ties, keys and output. | I dropped it. |
| Withholding edges at H2 | It was faster on 2 of 16 inputs and up to 40 times slower on others. I found no rule that told them apart. | Hold back edges only from H3 up. |
| A weaker guard for H2 stars | It passed 16,030 more stars and slowed the pass down. Those stars were small or failed the next test. | I dropped it. |
| A filter for live sets with one bit per key | The filter let 13% of lookups through, and 4% had a set. | Use two bits per key. |
| Sizing the same filter by the live sets | The filter kept rebuilding, and the time rose from 13.1 to 24.8 s. | Rebuild only after enough insertions. |
| H1 through the general pass | It was faster on 16 of 19 inputs and slower on three. Peak memory was higher on most inputs. | Keep a separate H1 pass. |
| Class matrices with their own memory | This was the fastest version. Peak memory was 6% higher, and the input gave no bound for it. | Lay the matrices over the used part of the slab. |
| Using the vertex a link folds onto as the first triangle of its star | It gave wrong bars on 2,000 points in a cube. | Keep the first triangle in its place in the order. Use that vertex only for the certificate. |
| Counts of live simplices for each edge in 32 bits | The counts overflow. A graph of 18 parts puts 2³² live simplices on one edge at H17. | Use 64 bits. |
| Checking at each edge whether to switch to class matrices | It was 1 to 4% slower on inputs that never switch. | Check once every 4,096 edges. |
| Widening rows of a float32 matrix into doubles | It was up to 8% slower. A row of 5,000 doubles fills the L1 cache. | Compile loops for each type. |
| Looking for safe edges in every band | It was up to 11% slower where few edges were safe. | Pause the search when a band keeps over half its edges. |
| Computing squares for all pairs before checking whether a cloud suits integers | It was up to 47% slower on clouds that do not suit integers. | Sample rows first. |

Two slowdowns came from the compiler. g++ stops inlining once a file has grown by a fixed share. Adding code anywhere in the file moved calls in hot loops out of line and made unrelated inputs 4% slower. The build lifts that cap. The compiler also produced slower code when the same loop was inside a lambda. Writing the loop out for each type was faster.

## What the literature search changed

A late search of papers and other programs corrected several notes that had said "possibly new". The radius search is an algorithm of Dragan, Habib and Viennot. Bertrand and Najman's *Morse frames* has the rule for writing down a star. holos used H1 class matrices for up to 64 points before this engine did. The details are in `docs/reference.md`. Looking earlier would have saved me some derivations.

## Open

1. For wide clouds with coordinates that are not whole numbers, computing distances still takes most of the time.
2. At full radius, H2 and H3 on spheres and tori take minutes, because nearly every pair is an edge and the pass can skip few stars.
3. A certificate that adapts to local density would help with clouds that have holes or distant clusters.
4. The proofs in `math.md` have not been peer reviewed.
