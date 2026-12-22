# References and prior work

Which part of the engine comes from which work, by concept. Theorem numbers M1 to M88 are those of `docs/math.md`.

Four relations are kept apart:

- **Established**: textbook or long published, used as it is.
- **Borrowed**: taken on purpose from the named work, and credited in the source.
- **Related**: published or public work that has the same thing, or something near it, and from which nothing was taken.
  Where it is the same, it has the priority.
- **Not identified**: no equivalent in the literature and programs examined. This is a statement about a bounded search,
  not a claim of being first.

This project was developed in private before its first release, so its own dates give it no priority over a public work.
Works marked † are cited from memory or through another paper; their text was not checked for this project.

## Reduction and cohomology

*Established.* Persistence and its matrix reduction (Edelsbrunner, Letscher and Zomorodian 2002†; Zomorodian and Carlsson
2005†); shortest spanning trees for degree 0 (Kruskal 1956†); clearing (Chen and Kerber 2011†); the equality of the bars of
homology and cohomology (de Silva, Morozov and Vejdemo-Johansson 2011).

*Borrowed.* The cohomology path follows Ripser (Bauer 2021): an implicit coboundary matrix, clearing in cohomology, apparent
and emergent pairs, the enclosing radius as the default threshold, packed distances and sorted sparse rows. The test for an
apparent facet uses Proposition 5 of Bauer, Matuszewski and Vejdemo-Johansson (2024). Cycles come from the cohomology
reduction as in Čufar and Virk (2023). Vertex weights follow Anai et al. (2019)† and Hickok et al. (2024)†, with p = 1.
Hashing and binomial numbering follow Knuth†.

## Active enumeration

*Borrowed.* The homology passes are built on RedZeD (Kapulkin and Kershaw 2026): exhaustive reduction, and enumerating only
the simplices that have a facet with a live set. The bucket sort of the edges, bit rows of earlier edges and inverse sets
come from the same work.

*Related.* The sets kept for each simplex are annotations in another form (Busaryev et al. 2012; Boissonnat, Dey and Maria
2013; Dey, Fan and Wang 2014). The first version of the compressed annotation matrix (arXiv 1304.6813v1, section 4.1)
already postpones writing down a creator. Lists with stale entries cleaned on reading are in MiniSat, and checked against a
forward record in Luo and Carey (2019). Recognising a birth by its first child is the apparent pair of Bauer (2021), Lemma
3.3, and RedZeD's Proposition 3.2. The filter in front of the table of live sets is a blocked Bloom filter (Bloom 1970†;
Putze, Sanders and Singler 2007†; Lang et al. 2019).

*Not identified.* One depth-first walk of an edge's star through every degree that goes down only below births; checking
stale inverse entries by content inside a reduction.

## Order, keys and neighbour rows

*Borrowed.* A triangle ordered by its longest edge and then its third vertex (Dory, Aggarwal and Periwal 2021); a cofacet
listed from one facet only (Bauer, Matuszewski and Vejdemo-Johansson 2024, Theorem 3, of which the rule here is the mirror
image).

*Related.* The same parent rule is in Perseus (`rips_engine.hpp`). Neighbour rows that carry the order of an edge are in Dory
and in the edge collapser of GUDHI and giotto-ph. A renumbered bit matrix of an edge's common neighbours is used for counting
cliques by Almasri et al. (2022) and G2Miner (Chen and Arvind 2022); flagser (Lütgehetmann et al. 2020) keeps one for the
whole graph.

*Not identified.* Rank-carrying rows and per-star planes inside a homology pass for persistence.

## Streaming the edges

*Borrowed.* Sorting with limited storage by repeated passes (Munro and Paterson 1980); time against a stated workspace, which
is how `--memory` is presented (Banyassady, Barba and Mulzer 2017); bands of pair lengths from a spatial structure into a
continuing Kruskal (MemoGFK, Wang et al. 2021); cells of points (Bentley 1975).

*Related.* Batches generated again instead of stored (Chan and Chen 2007; Banyassady, Barba and Mulzer 2017); a budget of M
edges for clustering (Loewenstein et al. 2008); pairs of cells skipped by their range of distances (Hjaltason and Samet
1998); cell bounds without a tolerance (Corrfunc, Sinha and Garrison 2019); H1 without all distances at once (Koyama, Mémoli,
Robins and Turner 2026); a stream of edges into a continuing reduction (Vejdemo-Johansson 2011).

*Not identified.* Every Rips edge, in the exact order, regenerated under a cap into one continuing H1 reduction; bounds of
cells that hold for the rounded lengths at both ends (M84).

## Ending below the enclosing radius

*Borrowed.* That a new H1 class needs an edge without a strictly closer third point (Smith and Kurlin 2024, Proposition 3.1);
the smallest ball around a set of given diameter (Jung 1901†); bounds on eccentricities (Takes and Kosters 2013).

*Related, and earlier in substance.* Virk (2018) gives the vanishing of H1 past twice the covering radius, and Attali, Lieutier
and Salinas (2013), Theorem 7, the end in every degree with the constant of the ambient dimension; that these results cover
M31 in those cases is a deduction made here. Koyama et al. stop when all births have died. The algorithm that finds the
enclosing radius from a few rows (M82) is Algorithm 1 of Dragan, Habib and Viennot (2018), stated there for graphs.

*Related: holos.* Version 0.10.0 (commit `1c10a72`, public since 16 December 2026) ends H1 by a cover of the bounding box in
rounded arithmetic (`distances/point_cloud/cover.rs`). Its cover rules out new classes past the cutoff but not live ones, so the
result is taken only if no class is left alive there. On matrices with a finite threshold it tries a cutoff whose longer edges must have a
witness, and gives the trial up at the first edge whose search finds none; here the pass goes on to the longest pair without a
witness. It uses nearly the same rounds for the radius of a point cloud (`forest.rs`), and ends H2 and H3 early from the links of the
last edges (`reduce/cutoff.rs`). These overlap with the certified end, the trial prefix
and the radius search of this engine. They were developed apart as far as can be seen, and holos was public first.

*Not identified.* The constant for the degrees from 2 up to below the ambient dimension and that it is sharp (M31, M32); going
on from a failed trial, in order, only to the longest pair without a witness.

## Skipping and writing down whole stars

*Borrowed.* Dominated edges (Boissonnat and Pritam 2020); strong collapse (Barmak and Minian 2012); carrying annotations
across a simplicial map (Dey, Fan and Wang 2014).

*Related, and earlier in substance.* The homology of adding one edge is that of its link, shifted (Adamaszek 2012; Pritam
2026). An edge with a dismantlable common neighbourhood may be deleted (Boulet, Fieux and Jouve 2010; Ivashchenko 1994†).
Perseus never enumerates the simplices of an edge whose link is a cone; its results at H3 were the reason to look at whole
stars here. **The rule that writes down the sets of a dismantled star (M17, M46, and M16 in the case the engine uses) is rule 3
of Bertrand and Najman, *Morse frames* (2024).** Nearby algebra is in Rubio and Sergeraert (2013), Kozlov (2005), Mischaikow and
Nanda (2013), Maria and Schreiber (2018) and González-Díaz et al. (2006). holos carries one or two H2 cocycles past edges with
a connected link by zero, which is the guard of M11 at K = 2 for one cocycle.

*Not identified.* The guards for all live sets at once and the skip they allow in a homology reduction (M10 to M13); what active
enumeration must do after a star is written down (M19); which simplices then have to be visited (M47).

## Withheld edges

*Borrowed.* Letting an edge wait (Boissonnat and Pritam 2020).

*Related.* The forward sweep and its invariant are in the same paper, with cones as the certificate, and in the code of
giotto-ph's collapser. Perseus gives up its edge collapse when too small a share of the edges goes (`collapse.hpp`); here the sweep
gives up when more edges come back than stay out. Glisse and Pritam (2022) sweep backwards. Pritam (2026), Theorem 3.4, shows when an edge may arrive
later. The local tests of M86 are cases of moves in Dochtermann and Matsushita (2025).

*Not identified.* The forward sweep with a dismantled link as the certificate, kept true by two local tests.

## Masks

*Borrowed.* Apparent pairs (Bauer 2021) and RedZeD's criterion that a simplex with only inactive facets changes nothing.

*Related.* Perseus tests words of common neighbours against live edges, one degree lower. holos remakes a word of candidates
after each update and removes apparent pairs a word at a time. Ripser++ (Zhang, Xiao and Wang 2020) and giotto-ph find apparent
pairs in bulk with threads.

*Not identified.* Whole words of sibling simplices tested against planes of live sets (M21 to M25, M48, M52).

## H1 on class planes, and bands of edges

*Borrowed.* The relation between the sets of a triangle's sides (RedZeD).

*Related, and earlier in substance.* One cocycle for each live class is in de Silva and Vejdemo-Johansson (2009) and in
Algorithm 3 of de Silva, Morozov and Vejdemo-Johansson (2011). **A symmetric bit matrix for each live class, the test of 64
triangles by two rows, and ending one class at a time (M59, M60) are in holos 0.10.0, up to 64 points.** Annotations packed in
words are in Boissonnat, Dey and Maria (2012). That an edge with a settled triangle changes nothing is step 2 of RedZeD's section
3. Sorting only what matters is common practice (Ripser; Filter-Kruskal, Osipov, Sanders and Singler 2009).

*Not identified.* The class planes laid over a stream past 64 points with their row sets and the way back to sets (M61, M62);
edges of different lengths let in unsorted on the state of the reduction (M66 to M68).

## Numbers

*Borrowed.* A float32 length and an index in one word (Perseus, after 6.1.0); here the two end points take the place of the
index (M64). Fast number parsing comes with the standard library.

*Related.* Float32 distance matrices (Ripser). holos sorts an edge as one number of 128 bits with the length above both ends, and above
12 dimensions drops a pair past a threshold on the squared differences of its first coordinates (0.10.0). The partial sums of M42 are
proved here but not used. Bounds first and exact values only where they decide are the float filters of
Melquiond and Pion (2007) and Meyer and Pion (2008), and the VA-file of Weber, Schek and Blott (1998).

*Not identified.* A whole H1 stream run on integer squares whose bars equal those of the rounded lengths to the bit (M69 to M73).

## Examples in `math.md`

M88, on two distant clusters, is known: Nagel and Reiner (2007), Proposition 6.2; Barmak (2010), Theorem 4.10; Chowdhury and Mémoli
(2018), Theorem 3, for the maps. The argument behind M87 is a known technique (Har-Peled and Mendel 2005); its use for H1 was not
identified elsewhere.

## Programs

| Program | Version examined | Licence | Relation |
| --- | --- | --- | --- |
| [Ripser](https://github.com/Ripser/ripser) | 1.2.1, `01add51` | MIT | source of the cohomology path; compared in tests and benchmarks |
| [RedZeD](https://github.com/nkershaw01/RedZeD) | `22ef1bf` | MIT | source of active enumeration; benchmarked |
| [Perseus](https://github.com/viditnanda/perseus) | `9f853f6`, 6.1.0 with later changes | MIT | source of the one-word edge; benchmarked |
| [GUDHI](https://gudhi.inria.fr) | 3.13.0 | MIT for the parts used | benchmarked; its edge collapser read |
| [giotto-ph](https://github.com/giotto-ai/giotto-ph) | 0.2.4; code read at `21397fc` | AGPL-3.0 | benchmarked and read; no code taken |
| [Dory](https://github.com/nihcompmed/Dory) | `b6d9b08` | MIT | source of the triangle key |
| [EuclideanPH1](https://github.com/musashi-7430251/EuclideanPH1) | `4e3d89f` | none stated | read, and run in early comparisons |
| [holos](https://github.com/t0rsion/holos) | 0.10.0, `1c10a72` | Apache-2.0 or MIT | read; never run or timed here |
| Ripser++, Ripserer.jl, flagser, MorseFrames | | | read in part |

No code of these programs is included in this repository.

## Works cited

The papers `math.md` cites for a single lemma are listed there, in section 12.

- Adamaszek, *Splittings of independence complexes and the powers of cycles*, 2012, [arXiv 1106.6250](https://arxiv.org/abs/1106.6250).
- Aggarwal, Periwal, *Dory*, 2021, [arXiv 2103.05608](https://arxiv.org/abs/2103.05608).
- Almasri, El Hajj, Nagi, Xiong, Hwu, *Parallel k-clique counting on GPUs*, 2022, [arXiv 2104.13209](https://arxiv.org/abs/2104.13209).
- Attali, Lieutier, Salinas, *Vietoris-Rips complexes also provide topologically correct reconstructions of sampled shapes*, 2013, [HAL](https://hal.science/hal-00785072).
- Banyassady, Barba, Mulzer, *Time-space trade-offs for computing Euclidean minimum spanning trees*, 2017, [arXiv 1712.06431](https://arxiv.org/abs/1712.06431).
- Barmak, *Star clusters in independence complexes of graphs*, 2010, [arXiv 1007.0418](https://arxiv.org/abs/1007.0418).
- Barmak, Minian, *Strong homotopy types, nerves and collapses*, 2012, [arXiv 0907.2954](https://arxiv.org/abs/0907.2954).
- Bauer, *Ripser: efficient computation of Vietoris-Rips persistence barcodes*, 2021, [arXiv 1908.02518](https://arxiv.org/abs/1908.02518).
- Bauer, Matuszewski, Vejdemo-Johansson, *Generating cofaces in Vietoris-Rips filtration order*, 2024, [arXiv 2411.05495](https://arxiv.org/abs/2411.05495).
- Bentley, *A survey of techniques for fixed radius near neighbor searching*, 1975.
- Bertrand, Najman, *Morse frames*, 2024, [arXiv 2402.02874](https://arxiv.org/abs/2402.02874).
- Boissonnat, Dey, Maria, *The compressed annotation matrix*, 2013, [arXiv 1304.6813](https://arxiv.org/abs/1304.6813); *A space and time efficient implementation for computing persistent homology*, Inria RR-8195, 2012, [HAL](https://inria.hal.science/hal-00761468v1).
- Boissonnat, Pritam, *Edge collapse and persistence of flag complexes*, 2020, [DOI](https://doi.org/10.4230/LIPIcs.SoCG.2020.19).
- Boulet, Fieux, Jouve, *Simplicial simple-homotopy of flag complexes in terms of graphs*, 2010, [arXiv 0809.1751](https://arxiv.org/abs/0809.1751).
- Burella Pérez, Hauke, Lupo, Caorsi, Dassatti, *giotto-ph*, 2021, [arXiv 2107.05412](https://arxiv.org/abs/2107.05412).
- Busaryev, Cabello, Chen, Dey, Wang, *Annotating simplices with a homology basis and its applications*, 2012, [arXiv 1107.3793](https://arxiv.org/abs/1107.3793).
- Chan, Chen, *Multi-pass geometric algorithms*, 2007, [DOI](https://doi.org/10.1007/s00454-006-1275-6).
- Chen, Arvind, *Efficient and scalable graph pattern mining on GPUs*, 2022, [PDF](https://www.usenix.org/system/files/osdi22-chen.pdf).
- Chowdhury, Mémoli, *A functorial Dowker theorem and persistent homology of asymmetric networks*, 2018, [arXiv 1608.05432](https://arxiv.org/abs/1608.05432).
- Čufar, Virk, *Fast computation of persistent homology representatives with involuted persistent homology*, 2023, [arXiv 2105.03629](https://arxiv.org/abs/2105.03629).
- de Silva, Morozov, Vejdemo-Johansson, *Dualities in persistent (co)homology*, 2011, [arXiv 1107.5665](https://arxiv.org/abs/1107.5665).
- de Silva, Vejdemo-Johansson, *Persistent cohomology and circular coordinates*, 2009, [arXiv 0905.4887](https://arxiv.org/abs/0905.4887).
- Dey, Fan, Wang, *Computing topological persistence for simplicial maps*, 2014, [arXiv 1208.5018](https://arxiv.org/abs/1208.5018).
- Dochtermann, Matsushita, *Simple homotopy of flag simplicial complexes and contractible contractions of graphs*, 2025, [arXiv 2312.10976](https://arxiv.org/abs/2312.10976).
- Dragan, Habib, Viennot, *Revisiting radius, diameter, and all eccentricity computation in graphs through certificates*, 2018, version 1, [arXiv 1803.04660v1](https://arxiv.org/abs/1803.04660v1). Later versions have another title, another numbering and Ducoffe as a further author.
- Glisse, Pritam, *Swap, shift and trim to edge collapse a filtration*, 2022, [arXiv 2203.07022](https://arxiv.org/abs/2203.07022).
- González-Díaz, Medrano, Sánchez-Peláez, Real, *Simplicial perturbation techniques and effective homology*, 2006.
- Har-Peled, Mendel, *Fast construction of nets in low dimensional metrics and their applications*, 2005, [arXiv cs/0409057](https://arxiv.org/abs/cs/0409057).
- Hjaltason, Samet, *Incremental distance join algorithms for spatial databases*, 1998, [PDF](https://www.cs.umd.edu/~hjs/pubs/incjoin.pdf).
- Kapulkin, Kershaw, *RedZeD*, 2026, [arXiv 2606.06310](https://arxiv.org/abs/2606.06310).
- Koyama, Mémoli, Robins, Turner, *Computation of degree-1 persistent homology on larger point-clouds using the Reduced Vietoris-Rips filtration*, 2026, [arXiv 2307.16333](https://arxiv.org/abs/2307.16333).
- Kozlov, *Discrete Morse theory for free chain complexes*, 2005, [arXiv cs/0504090](https://arxiv.org/abs/cs/0504090).
- Lang, Neumann, Kemper, Boncz, *Performance-optimal filtering: Bloom overtakes Cuckoo at high throughput*, 2019, [PDF](https://ir.cwi.nl/pub/29441/29441.pdf).
- Loewenstein, Portugaly, Fromer, Linial, on memory-constrained UPGMA, 2008, [DOI](https://doi.org/10.1093/bioinformatics/btn174).
- Luo, Carey, *Efficient data ingestion and query processing for LSM-based storage systems*, 2019, [arXiv 1808.08896](https://arxiv.org/abs/1808.08896).
- Lütgehetmann, Govc, Smith, Levi, *Computing persistent homology of directed flag complexes*, 2020, [arXiv 1906.10458](https://arxiv.org/abs/1906.10458).
- Maria, Schreiber, *Discrete Morse theory for computing zigzag persistence*, 2018, [arXiv 1807.05172](https://arxiv.org/abs/1807.05172).
- Melquiond, Pion, *Formally certified floating-point filters for homogeneous geometric predicates*, 2007, [PDF](https://www.numdam.org/article/ITA_2007__41_1_57_0.pdf).
- Meyer, Pion, *FPG: a code generator for fast and certified geometric predicates*, 2008, [HAL](https://inria.hal.science/inria-00344297/document).
- Mischaikow, Nanda, *Morse theory for filtrations and efficient computation of persistent homology*, 2013, [DOI](https://doi.org/10.1007/s00454-013-9529-6).
- Munro, Paterson, *Selection and sorting with limited storage*, 1980, [PDF](https://sites.cs.ucsb.edu/~suri/cs290/MunroPat.pdf).
- Nagel, Reiner, *Betti numbers of monomial ideals and shifted skew shapes*, 2007, [arXiv 0712.2537](https://arxiv.org/abs/0712.2537).
- Osipov, Sanders, Singler, *The Filter-Kruskal minimum spanning tree algorithm*, 2009.
- Otter, Porter, Tillmann, Grindrod, Harrington, *A roadmap for the computation of persistent homology*, 2017, [DOI](https://doi.org/10.1140/epjds/s13688-017-0109-5).
- Pritam, *Homological trimming and regularity of filtrations via local obstruction modules*, 2026, [arXiv 2609.28160](https://arxiv.org/abs/2609.28160).
- Rubio, Sergeraert, *Constructive homological algebra and applications*, 2013, [arXiv 1208.3816](https://arxiv.org/abs/1208.3816).
- Sinha, Garrison, *Corrfunc: blazing fast correlation functions with AVX512F SIMD intrinsics*, 2019, [arXiv 1911.08275](https://arxiv.org/abs/1911.08275).
- Smith, Kurlin, *Generic families of finite metric spaces with identical or trivial 1-dimensional persistence*, 2024, [arXiv 2202.00577](https://arxiv.org/abs/2202.00577).
- Takes, Kosters, *Computing the eccentricity distribution of large graphs*, 2013, [MDPI](https://www.mdpi.com/1999-4893/6/1/100).
- Vejdemo-Johansson, *Interleaved computation for persistent homology*, 2011, [arXiv 1105.6305](https://arxiv.org/abs/1105.6305).
- Virk, *Approximations of 1-dimensional intrinsic persistence of geodesic spaces and their stability*, 2018, [arXiv 1711.05111](https://arxiv.org/abs/1711.05111).
- Wang, Yu, Gu, Shun, *Fast parallel algorithms for Euclidean minimum spanning tree and hierarchical spatial clustering*, 2021, [arXiv 2104.01126](https://arxiv.org/abs/2104.01126).
- Weber, Schek, Blott, *A quantitative analysis and performance study for similarity-search methods in high-dimensional spaces*, 1998.
- Zhang, Xiao, Wang, *GPU-accelerated computation of Vietoris-Rips persistence barcodes*, 2020, [arXiv 2003.07989](https://arxiv.org/abs/2003.07989).
