# References and prior work

This page gives the sources for each part of the engine, grouped by concept. Theorem numbers M1 to M88 come from `docs/math.md`.

- **Established** means I use a textbook or long-published result as it is.
- **Borrowed** means I chose to use something from the named work and credit it in the source.
- **Related** means published or public work does the same thing or something close. I took nothing from it. Where it does the same thing, that work has priority.
- **Not identified** means I found no equivalent in the literature and programs I examined. My search was limited, and the question of who was first stays open.

I developed this project in private before its first release. Its own dates give it no priority over public work. I cite works marked † from memory or through another paper. I did not check their text for this project.

## Reduction and cohomology

*Established.* The engine uses persistence and its matrix reduction (Edelsbrunner, Letscher and Zomorodian 2002†, and Zomorodian and Carlsson 2005†). It uses shortest spanning trees for degree 0 (Kruskal 1956†) and clearing (Chen and Kerber 2011†). The bars of homology and cohomology are equal (de Silva, Morozov and Vejdemo-Johansson 2011).

*Borrowed.* The cohomology path follows Ripser (Bauer 2021). It uses an implicit coboundary matrix and clears in cohomology. It uses apparent and emergent pairs. The enclosing radius is the default threshold. Distances are packed, and sparse rows are sorted. The test for an apparent facet uses Proposition 5 of Bauer, Matuszewski and Vejdemo-Johansson (2024). The engine gets cycles from the cohomology reduction as in Čufar and Virk (2023). Vertex weights follow Anai et al. (2019)† and Hickok et al. (2024)† with p = 1. Hashing and binomial numbering follow Knuth†.

## Active enumeration

*Borrowed.* The homology passes build on RedZeD (Kapulkin and Kershaw 2026). They reduce exhaustively and list only simplices with a facet that has a live set. The edge bucket sort, bit rows of earlier edges and inverse sets also come from RedZeD.

*Related.* The sets for each simplex are another way to store annotations (Busaryev et al. 2012, Boissonnat, Dey and Maria 2013, and Dey, Fan and Wang 2014). The first version of the compressed annotation matrix (arXiv 1304.6813v1, section 4.1) already delays writing down a creator. MiniSat cleans stale list entries when it reads them. Luo and Carey (2019) check such entries against a forward record. Recognising a birth by its first child is the apparent pair from Lemma 3.3 of Bauer (2021) and Proposition 3.2 of RedZeD. The filter in front of the live-set table is a blocked Bloom filter (Bloom 1970†, Putze, Sanders and Singler 2007†, and Lang et al. 2019).

*Not identified.* I found no equivalent for a single depth-first walk through every degree of an edge's star that descends only below births. I also found none for checking stale inverse entries by their contents during a reduction.

## Order, keys and neighbour rows

*Borrowed.* The engine orders a triangle by its longest edge, then by its third vertex (Dory, Aggarwal and Periwal 2021). It lists each cofacet from only one facet. The rule here mirrors Theorem 3 of Bauer, Matuszewski and Vejdemo-Johansson (2024).

*Related.* Perseus uses the same parent rule (`rips_engine.hpp`). Dory and the edge collapser in GUDHI and giotto-ph use neighbour rows that carry the order of an edge. Almasri et al. (2022) and G2Miner (Chen and Arvind 2022) count cliques with a renumbered bit matrix of an edge's common neighbours. flagser (Lütgehetmann et al. 2020) keeps one bit matrix for the whole graph.

*Not identified.* I found no equivalent for using rows that carry ranks and planes for each star inside a homology pass for persistence.

## Streaming the edges

*Borrowed.* The engine sorts in repeated passes when storage is limited (Munro and Paterson 1980). The `--memory` option presents the trade-off between time and a stated workspace (Banyassady, Barba and Mulzer 2017). MemoGFK (Wang et al. 2021) feeds bands of pair lengths from a spatial structure into a continuing Kruskal run. The engine takes the bands of lengths from there. It uses cells of points (Bentley 1975).

*Related.* Chan and Chen (2007) and Banyassady, Barba and Mulzer (2017) regenerate batches to save storing them. Loewenstein et al. (2008) use a budget of M edges for clustering. Hjaltason and Samet (1998) skip cell pairs based on their range of distances. Corrfunc uses cell bounds without a tolerance (Sinha and Garrison 2019). Koyama, Mémoli, Robins and Turner (2026) compute H1 without holding all distances at once. Vejdemo-Johansson (2011) streams edges into a continuing reduction.

*Not identified.* I found no equivalent for regenerating every Rips edge under a cap, in the exact order, and feeding the edges into one continuing H1 reduction. I also found none for cell bounds that hold for the rounded lengths at both ends (M84).

## Ending below the enclosing radius

*Borrowed.* A new H1 class needs an edge without a strictly closer third point (Smith and Kurlin 2024, Proposition 3.1). The engine uses the smallest ball around a set of given diameter (Jung 1901†) and bounds on eccentricities (Takes and Kosters 2013).

*Related, and earlier in substance.* Virk (2018) shows that H1 vanishes past twice the covering radius. Theorem 7 of Attali, Lieutier and Salinas (2013) gives the end in every degree with the constant of the ambient dimension. I deduced here that those results cover M31 in those cases. Koyama et al. stop when all births have died. The engine finds the enclosing radius from a few rows (M82) with Algorithm 1 of Dragan, Habib and Viennot (2018). They state it for graphs.

*Related (holos).* Version 0.10.0 (commit `1c10a72`, public since 16 December 2026) uses a cover of the bounding box in rounded arithmetic to end H1 (`distances/point_cloud/cover.rs`). The cover rules out new classes past the cutoff. It does not rule out that a live class goes on past it. So holos accepts the result only if no class is still alive at the cutoff. On matrices with a finite threshold, holos tries a cutoff that requires a witness for each longer edge. It drops the trial at the first edge whose search finds none. The pass here continues to the longest pair without a witness. holos uses nearly the same rounds to find the radius of a point cloud (`forest.rs`). It also uses the links of the last edges to end H2 and H3 early (`reduce/cutoff.rs`). This overlaps with the engine's certified end, trial prefix and radius search. As far as I can tell, the two projects developed these parts separately. holos was public first.

*Not identified.* For degrees from 2 up to but below the ambient dimension, I found no equivalent of the constant or of the result that it is sharp (M31, M32). I also found none for continuing in order after a failed trial only as far as the longest pair without a witness.

## Skipping and writing down whole stars

*Borrowed.* The engine uses dominated edges (Boissonnat and Pritam 2020) and strong collapse (Barmak and Minian 2012). It carries annotations across a simplicial map (Dey, Fan and Wang 2014).

*Related, and earlier in substance.* The homology of adding one edge is the shifted homology of its link (Adamaszek 2012 and Pritam 2026). An edge with a dismantlable common neighbourhood can be deleted (Boulet, Fieux and Jouve 2010, and Ivashchenko 1994†). Perseus never lists the simplices of an edge whose link is a cone. Its H3 results led me to look at whole stars. **The rule for writing down the sets of a dismantled star (M17, M46, and M16 in the case the engine uses) is rule 3 of Bertrand and Najman, *Morse frames* (2024).** Related algebra appears in Rubio and Sergeraert (2013), Kozlov (2005), Mischaikow and Nanda (2013), Maria and Schreiber (2018) and González-Díaz et al. (2006). holos carries one or two H2 cocycles past edges with a connected link by zero. For one cocycle, this is the guard of M11 at K = 2.

*Not identified.* I found no equivalent for the guards that cover all live sets at once and the skip they allow in a homology reduction (M10 to M13). I also found none for what active enumeration must do after the engine writes down a star (M19) or which simplices it must visit after that (M47).

## Withheld edges

*Borrowed.* The engine can let an edge wait (Boissonnat and Pritam 2020).

*Related.* The same paper and the code of giotto-ph's collapser have the forward sweep and its invariant, with cones as the certificate. Perseus gives up on edge collapse when it removes too small a share of the edges (`collapse.hpp`). The sweep here gives up when more edges come back than stay out. Glisse and Pritam (2022) sweep backwards. Theorem 3.4 of Pritam (2026) shows when an edge may arrive later. The local tests of M86 are cases of moves in Dochtermann and Matsushita (2025).

*Not identified.* I found no equivalent for a forward sweep that uses a dismantled link as the certificate and uses two local tests to maintain the invariant.

## Masks

*Borrowed.* The engine uses apparent pairs (Bauer 2021). It also uses RedZeD's criterion that a simplex with only inactive facets changes nothing.

*Related.* Perseus tests words of common neighbours against live edges one degree lower. holos rebuilds a word of candidates after each update. It removes apparent pairs a word at a time. Ripser++ (Zhang, Xiao and Wang 2020) and giotto-ph use threads to find apparent pairs in bulk.

*Not identified.* I found no equivalent for testing whole words of sibling simplices against planes of live sets (M21 to M25, M48, M52).

## H1 on class planes, and bands of edges

*Borrowed.* The relation between the sets of a triangle's sides comes from RedZeD.

*Related, and earlier in substance.* De Silva and Vejdemo-Johansson (2009) use one cocycle for each live class, as does Algorithm 3 of de Silva, Morozov and Vejdemo-Johansson (2011). **For up to 64 points, holos 0.10.0 uses a symmetric bit matrix for each live class, tests 64 triangles with two rows, and ends one class at a time (M59, M60).** Boissonnat, Dey and Maria (2012) pack annotations in words. Step 2 of RedZeD's section 3 says that an edge with a settled triangle changes nothing. Sorting only what matters is common practice, as in Ripser and Filter-Kruskal (Osipov, Sanders and Singler 2009).

*Not identified.* I found no equivalent for using class planes over a stream past 64 points, with their row sets and the conversion back to sets (M61, M62). I also found none for using the state of the reduction to admit unsorted edges of different lengths (M66 to M68).

## Numbers

*Borrowed.* Perseus packs a float32 length and an index into one word (after 6.1.0). The engine puts the two end points in place of the index (M64). The standard library provides fast number parsing.

*Related.* Ripser uses float32 distance matrices. holos 0.10.0 sorts an edge as one 128-bit number with the length above both ends. Above 12 dimensions, it drops a pair past a threshold on the squared differences of its first coordinates. M42 proves that such a partial sum is a lower bound, rounding included. The engine does not use it. The float filters of Melquiond and Pion (2007) and Meyer and Pion (2008) use bounds first. They compute exact values only when the bounds do not decide. The VA-file of Weber, Schek and Blott (1998) does the same.

*Not identified.* I found no equivalent for running a whole H1 stream on integer squares and getting bars that match those from the rounded lengths bit for bit (M69 to M73).

## Examples in `math.md`

The two-distant-cluster result in M88 is known from Proposition 6.2 of Nagel and Reiner (2007) and Theorem 4.10 of Barmak (2010). The maps are in Theorem 3 of Chowdhury and Mémoli (2018). The argument behind M87 uses a known technique (Har-Peled and Mendel 2005). I did not find its use for H1 elsewhere.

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

This repository contains no code from these programs.

## Works cited

Section 12 of `math.md` lists the papers it cites for a single lemma.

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
