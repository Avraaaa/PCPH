# The mathematics of the engine

This file holds the definitions, lemmas and theorems behind the homology passes of `src/homology.cpp`. They are stated for every degree
where they hold. Each one has a proof. Most have a small example and say what breaks without a hypothesis. The status notes say what is known about where
a result comes from. The statements are numbered M1 to M88. Comments in the source use the same numbers.

**How the results were checked.** The script `tests/theory.py` tries most of the statements on thousands of small random filtrations, with
K = 1 to 6. It compares them with a plain boundary reduction. Section 11 lists which statements it covers and which it does not. The script
also has 39 mutants. Each one breaks a hypothesis or a rule on purpose, and the test must catch it. Not every hypothesis here has a mutant. The proofs have not been
peer reviewed. A test that finds no error is not a proof.

**Status words.**

| Word | Meaning |
| --- | --- |
| *standard* | textbook algebra; proved here only so that the file stands alone |
| *known* | published in the form used, source named |
| *project* | proved in this project for one degree or one use; no earlier source found |
| *general form* | a project result for one degree, proved here for all |
| *derived here* | proved for this file; what is known of its parts is said beside it |
| *no source found* | not stated in the papers and programs examined (section 12 and `docs/reference.md`). Not a claim of being first |

**In which order to read.** The numbers follow the order in which the results were proved. The file itself is in a different order. If persistence
is new to you, start with section 13. It explains what a reduction is, why it gives the bars, and why a run may stop early. Then read sections
1 and 2. After that you can start at any row of this table.

**What rests on what.** This table lists the parts of the engine and the statements each one needs.

| Part of the engine | Statements |
| --- | --- |
| Any matrix reduction; clearing; the cohomology path | M74 to M79 |
| Any order among equal lengths | M75 |
| H0 and the births of H1 (`DisjointSet`) | M80 |
| The default threshold and how it is found | M81; M82 (few rows), M72 (whole numbers) |
| The live sets of `ActiveH1` and `ActiveHk` | M1 to M4, M53, M54, M58 |
| Slabs of edges, whatever their number; slabs from a grid | M30, M84 |
| The end of the H1 stream, and trials with witnesses | M7, M27 to M29, M31 at K = 1, M83 |
| The certified end in every degree | M31, M83 |
| Top simplices skipped a word at a time | M20 to M26, M48, M52 |
| Whole stars skipped | M5 to M14, M55, M56 |
| Whole stars written down | M15 to M19, M46, M47, M49 |
| Withheld edges | M14, M18, M85, M86 |
| One pass for every degree; compiled for each; on rows and small planes for sparse graphs | M1, M20; M45; M57 |
| H1 on a bit matrix a class | M33 to M38, M59 to M62 |
| A float32 matrix; an edge in 8 bytes | M63, M64 |
| Edges that need no place in the order | M65 to M68, with M35 |
| Lengths from whole numbers | M69 to M73, with M40 for the order of the sum |
| **Proved, not used by the engine** | M39, M41 to M44, M50, M51 (not built, or dropped); M8, M12, M32, M87, M88 (limits, sharpness, examples) |

## 1. Setting

**Field and graph.** Chains are over Z/2: a chain is a set of simplices, a sum is a symmetric difference (XOR). The
vertices 0, …, n−1 all enter first. The edges enter one at a time, e₁ < e₂ < …, by length and then by colex index,
so ties are ordered. G_i is the graph of the first i edges and K_i its flag complex: every clique is a simplex. The
**latest edge** of a simplex is its edge of greatest rank.

**One step.** The edge uv = e_i arrives. Write A = K_{i−1}, B = K_i, and

- C = the vertices joined to both u and v by earlier edges,
- L = the flag complex of the earlier edges inside C, the **earlier link** of uv.

The new simplices are exactly uv∪τ for τ in L, the empty τ giving uv itself: a new clique must contain uv, and the
rest of it is then a clique of earlier edges inside C. They are the **star** of uv.

**Reduced homology.** H̃_j(L) uses the augmented chains: ∂ of a vertex is the empty simplex, which spans degree −1.
So H̃₋₁(L) = 0 exactly when L has a vertex, and then H̃₀(L) = 0 exactly when L is connected. L is **zero through
degree m** if H̃_j(L) = 0 for −1 ≤ j ≤ m.

**Static order.** Write a simplex with latest edge uv as (uv; w₁ > w₂ > … > w_m), its other vertices in decreasing
order. Simplices are processed by the rank of uv, then lexicographically by w₁, w₂, …, a prefix first. The engine's
walk visits them this way: a simplex, then its **children**, which append one smaller vertex, in ascending order.

**Exhaustive reduction** (RedZeD's). K ≥ 1 is the top degree wanted. For each k the engine keeps
a set R[s] of live birth numbers for every processed k-simplex s; most are empty. When a (k+1)-simplex t arrives:

- bar(t) = the XOR of R[f] over the facets f of t;
- if bar(t) is empty, t starts a class: R[t] = {t}, a new number, larger than all others;
- otherwise t ends the class j = max bar(t), and every set holding j is XORed with bar(t). R[t] stays empty.

An edge starts a class when its two ends are already connected. A simplex is **active** if its set is not empty.

## 2. What the sets mean

### M1. Theorem. The sets are an ordered annotation

Let φ_k send a chain of k-simplices to the XOR of their sets, and let D_k be the live births of degree k ≥ 1. After
every simplex, with X the complex so far:

1. φ_k(∂t) = 0 for every (k+1)-simplex t of X;
2. φ_k induces an isomorphism H_k(X) → F₂^{D_k};
3. for every earlier complex X′ ⊆ X, the classes of X that come from X′ are sent onto the span of the births of D_k
   that lie in X′;
4. each birth is paired with the simplex that ends it in the sense of persistence.

**Proof.** By induction over the simplices. At the start everything is zero. Let s arrive.

*s has degree k and ∂s is not a boundary in X.* No cycle contains s: ∂(s + c) = 0 with c in X would give ∂s = ∂c.
So the cycles and boundaries of degree k are unchanged, and the empty set on s is right.

*s has degree k and ∂s = ∂c with c in X.* Then s + c is a cycle, every cycle containing s differs from it by an old
one, and nothing of degree k+1 contains s yet. H_k grows by one dimension. The new number is 1 on s + c and 0 on
every old cycle, so the map stays an isomorphism, and 3 holds because the new number belongs only to complexes that
contain s.

*s has degree k + 1.* The cycles of degree k stay and the boundaries gain ∂s. Put b = φ_k(∂s) = bar(s). If b = 0,
then ∂s was a boundary by 2, and nothing changes. Otherwise let j = max b and P(y) = y + y_j b, where y_j is the
coefficient of j in y. P(y) has no j, because b_j = 1; P fixes every y without j, so it is onto the remaining
numbers; and P(y) = 0 forces y = 0 or y = b. So P is the quotient by b, which is the quotient of H_k by [∂s].
Replacing every set y by P(y) is exactly the engine's update. For 3 and 4: the other numbers of b are older than j.
The span of a prefix without j is fixed by P and does not contain b. The span of a prefix with j contains all of b,
and its image is spanned by its births except j. So exactly the prefixes that contain j lose one dimension, which
says that the interval starting at j ends at s.

The engine's case split is the right one: bar(s) = φ(∂s) is empty exactly when ∂s is a boundary, by 1 and 2 one
degree lower (for edges, by connectedness). Other dimensions change neither cycles nor boundaries of degree k. ∎

**Example.** Births p < q, and a triangle with bar {p, q}. It ends q, and the sets change {p} → {p}, {q} → {p},
{p, q} → ∅. **Needed.** Ending p instead of q would give the surviving class the wrong birth. Updating only one
holder of q would leave sets that name a dead class. **Status.** *Known*: annotations (Busaryev et al. 2012), their
persistent update (Boissonnat, Dey and Maria 2013), the exhaustive form (RedZeD 2026). Part 3 is the form needed
below.

### M2. Theorem. Any ordered annotation gives the same later bars

Let two states describe the same complex X with the same past bars, both satisfying 1 to 3 of M1 for the same
births. Process the same later simplices in the same order by the exhaustive rule. Then every later birth, death and
pairing is the same, even if the two states disagree on many simplices.

**Proof.** Let φ, ψ be the two maps and T the map with ψ(z) = Tφ(z) on cycles; it is an isomorphism of the span of the
live numbers, and by 3 it sends the span of the births up to any point onto itself. For a later simplex t, ∂t is an
old cycle, so the two bars are b and Tb: one is empty exactly when the other is. If both are empty, both states add
the same birth j. Let z be a new cycle containing t, with φ(z) = j + y and ψ(z) = j + y′, where y and y′ are older.
Extend T by T(j) = j + y′ + T(y). Then ψ = Tφ on z, hence on all cycles, and T still preserves every prefix, as j is
the youngest birth and is the only new one. (T(j) = j may be wrong: the two states can differ on the old part of z.)
If not, the maximum of b is the first birth such that the span of the births up to it contains b, and T preserves
those spans, so max Tb = max b: the same class ends. The quotients by b and by Tb correspond under T, and M1's
argument keeps 1 to 3 in both. Induct. ∎

**Example.** Live p < q. Replacing every set by its image under p ↦ p, q ↦ p + q changes the sets and no bar.
Exchanging p and q breaks 3: a later bar {q} would end the wrong class. **Status.** *Standard* linear algebra. Dey,
Fan and Wang (2014, Propositions 4.4 and 5.3) prove what they need of it for their own transfer.

### M3. Lemma. A chain whose sets cancel keeps cancelling

If φ(c) = 0 for a chain c of processed simplices, it stays 0. **Proof.** A birth adds a number that c does not hold.
A death applies the linear map P to every set, and P(0) = 0. ∎ *Standard.* In particular a set that has become empty
never fills again.

### M4. Lemma. The first coface, and when a top simplex changes nothing

Let x be a K-simplex that starts a class, with its children t = x∪y processed straight after it. Let S_y be the XOR
of the sets of the other facets of t, just before x. Then

(a) the first child y₁ ends x's own class and leaves R[x] = S_{y₁}, with no other set changed;
(b) x and all its children together leave every set and every live birth as they were if and only if x has a child
and S_y = ∅ for every child.

**Proof.** (a) The number x is in R[x] only. The first bar is {x} + S_{y₁}, its maximum is x, and the only holder
becomes {x} + {x} + S_{y₁} = S_{y₁}. (b) If every S_y is empty, the first child empties R[x] and every later bar is
empty. Conversely, with no child the class of x stays. With one, a nonempty bar after the first child would end an
older class, and nothing processed here brings it back; so R[x] = S_{y₁} never changes again, and must be empty at the
end. Then every other bar, which is S_y, is empty too. ∎ Such an x, with its children, is called an **identity**.

**Example.** Two children with S = {a} and S = ∅: the first writes {a} on x, the second ends a. Not an identity,
although x's own class lasted no time. **Status.** (a) *project*; (b) a direct consequence, no
source found.

## 3. What one edge can change

### M5. Lemma. The new simplices are the link, shifted by two

H_q(B, A) ≅ H̃_{q−2}(L) for q ≥ 1, and H₀(B, A) = 0.

**Proof.** Send τ in L to uv∪τ: a bijection from the simplices of L, the empty one included, to the new simplices,
raising the dimension by two. For τ nonempty, ∂(uv∪τ) = u∪τ + v∪τ + uv∪∂τ with ∂ the augmented boundary of L. The
first two are old, so the relative boundary is uv∪∂τ. For τ empty both sides are 0. No vertex is new. ∎

**Example.** L = two points a, b with no edge: uva and uvb both have relative boundary uv, so H₂(B, A) is spanned by
uva + uvb and H₁(B, A) = 0, matching H̃₀(L) = F₂ and H̃₋₁(L) = 0. **Status.** *Known*: Adamaszek (2012), Proposition 3.4,
before homology is taken and for independence complexes; Pritam (2026), Theorem 4.2, for every length of a filtration.

### M6. Theorem. Births and deaths, degree by degree

For q ≥ 1 the sequence

    H̃_{q−1}(L) —δ→ H_q(A) → H_q(B) → H̃_{q−2}(L) —δ→ H_{q−1}(A)

is exact, where δ sends a cycle c of L to the class of u∪c + v∪c. So:

1. the old classes of degree q that uv ends are the image of the first δ; none, if H̃_{q−1}(L) = 0;
2. the classes of degree q that are born and outlive the star, that is the quotient of H_q(B) by the image of H_q(A),
   correspond to the kernel of the second δ; none, if H̃_{q−2}(L) = 0;
3. if L is zero through degree K−1, **nothing changes** in degrees 0 to K: the maps H_q(A) → H_q(B) are isomorphisms;
4. if nothing changes in degrees 0 to K, then L is zero through degree K−2.

**Proof.** This is the long exact sequence of the pair (B, A) with M5 put in. *At H_q(A)*: an old cycle z dies in B
exactly when z = ∂d for a chain d of B; write d = uv∪c + a with a in A. The new part of ∂d is uv∪∂c, so c is a cycle,
and z = u∪c + v∪c + ∂a. *At H_q(B)*: a cycle uv∪c + a of B has relative class zero exactly when c = ∂e in L; adding
∂(uv∪e) then removes its new part, so it is homologous to an old cycle. *At H̃_{q−2}(L)*: a cycle c of L comes from a
cycle uv∪c + a of B exactly when u∪c + v∪c = ∂a, that is when δ sends it to 0. Parts 1 to 3 follow; in degree 0, L
nonempty means that u and v were connected. For 4: if H_q(A) → H_q(B) is an isomorphism for q = 0, …, K then, for
1 ≤ q ≤ K, the map H_q(B) → H_q(B, A) is zero, and the map H_q(B, A) → H_{q−1}(A) is both zero and one to one; so
H_q(B, A) = 0. ∎

**Example.** A square with opposite corners u, v and the others a, b. Adding the diagonal uv: L = {a, b}, δ(a + b) is
the square itself, so one H1 class ends and no H2 class starts. **Status.** *Known*, as M5. The two edge-collapse papers
read ask for more: domination, that is, a link that is a cone (Boissonnat and Pritam 2020, section 3; Glisse and
Pritam 2022, section 2).

### M7. Theorem. The exact condition when nothing is alive

Suppose H_q(A) = 0 for 1 ≤ q ≤ K. Then uv merges no components and leaves H_q(B) = 0 for 1 ≤ q ≤ K **if and only if**
L is zero through degree K−2. More exactly, if L is nonempty then H₁(B) = 0 and H_q(B) ≅ H̃_{q−2}(L) for 2 ≤ q ≤ K.

**Proof.** If L is nonempty, u and v are connected through a common neighbour. In M6 the groups H_q(A) and H_{q−1}(A)
are zero for 2 ≤ q ≤ K, so H_q(B) ≅ H̃_{q−2}(L); and H₁(B) is a quotient of H₁(A) = 0, as H̃₋₁(L) = 0. If L is empty,
the only new simplex is uv: it merges two components, or closes a path into a cycle that no triangle can bound. ∎

**In words.** K = 1: one common earlier neighbour is enough. K = 2: L nonempty and connected. K = 3: also no loop in L.
**Status.** K = 1 is Smith and Kurlin's Proposition 3.1 (a cycle is created only by a "medium" edge;
also Goričan and Virk 2023, Theorem 4.20). For K ≥ 2 one line from M6; for a link with no reduced homology through degree d, the code of holos (`reduce/links.rs`, 2026) states that H2 to H(d+1) are kept and no class of degree d+2 starts (H0 and H1 are settled by L being nonempty, as in the proof); not found as an "if and only if".

### M8. Lemma. Every degree of the condition is needed

For each j ≥ 0 there are 2j + 6 vertices and an edge uv whose old complex has no homology in positive degrees, whose
link is nonempty with H̃_j(L) = F₂ and all other reduced homology zero, and which starts one class, of degree j + 2.

**Proof.** Take j + 3 pairs of opposite vertices and all edges except the opposite ones; leave out one more edge uv.
Let u′, v′ be opposite u and v. Every neighbour of u other than v′ is joined to v′, so the link of u is a cone, and
removing u does not change homology (M5's argument, for a vertex instead of an edge). What is left is a cone with apex
u′. So the old complex has no positive homology. The common neighbours of u and v are the other j + 1 pairs. Their flag
complex is the join of j + 1 copies of two points. Joining a complex with two points p, q raises its reduced homology
by one degree: a cycle a + p∪b + q∪d has ∂b = ∂d = 0 and ∂a = b + d, so adding ∂(p∪a) turns it into p∪d + q∪d, which
bounds exactly when d does. So L has the reduced homology of a sphere of dimension j. Apply M7, with K = j + 2 for the
class and any larger K for the other degrees. ∎

**Example.** j = 0: the octahedron without one edge. The last edge has two isolated points a, b as its link and closes
the sphere, although it has two common neighbours. So one common neighbour is *not* a certificate for H2. **Status.**
*Standard* family (boundaries of cross-polytopes).

## 4. Skipping a whole star, with guards

### M9. Lemma. The first triangle

Let C be nonempty and w₀ any vertex of it. Processing uv and then uvw₀ leaves R[uv] = R[uw₀] ⊕ R[vw₀] and changes no
other set. If L is connected, every other triangle uvw then has an empty bar.

**Proof.** uv starts a class, as u and v are connected through w₀, and the rest is the argument of M4(a). Put
d(w) = R[uw] ⊕ R[vw]. For an edge wz of L, the triangles uwz and vwz are old, so by M1

    R[uw] + R[uz] + R[wz] = 0   and   R[vw] + R[vz] + R[wz] = 0.

Adding, d(w) = d(z). So d is constant along paths of L, and bar(uvw) = R[uv] + d(w) = d(w₀) + d(w) = 0. ∎

**Example.** In the square of M6, d(a) ≠ d(b): L is not connected, and the second triangle ends the class.
**Status.** *Project*. Koyama, Mémoli, Robins and Turner (2026, Theorem 4.1) use the same fact
the other way round: they keep one triangle for each component of an edge's lune.

### M10. Lemma. When empty sets are right

Let k ≥ 2. Keep all old sets of degree k and give every new k-simplex the empty set. Then φ_k is zero on every new
boundary if and only if the **pair guard** holds:

    P_k:   R[u∪τ] = R[v∪τ]   for every (k−1)-simplex τ of L.

**Proof.** A new (k+1)-simplex is uv∪τ with τ of dimension k−1. Its facets are u∪τ, v∪τ, and new ones, which hold
nothing. ∎

**Stronger guards.** F_k: both sets are empty. G_k: no active k-simplex contains an edge uw or vw with w in C.
G_k ⇒ F_k ⇒ P_k, because u∪τ contains such an edge. The engine tests G₂ and G₃ on a projected bit plane a degree.
**Example.** L = the edge ab, R[uab] = {h}, R[vab] = ∅: with empty new sets the tetrahedron uvab would get bar {h}.
**Status.** P_k, F_k, G_k for all live sets: no source found (G₂ for one cocycle: holos, see M11); G₂ and G₃: *project*. Skipping a star at arrival is itself known where the link is a
cone (Perseus's cone levels, in cohomology, which needs no guard).

### M11. Theorem. The guarded whole-star skip, for every top degree

Let the state be the exhaustive one through degree K ≥ 1. Suppose C is nonempty, H̃_j(L) = 0 for 0 ≤ j ≤ max(K−2, 0),
and P_k holds for 2 ≤ k ≤ K. Then processing the whole star of uv leaves exactly

- R[uv] = R[uw₀] ⊕ R[vw₀] with w₀ = min C,
- every other new set empty, and every old set as it was,
- the same live births,

and no bar of positive length. So the star may be skipped past its first triangle.

**Proof.** L is connected, so degree 1 is M9. Let 2 ≤ k ≤ K.

*Claim: while the star is processed, the sets of new k-simplices hold only births made in this star, and the old sets
of degree k do not change.* True at the start. A birth puts its own number on itself. For a (k+1)-simplex uv∪τ the two
old facets cancel by P_k, as the old sets have not changed, so its bar is a sum of sets of new simplices: only new
births. If the bar is not empty, the class it ends is a new one, held only by new simplices, whose sets stay sums of new
births. Simplices of other dimensions do not touch the sets of degree k.

So no old class of degree k ends. By M5, H_k(B, A) ≅ H̃_{k−2}(L) = 0, so H_k(A) → H_k(B) is onto and
dim H_k(B) ≤ dim H_k(A). By M1 both dimensions count live births. The old ones are all still there, so no new one is
left. The new sets hold only live births made in the star, so they are empty. All births and deaths inside the star have
the length of uv: no bar. ∎

**Note.** "Nothing changes in homology" needs, from the link alone, degrees up to K−1 (M6). Here K−2 is enough: a hole of
degree K−1 in L can end an old class of degree K only through old sets that P_K would have seen.

**Example.** K = 2, L the path 0 — 2 — 1, every old set empty. The triangle uv0 settles uv. Then uv1 and uv2 start
classes b₁, b₂; the tetrahedra uv20 and uv21 have bars {b₂} and {b₁, b₂}, and both classes end. **Status.** K = 2
(connected link) and K = 3 (dismantled link) are *project*. For K = 2 and one cocycle holos has the same guard with a connected link
(`reduce/lift.rs`, public since 16 December 2026), to carry the cocycle on by zero; it skips no star in a homology reduction. *General form*, for all live sets at once, with a weaker guard; no source
found.

### M12. Corollary. Neither hypothesis can be dropped

(a) For every k ≥ 2 there is a star where every guard holds, only H̃_{k−2}(L) is not zero, and a class of degree k is
born and stays. (b) For every k ≥ 2 there is a star whose link is a cone and where all guards but P_k hold, and empty
sets would be wrong.

**Proof.** (a) Let S be the flag sphere of dimension k−2 from M8. Take the edges of the path u — p — q — v, the edges of
S, and all edges between the two. This is the join of a path and S. It has no positive homology: u folds onto p, p onto
q, v onto q, leaving a cone on q. So nothing is alive and all guards hold. Neither p nor q is joined to both u and v, so
L = S. By M7 a class of degree k is born. (b) Take the cross-polytope boundary of dimension k, ordered so that a facet
u∪τ comes last: it starts the sphere's class h, and R[u∪τ] = {h}. Join a new vertex v to the vertices of τ only: this adds
v∪τ along τ, changes no homology, and R[v∪τ] = ∅ because no cycle contains v∪τ. Now add uv. L is the simplex τ, a cone,
but uv∪τ would get the bar {h}. ∎

**Smallest cases.** (a) k = 2: six vertices, an octahedron closing. (b) k = 2: seven vertices.

### M13. Lemma. The lists, the projected planes and the numbers

Suppose the engine keeps, for each active k-simplex, an entry in a list at each of its facets (append at the end; erase by
moving the last entry into the gap), a count per projected edge, and an inverse list per class. Under M11 the skipped part
of the star would have left all of them as they were, the order inside every list included. Only the birth numbers used up
differ, by a renaming that keeps their order.

**Proof.** By the claim in M11 no old simplex gains or loses an entry. Every entry made in the star is appended after
the old ones. Erasing a temporary entry moves the last entry into its place, and both lie behind the old entries, so
the old part never moves. At the end no temporary entry is left, and each count that went up has come down. Numbers
given inside the star belong to classes that are gone. ∎

**Still to be done when skipping.** Put uv into the graph of earlier edges, and write R[uv]. **Status.** *Project*; no source found.

### M14. Corollary. An edge withheld, returned, and dismantled again

The engine keeps some edges out of the graph and puts them back later. M11 applies to such an
edge at its place in the order the pass sees, with the link it has there. **Proof.** M5, M9 and M11 speak only of the
complex of the edges processed so far and of the next edge; none uses when the edge was first met. ∎ The link to test
is the one in the pass's own graph, not the one seen while withholding.

## 5. Writing a star down without guards

### M15. Lemma. A contraction of the link folds the star away

A **contraction** of L is a linear map c from chains of L to chains one degree up, the empty simplex included, with
∂c + c∂ = id **and c(∅) = a, one vertex**. (The equation alone allows c(∅) to be an odd number of vertices; then p(uv)
below must use all of them.) Define p on the chains of B by p(s) = s for old s, and

    p(uv∪τ) = u∪c(τ) + v∪c(τ),   in particular   p(uv) = ua + va.

Then p is a chain map from B to A that is the identity on A, and in homology it is the inverse of the inclusion.

**Proof.** For a chain η of L, ∂(u∪η) = η + u∪∂η, and the same for v. Write (u + v)∪η for u∪η + v∪η; then
∂((u + v)∪η) = (u + v)∪∂η. Hence

    ∂p(uv∪τ) = (u + v)∪∂c(τ) = (u + v)∪(τ + c(∂τ)) = u∪τ + v∪τ + p(uv∪∂τ) = p(∂(uv∪τ)).

Let h be 0 on old simplices and h(uv∪τ) = uv∪c(τ). Then

    (∂h + h∂)(uv∪τ) = (u + v)∪c(τ) + uv∪∂c(τ) + uv∪c(∂τ) = p(uv∪τ) + uv∪τ.

So p followed by the inclusion is homotopic to the identity. All u∪c(τ) and v∪c(τ) exist in A because c(τ) lies in L. ∎

**Example.** L = the edge ab, c(∅) = a, c(a) = 0, c(b) = ab, c(ab) = 0. Then uv ↦ ua + va, uva ↦ 0, uvb ↦ uab + vab,
uvab ↦ 0. **Status.** *Known*: the reduction of a cone (Rubio and Sergeraert 2013, Theorem 63), applied to the star;
in the form of matchings Kozlov (2005), Theorem 2.1.

### M16. Theorem. The star can be written down, with no guard and no reduction

Let the state satisfy 1 to 3 of M1 through degree K, and let L have a contraction c. Keep every old set and every live
birth. For every new simplex of degree at most K set

    R[uv] = R[ua] ⊕ R[va],
    R[uv∪τ] = the XOR of R[u∪ρ] ⊕ R[v∪ρ] over the simplices ρ of c(τ).

The new state satisfies 1 to 3 for B. No bar of positive length starts or ends at uv, and every later bar is the one the full reduction
finds.

**Proof.** The new map is φ′ = φ∘p. It is zero on boundaries: φp∂t = φ∂pt = 0. In homology it is φ's isomorphism after
p's, so an isomorphism. On every earlier complex p is the identity, so the image of its classes is unchanged, and
every class of B comes from A: 3 holds. M2 gives the rest. ∎

**What it is not.** The sets need not equal those of the full reduction, and a simplex that the full reduction counts
as a death can carry a nonempty set here. **Example** (the case M12(b), which the guards refuse). L = the edge ab with
apex a, R[uab] = {h}, R[vab] = ∅. The rule writes R[uvb] = {h} and R[uva] = ∅, and the bar of uvab is {h} + {h} = ∅.
With apex b it writes {h} on uva instead, the triangle that the full reduction would have counted as a death.

**Status.** *Known in substance* for the contraction of a dismantled link (M18, M46), the one the engine uses; for any other contraction it is M15 followed by the old annotation. Bertrand and Najman, *Morse frames* (2024),
Definition 4 and section 5, rule 3: when a free pair (σ, τ) is added, τ gets 0, σ gets the sum over the other facets of τ, and nothing else changes; the result is an annotation.
**Why that is this theorem**, for a dismantled link: read L as in M46, first the cone of a, then the vertices w one by one, each dominated by an earlier s. Pair uv∪τ with uv∪a∪τ (τ in the cone, a ∉ τ, τ = ∅ allowed), and uv∪w∪τ′
with uv∪w∪s∪τ′ (τ′ among the earlier neighbours of w, s ∉ τ′). Every new simplex is in one pair, the upper ones exist by domination, and in this order, smaller simplices first inside a stage, each pair is free when it comes: every other facet of its upper simplex is old, or was added with an earlier pair (dropping a vertex of τ or τ′ gives an upper simplex of the same stage; dropping w gives uv∪s∪τ′, a simplex of an earlier stage, upper or lower, whose set is ψ(s∪τ′)). The upper simplices get 0. The facets of uv∪a∪τ other than
uv∪τ are u∪a∪τ, v∪a∪τ and upper ones, so R[uv∪τ] = R[u∪a∪τ] ⊕ R[v∪a∪τ], which is M17; those of uv∪w∪s∪τ′ give g(w∪s∪τ′) ⊕ ψ(s∪τ′), which is M46. ∎ Tried on 20,000 random stars as well, with no difference (a separate script, not in this repository).
That no bar of positive length starts or ends (the pairs inside the star have length zero) is Mischaikow and Nanda's Theorem 4.3 (2013) for this matching. For any acyclic link see M15. Nearest before that: Dey, Fan and Wang (2014), Proposition 4.4 and section 4.2, who carry annotations between *existing* simplices for a vertex map
(Dey and Wang 2021, Proposition 4.8), and González-Díaz et al. (2006), who carry them through a chain map (Algorithm 4) and add simplices one at a time.
*No source found* for: the use of such a contraction at an arriving edge where a guard fails, for all live sets at once. For one H2 cocycle holos (`reduce/lift.rs`, public since 16 December 2026) finds the new values there by walking a connected link.

### M17. Corollary. The cone case is a walk over two lists

If a vertex a of L is joined to all the others, then c(τ) = a∪τ when a ∉ τ, and 0 when a ∈ τ, is a contraction, and
M16 reads

    R[uv∪τ] = R[ua∪τ] ⊕ R[va∪τ]  if a ∉ τ,   and ∅ if a ∈ τ.

So the only sets to read are those of active simplices that contain ua or va and whose other vertices lie in C; each
gives one contribution.

**Proof.** If a ∉ τ, then ∂(a∪τ) = τ + a∪∂τ and c(∂τ) = a∪∂τ: the sum is τ. If a ∈ τ, only the facet τ∖a misses a, and
c brings it back to τ. Both hold for τ = ∅ and for a vertex. A nonempty XOR needs a nonempty term, and each term sits
on a simplex containing ua or va. ∎

### M18. Lemma. A contraction from a dismantling

Let L be taken apart to one vertex a by removing w₀, w₁, …, w_{d−1} in turn, each w_r **dominated** then by a
remaining s_r: s_r is a neighbour of w_r, and every other remaining neighbour of w_r is joined to s_r. Let f_r replace
w_r by s_r (a simplex holding both goes to 0), let F_r = f_{r−1} ⋯ f₀, and let D_r(σ) = σ∪s_r if w_r ∈ σ and s_r ∉ σ,
else 0. Then

    c(∅) = a,   c(σ) = Σ_r D_r F_r(σ)

is a contraction, and c of one simplex has at most d terms.

**Proof.** We show ∂D_r + D_r∂ = id + f_r on nonempty simplices σ. *If w_r ∉ σ*, both sides are 0. *If w_r ∈ σ and s_r
∉ σ*, then σ∪s_r is a simplex by domination. Its facets are σ (drop s_r), f_r(σ) (drop w_r), and (σ∖x)∪s_r for every
other vertex x of σ; the last ones are the terms of D_r∂σ. *If both are in σ*, then D_rσ = f_rσ = 0, and of the facets
of σ only σ∖s_r holds w_r without s_r; D_r sends it to σ. The f_r are chain maps, so the sum over r telescopes: ∂c +
c∂ = id + F_d on nonempty simplices, before the term c(∅) is counted. F_d sends every vertex to a and every larger
simplex to 0, and the term c(∅) = a in c∂ cancels exactly that. F_r of a simplex is a simplex or 0, so each r gives at
most one term. ∎

**The engine's certificate gives one.** The search for a certificate grows a set from the closed neighbourhood of an
anchor, adding w when one of its neighbours inside the set, s, is joined to all the others. Undone in reverse, that is a
dismantling with witnesses s which ends in a cone. **Example.** The path 0 — 1 — 2 — 3 with 0→1, 3→2, 1→2: c(0) = 01 + 12,
c(1) = 12, c(2) = 0, c(3) = 23, and c of every edge is 0. **Status.** Dominated vertices and strong collapses are *known*
(Barmak and Minian 2009, Definition 2.1, Proposition 2.9; any order will do, Theorem 2.11), and that such an edge may be added or deleted is Boulet, Fieux and Jouve (2010, Definition 4.1, Lemma 1.6); the contraction is *standard*.

### M19. Theorem. What a pass must do after writing a star down

Active enumeration stays correct after M16 if

- every nonempty set written is found by later lookups,
- it is entered in the inverse lists of all its births and, in degree K, in the face lists and the projected planes,
- uv is in the graph of earlier edges, and births keep their order and their values,
- no step assumes that a simplex once counted as a death has an empty set.

**Proof.** By M16 all (K+1)-simplices of the star have empty bars, though none was visited, so nothing is owed for
them in degrees up to K. Let a later K-simplex s start a class. Its number lies on s only, and the other facets of its
children come before s. A child with another active facet is found through the lists and planes, which by assumption
miss no active simplex. All other children have bar R[s]. After the first of them R[s] is empty, and it stays so (M3),
so processing one of them is enough.

The engine takes the children with another active facet first, not in ascending order, so this is the exhaustive rule
for another order of the children of s. That order is also valid: every facet of a child comes before it, children of
s have no cofaces in the run, and all of them have the length of the same latest edge. Apply M2 with that order to
both states. Two valid orders of one filtration by length have the same bars by length (M1), though another child may
end a given class. ∎

**Status.** No source found.

**Cost.** M16 turns a failed guard from "reduce the star" into "write it down", but every nonempty set written is one
more active simplex to carry. Whether that pays is a measurement, not a theorem.

## 6. Skipping top simplices a word at a time

Fix K ≥ 2 and a (K−1)-simplex s = (uv; w₁ > … > w_{K−2}). Its children are s∪z for the common earlier neighbours z of
all of s that lie below w_{K−2} (no bound if K = 2), in ascending order: the **siblings**. P(a, b) = 1 if some active
completed K-simplex contains the edge ab, and the edge is **clear** if P(a, b) = 0. A stale 1 is allowed, a stale 0 is
not.

### M20. Lemma. An earlier sibling joined to z witnesses a birth

Let x = s∪z. Its children are x∪y for the siblings y < z with yz an earlier edge. Every facet of x∪y other than x
comes before x. If x has a child, x starts a class.

**Proof.** A child keeps the latest edge uv and appends a vertex smaller than z that is joined to all of x: the
condition stated. Facets of x∪y: dropping u or v leaves an earlier latest edge; dropping z gives s∪y, an earlier
sibling; dropping w_i puts a smaller vertex at its place in the sequence. All come before x. From ∂∂ = 0, ∂x is the
boundary of the sum of those facets. So ∂x is already a boundary, and x starts a class (M1). ∎ **Status.** *Known*:
x and its first child are an apparent pair (Bauer 2021, Lemma 3.3); RedZeD's Proposition 3.2 is the same statement turned round.

### M21. Lemma. Which edges meet every facet

Let X be a set of K + 1 vertices and F a nonempty set of edges on X.

(a) Every K-subset of X contains an edge of F if and only if no vertex lies on all edges of F. The minimal such F are
two disjoint edges (K ≥ 3) and the three edges of a triangle (K ≥ 2). (b) Let X = s∪z. Every set X∖a with a ∈ s
contains an edge of F if and only if no vertex of s lies on all edges of F. The minimal such F are two disjoint edges,
two edges za, zb with a ≠ b, and the three edges of a triangle inside s.

**Proof.** X∖a contains no edge of F exactly when a lies on all of them: both conditions. A single edge fails, since
an end of it lies in s. Two edges work in (a) if they are disjoint, and in (b) also if they share only z. Now let F
work and contain no such pair. Some two of its edges share a vertex a, in case (b) a vertex a ≠ z; call them ab and
ac. Some edge of F avoids a, and it is disjoint from neither, so it is bc. The triangle abc works by itself. In (b) it
lies in s, as a triangle through z has two edges that share only z. ∎ *Standard* combinatorics.

### M22. Theorem. A full cover, and any earlier witness

Let x = s∪z. If some sibling y < z has yz an earlier edge, and some set F of clear edges of x meets every facet of x
(M21(a)), then x is an identity (M4).

**Proof.** By M20, x starts a class and has a child. Let x∪y′ be any child. A facet other than x is (x∖a)∪y′, and x∖a
contains an edge of F. That edge is clear, so the facet is not active. So every S_{y′} is empty, and M4(b) applies. ∎

**In the engine.** An earlier H2 mask asked for uv, uz, vz clear; M23 has replaced it.
The earlier H3 pass and the general pass ask for uv and w_{K−2}z clear, with one fixed witness, the first
sibling. The proof allows any disjoint pair and any earlier witness, also one that was itself skipped. **Status.**
*General form*; no source found.

### M23. Theorem. The obstruction row

Let Q be any set of completed earlier siblings, and let D contain every earlier sibling y with s∪y active. Let W be
the union of the earlier neighbours of the members of Q, and B the same for D. If z ∈ W, z ∉ B, and some set of clear
edges of s∪z meets every facet (s∖a)∪z with a ∈ s (M21(b)), then s∪z is an identity. In particular, with N a word of
unvisited siblings and any two distinct a, b in s, every z in

    N ∧ W ∧ ¬(B ∨ P[a] ∨ P[b])

may be skipped (up to M26), for every K ≥ 2.

**Proof.** z ∈ W gives a witness, so s∪z starts a class and has a child (M20). Let s∪z∪y′ be any child. y′z is an
earlier edge, so y′ ∉ D, as otherwise z ∈ B; so the facet s∪y′ is not active. Every other facet is (s∖a)∪z∪y′, which
contains a clear edge. So every S_{y′} is empty: M4(b). For the word, the edges za and zb are clear and share only z:
M21(b). D may keep siblings that have become inactive since: that only refuses more, and by M3 an inactive one never
becomes active again. ∎

**Example.** K = 3, s = uv4, siblings 0 and 1 inactive, 2 active; 13 is an earlier edge, 03 and 23 are not. Take z =
3: the witness is 1, and 3 is not in B. With u3 and v3 clear it is skipped although uv itself is not clear.
**Needed.** Without B: let L have vertices 0, 1, 2 and edges 02, 12. uv1 starts a class that only the tetrahedron uv21
ends; skipping uv2 would leave it alive for ever. **Status.** K = 2 is *project*; *general form*, no source
found.

### M24. Theorem. The exact word for M23's condition on facets

Let T be the set of vertices a of s such that no edge inside s∖a is clear. For a given z, a set of clear edges as M23
needs exists if and only if for every a in T some b in s∖a has bz clear. As a word:

    N ∧ W ∧ ¬B ∧ ⋀_{a∈T} ¬( ⋀_{b∈s∖a} P[b] ).

**Proof.** The facet (s∖a)∪z contains a clear edge inside s∖a unless a ∈ T, and then it needs a clear edge bz. If all
these facets contain a clear edge, the set of all clear edges serves as F. Conversely, F puts a clear edge in each of
them. ∎

T depends only on s. If two clear edges inside s are disjoint, or three form a triangle, T is empty and no row of z is
read. **Status.** *General form*; no source found.

### M25. Theorem. One step further, through the witness

M23 stays true if its condition on facets is replaced by: there are no a in T and earlier sibling y with yz an earlier
edge, P(y, z) = 1, and P(b, z) = P(b, y) = 1 for all b in s∖a. This accepts every z that M24 accepts.

**Proof.** If a facet (s∖a)∪z∪y′ were active, all its edges would have P = 1; so a ∈ T, and y = y′ would be such a
sibling. If M24 accepts z, then for every a in T some bz is clear, so there is no such pair a, y. ∎ It must look at
every earlier sibling, the skipped ones too, and may cost more than it saves. Not planned unless a measurement asks
for it.

### M26. Lemma. How far one mask may be used

Let M be such a mask over a word of unvisited siblings, and z* the first sibling of the word not in M. The siblings in
M below z* may be skipped together. After z* is processed the mask must be computed again.

**Proof.** Each skipped sibling leaves the state as it was, so the condition of the next one still holds. z* may
become active, which sets bits of P and of B. ∎ **Needed.** In the example "without B" of M23, the mask after sibling
0 accepts 2; after sibling 1 it must not.

## 7. Ending the stream early

### M27. Theorem. A certified suffix

Process every edge of length at most r, ties complete. Suppose no class of degree 1 to K is alive, and that every
later edge up to length E has, when it arrives, an earlier link that is zero through degree K−2. Then no bar of degree
0 to K starts or ends in (r, E], and the run may stop at r if E is the end of the filtration. **Proof.** M7, edge by
edge: its conclusion is its hypothesis for the next edge. ∎ **Status.** K = 1 is *project*, and Koyama et al.
(2026, p. 25) stop when all births have died; holos (`scalar/prefix.rs`, public since 16 December 2026) ends H1 by this argument; *general form*, no source found.

### M28. Theorem. Certified edges among uncertified ones

An edge whose link is zero through degree K−2 starts no class of degree 1 to K that outlives its star, and ends none
of degree below K, whatever is alive. It can end a class of degree K. So the certified edges that lie before an
uncertified one must still be processed.

**Proof.** M6, parts 1 and 2. For the last claim let K ≥ 2 and take M8's graph with j = K−2. Its missing edge is
uncertified and starts a class of degree K. Then join an opposite pair: its link is the join of the other K pairs, a
sphere of dimension K−1, so it is zero through K−2 and certified; and the complex becomes a cone, so the class ends.
For K = 1 take the path 0 — 1 — 2 — 3, then 03, then 02: 02 has two common neighbours and ends the class of 03. ∎

### M29. Corollary. The trial

At a length r where no class of degree 1 to K is alive, let U be the greatest length of a later edge *not shown* to be
certified (r if there is none). Process **all** edges up to U. If no class is alive there, the run may stop at U. A
search that gives up only makes U larger, so any budget for it is safe. **Proof.** M27 from U on; M28 is why the
certified edges up to U are processed too. ∎

**Why one hit is enough only for H1.** A common neighbour found among some of the candidates shows that L is nonempty.
A connected part of L does not show that L is connected: take two isolated points, and one of them. For K ≥ 2 the
certificate must speak of the whole link. (It need not read all of it: a common neighbour joined to all the others
settles every degree.)

### M30. Lemma. Slabs, lists and planes do not depend on the degree

(a) The star of uv depends only on uv and the graph of earlier edges. So the edges may arrive in batches of any size,
split anywhere inside a tie, if their order is kept and the graph and the sets are carried over. (b) The children of
(uv; w₁, …, w_m) are the common earlier neighbours of all its vertices that lie below w_m. Any representation that
returns this set in ascending order gives the same walk. **Proof.** Both are section 1's description of the star, and
induction over the edges. ∎ *Standard.*

### M31. Theorem. Past δ/(1 − J_K) nothing is left

Let P be a nonempty finite set in Euclidean space with every point of its convex hull within δ of P, let K ≥ 1 and
J_K = √(K/(2(K+1))). For r ≥ δ/(1 − J_K) the complex VR_{≤r}(P) has zero reduced homology through degree K.

**Proof.** Let first r > δ/(1 − J_K).

*Centres.* Let σ be a set of m′ ≤ K+1 points with diameter at most r, and q, R the centre and radius of its smallest
enclosing ball. q lies in the hull of the points at distance R, since otherwise moving q towards that hull would
shrink the ball. So q = Σλ_i p_i over m ≤ K+1 such points, with λ_i ≥ 0 and Σλ_i = 1, and R² = ½ ΣΣ λ_iλ_j |p_i −
p_j|² ≤ ½ r² (1 − Σλ_i²) ≤ ½ r² (1 − 1/m) ≤ J_K² r².

*Convex sets.* J_K ≥ ½, so δ < r/2, and J_K r < r − δ. Choose t with max(δ, J_K r) < t < r − δ. For a simplex σ of
dimension at most K let D_σ be the set of points of hull(P) within t of all its vertices. It is convex, contains q,
and shrinks as σ grows. Put D_∅ = hull(P).

*Filling in space.* Let c be a reduced i-cycle, 0 ≤ i ≤ K. For every simplex σ of VR_{≤r}(P) of dimension −1 (the
empty one) to i, going down in size, choose an augmented singular chain d_σ in D_σ, of degree i − dim σ. For an
i-simplex σ, d_σ is a point of D_σ if σ ∈ c, and 0 if not. For a smaller σ, the empty one last, choose d_σ with ∂d_σ =
Σ d_τ over the τ ⊃ σ with one more vertex. The right side is a cycle: for σ of dimension i−1 its number of points is
even because ∂c = 0; below that, each simplex with two more vertices than σ is reached through two τ. And a cycle in a
nonempty convex set bounds, by coning to a point of the set.

*Small pieces.* Subdivide all d_σ the same number of times, until every piece has diameter less than r − 2δ. The
boundary equations stay.

*Back to P.* Send each vertex b of a piece to a point q(b) of P within δ of it, always the same for the same b. Two
vertices of one piece go to points at distance less than 2δ + (r − 2δ) = r; and q(b) is within δ + t < r of every
vertex of σ. Let d̂_σ be the image chain, where a piece with two equal images counts 0. Then F = Σ_σ σ∪d̂_σ, over the
same σ, is a chain of degree i + 1 and lies in VR_{≤r}(P) (a join with a repeated vertex counts 0). In ∂F = Σ_σ
∂σ∪d̂_σ + Σ_σ σ∪∂d̂_σ every term σ∪d̂_τ with τ one vertex larger than σ occurs once in each sum. What is left is σ
itself for each i-simplex σ of c, from the boundary of its point. So ∂F = c.

*Equality.* There are finitely many lengths, so VR_{≤r} = VR_{≤r+ε} for a small ε > 0. ∎

**Rounded lengths.** If every computed length is within e of the true one and δ̂ ≥ δ, the strict condition r > (δ̂ +
2e)/(1 − J_K) is enough: use J_K(r + e) for the centres and r − e for the new edges. **Example.** K = 1: J₁ = ½ and
the cutoff is 2δ; K = 2: 2.37 δ; K = 3: 2.58 δ. **Status.** K = 1 is *known* (Virk 2018, Propositions 2.5 and 3.6,
with the convex hull as the space), and so is every degree with J of the ambient dimension (Attali, Lieutier and Salinas 2013, Theorem 7); both are deductions from their theorems. For
K from 2 up to below the dimension: *project* (first with another proof, through Vietoris and Begle), no source found. The bound on R is Jung's (1901, from memory).

### M32. Lemma. The constant cannot be improved

In Euclidean space of dimension at least K+1, no constant smaller than 1/(1 − J_K) works in M31. In particular 2δ is
not enough for K ≥ 2.

**Proof.** Take the 2K+2 points ±e_i/√2, at distance 1 from each other except for opposite points; at r = 1 they span
a K-sphere. Let D be the set of points within 1 of every vertex p_i of one facet, and q the centroid of that facet, at
distance J_K from each p_i. For x in D the mean of |x − p_i|² is |x − q|² + J_K², so some |x − p_i| ≥ J_K, and moving
x away from that p_i leaves D after at most 1 − J_K. Take a box that contains the 2K+2 points and D, with a margin
around D. The points of the box outside D come within 1 − J_K + ε of every point of the box, and by compactness
finitely many of them do. Add these to the 2K+2 points; the hull of all of them stays inside the box, so its points
are covered too. None is within 1 of the whole facet, so at r = 1 no (K+1)-simplex contains the facet. The sphere's
cycle contains the facet, so it bounds nothing. ∎ **Status.** *Project*; no source found.

## 8. H1 with one bit plane a class

For H1, the sums d(w) = R[uw] ⊕ R[vw] of M9 decide everything. This section turns the sets around: instead of a set of
classes for each edge, a set of edges for each class. M33 to M39 were written for it; M59 to M62 are what the H1 pass
runs, and M65 to M68 are about edges that need no place in the order.

### M33. Lemma. d is constant on every component of the earlier link

Proved inside M9: an earlier edge wz of L gives d(w) = d(z). ∎ Two components may still agree. (See M9 for Koyama et
al.'s use of the components.)

### M34. Theorem. How many classes an edge ends, and which

Let C be nonempty, L₀, …, L_{r−1} the components of L, d_h the value of d on L_h, and M the span of the d_h + d₀,
h ≥ 1. The edge uv ends exactly dim M old classes, and they are the maxima of the nonzero vectors of M. So at most r −
1 old classes end.

**Proof.** Let the first triangle be at w₀, and number the components so that w₀ ∈ L₀. After it the bar of uvw is
d(w) + d₀ with the updates so far applied to it (M9, M3). Suppose the combined update so far is linear with kernel N,
the span of the vectors d(w) + d₀ met so far. The next vector m is sent to 0 exactly when m ∈ N; if not, a class ends
and the new kernel is N + span(m), as in M1. So a class ends exactly when the span grows, dim M times in all. A birth
j is ended when, after dividing by M, the births up to j span no more than those before j; that is the case exactly
when M holds a vector with maximum j. M does not depend on which component is called L₀. ∎

**Examples.** Two deaths at one edge: u and v joined to a, b, c, with no edge among a, b, c; then d = ∅, {p}, {q}.
Fewer than r − 1: in the octahedron without uv, r = 2 but d₀ = d₁, since the square is filled on the other side; uv
starts an H2 class instead. **Status.** M6 for q = 1, so *known*; also Koyama et al. (2026), Theorem 4.1 and section 6.1.

### M35. Theorem. The order of the triangles does not matter for the state

Processing the triangles of uv in any order ends the same classes and leaves the same set on every edge. Only which
triangle ends which class can change.

**Proof.** By M34 the ended births are fixed. Let U be the span of the surviving ones. The combined update has kernel
M, its values lie in U, and it fixes every surviving birth, because an update changes only vectors that hold the class
being ended. So M ∩ U = 0, the whole space is M ⊕ U, and the update is the projection onto U along M: determined. The
set of uv is the image of d(w₀), and d(w) differs from d(w₀) by a vector of M. ∎

**Example.** The square: either triangle of the diagonal can be the one that ends the class. The printed bars, a
degree and two lengths, are the same either way; only the pass's internal pairing of simplices depends on the order.

### M36. Theorem. The reduction on planes

For each live class c let A_c be the symmetric n × n bit matrix with A_c[a][b] = 1 exactly when c ∈ R[ab], and E the
matrix of earlier edges. For an arriving uv with a common neighbour, let h = R[uv] = d(w₀) after its first triangle.
Word by word,

    C = E[u] ∧ E[v],   F_c = C ∧ (A_c[u] ⊕ A_c[v] ⊕ h_c),

where h_c stands for all ones if c ∈ h and all zeros if not. The triangles with a nonempty bar are the ones of ⋁_c
F_c, and the bar at w is {c : F_c[w] = 1}. Ending j with bar b is: A_c ^= A_j for every c in b other than j, the same
for h, and then A_j is dropped.

**Proof.** F_c[w] is the coefficient of c in R[uw] + R[vw] + R[uv]. The update "R[s] += b if j ∈ R[s]" changes the
coefficient of c ∈ b at exactly the edges s that hold j: A_c ^= A_j. ∎ E cannot be read off the planes: tree edges,
and most others, hold no class.

**Status.** Keeping one cocycle for each live class is *known* (de Silva and Vejdemo-Johansson 2009, section 2.3; de
Silva, Morozov and Vejdemo-Johansson 2011, Algorithm 3), and Boissonnat, Dey and Maria (2013, section 3.2) link the
nonzero entries of each annotation row. A dense symmetric plane for each class, evaluated over all common neighbours
at once, one plane for each live class: *known*, holos, `scalar/small_h1.rs`, public since 16 December 2026, up to 64 vertices.

### M37. Theorem. Decide first, update once

All deaths of one edge can be decided on the rows F_c alone. Keep a bit matrix T with a row for each surviving and a
column for each old live class, the identity at the start. For a death of j with bar b: for every c in b other than j,
F_c ^= F_j, T_c ^= T_j, h_c ^= h_j; then drop row j. At the end, for each surviving c, A_c becomes the XOR of the old
A_a over a ∈ T_c. Every a ≠ c in T_c is a class ended at this edge, so the surviving planes can be updated in place.

**Proof.** By induction the column of F at w is T(d(w) + d(w₀)), and h = T d(w₀): the row operations multiply by the
update of M1. So every decision is the one M36 takes. In the end the old set R[s] becomes T R[s], which is the formula
for A_c. T fixes every surviving birth (M35), so T restricted to the survivors is the identity. ∎

**Cost.** A plane has n⌈n/64⌉ words: 0.5 MB at 2,000 points, 3.2 MB at 5,000, 512 MB at 64,000. Deciding reads about
2(1 + live)⌈n/64⌉ words an edge. M36 spends n⌈n/64⌉ word XORs at every death for each class of b but j; M37 spends as
many for each pair of a surviving c and an ended a with a ∈ T_c, and none when no class survives. Neither is always
the smaller.

### M38. Lemma. Changing between sets and planes

Between two edges, the sets R and the planes determine each other. A change there and back that gives exactly the same state must carry over: the
earlier edges; the components; the number, length and id of every live birth; the next number; and the record of every
edge with a nonempty set (the engine does with less, M62), **also when the class which that edge started has ended**. **Proof.** A_c[a][b] = 1 and c ∈
R[ab] are the same statement; the rest is what later steps read. ∎ **Example.** Edges 01, 12, 23, 03, 34, 04: 03
starts p, the class of 04 ends at once, and R[04] = {p}. Records kept only for live classes lose 04. No class is alive
exactly when every set is empty, because a live c has c ∈ R[c].

### M39. Remark. Higher degrees

The same transpose works in degree K, with A_c[σ][v] over (K−1)-simplices σ; the bar of s∪w is then φ_c(s) plus the
XOR of K + 1 entries. But a class then needs 8·C(n, K)·⌈n/64⌉ bytes: 64 MB a class for H2 at 1,000 points, 63 GB at
10,000. Correct, and of no use here beyond H1.

### M59. Corollary. One class alive: two flags decide an edge

Let p be the only live class of H1, A its plane, and uv an arriving edge with C = E[u] ∧ E[v] nonempty. Put T = C ∧ (A[u] ⊕
A[v]).

- T = ∅: nothing ends, and R[uv] = ∅.
- T = C: nothing ends, and R[uv] = {p}.
- Otherwise p ends at uv, and every set is empty.

**Proof.** T is the set of w in C with d(w) = {p}; for the others d(w) = ∅. By M34 the span M is generated by the sums
d(w) + d(w₀). In the first two cases all d are equal, so M = 0 and R[uv] = d(w₀) (M35). In the third M = {∅, {p}}: p
ends, and the projection of M35 sends every set to ∅. ∎

**Example.** The square 01, 12, 03, 23 at length 1: 23 starts p, and A holds 23 only. The diagonal 02 has C = {1, 3}, d(1)
= ∅ and d(3) = {p}, so p ends. In the pentagon 01, 12, 23, 34, 04, where 34 starts p, the edge 03 has C = {4} and d(4) =
{p}, so R[03] = {p}. Then 02 has C = {1, 3}, d(1) = ∅ and d(3) = {p}, and p ends.

**What fails without it.** *One class*: with p and q alive and d = {p}, {q}, one plane of "some class" sees T = C and ends
nothing, though q ends. *Both flags*: the square. *C nonempty*: for C = ∅ both T = ∅ and T = C hold; uv then joins two
components or starts a class. **Status.** A case of M34 to M36. The word T is *known*: holos, public since 16 December 2026, for every live class up to 64 vertices (`scalar/small_h1.rs`); for the column being reduced (`reduce/sweep.rs`) with the value c of uv itself added, which gives T if c = 0 and C without T if c = 1.

### M60. Theorem. One violated relation at a time

Let uv arrive with C nonempty, w₀ ∈ C and s = d(w₀). Go through the live classes in any fixed order. At class q:

- if some w ∈ C has d(w) and s differing at q, put b = s + d(w), end its youngest class j, replace A_k by A_k ⊕ A_j for every
  other k ∈ b, replace s by s + b if j ∈ s, drop j, and look at q again (at the next class if q = j);
- if not, pass q for good.

When every class is passed, put uv into A_k for each k ∈ s. The same classes end as in the full reduction, and the same sets
result. Each end costs one search that finds something, so at most as many as there are live classes.

**Proof.**
1. *A step is a step of the reduction.* After the first triangle R[uv] = d(w₀). Updates are linear (M1), so with the current
   planes and s the bar of uvw is d(w) + s = b, which is not 0. Ending j by b is M36.
2. *A passed class stays passed.* If q is passed, d(w) and s agree at q for every w ∈ C, so b does not hold q. The update by b
   changes the coordinate of q only if q ∈ b. So d(w) and s still agree at q afterwards.
3. *At the end* d(w) = s for every w ∈ C. The triangles never used have an empty bar, so processing them last changes nothing,
   and those used keep an empty bar (M3). All of this is one order of the star's triangles, and by M35 the order does not
   change the state. ∎

**Example.** p < q < r alive, and four common neighbours with d = {p, q}, {p}, {q, r}, {r}. Start with s = {p, q}. Class p: the
third has d without p, b = {p, q} + {q, r} = {p, r}, so r ends, and A_p takes A_r: now d = {p, q}, {p}, {p, q}, {p}, and s = {p, q}. Class p agrees
everywhere. Class q: the second has d = {p}, b = {q}, q ends, d = {p} four times, s = {p}. So uv holds p, and q and r have ended. By
M34, M is spanned by {q}, {p, r} and {p, q, r}, whose maxima are q and r.

**What fails without it.** *The update of the other planes*: above, an edge that held r would lose p (mutant `project`). *Passing only a class that
agrees everywhere*: three common neighbours with d = {p}, ∅, {p, q}, and the order q, p. The third ends q. A search that then skips the next class never
sees that the second disagrees on p, and p lives on (mutant `passed`). *The youngest class*: for b = {p, r}, ending p would keep the wrong birth.

**Status.** *Known*: holos, `scalar/small_h1.rs`, public since 16 December 2026, up to 64 vertices; M34 to M36 in another order. It takes the classes youngest first. For each class q that fails it takes a pair of its own, the lowest w of value 1 and the lowest of value 0, in place of w and w₀. The younger ones have then been passed, so they agree on that pair too, and the youngest class of b is q itself: q ends, and need not be looked at again. It replaces the search of all the F_c at once in M36, and needs no table of the
2^r values of d, which the first version of this idea had.

### M61. Lemma. Classes with no edge at either end

For each class keep a set ρ_c of rows that contains every a with A_c[a] ≠ 0: add u and v when uv enters A_c, and make ρ_k the
union of ρ_k and ρ_j when A_k becomes A_k ⊕ A_j. In M60 only the classes with u ∈ ρ_c or v ∈ ρ_c need a look. If there are none, one
common neighbour is enough: nothing ends and R[uv] = ∅.

**Proof.** If neither u nor v is in ρ_c, the rows A_c[u] and A_c[v] are 0, so no d(w) holds c, nor does s. Then no b holds c (step 2 above),
and A_c does not change in this star. The union holds every row of A_k ⊕ A_j that is not 0. ∎ ρ_c may be too large, which costs time
only, as in M58. **Example.** Two squares with no common vertex: the diagonal of one looks at one class. **What fails without it.** The union left out
(mutant `summary`): after A_p ^= A_r the edges that held r hold p, but their ends are not in ρ_p, and a later diagonal misses p.

### M62. Lemma. Back to sets, with new numbers

M38 keeps every number, so that a change there and back is the identity. Less is enough. Carry over the earlier edges, the components, the order
of the live births with their lengths and edges, and the two ends of every edge with a nonempty set. Then give the live classes 0, 1, … in the order of
their births, the other edges that hold a class the numbers after those, and later births the numbers after all of them. The later bars are the same.

**Proof.** The reduction uses the numbers to find the youngest class of a bar, so only the order of the live classes matters, and it is kept.
The pass also relies on a set holding no number above its owner's (the record of a class is read through its own edge). That holds for the edges of no class, whose
numbers are above all classes. It holds for the edge of a live class p, whose set is {p}: it starts as {p}, and an update by b with
youngest class j changes it only if j = p, which ends p. ∎ So the numbers in use never exceed the number of edges taken, however often the pass goes
back and forth. **Example.** The edges of M38: p alive with 03 and 04 holding it: 03 becomes 0 and 04 becomes 1. **What fails without it.** If
04 got 0 and 03 got 1 while p is still called 0, the birth read for p would be 04's.

Cut the edge order anywhere into bands. For one band let G⁻ be the graph before it, N its edges and G⁺ = G⁻ ∪ N. An edge of G⁻ is **active** if its set is not
empty when the band starts.

### M65. Lemma. An old empty witness fixes the edge's set

Let uv ∈ N and let w be joined to u and v in G⁻ with R[uw] = R[vw] = ∅ when the band starts. In every order of the band, uv joins no components, and from the end of
its star on R[uv] = ∅. **Proof.** u and v are connected through w. By M3 the two sets are still empty when uv arrives, so d(w) = ∅, and R[uv] is the image of d(w)
(M35). It stays empty by M3. ∎ The edge can still end classes through its other triangles: 24 in the example of M66 has the witness 1, and 34 there ends p though it has the witness 0. **Needed.** *An old witness*: one that comes in the same band may come later than uv (mutant `early` of M66). *Empty sets*: over 0-3-2 in
the square of M59 the diagonal 02 gets {p} from that triangle alone.

### M66. Theorem. The safe edges of a band can enter first, in any order

Let Z ⊆ N be the edges with a witness as in M65, and U = N ∖ Z. Call an edge of Z **safe** if no triangle of G⁺ on it has an active edge or an edge of U. Let I be the
safe edges and F = N ∖ I. Add I first, with empty sets and no reduction, then process F in its true order. Every bar of degree 0 and 1 of positive length is the one of the true
order, and after the band the sets agree on every edge.

**Proof.**
1. *Triangles on a safe edge.* Let t be a triangle of G⁺ with an edge in I. Its other edges are old and not active, so empty for good (M3), or in Z, so empty from the end of their
stars on (M65).
2. *A safe edge changes nothing.* When i ∈ I arrives, at whatever time, all its d(w) are ∅ by step 1. So nothing ends, R[i] = ∅, and no components join (M65).
3. *The edges of F meet the same relations.* Compare the true run with the changed one, edge by edge of F; suppose that before f = uv the sets agree on every edge the true run has, and that every edge only the changed run has is safe and holds the empty set (true at the start, by step 2). The changed run has all the earlier edges
of the true run, and perhaps safe edges that should come later. A common neighbour w that only the changed run sees has uw or vw in I. Then f lies in a triangle with a safe edge, so f ∉ U,
hence f ∈ Z, and it has an old witness w₀ with d(w₀) = ∅ in both runs. By step 1 d(w) = ∅ as well. The span of M34 is generated by the d(w) + d(w₀), and w adds ∅ to it: both runs
have the same span and the same image of d(w₀), so the same classes end and the same sets result. If there is no such w the common neighbours are the same. In both cases C is empty in one run
exactly when it is in the other, so f starts a class in both or in neither. Components agree by step 2.
4. The edges of F carry their true lengths. A class started and ended by one safe edge has length zero. ∎

**Example.** Points 0 = (0, 0), 1 = (1, 0), 2 = (1, 1), 3 = (0, 1), 4 = (½, 0). The edge 23 starts p at length 1. The band {24, 34}, both at √1.25: 24 has the empty witness 1 and 34 the empty witness 0, so U = ∅;
but the triangle 234 holds 23, which is active, so neither is safe. In order, 24 gets ∅; 34 sees d(0) = ∅ and d(2) = {p}, and p ends at √1.25. The next band {02, 13} has no class alive: both are safe, and
their lengths are never compared.
**Needed.** *The active edges*: without that rule p would live past √1.25 (mutant `active`). *The edges of U*: in the pentagon of M59 with 02 and 03 in one band, 02 is in Z and 03 is not, and the triangle 023 ends p (mutant
`unwitnessed`). *Witnesses in G⁻, not G⁺*: three points whose three edges share a band would all be safe, and two components would never join (mutant `early`).

### M67. Corollary. A cheaper test

An edge of Z is safe if neither end touches an active edge or an edge of U. **Proof.** Every other edge of a triangle on uv has u or v as an end. ∎ It is not necessary: in the example of M68 the edge 04 is safe by M66, but 0 is an end of 02. **Needed**: both parts are, by the examples of M66 (mutants `active` and `unwitnessed`).

### M68. Lemma. Marks from one scan

M67 asks which edges are in U, and that needs the set of every edge a witness lies over. On class planes only this is cheap: a set D₀ of vertices that contains both ends of every active edge, and whether u and v have a
common neighbour in G⁻ at all. Go once through the band, in any order, with D = D₀ at the start:

- both ends of uv in D: nothing to do;
- one end in D: put the other into D;
- neither in D: put both into D if u and v have no common neighbour in G⁻.

Let D₁ be D after the scan. Every edge of the band with no end in D₁ is safe, and M66 holds for the set I of these edges.

**Proof.**
1. *Unmarked ends touch no active edge.* D only grows, so u ∉ D means u ∉ D₀, and then R[uw] = ∅ for every old edge uw.
2. *With neither end in D, a common neighbour is a witness.* By 1 both its edges are empty. So then uv ∈ Z exactly when u and v have a common neighbour in G⁻.
3. *Both ends of an edge of U are in D₁.* Look at its visit. With both ends in D there is nothing to show, with one the rule adds the other, and with none there is no common neighbour by 2, so both are added. Marks stay.
4. An edge uv with no end in D₁ is therefore not in U, so it is in Z, and no active edge and no edge of U has u or v as an end. By M67 it is safe.
5. *Not all safe edges need go first.* The proof of M66 uses of I only that each of its edges is safe, so it holds for any set of safe edges. ∎

One scan is enough, since 3 is about the fixed set U and an edge visited once keeps its marks. The order of the scan can change how many edges are found, never a bar.

**Which D₀.** The union of the rows ρ_c of M61 over the live classes: if ab is active, some live c has A_c[a][b] = A_c[b][a] = 1, so a and b are in ρ_c. M61 keeps that when a class ends (ρ_k takes ρ_j), and going to planes marks both ends of every edge that holds a class, also of those whose own class has ended. ρ_c may be too large: that costs safe edges, not bars.

**Example.** Old edges 01, 12, 03, 14, 15 at length 1 and 23 at 1.1, which starts p, so D₀ = {2, 3}. The band is 02, 04, 45 at 1.2, 1.3, 1.4, all other pairs are 1.8 apart. Scanned as 45, 04, 02: 45 and 04 have the neighbour 1 and mark nothing, 02 has one end in D and marks 0. So 45 is safe, and
02 and 04 are kept (04 would be safe too). In order, 02 sees d(1) = ∅ and d(3) = {p}, and p ends at 1.2, with or without 45. Scanned as 02, 04, 45, the marks run along to 5 and nothing is found.

**Needed.** *D₀ holds both ends of every active edge*: the square 01, 12, 03, 23 with p at 23 and D₀ = {3} would take 02 as safe, and p would live on (mutant `rows`). *One marked end marks the other*: the pentagon 01, 12, 23, 04, 34 with p at 34, and the band 03, 02 in this order. 03 has the common neighbour 4, but d(4) = {p}. Without the rule 0
stays unmarked and 02 is taken as safe. In order, 03 gets {p}, and 02 ends p; with 02 first, 03 sees d(4) = {p} and d(2) = ∅ and ends p too early (mutant `oneend`). *No common neighbour marks both ends*: with the old path 01, 12, 23 the edge 03 starts a class that would be lost (mutant `unwitnessed`). *The marks after the
whole scan decide, not those at the visit*: in the pentagon, scanned 02 first, 02 is passed before 03 marks 0. *A common neighbour in G⁻, not in G⁺*: as in M66 (mutant `early`).

**What the engine does.** A band is a bucket of the slab. *On the sets* the edges with a nonempty set are taken out of the bit plane, so one intersection of two rows asks for a witness as in M65; then they are put back. The ends of the active edges and of the edges of U are marked (M67). *On class planes* D₀ comes from the rows ρ_c, the bit plane stays as it is, and the rule of M68
is followed. In both an edge with no marked end joins the graph unsorted; the others are sorted and reduced.
**Status.** The rule of M65, one edge at a time and in order, is *known* (RedZeD, section 3, Step 2). Koyama et al., section 6.1, is near: another short cut, by the lune alone, which never looks at the sets. M66 (edges of different lengths, unsorted), M67 and M68: no source found. M65 to M68 *derived here*; no claim of being first.

## 9. Distances, slots and a fixed degree

How lengths are computed and stored, and steps that change no result. M63 and M64 (float32, packed edges) and M69 to M73 (whole numbers) are built, and so is
M45 (the degree fixed at compile time). M41 and M42 (tiles of byte ranges and partial sums in double) and M43 and M44 (slot numbers for an H2 pass that
the general pass has replaced) are **proved but not built**; of M40 only the order of the sum is used. Arithmetic is in doubles, rounded to nearest, ties to even,
inputs finite.

### M40. Lemma. Any tiling of the pairs gives the same lengths, if each pair's sum is the same sum

The engine's squared length of a pair is q_d, with q₀ = 0 and q_{k+1} = add(q_k, a_k), where a_k is the rounded
difference on axis k and `add` (`PointDistances::addSquare`) is either rnd(q + a²), fused, or rnd(q + rnd(a²)), plain.
Compute many pairs interleaved, from copied coordinates. Each q_d comes out bit for bit the same if the copies are
exact, every pair has its own sum, the axes come in the same order, and the same form of `add` is used. The sign of
the difference does not matter.

**Proof.** Induction over the axes: equal q_k and equal |a_k| give equal q_{k+1}. Rounding to nearest, ties to even,
is symmetric about 0, so |rnd(a − b)| = |rnd(b − a)|. ∎

**Needed.** *Order*: the differences (1, 5·2⁻²⁹, 5·2⁻²⁹). Each small square is 25/64 of the last place of 1 and is
lost when added to 1 alone; added to each other first they are 50/64 of it, and the sum rounds up. So partial sums
over blocks of axes are not allowed. *Fused or plain*: the differences (5·2⁻²⁹, 1 + 2⁻²⁷) give two different sums. A
new loop must therefore be compiled to the same form as `addSquare`. **Status.** *Standard*. Packing itself is Goto
and van de Geijn's method for matrix products (section 4 there), where equality of bits is not discussed.

### M41. Theorem. One byte a pair is enough to skip it, never enough to accept it

The engine puts a length ℓ into bucket b(ℓ) = min(⌊rnd(ℓ s)⌋, 2047), for a scale s ≥ 0. Let the byte of a pair be
⌊b(ℓ)/8⌋. A slab that covers the buckets f, …, l−1, or part of one bucket, contains only pairs whose byte is between
⌊f/8⌋ and ⌊(l−1)/8⌋. So a pass over the slab may skip all other pairs, compute the rest exactly, and apply its exact
tests as before: same edges, and the same order after the slab's sort. If the byte was made with another scale,
compare it with the bytes of the slab's two end lengths at *that* scale.

**Proof.** Multiplying by s ≥ 0, rounding, taking the floor, the minimum with 2047, and dividing by 8 with floor all
keep ≤. So the byte is a nondecreasing function of ℓ, at any scale. Nothing in the slab is skipped; nothing outside
passes the exact tests; and the order is by (length, key), which no two pairs share. ∎

**Care.** Every byte value is in use, so a pair whose byte was never written must be computed. The check that all
lengths are finite must not be skipped with the pair. The upper byte is ⌊(l−1)/8⌋, not ⌊l/8⌋ exclusive: the slab [1,
2) would be lost. **Cost.** n(n−1)/2 bytes: 12.5 MB at 5,000 points, 50 MB at 10,000, 2 GB at 65,536. It saves one
exact computation for each skipped pair and pass, so it gives nothing without a pass after the one that writes the
bytes, or when all pairs share a few bytes. **Status.** Codes kept per *point* are known (Weber, Schek and Blott 1998,
section 4.1); a byte with the bucket of each element inside one sort: Sanders and Winkel (2004). The nearest is Column Sketches (Hentschel, Kester and Idreos 2018): one byte for each stored value, the exact value only where the byte does not decide. Codes per pair across the passes of one run: no source found.

### M42. Lemma. A partial sum is a lower bound, rounding included

In M40, 0 = q₀ ≤ q₁ ≤ … ≤ q_d for both forms of `add`. So a pass that keeps only pairs with q_d ≤ H may stop a pair as
soon as q_k > H. **Proof.** For r ≥ 0, q + r ≥ q, and rounding keeps ≤ and fixes the double q. ∎

**Care.** The test is strict: with length 5 allowed, the differences (3, 4) must survive. H is the largest square
whose root passes the length test (the engine's `getKeyRange`), not the square of the length. Only passes that need
nothing but "kept, and then its length" may stop: the count, the slabs, the splits. The radius pass needs row maxima.
A pair stopped early has not been checked for overflow. **Status.** *Known* (partial-distance search; Rakthanmanon et al. 2012, section 4.1.3).

### M43. Lemma. Eager lists can hold slot numbers

Let every active triangle own one slot that stores its set and its key, no slot having two owners. Let the lists at
its three edges hold its slot number, and let all three entries be removed, before the slot is reused, in the way the
present lists do it (last entry into the gap). Then every list entry leads to the set of the right triangle without a
lookup, and the lists have the same order as now. **Proof.** An entry exists only while its triangle is active, and
the slot has no other owner during that time. The operations on the lists are the present ones with another label. ∎

### M44. Theorem. Lazy inverse lists can hold slot numbers too, without a generation count

Let L[y] be a list of slot numbers for birth y, appended to whenever a set gains y. When a set loses y, or its slot is
freed, the entry stays and the list is marked **stale**. A freed slot holds the empty set until it is reused. To
collect the holders of y: read a list that is not stale as it is; in a stale one keep the slots whose *present* set
holds y, remove repeats, order them by the key of the present owner, and clear the mark. This gives exactly the active
triangles that hold y, each once, and in the order the present code (`InverseSets`) gives them.

**Proof.** A triangle holding y now gained it at some moment while it owned its slot, and that append is still in
L[y]; so it is found. A slot kept holds y in its present set, so it is not free and its present owner is a holder.
Repeats are removed. A list that is not stale has had only appends since it was exact, one for each new holder, so it
is exact and in order of arrival. The present code keeps keys instead of slots under the same rules. Both lists get
the same appends, the same marks and the same cleanings, so they have the same length and order. ∎

**The awkward case.** Triangle b in slot 1 holds y and is freed; triangle c gets slot 1 and also holds y. L[y] has
slot 1 twice, both pass the test, and both mean c. Which entry was b's does not matter, but removing repeats does:
over Z/2, updating c twice would undo the update. **Needed.** Without the mark, a list with left-over entries would be
read as it is. Sorting every list, stale or not, gives the right holders in another order, and then the
last-entry-into-the-gap erasures leave the lists at the edges in another order too.

**Then the run is the same.** Pivots are still chosen by birth keys, never by slots. With the same orders of edges,
siblings, lists and collected holders, every set operation is the same one, so all bars are. **Also needed.** The
seeds that `ActiveH2` copies out of the lists stay valid: in one triangle's loop the only new owner of a slot is the
triangle itself, at its first child, before any slot is freed.

**Bytes.** With P slots in the pool, A active triangles, a hash table of capacity H, M entries in all sets and J in
all inverse lists: now 24P + 16H + 48A + 8M + 8J, then 32P + 48A + 8M + 8J, with 64-bit slots; spare vector capacity
and the list of free slots, 8(P − A) in both, are left out. If P = A and the table is 35 to 70% full, that is 15 to 38
bytes a triangle less. After many triangles have died P stays large, and the gain is smaller. **Status.** *Standard*
technique, applied to the lazy lists of the pass.

### M63. Lemma. A matrix of 32-bit floats may stay one

Let w be the widening of a finite float32 to a double. A run that keeps the floats and applies w each time it reads a length reads the same doubles, and prints the same bars, as one that
stores w(x) for every length x at the start, if no new length is ever written back into the matrix.

**Proof.** Every float32, also a denormal one, is a double, so w rounds nothing: w(x) is the same double whenever it is taken. A run learns the lengths only by reading them.
Both runs read the same double at every place, so with the same slabs they take the same steps, by induction. A memory budget may plan other slabs, since the matrix is smaller; the edges still come in the
same order, and the reduction sees nothing else of the slabs, so the bars are the same. ∎ The order of the lengths is kept too, as w(x) < w(y) exactly when x < y.

**Example.** The float nearest to 0.1 is 0.100000001490116…; read twice it is twice that double, and so is the threshold, if that is this length. The *text* "0.1" is another double, below it: so the
threshold must not be read as a float, and an edge of that length is past the threshold 0.1 in both runs.

**What fails without it.** *Nothing written back*: with weights a length becomes max(l + ω_u + ω_v, 2ω_u, 2ω_v), which need not be a float. Take a square of sides 1 and diagonals 2, and a hub at distance 1 from each corner, with ω = 2⁻³⁰ at the hub
and 0 elsewhere. The square closes at 1, and the spokes fill it at 1 + 2⁻³⁰. Written back as floats the spokes are 1 long, and the bar [1, 1 + 2⁻³⁰) is lost (mutant `single`; the fixture is in `tests/differential.py`). So the engine makes a matrix of doubles when it applies weights. *Finite*: the reader refuses the other values, as before. **Status.** *Standard*.

**Bytes.** 4 a pair instead of 8: 2n(n − 1) bytes less, 190.7 MiB at n = 10,000.

### M64. Lemma. Eight bytes an edge

Let n ≤ 2¹⁶, and let every length be a finite IEEE 754 binary32 float d ≥ 0. Let b(d) be its 32 bits read as a whole number, with −0 replaced by +0. For an edge uv with u < v put

  W(uv) = b(d)·2³² + v·2¹⁶ + u.

Then W orders the edges as the filtration does (by length, then by the edge index C(v, 2) + u), and W gives back u, v and d as a number (a length −0 comes back as +0).

**Proof.** The three fields do not overlap, since u, v < 2¹⁶ and b(d) < 2³², so W gives them back and compares first by b(d), then by v, then by u. For floats d ≥ +0 the sign bit is 0, then come the exponent and the
fraction: a larger exponent is a larger float, and with equal exponents a larger fraction is; the largest subnormal lies below the smallest normal. So b(d) < b(d′) exactly when d < d′. For the rest: if v < v′ then C(v, 2) + u < C(v, 2) + v = C(v + 1, 2) ≤ C(v′, 2) + u′; and for equal v
the index compares u. ∎

**Example.** Length 1 has the bits 0x3F800000. The edges 12, 03 and 13 of length 1 give the low words 0x00020001, 0x00030000 and 0x00030001, in the order of their indices 2, 3 and 4.

**What fails without it.** *n ≤ 2¹⁶*: vertex 65,536 needs 17 bits; its edge with 0 would add 1 to b(d). *Float32 lengths*: 1 and 1 + 2⁻³⁰ would get the same bits, and the second edge could come first. *Finite*: a NaN has bits but no place in the order of lengths; +∞ alone would keep the order, as its bits lie above those of every finite length, but no length is infinite here. *d ≥ 0*: the bits of −1 are 0xBF800000, above those of +0, so an edge of length −1 would come after one of length 0. *+0 for −0*: the bits of −0 are 0x80000000,
above those of every finite length, so an edge of length −0 would come last (mutant `zero`). So a length −0 is printed as 0, the same number.

**Bytes.** 8 an edge instead of 16. With a limit of 2²⁴ edges a slab, the slab takes 128 MiB instead of 256. The class planes of M36 lie in the part of the slab already taken, which now has half the bytes. So they may also take 8 bytes for each edge of the slab from memory of their own. Let the slab be
reserved for C edges, the most any slab holds, and hold E ≤ C now, and let F be the bytes the sets gave back at the switch (M36). The words of the slab and of the planes outside it take at most 8C + 8E + F ≤ 16C + F bytes, and 16C + F is what the slab of pairs and the words of its planes could take. The bound counts these words only: the bit for each row of a plane, the records of the planes and the sets built again on the
way back lie outside it, as they did with pairs, so the peak of the program is measured, not bounded. On the way back to sets the planes outside move into the slab where it has room; one that finds none is held beside the sets built from it, as before this change. Under a `--memory` budget the 8 bytes an edge are not lent (no credit for packing); the planes still have the part of the slab already taken and the bytes F. **Status.** A float and an index in one word is *known* (Perseus, in the code after 6.1.0, commit `9f853f6`); with the two ends in place of the index, reading an edge back needs no
square root.

### M69. Lemma. From whole numbers to the true distance

Let a, b ∈ ℤᵈ and s > 0 with |x_k − a_k/s| ≤ e and |y_k − b_k/s| ≤ e on every axis, D = Σ(a_k − b_k)² and r = √D/s. Then |‖x − y‖ − r| ≤ E, with E = 2√d·e.
**Proof.** Put w = (a − b)/s. Every coordinate of (x − y) − w is at most 2e in size, so its norm is at most E; ‖w‖ = r, and the triangle inequality gives both sides. ∎ D is an integer, so its terms may be added in any order and any whole-number arithmetic that holds it.
**Example.** s = 1, a = (3, 4), b = 0, x = (3.125, 4.125), y = (−0.125, −0.125): r = 5, ‖x − y‖ = √28.625 ≈ 5.350, and E = √2/4 ≈ 0.354. **Needed**: both residuals, on every axis. d = 1, a = b = 0, x = 1/8, y = −1/8: the distance is 1/4, twice e (mutant `half`).

### M70. Lemma. From the true distance to the engine's length

Let ℓ be the engine's length: differences, squares and sums in double, axis after axis, fused or not, then a rounded root (M40). Let every nonzero exact result that is rounded on the way be a normal number, and nothing overflow. With u = 2⁻⁵³ and p = (d + 4)/2,
(1 − u)ᵖ ‖x − y‖ ≤ ℓ ≤ (1 + u)ᵖ ‖x − y‖. **Proof.** Each rounding multiplies by a factor in [1 − u, 1 + u], and exact zeros stay. The square of axis k carries the factor of its difference twice, at most one of its own, and one for each later sum; the first sum adds to 0 and is exact (fused:
its square has no factor of its own). That is at most d + 2 factors. All terms are ≥ 0, so the whole sum lies within (1 ± u)^{d+2} of the true one. The root halves the exponent and adds one factor. ∎
**A test for each coordinate.** x_k = 0 or 2⁻⁴⁵⁸ ≤ |x_k| ≤ 2⁵⁰⁰, for d ≤ 2¹⁶. Such numbers are multiples of 2⁻⁵¹⁰, so a nonzero difference is at least 2⁻⁵¹⁰ and its square at least 2⁻¹⁰²⁰; and the sums stay below 2¹⁰¹⁸. If every |x_k| ≤ 2¹⁵ any d ≤ 2²⁹ will do: the sums stay below 2⁶¹. ∎
**Example.** x = (3, 4, 0), y = 0: the sums are 9, 25, 25 and ℓ = 5. **Needed**: x = 2⁻⁶⁰⁰, y = 0 has the square 0 and ℓ = 0.

### M71. Theorem. A range in computed numbers

Let s be 1 or 255, D < 2³¹, d ≤ 2²⁹, the coordinates as in M70, M ≥ r for every pair, p = ⌈(d + 4)/2⌉, and let η be a double with

η ≥ (E + (p + 17/8)·u·M) / (1 − p·u).   (1)

Compute P = fl(fl(√D)·fl(1/s)), L = max(0, fl(P − η)) and H = fl(P + η). Then L ≤ ℓ ≤ H, and neither L nor H decreases when D grows.

**Proof.**
1. *The centre.* 2⁸ ≡ 1 mod 255, so 2⁶⁰ ≡ 16, and the double next to 1/255 is (2⁶⁰ − 16)/(255·2⁶⁰) = (1 − u/8)/255. The root and the product add a factor 1 ± u each. As (1 − u)²(1 − u/8) ≥ 1 − 17u/8 and (1 + u)²(1 − u/8) ≤ 1 + 17u/8, |P − r| ≤ (17/8)uM. For s = 1 this holds too.
2. *The length.* (1 − u)ᵖ ≥ 1 − pu and (1 + u)ᵖ ≤ 1/(1 − pu), so by M70 |ℓ − z| ≤ g·z with z = ‖x − y‖ and g = pu/(1 − pu); and z ≤ M + E by M69.
3. *Together.* |ℓ − P| ≤ g(M + E) + E + (17/8)uM = (E + puM)/(1 − pu) + (17/8)uM ≤ η.
4. *The ends cost nothing.* ℓ is a double. Rounding keeps order, so P − η ≤ ℓ ≤ P + η gives fl(P − η) ≤ fl(ℓ) = ℓ ≤ fl(P + η). And ℓ ≥ 0.
5. Every step from D to L and H keeps order, as η is one number for all pairs. ∎

**The numbers.** e: with f = fma(s, x_k, −a_k), one rounding of the exact s·x_k − a_k, the largest |f| moved up by one double and divided by s, rounded up; 0 if all f are 0, as a nonzero residual of such coordinates cannot round to 0. M: 2√d·max|a_k|/s, rounded up. (1) is computed with every step rounded up. For pixels with seven decimals E is 2.7·10⁻⁶ at d = 784, and the
rounding part a millionth of that.
**Whole numbers themselves.** If s = 1 and every residual is 0, all differences, squares and sums are integers below 2⁵³, so ℓ = fl(√D) exactly, and η = 0.
**Example.** x = (0.0039216, 0.0078431), y = 0, s = 255: a = (1, 2), D = 5, r = 0.008768894. The residuals are 3.1·10⁻⁸ and 3.7·10⁻⁸, so e = 4·10⁻⁸ will do and η = 1.132·10⁻⁷: the range is [0.008768781, 0.008769007], and ℓ = 0.008768875.
**Needed.** *The residuals* (mutant `noresidual`). *One η for all pairs*: with budgets 0 and 2 at the centres 1 and 2 the lower ends are 1 and 0. *The exact quotient*: x = fl(254/255) and y = 1 have no residual against the rounded quotients, but 1 − x is not fl(1/255).

### M72. Theorem. The enclosing radius from ranges

Let L_ij ≤ ℓ_ij ≤ H_ij, l_i = max_j L_ij, m_i = max_j ℓ_ij and R = min_i m_i. Go through the rows in any order with best = ∞; skip row i if l_i ≥ best, else let m be the largest ℓ_ij over the j with H_ij ≥ l_i and put best = min(best, m). At the end best = R, to the bit.
**Proof.** l_i ≤ m_i, so a skipped row cannot lower the minimum. In a row that is read, the j with L_ij = l_i has H_ij ≥ l_i, so it is measured, and its length is at least l_i; a j left out has ℓ_ij ≤ H_ij < l_i. So m = m_i. ∎ With L of M71, l_i = L(max_j D_ij), as L does not decrease: one whole number a point is enough.
**Example.** 0, 2, 5 on the line with ranges of ±0.1: l = (4.9, 2.9, 4.9). Go by rising l, as the engine does: row 1 comes first, measures only the pair 12 and gives 3; the other rows are skipped. In the order 0, 1, 2 row 0 would be read too.
**Needed.** *Equality in H_ij ≥ l_i*: two points with the range [1, 1] (mutant `strict`). *True lower ends*: 6 for the pair 12 makes the rows 1 and 2 skippable after row 0, and 5 results.

### M73. Theorem. Buckets from ranges

Let B be a map from lengths to bucket numbers that does not decrease, and t the threshold. Drop a pair with L > t. Put a pair with H ≤ t and B(L) = B(H) into that bucket. Measure every other pair and go by its ℓ. Then every bucket holds the pairs with ℓ ≤ t and B(ℓ) = its number, as if all had been measured; whole buckets in order are bands of M66; and with the edges
that M67 or M68 holds back measured and sorted by (ℓ, colex index), all bars of degree 0 and 1 of positive length, their printed ends and the Betti numbers at t are the same to the bit.
**Proof.** L > t gives ℓ > t, and H ≤ t gives ℓ ≤ t. B(L) ≤ B(ℓ) ≤ B(H), so equal ends give B(ℓ). If B(ℓ) < B(ℓ′) then ℓ < ℓ′, so equal lengths share a bucket and the buckets cut the order. The tests of M67 and M68 read the graph before the band, the sets and the ends of the band's edges, but no length in it. By M66 a safe edge ends no component and gives no bar of positive length, so its
length is never needed, and the others keep theirs. ∎ The engine's B is a rounded product with a scale, cut to a whole number and to the last bucket: each step keeps order.
**The histogram.** Counting and filling decide each pair by the same rule, so the counts are the sizes. If the histogram is made with another bound than t, its scale must be kept for the filling.
**Cells.** For whole numbers D in a run whose first and last member get the same answer (one bucket, or dropped), all get it, since L and H do not decrease. So one table of runs decides nearly every pair without a root.
**Example.** 0, 1, 2 and 10, 11, 12 on the line, t = 2.5, B(v) = ⌊v + 0.1⌋, ranges ±0.01. The four pairs of length 1 are in bucket 1, 02 and 35 in bucket 2, the rest is dropped. In bucket 2 both edges have an old witness and nothing is alive: safe, and never measured.
**Needed.** *Both ends in one bucket*: ℓ = 1.1 with the range [0.9, 1.2] and B = ⌊·⌋ (mutant `lower`). *Lengths of the edges held back*: 0 and 1 + 2⁻³⁰ with the whole numbers 0 and 1 join at 1 + 2⁻³⁰, not at 1 (mutant `centre`). *Degree 1*: at H2 a safe edge can end a class: in the octahedron the last three edges have witnesses, and the first of them fills the sphere.

**What the engine does.** A cloud of at least 16 coordinates, all within 2⁻¹²/s of whole numbers over s = 1 or 255, whose top degree is 1. The slab holds words (D, v, u) in buckets; `takeSafe` reads only v and u; what it holds back is measured and sorted.
**Status.** M69 to M73 *derived here*; bounds of this kind are standard error analysis, and bounds first with exact values where they matter is *known* (float filters: Melquiond and Pion 2007, Meyer and Pion 2008; Weber, Schek and Blott 1998, section 4). The whole, with the same bars to the bit: no source found.

### M45. Lemma. Fixing the degree when the code is compiled changes no step

Let the general pass (`ActiveHk`) run on the same edges once with its top degree K read from a variable, and once from
code compiled for that K. Both make the same births with the same keys, and the same set operations in the same order;
so the same bars with the same ends.

**Proof.** Induction over the steps of the walk, from the same empty start. Before a step let both have the same sets,
inverse lists, next key, earlier edges, projected plane, and the same simplex and candidates at every depth. Both then
take the lowest candidate that their masks leave; the masks read only the equal state. The vertices of the new simplex
are the same set, so any sorting gives the same ascending list, the same index and the same facet indices in the same
order. The tests (is the parent new, which facets hold a set) read equal state, so both take the same branch, use the
same key if it is a birth, and XOR the same sets in the same order. Below K both go one depth down. At K both run the
same two phases: first the children whose facets hold a set, in the same order, then the lowest child that is left;
each with its facets in the same order of deletion. The states stay equal. ∎

**What is fixed and what is not.** K fixes the depths (1 to K+1), the length of every array of one simplex (at most
K+2 vertices, K+3 partial sums) and the number of facets. The *sizes of the numbers* still depend on n: the largest
index is below C(n, min(K+1, ⌊n/2⌋)), and the keys number at most Σ_{d=1}^{K} C(n, d+1). The pass is used only if the
first is below 2⁶³ and the second at most 2⁶² (`ActiveHk<0>::fits`). At K = 8 and n = 10,000 the first fails, and the
run falls back to cohomology, which has index limits of its own. **Example.** K = 2 on the triangle 0, 1, 2 with edges 01, 02, 12 in this order: 12 gets key 0,
its one child is 120, whose facets have the indices 0, 1 and 2; no facet but the parent holds a set, so the new class
dies at once, in both forms. **Status.** *Standard*. Checked by running both on the same inputs.

## 10. What the code of the star and the mask relies on

### M46. Theorem. The sets of a star can be written while its link grows back

Let L be dismantled as in M18, but read it backwards: start with the full subcomplex L_0 on a and its neighbours in L,
then add w_1, w_2, …, each with a dominating vertex s_i among the vertices already there (s_i is a neighbour of w_i,
and every other neighbour of w_i already there is joined to s_i). Write g(ρ) = R[u∪ρ] ⊕ R[v∪ρ] for ρ in L, and ψ(τ)
for the set that M16 gives to uv∪τ with **the contraction of this schedule**: the folds w_i → s_i, the last first, and
then every other vertex of L_0 onto a. (Another schedule can give other sets, as valid: on an edge ab, folding onto a
puts g(ab) on b, folding onto b puts it on a.) Then, for the degrees up to K,

- ψ(∅) = g(w) for any vertex w of C;
- on L_0: ψ(τ) = g(a∪τ) if a ∉ τ, and ∅ if a ∈ τ;
- for τ = w_i∪τ′ with τ′ among the vertices already there: ψ(τ) = ∅ if s_i ∈ τ′, and otherwise **ψ(w_i∪τ′) =
  g(w_i∪s_i∪τ′) ⊕ ψ(s_i∪τ′)**.

**Proof.** At the removal of w_i exactly the vertices are left that were there when w_i was added, so the hypothesis
of M18 holds. Separate its first fold f: c = D + c′f, with c′ the contraction of what is left. If w_i ∉ τ, then Dτ = 0
and fτ = τ, so c(τ) = c′(τ): adding vertices never changes what was written. If w_i and s_i are both in τ, both terms
are 0. Otherwise Dτ = w_i∪s_i∪τ′, a simplex by domination, and fτ = s_i∪τ′. Apply g, which is linear, and
g(c′(s_i∪τ′)) = ψ(s_i∪τ′). On L_0, if a ∉ τ, the first fold that meets τ contributes a∪τ, and its image holds a. A
later fold w → a contributes nothing on a simplex that holds a, and its image holds a or is 0. So the sum is a∪τ, or 0
if a ∈ τ: M17. For ψ(∅): g is constant on the connected L (M9). ∎

**Example.** The path 0 — 1 — 2 — 3 with a = 1 and then w = 3, s = 2. If g(01) = {p}, g(12) = {q}, g(23) = {p, q},
then ψ(0) = {p}, ψ(1) = ∅, ψ(2) = {q}, and ψ(3) = {p, q} ⊕ {q} = {p}. The bar of uv23 is g(23) ⊕ ψ(2) ⊕ ψ(3) = ∅, as
it must be. **Needed.** On the path a — b — c — d, d must be added after c: the other way round c would have to be
dominated with d there, and b and d are not joined. **Status.** *Known in substance*, as M16: the rule of Bertrand and Najman
on these pairs.

### M47. Theorem. What has to be visited

Let P have a bit for at least every pair of vertices on an edge of an active simplex of degree 2 to K. All searches
below run over **simplices of L** in a fixed order of the vertices; P only narrows them. The nonempty ψ(τ) with 1 ≤
|τ| ≤ K−1 are all found, each once, by:

1. on L_0, the simplices τ that are cliques of P inside the neighbours of a whose vertices are joined in P to a and to
   u (if ua is in P) or to v (if va is);
2. for each w_i, with τ′ always among the neighbours of w_i that are already there, other than s_i: first the τ′ with
   ψ(s_i∪τ′) already written; then the cliques τ′ of P, the empty one included, found as in 1 with w_i and s_i fixed,
   leaving out those with ψ(s_i∪τ′) ≠ ∅.

**Proof.** 1: if ψ(τ) ≠ ∅, then R[u∪a∪τ] or R[v∪a∪τ] is nonempty, and all edges of that simplex are in P. 2: if
ψ(s_i∪τ′) ≠ ∅ the first search meets it, whatever g adds. If it is empty, g(w_i∪s_i∪τ′) is not, and the argument of 1
applies. The two cases exclude each other, a fixed order of the vertices gives each clique once, and every simplex
outside L_0 has one last added vertex. ∎

**Care.** A τ′ left out in the second search must not stop the search below it: ψ(s_i∪τ′) ≠ ∅ says nothing about
larger τ′. A missing bit of P loses a set (M12(b)); an extra one costs a lookup, as long as τ is checked to be a
simplex: on the path 0 — a — 1 an extra bit 01 must not give τ = {0, 1}. **Cost.** In a cone at most as many sets are
written as there are active simplices on the edges ua and va. The search itself can visit more: for K = 3, m active
triangles uax_i and all pairs x_ix_j, edges of L and in P for other reasons, give m(m+1)/2 visits.

### M48. Lemma. The mask as it is computed

For K ≥ 2 and a (K−1)-simplex s = (uv; w₁ > … ) let W be the union of the earlier neighbours of the siblings
*processed* so far, B that of the *listed* ones among them, and T a set of vertices of s holding at least every a such
that all edges inside s∖a are projected. With refused = B ∨ ⋁_{a∈T} ⋀_{b∈s∖a} P[b], the words

    N ∧ W ∧ ¬refused,   and for K ≥ 3 with uv clear   N ∧ W ∧ ¬(refused ∧ P[w_last]),

mask only identities. The flags T may be kept until a sibling is listed. The **word** may be used only up to its first
unmasked sibling, and is then computed again from the new W, B and P (M26).

**Proof.** The first is M24; the second is its union with M22 for the disjoint edges uv and w_last z. Fewer witnesses
and more refusals only mask less, so a masked sibling need not be a witness. It need not be in B either: its set is
empty, and stays so (M3). While the siblings of s are processed, only the sibling just finished can become a listed
simplex; deaths only take bits out of P. So without a listing the true T can only shrink. ∎ At K = 2 this is the rule
of the H2 pass. At K = 3 it masks whatever the earlier H3 pass masked from the same planes and witnesses, and on some inputs
more.

### M49. Theorem. Written stars, skipped stars, masks and the order of cofaces together

A run that writes stars by M46, skips guarded ones by M11, masks by M48, and takes the children of a top simplex in
any order has the bars of positive length and the surviving classes of the exhaustive reduction, if every set it
writes is stored and listed as M19 asks, every edge of an active simplex is projected, uv enters the graph after its
star, and births keep their order and lengths.

**Proof.** At every edge the state is an ordered annotation of the same complex with the same live births. Two of them
are related by a map that keeps the span of every prefix of births, so any later simplex order gives both the same
bars (M2); M11, M22 and M24 ask nothing else of the state they start from. The children y of a top simplex x have no
cofaces in the run and one length, and all their other facets come before x (M20). Let S_y be the sum of those facets
*before the first child*. A child later in the block reads the image of {x} ⊕ S_y under the updates so far, and
divides by it; so after all of them the sets are divided by the span of all {x} ⊕ S_y, which does not depend on the
order, and the births that end are the maxima of that span (the argument of M34). ∎ The pairs of simplices inside a
star, and which simplices hold sets, can differ. **Needed.** M16's link ab with g(ab) = {h}: if the set written on uvb
cannot be looked up, the boundary of uvab reads {h} and ends h wrongly.

### M50. Theorem. Part of a star can be written when its link does not fold up

Let H be the full subcomplex of L on a vertex set U ≠ ∅, and let H be dismantled to a vertex. Write the sets of uv∪τ
for all τ in H by M16, with the contraction of M18 (or grown as in M46). Then process only the simplices uv∪τ with τ
**not** inside U, every one after its facets. All bars are right.

**Proof.** X = A ∪ {uv∪τ : τ in H} is a complex: a facet of uv∪τ is old, or of the same form. The proofs of M15 and
M16 use only the cones u∪τ, v∪τ for τ in H and the contraction of H, so they hold for A ⊆ X, although X need not be a
flag complex. The other simplices of the star are then added one by one, with the length of uv, in an order that
respects faces. M1 makes each step right, and both orders have the same complex at the end of the length, so the bars
agree. ∎

**Example.** L = the square a, b, w, c. From a the neighbours b, c are reached; w is joined to both and dominated by
neither. Only uvw, uvwb and uvwc are left to process, out of 4 triangles and 4 tetrahedra. If all old sets are empty,
uvw starts an H2 class, uvwb ends it, and uvwc starts the H3 class that M7 predicts. (For K = 2 that birth is out of
range, but uvwc must still be processed: with other sets it can end an H2 class.) **How much is left:** for K = 2, all
triangles at the vertices outside U, and the tetrahedra that hold one. **Status.** The method, free pairs mixed with single
simplices, is Bertrand and Najman's (section 5); this statement on the link was not found. Not built.

### M51. Theorem. A link with one hole needs one reduction step

Let σ be a simplex of L of degree r ≥ 1 that is in no larger one, and let H = L∖{σ} have a contraction c. Write the
star over H by M16 and process the one simplex uv∪σ. Its bar is g(z) for z = σ + c(∂σ), which is a cycle: ∂z = ∂σ +
∂c(∂σ) = ∂σ + ∂σ = 0, as c(∂(∂σ)) = 0. All bars are right.

**Proof.** The simplices uv∪τ with τ in H form, with A, a complex X, and M16 applies to it. uv∪σ is the only other
one, and its facets are in X. Its bar is g(σ) ⊕ ⨁ ψ(ρ) over the facets ρ of σ, which is g(σ) ⊕ g(c(∂σ)). ∎ If g(z) ≠ ∅
an old class of degree r+1 ends (seen if r+1 ≤ K), if not a class of degree r+2 starts (kept if r+2 ≤ K); the link
alone does not say which. **Example.** The square 0, 1, 2, 3 without the edge 03 is a path; z is the whole square. On
the octahedron whose last edge is uv, this is how its H2 class ends, already at K = 2. **Status.** As M50
Not built: the certificate may cost more than it saves.

### M52. Lemma. The mask's tests, one after another

In the notation of M48, let A = N ∧ W ∧ ¬B, and let m(z) be the number of vertices b of s with zb not projected.

1. A child z in A with m(z) ≥ 2 is an identity, whatever T is. If T is all of s, these are exactly the children that
   the first word of M48 masks.
2. The exact T (all a such that every edge inside s∖a is projected) is the set of vertices that lie on *every*
   unprojected edge of s, and all of s if there is none. So it is all of s at K = 2, and otherwise either that or at
   most two vertices.
3. Try the tests in the order "uv and w_last z are disjoint and clear", (1), T, and stop as soon as the first child not
   yet certified is not in A. The run of certified children up to the first one that is not is the same as with every
   test evaluated **with the same T**. A T found at any moment while the children of s are processed may be used for
   all children of s after it, also when one of them was listed in between.
4. An s with one child needs no mask.

**Proof.** (1) A facet of s+z+y without a vertex a of s is (s∖a)+z+y, which holds the edges from z to s∖a. Of two missing ones at most one
goes with a, so no such facet is projected for any a, and M23 applies. If T = s and m(z) ≤ 1, take for a the vertex of
the missing edge, or any: all edges from z to s∖a are there, and M48 refuses z. (2) Every edge inside s∖a is projected
iff each unprojected edge of s contains a. Two different edges share at most one vertex, one edge has two. At K = 2, s
is the edge uv and s∖a has no edge. (3) The last two tests add only children in A, so once the first uncertified child
is not in A the run cannot grow; by (1) the test with T = s adds nothing to (1). A live
facet (s∖a)+z+y was live when the first child of s was processed: since then only children s+y' can have been listed,
which hold a, and an empty set stays empty (M3). So it was live at the moment T was found, its edges inside s∖a were projected then, and T
holds a. (This is why M48's rule, to find T again after a listing, is not needed; a mutant without it is never wrong.) Fewer masked children are always right (M26, M48).
(4) W is empty at a first child. ∎

**Example.** s = {u, v, 4} with uv, u4, v4 unprojected: the sets on all of them are {u, v}, then {u}, then ∅, so T = ∅.
For z with only 4z projected, m(z) = 2: no a takes away both uz and vz. **What fails without it.** Without W a first
child can be a class that lives on; without ¬B, M23's example; with m(z) = 1 and T = s, the facet without that vertex
may be live. A T = s kept after deaths masks less than a fresh one would: the statement compares equal T only.
**Status.** Elementary.

### M53. Lemma. Which births need a place in a table

Keys are given out in the order of the walk. Keep the pair (first key f_r of the edge r, r) only for the edges with a
key born there that is still alive when the star of r ends, in any degree. Then the length of a birth j looked up
*after* its star is that of the last pair with f ≤ j; inside its star it is the length of the edge being processed
(j ≥ f_r).

**Proof.** Keys only grow, so the keys of different edges are separate ranges in the order of the edges. A key looked up after its star
was alive at the star's end, as a deleted key never returns; so its edge has a pair, and no later pair starts at
or before j. ∎ **Example.** Edge 4 bears 7 and 8, and 8 lives on; edge 5 bears 9 and kills it. The pair (7, 4) is
enough. Looking up 9 later would give edge 4: that is why a key of the current star must not be looked up. Bars of
length zero are dropped by comparing lengths, not edges, as different edges can be equally long. **Status.** Elementary.

### M54. Lemma. Which facets and cofacets need a look

Let P hold every edge of every simplex of one dimension d that has a set (for d = 1, the edges with a set themselves).
For a simplex x let T(x) be the vertices that lie on every edge of x missing from P, and all of x if none is missing.

1. Let x = s+z have dimension d+1. A facet of x other than s can have a set only if it is x∖a with a in s and in T(x).
   So if two edges from z to s are missing, or T(x) has no vertex of s, only s needs a look.
2. Let x be a top simplex that was just born, P the plane of the top simplices with a set, and z a child of x. If
   x+z has a facet with a set other than x, it is x∖a+z with a in T(x) and bz in P for all b in x∖a. So if T(x) is
   empty no child has one.
3. A top simplex that is born and killed at once, with no other live facet in between, never needs its index.

**Proof.** (1) x∖a has a set, so all its edges are in P; every missing edge then contains a. Two missing edges from z
have only z in common, which is not in s. (2) The edges of x∖a+z are those of x∖a, so a is in T(x) as in (1), and the
bz. (3) Its set is the one key of its birth, kept at hand; its death takes the key away (M4), and nothing is stored. ∎

**Example.** x = 012, with 01 and 02 missing: T(x) = {0}. A child 3 is tried only if 13 and 23 are in P. **What fails
without it.** If P lacks the edge 13 of a live 123, the facet is missed and a bar is wrong; a P with more edges than
needed only costs time. In (3) a second live facet leaves a nonempty set on x, which must be stored. **Status.**
Elementary; the same argument as M23 and M52.

### M55. Lemma. Finding an apex of a link

Let C be a nonempty link and N[w] a vertex with its neighbours in C. The apexes of C, the a with N[a] = C, are the
intersection of N[w] over all w in C. The search "start with A = C; take the least a in A; if C has an x that is not in
N[a], keep in A only the neighbours of x, else stop with a" ends with an apex if there is one and with A empty if not, after at most
|C| steps.

**Proof.** a is in N[w] exactly if w is in N[a]; so a is in all of them exactly if N[a] = C. A always holds every apex:
an apex is a neighbour of x, or x itself, and x is none, as it misses a. Each step that does not stop removes a, which
is no neighbour of x. ∎ **Example.** On the path 0, 1, 2: 0 misses 2, so
only the neighbour of 2 is left, A = {1}, and 1 is an apex. **What fails without it.** In the intersection N[w] must hold w: with
neighbours only, the one vertex of a one-vertex link is lost. **Status.** Standard graph theory. A step costs two passes over the words of a row, and on a
link without an apex A is usually empty after a few, where counting every degree reads |C| rows.

### M56. Corollary of M11. At K = 2 with clear guards only connectivity counts

If no live triangle touches an edge uw or vw, the star changes nothing past its first triangle exactly when its link is
connected; a contraction need not be looked for. A test that says "connected" only if it is so may say "no" too often.

**Proof.** M11 at K = 2 asks for zero reduced homology of the link in degree 0 only. ∎ **Example.** A square without
diagonals: connected, not contractible, and still skipped at K = 2. At K = 3 it must not be: the hole gives a new class
(M7). **Status.** A case of M11; its guard and connected link, for one cocycle, are also in holos (see there); for degree 1, without guards, Pritam (2026, p. 16) also asks only whether the link is connected.

### M57. Theorem. Small planes for one star are enough

Let uv be the edge of rank x, C its common neighbours by edges of rank below x, c = |C|. Give the vertices of C the
places 0, …, c−1 in ascending order, and u, v the places c, c+1. Walk the star on planes over these c+2 places, where a
bit is set exactly if it is set in the n×n plane for the vertices the places stand for, and compute every colex index from
the vertices, not the places. For every K the pass then takes the same reduction steps in the same order as on the n×n
planes, up to masked identities, and gives the same bars.

**Proof.** The first candidates are C on both. A child's candidates are its parent's, cut with the earlier neighbours of
the new vertex z and with the vertices below z; places keep the order inside C, so both walks visit the same children in
the same order, and never leave C. The masks read planes only at pairs of vertices of the simplex and the candidates; the
tests of links, folds and written stars only at pairs in C ∪ {u, v}. So no bit outside the small planes decides anything.
All lookups and sums use the same indices. Only the word boundaries differ, so a mask may be computed at another moment;
it then certifies other identities (M26, M52), which change nothing but the count of masked simplices.

*The planes stay right.* Each live bit is also kept by the rank of its edge. When a star is opened its planes are read
from these, for the edges between its places. When an edge gains or loses its bit, the one by rank always changes, and the
one in the plane if both ends have a place. By induction the two agree all through the star. The edge uv has rank x: it
is not "before x", but its own set and its simplices can be marked during its star, and are seen at once and later. ∎

**Cost.** At most 4(c+2)⌈(c+2)/64⌉·8 bytes of planes, c ≤ min(deg u, deg v), and opening reads the rows of C, u and v
once, or searches a row that is much longer than the star, and clears the planes. **Example.** u = 3, v = 4, C = {2, 65}, 2 and 65 joined: the places are 2 → 0, 65 → 1, 3 → 2, 4 → 3. The child 2 of
65 was in another word and is now in the same one. **What fails without it.** With the places in another order, the first
triangle and all keys change. With indices from places, the triangle 2, 3, 4 gets the index of 0, 2, 3. With an edge of
rank above x let in, a triangle is made too early. Without the bit by rank, a later star does not see a live edge.
**Status.** Elementary: an induced subgraph and a map that keeps the order. A renumbered bit matrix of an edge's common neighbours is *known* for counting cliques (Almasri et al. 2022, sections 3.2 and 3.4; G2Miner 2022, Figure 7); flagser (section 3) has one matrix for the whole graph. In persistence, by rank and with live bits: no source found.

### M58. Lemma. A filter with false alarms only, and one look at each facet

Keep beside the table of live sets a bit array F, and give each key y a nonempty set h(y) of bits, fixed
from one rebuild to the next. Insert: set the bits h(y). Erase: do nothing. Now and then rebuild: clear F, choose h anew
if wished, and set h(y) for every live y. Then:

1. if some bit of h(y) is 0, y has no live set;
2. for a child c = x + z of the top simplex x, the sum β(c) of R[f] over the facets f of c, and whether a facet other than
   x is live, both come from at most one look-up of each facet in the sets as they are then, in any order, with x last.

**Proof.** (1) By induction over the operations, every live y has all of h(y) set. An insertion sets them, and no other
operation but a rebuild clears a bit. A rebuild sets them for every live key. So a bit at 0 means y is not live. (2) The
facets of c are distinct, as each lacks another vertex, and no set changes while they are looked up. The
sum is over Z/2, so the order of its terms does not matter, and a facet without a set adds 0. If x is fresh, its set {x} is not
stored: the bar is {x} + S with S the sum over the others, its youngest term is x, and R[x] = S is installed (M4). The facets other than x are
all seen before x, so whether one is live is known by then. If none is, β(c) is not needed now, and x is not looked up: c is
left for the second step, where the first such child, if x is still live, has the bar R[x] and kills a class. ∎

**Cost.** A bit at 1 proves nothing: the table is asked. With both bits of h(y) in one word, an absent key passes with probability about
the mean of p², p the part of a word's bits that are set, over the words: more than the square of the mean, as some words are
fuller than others. Each rebuild reads the whole table, so it is made only after more than half as many insertions as the table
had slots at the last one: constant time an insertion on average. **Example.** h(5) = {1, 3}, h(6) = {3, 4}, h(7) = {1, 4}. Insert 5 and 6: F = {1, 3, 4}. Then
7 passes though it is absent (a false alarm), and 8 with h(8) = {0, 3} is refused rightly. Erase 5: F keeps 1, so 7 and 5 still pass,
and the table says no. A rebuild leaves {3, 4}. **What fails without it.** If a rebuild leaves out a live key, or an erasure clears a bit
that two keys share (3 above, with 5), a live set is reported absent and the bar loses a term. If
"another facet is live" were read off the sum, two facets with the same set {a} would cancel and the child would look like
one without any. If sets were kept from one child to the next, a set emptied by the first child's death would count again.
**Status.** Known: Bloom filters (Bloom 1970), here blocked (Putze, Sanders and Singler; one word a key: Lang et al. 2019, section 3.1).

## 11. The checks

`python tests/theory.py 4000 1` takes about a minute. It draws 4,000 filtrations on 4 to 14 vertices with K = 1 to 6:
random orders, small grids with many ties, and cross-polytopes whose opposite edges come last. Bars are compared with
a plain column reduction by the rank of the edges that start and end them. The counts below are from that command;
seed 2 gives no failure either.

| Statement | Times checked, none wrong | Mutant that must fail, and does |
| --- | --- | --- |
| M1, the bars | 4,000 filtrations | — |
| M4(b) | 148,838 | — |
| M6, parts 3 and 4 | 32,115 and 32,196 | — |
| M7, the condition and the Betti numbers | 48,247 and 23,121 | `connected`: one degree less of the link |
| M11, K = 1 to 6 | 31,812 edges, 5 of them with a hole of degree K−1 in the link; on 527 others only a guard failed | `acyclic`: one degree less of the link; `guard`: no guard |
| M18, ∂c + c∂ = id on the whole link | 625,444 simplices | — |
| M16: every new boundary is zero at once; the final bars | 28,777 stars, 280 with a nonempty set in degree 2 or more; 4,000 filtrations | `install`: empty sets instead (both checks fail) |
| M22 | 66,654 | `witness`: any earlier sibling, joined or not |
| M23 | 66,154 | `row`: no obstruction row; `cover`: one facet left out; `witness` |
| M24, the formula against all covers | 148,838; it refuses 1,252 | — |
| M25 | 66,505 accepted, 351 of them refused by M24 | `witness`, `row` |
| M28 | 33,084; 888 ended a class of degree K | — |
| M33 to M37 | 38,989 edges, 4,996 with an old death, 356 with two or more | `rank`: vectors not shifted by d₀ (M34) |
| M59, the two flags and the set of the edge | 7,913 edges with one class alive, each | — |
| M60 and M61, every set and end after every edge | 68,785 edges; 420 end two classes or more, 8,489 leave a class out by M61 | `project`: the other planes not updated; `passed`: no second look at a class; `summary`: the rows not joined |
| M62, the set of a live class's own edge; the bars when the numbers are given anew between edges | 39,851; 4,000 filtrations, renumbered 6,208 times | `renumber`: later births not numbered after the rest |
| M40, the sign only | 8,000 sums; fused and plain differ on 277 of 4,000 pairs | — |
| M41, the byte ranges | 747 in a slab, 4,000 at another scale | — |
| M42, the rising sums, and a stop at the largest allowed square, in the test's own code | 8,000; the squared length as the limit would have lost 408 | — |
| M63: there and back, and the order, on finite floats ≥ 0 of any bits; a weighted length is kept | 8,000 pairs each; 5,383 of the weighted lengths are no float | `single`: they are taken to be |
| M64: the order of two words against that of the edges, and back; lengths of any bits, zeros of both signs, vertices near 2¹⁶ | 16,000 pairs | `zero`: −0 keeps its bits |
| M65 to M68, bars of degree 0 and 1 of runs that take the safe edges of a band first, with bands of random width | 12,162 bands; in 552 of them edges were safe while a class was alive, and in 56 by the marks of M68 | `active`: active edges forgotten; `unwitnessed`: edges with no empty witness forgotten; `early`: witnesses in G⁺; `rows` and `oneend`: the marks of M68 without one of its rules |
| M71, the range around the length the engine computes, in doubles, fused or not; its ends rise with the square | 36,907 pairs; the ends for the least and the greatest square of 4,000 clouds | `half` (M71): one residual in place of two; `noresidual` (M71): none |
| M72, the radius, to the bit | 4,000 clouds | `strict` (M72): the farthest pair not measured |
| M73, the bucket, the order and the length of every edge as from the lengths; the bars themselves are compared by `tests/differential.py` | 4,000 clouds; 25,659 pairs placed without their length | `lower` (M73): the bucket of the lower end; `centre` (M73): the middle of the range in place of the length |
| M74, the image of the homology against the pairs; the pairs of two reductions in different orders of adding | 4,000 filtrations, each | — |
| M75 to M78: another order of the ties; clearing; the pairs of cohomology; the numbers of simplices, back to the vertices, of cofacets, and that these grow with w | 4,000, each | — |
| M79, pairs without a reduction; emergent pairs | 34,493; 38,699 | `oldest`: any cofacet with s as its youngest facet |
| M80, which edges join and which start a class; the bars of degree 0 with births, the infinite one too | 33,897 edges; 4,000 filtrations | `elder`: the older component's bar ends |
| M81, cut after the enclosing radius, with weights; M82, the radius from a few rows | 4,000, each | `below` (M81): the edges as long as the radius left out |
| M83, the cover of the box; M84, bounds of cells for the computed length | 4,000; 39,697 pairs, 5,280 bounds attained | `piece` (M83): one box left out; `swapped` (M84): the lower bound summed from the last axis on; `spans` (M84): the greatest difference of two slices for the least |
| M85, bars with withheld edges | 4,000; an edge came back in 535 of them | `stay`: no edge comes back |
| M86, a dominated new vertex; a new edge whose link is a cone | 2,115; 584 | `dominated`: any vertex or edge with a nonempty link |
| M87, one hidden length, with degree 0; M88, two clusters at one length, and its maps between two lengths | 4,000; 3,773; 4,000 | `isolated` (M88): components without an edge counted |
| M44, the holders and their order | 79,902 collections, and two lists by hand; 4,496 cleanings removed repeats | `stale`: a loss leaves no mark |
| M46, against the contraction of M18 read at once; the same for a cone; the edge set from every common neighbour | 354,419 sets; 1,857,365; 66,945 | — |
| M52: part 2; an older T holds the newer one; part 3, the runs | 4,000 of each, on random planes (K = 2 to 6, up to 8 children) | `flags`: one end of a missing edge only; `missing`: one missing edge is taken to be enough |
| M55: the set of apexes; what the search finds; its steps | 4,000 graphs each, on 1 to 9 vertices | `apex`: the neighbours of x are dropped instead of kept |
| M50 and M51, the final bars | 4,000 filtrations; 7,103 links folded up in part, 390 without one edge | `part` (M50): the triangles that are left are not processed; `hole` (M51): the last tetrahedron is not |

**What the numbers do not say.**

- M1 compares the bars, not parts 1 to 3, and not pairs inside one star; the reducer and the reference share the
  routine that lists cliques.
- For M16, few of the stars (the number in the table) had something other than empty sets to write in degree 2 or
  more.
- For M51 only a missing edge is tried (r = 1), not larger simplices. For M50 the search for folds also stops at
  random, so some of its links would have folded up whole.
- Ties are broken by rank before the comparison, so the tests see every rank as its own length.
- M35 tries all orders of up to three triangles, and four random ones beyond.
- For M40 only the sign of the difference is tried, not pairs computed in tiles; for M41 not the edges of a slab that
  shares a bucket with its neighbour. The engine uses neither, so no other test covers these two cases.
- **No direct check**: M2, M8, M12, M21's list of minimal covers, M27, M29, M30, M32, M39, M43, M45, M47, M49
  (proofs only; M8, M12 and M32 are constructions).
- **Checked in the engine instead**, for the masks and guards it has now: M11, M13 and M26 for H2 and H3 by its shadow
  builds, which process what would be skipped and stop if it matters, on whole graphs; M14 by the builds that withhold
  edges (`ph_cli_check`, `ph_cli_check_sparse`), by their bars only; M31 by `tests/differential.py`, which compares
  runs with and without the cutoff on clouds. The general forms of M11, M16 to M19, M46 and M47 by
  `ph_cli_check_general_stars`, which checks every new boundary and every list after a star; M47's "Care" has no test that
  reaches it. M36, M38 and M59 to M62 are run by `ph_cli_check_planes` and `ph_cli_check_planes_few` at every H1 edge where the planes may be used: earlier edges in the bit plane, room, and a free plane for each live class; the others go through the sets. M65 to M68 are run on edges of 8 bytes by `ph_cli_check_bands`, `ph_cli_check_planes` and `ph_cli_check_planes_few`, which ask in every band. Of M48 the two parts are tried (M22 to M24); the joined word and the flags are tried in the engine, by the shadow builds. M53 and M54 are proofs, and tried by the engine's tests. M56 is a case of M11. M58 is a proof; the checked builds ask the table at every look-up whether the filter was right. M57 is a proof, and tried by the row builds, whose bars
  and numbers of skipped stars are compared with those on planes.

## 12. Sources, and how they were read

Where a row does not say otherwise, the full text was examined for the statements cited, and quotations were searched for in it. A
row that says *in part* rests on the sections named, *from memory* on no reading for this file, and *not read* on what others say of the paper.
`docs/reference.md` puts these works beside the engine.

| Paper | Used for |
| --- | --- |
| Busaryev, Cabello, Chen, Dey and Wang, *Annotating Simplices with a Homology Basis and Its Applications*, arXiv:1107.3793, 2012 | M1: annotations (Definition 4.1, Theorem 6.2) |
| Boissonnat, Dey and Maria, *The compressed annotation matrix*, arXiv:1304.6813, 2013; Algorithmica 73, 2015 | M1, M36: the persistent update, rows and columns as lists (sections 2, 3.2) |
| Bertrand and Najman, *Morse frames*, arXiv:2402.02874, 2024; Rubio and Sergeraert, arXiv:1208.3816 (part); Kozlov, arXiv:cs/0504090 | M15 to M17, M46, M50, M51 |
| Adamaszek, arXiv:1106.6250, 2012; Pritam, arXiv:2609.28160, 2026; Boulet, Fieux and Jouve, arXiv:0809.1751, 2010 | M5, M6, M18, M56, M85 |
| Virk, arXiv:1711.05111, 2018; Attali, Lieutier and Salinas, *Vietoris-Rips complexes also provide topologically correct reconstructions of sampled shapes*, 2013 (both nearly in full) | M31 |
| Nagel and Reiner, arXiv:0712.2537; Barmak, arXiv:1007.0418; Chowdhury and Mémoli, arXiv:1608.05432; Mutapcic and Boyd 2009; Har-Peled and Mendel, arXiv:cs/0409057 (all in part) | M82, M87, M88 |
| Further works, with their relation to the engine | `docs/reference.md` |
| Dey, Fan and Wang, *Computing Topological Persistence for Simplicial Maps*, arXiv:1208.5018, 2014 | M2, M16: annotation transfer (Propositions 4.4, 4.5, 5.2, 5.3) |
| González-Díaz, Medrano, Sánchez-Peláez and Real, *Simplicial Perturbation Techniques and Effective Homology*, CASC 2006, LNCS 4194, 166–177; González-Díaz, Ion, Jiménez and Poyatos, *Incremental-Decremental Algorithm for Computing AT-Models and Persistent Homology*, CAIP 2011, LNCS 6854, 286–293; González-Díaz et al., *Integral Operators for Computing Homology Generators at Any Dimension*, CIARP 2008, LNCS 5197, 356–363 | M16: the same device for single simplices and edge contractions; all three read in full |
| Dey and Wang, *Computational Topology for Data Analysis*, 2021 | M16: Proposition 4.8 only, section 4.2.4 |
| de Silva and Vejdemo-Johansson, *Persistent Cohomology and Circular Coordinates*, arXiv:0905.4887, 2009 | M36: a list of live cocycles (section 2.3) |
| de Silva, Morozov and Vejdemo-Johansson, *Dualities in Persistent (Co)Homology*, arXiv:1107.5665, 2011 | M77: the pairs of homology and cohomology; M36: the same as Algorithm 3 |
| Kapulkin and Kershaw, *RedZeD*, arXiv:2606.06310, 2026 | M1, M19: exhaustive reduction and active enumeration (Algorithm 2, Proposition 3.2) |
| Bauer, *Ripser*, arXiv:1908.02518, 2021 | M20, M79: apparent pairs (Definition 3.2, Lemma 3.3, Proposition 3.9); M74, M76, M78, M81: reduction, clearing, simplex numbers, the enclosing radius (sections 3 and 4) |
| Boissonnat and Pritam, *Edge Collapse and Persistence of Flag Complexes*, SoCG 2020 | M6, M85: dominated edges (section 3, Theorem 8) |
| Glisse and Pritam, *Swap, Shift and Trim to Edge Collapse a Filtration*, arXiv:2203.07022, 2022 | M6: moving dominated edges (Lemmas 1 to 3) |
| Barmak and Minian, *Strong homotopy types, nerves and collapses*, arXiv:0907.2954, 2009 | M18, M86: strong collapse (Definition 2.1, Proposition 2.9) |
| Mischaikow and Nanda, *Morse Theory for Filtrations and Efficient Computation of Persistent Homology*, Discrete Comput. Geom. 50, 2013 | compared with M2 and M15: filtered chain equivalences (Proposition 3.4) |
| Smith and Kurlin, *Generic families of finite metric spaces with identical or trivial 1-dimensional persistence*, arXiv:2202.00577, 2024 | M7 at K = 1 (Proposition 3.1) |
| Koyama, Mémoli, Robins and Turner, *Computation of degree-1 persistent homology on larger point-clouds using the Reduced Vietoris-Rips filtration*, arXiv:2307.16333, 2026 | compared with M9 and M33: one triangle for each component of a lune (Theorem 4.1; Theorem A.5 for higher degrees) |
| Koyama, Robins and Turner, *The distilled Vietoris-Rips filtration for persistent homology and a new memory-efficient algorithm*, arXiv:2412.07805, 2024 | compared with M27; nothing used |
| Goto and van de Geijn, *Anatomy of High-Performance Matrix Multiplication*, ACM Trans. Math. Softw.; Weber, Schek and Blott, *A Quantitative Analysis and Performance Study for Similarity-Search Methods in High-Dimensional Spaces*, VLDB 1998 | compared with M40 and M41 |
| Lütgehetmann, Govc, Smith and Levi, *Computing persistent homology of directed flag complexes*, arXiv:1906.10458 | M57: compared with, section 3 |
| Putze, Sanders and Singler, *Cache-, Hash- and Space-Efficient Bloom Filters*, WEA 2007, LNCS 4525, 108–121; ACM J. Exp. Algorithmics 14, 2009 | M58: filters kept in one cache line; **not read**, no copy was available |
| Chen and Kerber, *Persistent Homology Computation with a Twist*, EuroCG 2011; Edelsbrunner, Letscher and Zomorodian 2002; Zomorodian and Carlsson 2005; Cohen-Steiner, Edelsbrunner and Morozov 2006; Kruskal 1956 | M74, M76, M80; **from memory**, not read for this file. The proofs here do not lean on them |
| **Dragan, Habib and Viennot, arXiv:1803.04660v1, 2018; with Ducoffe, version 5, 2026** (each in part) | **M82: the same algorithm** |
| holos 0.10.0, commit `1c10a72`, github.com/t0rsion/holos, 2026 (code; no paper found) | M7; the guard G₂ of M11 and M56 with a connected link, for one cocycle carried on by zero; M27 at K = 1, M36, M59, **M60**, M82; M83 with corners of the box allowed |
| Takes and Kosters 2013; Borassi et al. 2015 | M82: bounds on eccentricities in graphs, compared with |
| Bentley 1975 | M84: cells of points, compared with |
| Hatcher, *Algebraic Topology*, 2002; Jung, 1901 | M5, M6, M31; **from memory**, not read for this file |

## 13. The foundations: what every pass rests on

Sections 1 to 10 take for granted that a reduction gives the bars, that a run may stop at the enclosing radius, and more of that kind. Here these statements stand with their proofs. Most are textbook or published; they are proved again in this file's notation, because the engine leans on their exact form: ties, rounded lengths, thresholds that count. Read this section first if persistence is new to you, then section 1.

**Notation.** The simplices are numbered 1, …, m so that faces come before cofaces and shorter simplices before longer ones; K_a holds the first a. D is the m × m boundary matrix over Z/2: column j has a one in row i when i is a facet of j. The **pivot** of a nonzero column is its greatest row with a one. A **reduction** adds columns to later columns until no two nonzero columns have the same pivot. Z_p, B_p and C_p are cycles, boundaries and chains of degree p.

### M74. Theorem. A reduction gives the bars

(a) The set of pairs (pivot of column j, j) is the same for every reduction. (b) For a ≤ b the image of H_p(K_a) → H_p(K_b) has as many dimensions as there are p-simplices i ≤ a whose reduced column is zero and that are not the pivot of a column j ≤ b. So the class born at i lives until j if (i, j) is a pair, and for ever if i is in none.

**Proof.** (a) Let ρ(i, j) be the rank of the part of the matrix in the rows ≥ i and the columns ≤ j. Adding a column to a later one does not change ρ. In a reduced matrix the columns ≤ j with pivot ≥ i stay nonzero in those rows and have distinct pivots, so they are independent; the others vanish there. So ρ(i, j) counts the pairs (i′, j′) with i′ ≥ i and j′ ≤ j, and (i, j) is a pair exactly when ρ(i, j) − ρ(i+1, j) − ρ(i, j−1) + ρ(i+1, j−1) = 1, which speaks of D only.
(b) Z_p(K_a) has one dimension for each p-simplex ≤ a with a zero reduced column, by rank and nullity. B_p(K_b) is spanned by the nonzero reduced columns j ≤ b of degree p+1. A sum of some of them has the greatest of their pivots as its youngest simplex, so it lies in C_p(K_a) exactly when all those pivots are ≤ a, and then the columns lie there themselves. So B_p(K_b) ∩ Z_p(K_a) has one dimension for each pair (i, j) with i ≤ a, j ≤ b and i of degree p, and each such i has a zero column (M76). The image is Z_p(K_a) / (B_p(K_b) ∩ Z_p(K_a)). ∎

**Example.** Vertices 0, 1, 2, edges 01, 12, 02, triangle 012. Column 01 has pivot 1 and 12 has pivot 2; 02 + 12 + 01 = 0; the triangle has pivot 02. Pairs (1, 01), (2, 12), (02, 012); vertex 0 lives for ever. **Needed.** *Only later columns*: adding 12 to 01 gives 01 the pivot 2 and pairs vertex 2 with the edge 01, which does not contain it. **Status.** *Known*: Edelsbrunner, Letscher and Zomorodian (2002), Zomorodian and Carlsson (2005), and for (a) Cohen-Steiner, Edelsbrunner and Morozov (2006); from memory, not read for this file. Bauer (2021), section 3, gives the same with proofs.

### M75. Lemma. The order among equal lengths changes no bar of positive length

Let two numberings both refine the same lengths. For x < y the number of bars [x, y) is the same, and so is the number of infinite bars born at x.
**Proof.** Write K(x) for the complex of all simplices up to length x, x⁻ for the length before x, and β(x, y) for the dimension of the image of H_p(K(x)) → H_p(K(y)). None of these depends on the numbering. By M74 (b), β(x, y) counts the bars born by x that are alive after y, so those born exactly at x that end exactly at y number β(x, y⁻) − β(x⁻, y⁻) − β(x, y) + β(x⁻, y); with y the greatest length, β(x, y) − β(x⁻, y) counts the infinite ones. ∎
**Example.** The square 0123 with sides 1 and diagonals √2. The fourth side starts a class. At √2 take the order 02, 012, 023, 13, 013, 123, 0123: 02 starts a class and 012 ends it, 023 ends the class of the square, 13 starts a class and 013 ends it, 123 starts one of degree 2 and 0123 ends it. With 13, 013, 123 before 02 it is 123 that ends the square's class. The one bar of degree 1 is [1, √2) both ways. **Needed.** *Positive length*: which simplices are paired inside one length does change. Only their number is fixed, for each degree k and length x. Every k-simplex of length x starts or ends one bar: take off those that start a finite bar of positive length, those that start an infinite one, those that end a bar of degree k − 1 of positive length, and as many as there are pairs of length 0 in degree k − 1; what is left is the number of pairs of length 0 in degree k. From degree 1 up the fast engine records no bar of length 0. In degree 0 it records every merge, so equal points give bars [0, 0) in `all_intervals`, and the oracle (`--engine boundary`) writes those of every degree there. `useful_intervals` leaves out all bars of length up to 10⁻⁶. **Status.** *Standard.*

### M76. Lemma. Clearing

(a) If i is a pivot, column i reduces to zero. (b) If the reduced column j is not zero, j is no pivot. So in a run from the top degree down, the column of every pivot met may be skipped.
**Proof.** (a) Let c be the reduced column with pivot i. It is a sum of boundaries, so ∂c = 0, and i is its youngest simplex: column i of D is the sum of the columns of the older simplices of c. So the first i columns have the rank of the first i − 1, and the reduced column i adds nothing to it. The nonzero reduced columns are independent, so it is zero. (b) is (a) read backwards. ∎
**Example.** In M74 the triangle has the pivot 02, so column 02 need not be reduced. **Needed.** *∂∂ = 0*: for the matrix with the rows of column 3 at 2 and of column 2 at 1, which is no boundary matrix, 2 is a pivot and its column is not zero. **Status.** *Known*: Chen and Kerber (2011), from memory; Bauer (2021), section 3.2.

### M77. Theorem. Cohomology gives the same pairs

Let D* be D turned over: D*[r, c] = D[m+1−c, m+1−r]. If (i, j) is a pair of D, then (m+1−j, m+1−i) is one of D*, and these are all. **Proof.** The part of D* in the rows ≥ m+1−j and the columns ≤ m+1−i is, turned over, the part of D in the rows ≥ i and the columns ≤ j. So both have the same rank, and by the formula in M74 (a) the pairs correspond. ∎
Column m+1−i of D* lists the cofacets of i, the oldest cofacet being the pivot. M76 holds for D* too (the coboundary squares to zero), so there clearing runs from the lowest degree up: a simplex that ended a class one degree lower is skipped. **Why it pays.** In degree k the simplices that have a column are those that start classes of degree k; without clearing all k-simplices would. The columns of the top degree K+1, by far the most, are never built.
**Example.** M74's complex: the coboundary of 01 is {012}, of 12 {012} and of 02 {012}. In the turned order 02 comes first and takes 012; then 12 + 02 = 0 and 01 + 02 = 0. The pairs are those of M74. **Status.** *Known*: de Silva, Morozov and Vejdemo-Johansson (2011).

### M78. Lemma. Numbers for simplices

For v_k > … > v_0 ≥ 0 put N(v) = Σ C(v_i, i+1). On the (k+1)-subsets of {0, …, n−1} N is a bijection onto {0, …, C(n, k+1) − 1}, and it orders them by v_k, then v_{k−1}, and so on (*colex*). The top vertex is the greatest v with C(v, k+1) ≤ N.
**Proof.** By induction on k. C(v, k+1) subsets have all their vertices below v, so those with top vertex v take, by induction for the rest, the numbers from C(v, k+1) to C(v, k+1) + C(v, k) − 1 = C(v+1, k+1) − 1. These runs follow each other without a gap. ∎
**A cofacet's number.** Put w between v_{j+1} and v_j; j = −1 when w is below all vertices, j = k when it is above all. The vertices above get an index one higher, those below keep theirs: N = Σ_{i>j} C(v_i, i+2) + C(w, j+2) + Σ_{i≤j} C(v_i, i+1), an empty sum being 0. Two running sums give all cofacets in turn. *It grows with w*: of s∪w and s∪w′ with w < w′ the greatest vertex that is in only one is w′. **Example.** {4, 2, 1} has C(4,3) + C(2,2) + C(1,1) = 4 + 1 + 1 = 6; {4, 3, 2, 1} has C(4,4) + C(3,3) + C(2,2) + C(1,1) = 4. The lemma is about whole numbers of any size. **In the engine** they are 64-bit, so the greatest number it forms must stay below 2⁶³: that of a cofacet, up to C(n, k+2) − 1 and not C(n, k+1) − 1. `BinomialTable` refuses a run when the greatest binomial of its table, C(n, min(k′, ⌊n/2⌋)) with k′ its last column, does not fit. **Status.** *Standard*; Bauer (2021), section 4.

### M79. Lemma. Pairs that need no reduction

Let s be the youngest facet of t, and t the oldest cofacet of s. Then (s, t) is a pair. **Proof.** Column t has the pivot s. No column before t has a one in row s, so no sum of them has, and no earlier reduced column has the pivot s. So column t is reduced as it stands. ∎
**Emergent pairs.** Let t be the oldest cofacet of s. In D* the column of s has the pivot t as it stands. If no earlier column of D* ended with the pivot t, then (s, t) is a pair, and the rest of the column need not be written down; if one did, the reduction goes on with the whole column. An apparent pair counts as such a column although it was never built, so the engine asks both its table of pivots and whether the youngest facet of t is another simplex paired with t in this way.
**Finding t without the whole column.** No cofacet is shorter than s, and here equal lengths of one degree are ordered by their numbers. The scan adds the vertices in rising order, so the numbers rise (M78). So the first cofacet as long as s is the oldest of all, and the scan can stop there. *That order is needed*: in a regular tetrahedron both cofacets of an edge have its length, and a scan in another order may meet the younger first.
**Example.** In a triangle with sides 1, 2, 3 the longest side and the triangle are such a pair. **Needed.** *Oldest*: on 0, 1, 2, 3 let 02 be the youngest edge and 012 come before 023. Both triangles have the youngest facet 02, but only 012 is its oldest cofacet; 023 + 012 has another pivot. **Status.** *Known*: Bauer (2021), Definition 3.2 and Lemma 3.3.

### M80. Theorem. Components, the tree, and the births of degree 1

Let every vertex v have a birth b(v), and every edge a length no less than the births of its ends. When uv arrives in order:

- if u and v lie in different components, the bar of the component whose oldest vertex is younger ends at uv;
- otherwise uv starts a class of degree 1.

So with m edges, n vertices and c components at the end, n − c edges end a bar of degree 0 (the edges of a minimum spanning forest) and m − n + c start one of degree 1.
**Proof.** ∂(uv) = u + v is a boundary of earlier edges exactly when a path of them joins u and v. If none does, by M1 at degree 0 the class that ends is the youngest birth in φ(u + v), and φ(u) is the oldest vertex of u's component: φ is constant on components, and each component keeps the number of its oldest vertex, by induction. If a path does, uv closes a cycle, and M1 starts a class. The edges of the first kind are those Kruskal's algorithm takes; each lowers the number of components by one. ∎
**Example.** The points 0, 1, 3 on a line: 01 ends a bar at 1, 12 one at 2, and 02 starts a class at 3, which the triangle ends at 3. **Needed.** *The older one stays*: with births 0 and 5 and an edge at 7 the bars are [0, ∞) and [5, 7), not [0, 7) and [5, ∞). **Status.** *Known*: the elder rule; Kruskal (1956), from memory.

### M81. Theorem. Nothing happens after the enclosing radius

Put R = min_x max_y ℓ(x, y), where ℓ(x, x) is the birth of x (0 without weights) and ℓ(x, y) is no less than the births of x and y. For every r ≥ R the complex K(r) of all simplices up to r is a cone. So every bar of positive length and degree ≥ 1 ends by R, one bar of degree 0 is infinite and all others of that degree end by R, and the bars of positive length of the filtration cut off after R (every edge with ℓ ≤ R kept) are those of the whole.
**Proof.** Let x reach R. Every y is born by R and joined to x. If σ is a simplex of K(r), all edges of σ∪x are there, so σ∪x is one: a cone, whose reduced homology is zero (send σ without x to σ∪x). So β(a, b) = 0 for b ≥ R in degree ≥ 1, whatever a ≤ b: the map ends in the homology of a cone. By M75's formula no bar of positive length and degree ≥ 1, born before R or after, is alive at R or later; pairs of length 0 there may be later, as 02 and 012 at 3 in the example. In degree 0 all vertices are born by R and K(R) is connected, so no edge after R joins anything: one bar is infinite, and every other, of length 0 or not, has ended by R. ∎
**Any numbers will do.** The proof never uses the triangle inequality, so it holds for the lengths as computed, with their rounding, and for any symmetric matrix. **Example.** 0, 1, 3 on a line: the rows have the greatest lengths 3, 2, 3, so R = 2, and 02 at 3 is not needed. **Needed.** *Equality*: with edges below R only, the points 0 and 1 stay two components. **Status.** *Known*: Bauer (2021), section 4; here with births.

### M82. Theorem. The radius from a few rows

Let Q(i, j) ≥ 0 be a symmetric matrix with zero diagonal, e(i) = max_j Q(i, j) and r = min_i e(i). Start with b = 0 and U = ∞. In a round take the first i with the least b(i), read its row, put U = min(U, e(i)), take the first f with Q(i, f) = e(i), read its row and put b(j) = max(b(j), Q(j, f)) for all j. Stop when min b ≥ U. Then U = r, after at most n rounds.
**Proof.** Q(j, f) ≤ e(j), so b ≤ e always, and min b ≤ r ≤ U. At the stop all three are equal. After the round of i, b(i) ≥ Q(i, f) = e(i) ≥ U; b only grows and U only falls, so while the loop runs i is never the least again. So every round takes a new i, and after n rounds min b ≥ U. ∎
**Example.** The points 0, 2, 3, 7 on a line, Q the squares: the rounds take 0 (e = 49, f = 7), 7 (e = 49, f = 0) and 3 (e = 16, f = 7); then b = (49, 25, 16, 49) and U = 16: the radius is 4, and the row of 2 was never read. **Needed.** *Symmetry*: the bound reads row f and takes Q(f, j) for an entry of row j. With the rows (0, 5, 0), (5, 0, 5), (1, 1, 0) the rounds of 0 and 1 give b = (5, 5, 5) and U = 5, but row 2 has the greatest entry 1. No triangle inequality is used, so rounded squares will do. **Status.** *Known*: this is Algorithm 1 of Dragan, Habib and Viennot (2018, arXiv:1803.04660v1), and Theorem 14 of its version 5 (Dragan, Ducoffe, Habib and Viennot 2026), stated for graphs: the same rule for the rows, but for ties (its farthest vertex is the one of highest rank, here the first), and the same bounds. It returns one step sooner, before the row of f, when e(i) = b(i); then min b = e(i) ≥ U, so the stop here comes in the same round, one row later. The general method: solve on a few constraints and add the one most violated (Mutapcic and Boyd 2009, section 5.1), for centers Chen and Handler (1987), as told by Ales et al. (2024); for graphs Takes and Kosters (2013) and Borassi et al. (2015). Its use in a Rips program: also in holos (`distances/point_cloud/forest.rs`, public since 16 December 2026).

### M83. Lemma. How far a point of the box can be from the cloud

Cut the bounding box of P into closed boxes Q₁, …, Q_q that cover it. For Q = Π[l_k, h_k] and w ∈ P put F(Q, w)² = Σ_k max(|w_k − l_k|, |w_k − h_k|)². Then every point of the box, and so of the convex hull of P, is within δ̂ = max_i min_w F(Q_i, w) of P, and the minimum may be taken over any nonempty set of points for each Q_i.
**Proof.** For x in Q each |w_k − x_k| is at most the greater of its values at the two ends, as |·| is convex. So |x − w| ≤ F(Q, w), for the best w too. ∎ With M31 at K = 1 this certifies that past 2δ̂ nothing is left; the engine adds the rounding.
**Example.** The corners of the unit square. One box: F = √2 for each corner, δ̂ = √2. Four boxes of side ½: δ̂ = √2/2, which the centre attains. **Needed.** *Every piece*: 0, 3, 4 on a line with the pieces [0, 3] and [3, 4] give 3 and 1. Without the first δ̂ = 1, but 1.5 is 1.5 away from the cloud. **Status.** *Project*; elementary. holos (`distances/point_cloud/cover.rs`, public since 16 December 2026) takes the same farthest corner of each piece, up to 3 dimensions, but lets a corner of the whole box stand for w. So it bounds the distance to the cloud *or* to such a corner, which can be less: for the piece [0, ½]² of the unit square and the points (0, 1) and (1, 0) the corner (0, 0) gives √½, either point √(5/4). That rules out new classes, not live ones.

### M84. Lemma. Bounds from cells that hold for the computed lengths

Let the points be numbered along each axis by slices, a greater coordinate never in a lower slice. For slices c apart by d on axis k let g_k(d) be the least rounded difference min(slice c+d) − max(slice c) over c, and s_k(d) the greatest rounded max(slice c+d) − min(slice c); g_k(0) = 0. Sum the squares of the g_k (of the s_k) axis after axis with the operation of M40. Then the first sum is ≤ the computed squared length of every pair of points d_k slices apart on each axis k, and the second is ≥ it.
**Proof.** |x_k − y_k| lies between the two real differences, and rounding to nearest keeps order, so g_k ≤ fl(|x_k − y_k|) ≤ s_k. One step, fl(S + a²) fused or fl(S + fl(a²)), does not decrease in S ≥ 0 or in a ≥ 0. Induct over the axes. ∎ So a slab may leave out every pair of cells whose bounds miss its range, with no tolerance, and it still reads exactly the pairs a scan of all rows would.
**Example.** Slices {0, 1} and {3, 4}: g(1) = 2 and s(1) = 4. **Needed.** *The same operation in the same order*: let two points differ by (¾, ¾, 2²⁶), each alone in its slice. In that order the squares sum to 1.125 + 2⁵², rounded to 2⁵² + 1. From the last axis on they give 2⁵² + 1 after two and 2⁵² + 2 after three. So a lower bound summed that way would exceed the length, and the edge could be lost at the end of a slab. **Status.** *Project*; no source found for both ends in rounded arithmetic. Cells are Bentley's (1975), skipping pairs by their range Hjaltason and Samet's (1998, 2.2.3).

### M85. Theorem. An edge with an acyclic link can wait

Let uv join a graph G, with the link L = the flag complex of G on the common neighbours of u and v, and let H̃(L) = 0 in every degree (L not empty). Then the inclusion Flag(G) → Flag(G + uv) is an isomorphism in homology in every degree.
**Proof.** The new simplices are uv∪τ with τ in L or τ = ∅, the edge itself (section 1). The quotient of the chains of Flag(G + uv) by those of Flag(G) has all of these as a basis, and in it ∂(uv∪τ) = uv∪∂τ, as dropping u or v leaves an old simplex. So H_k of the pair is H̃_{k−2}(L) = 0 (M5), and the long exact sequence gives the claim. ∎
**Withheld edges.** Let e₁ < … < e_m be the edges, G_i the first i of them, split into an inserted part G′_i and a withheld part W_i, where an inserted edge stays inserted: G′_i ⊆ G′_{i+1}. For w ∈ W_i of rank j let H_w(i) = {edges of G_i of rank < j} ∪ {edges of G′_i of rank > j}. *If for every i and every w ∈ W_i the link of w in H_w(i) is acyclic, then Flag(G′_i) → Flag(G_i) is an isomorphism in homology for every i, and the filtration of the G′ has the same bars of positive length in every degree.* **Proof.** Add W_i to G′_i in order of rank. When w comes, the graph is G′_i with the withheld edges of lower rank: every edge of G_i below the rank of w, and the inserted ones above it, which is H_w(i). So each step is an isomorphism. The maps for i and i + 1 commute, being inclusions, so β agrees for all pairs of lengths, and M75's formula gives the bars. ∎
**How the engine keeps the condition.** An arriving edge is withheld if its link in G_{i−1} = H(i) is dismantled (M18). When an edge xy is inserted, only links of withheld edges of lower rank can change, by a new vertex or by the new edge xy; M86 checks those, and an edge that fails is inserted too.
**Example.** The edges ac, bc, ad, be, de, ab, bd at 1 to 7. ab has the link {c} and waits; bd at 7 makes it {c, d}, two points, so ab must come back at 7. **Needed.** *Coming back*: in that example without the check the cycle a c b d would live past 7. *Staying inserted*: else the G′_i are no filtration and have no bars; a triangle's last edge has a link of one point at every later step and could be taken out again. **Status.** The first part is *known* (M5; Pritam 2026, Theorem 3.4 for an edge that comes later, Corollary 4.3 for one that goes). The second generalises Boissonnat and Pritam (2020): their Algorithm 1 tests a waiting edge in the same graph H_w(i), and their Lemma 6 is the invariant for dominated edges and the graphs of that algorithm; here the link need only be acyclic and the G′_i need only grow. Glisse and Pritam (2022) move edges in a backward sweep. With a dismantled link: no source found.

### M86. Lemma. Small changes that keep a link acyclic

Let L be an acyclic flag complex. (a) Add a vertex q joined to the vertices N of L, N not empty, one of them joined to all the others in N: the new complex is acyclic. (b) Add an edge xy between vertices of L, the common neighbours M of x and y in L not empty and one of them joined to all the others: the new complex is acyclic.
**Proof.** (a) The new simplices are q∪τ with τ in Flag(N) or empty, so H_k of the pair is H̃_{k−1}(Flag N), and Flag(N) is a cone. (b) is M85 with the link Flag(M), a cone. In both cases the long exact sequence leaves H̃ as it was. ∎
**Example.** L the path 1 — 2 — 3. The edge 13 has M = {2}: a triangle, still acyclic. A vertex q joined to 1 and 3 only makes a square: there no vertex of N = {1, 3} is joined to the other. **Status.** *Known*: (a) Barmak and Minian (2009), Proposition 2.9; both are the cone case of the moves I2 and I4 in Dochtermann and Matsushita (2025), Definition 2.7. Used to keep the certificate of a waiting edge: no source found.

### M87. Theorem. Lengths alone: no algorithm with fewer than quadratically many queries

Let n = 2p. Every algorithm that asks for lengths one at a time and is right about the bars of degree 1 for every metric space must, for some space of n points, ask for at least (p − 1)² lengths, even if it is told all bars of degree 0.
**Proof.** Points a₀, …, a_{p−1} and b₀, …, b_{p−1}: every length among the a's and among the b's is 1, ℓ(a₀, b₀) = 3/2, every other cross length is 2. All lengths lie in [1, 2], so the triangle inequality holds. There is no bar of degree 1: up to 3/2 the complex is two simplices, then with an edge between them, and at 2 it is a simplex. Change one ℓ(a_i, b_j) with i, j ≥ 1 from 2 to 3/2. The bars of degree 0 stay. But at 3/2 the cycle a₀ a_i b_j b₀ has neither diagonal, and no triangle holds a cross edge, so it bounds nothing until 2: a bar [3/2, 2). An algorithm that has not asked for ℓ(a_i, b_j) answers the same for both spaces and is wrong for one. ∎
All C(n, 2) lengths are about twice as many as (p − 1)² ≈ n²/4, so reading them all is optimal up to that factor, in the worst case. An exact method with subquadratically many queries must use more than lengths: M31 and M83 use coordinates. **Not shown**: the same for metrics of bounded doubling dimension (here p points lie at distance 1 from each other, so a ball of radius 1 needs p balls of radius ½), or with the relative neighbourhood graph given (shortening a_i b_j takes the cross pairs a_i b_k and a_k b_j out of it, as b_j and a_i are now closer to both ends). **Status.** *Project*; adversary arguments of this kind are *known* (Har-Peled and Mendel 2005, section 10), for H1 no source found.

### M88. Theorem. Two clusters far apart

Let the points split into A and B, every length inside A and inside B less than every cross length. At a length r no less than the greatest inner length let Γ be the bipartite graph of the cross pairs with ℓ ≤ r, with at least one edge. Then H₁ of the complex at r has one dimension less than Γ has components that contain an edge, and the maps between lengths agree. **Proof.** Let X be the complex; A and B are full simplices in it. For a point of X let s be the total weight of its vertices in B. The part with s < 1 shrinks onto the simplex A, the part with s > 0 onto B, and their intersection onto the part s = ½, which is made of the cells σ × τ with σ ⊆ A, τ ⊆ B both nonempty and σ ∪ τ in X. Call it Q. Mayer and Vietoris give H_k(X) ≅ H̃_{k−1}(Q) for k ≥ 1. The vertices of Q are the edges ab of Γ, and ab, a′b (or ab, ab′) are joined in Q whenever both are edges of Γ, as A and B are complete. So the components of Q are those of Γ that hold an edge. All maps come from inclusions. ∎
**Example.** Two cross edges with no end in common, a₀b₀ and a₁b₁, give one class, the cycle a₀a₁b₁b₀; add a₀b₁ and it is gone. **Needed.** *Isolated vertices do not count*: with one cross edge and two points a side Γ has three components, but H₁ = 0. **Status.** *Known*: Nagel and Reiner (2007), Proposition 6.2, with this proof; Barmak (2010), proof of Theorem 4.10; the maps, Chowdhury and Mémoli (2018), Theorem 3.
