# Partial results on the Birkhoff–Lewis conjecture for 4 < q < 5

*Computational verification to 26 vertices, a normalized-monotonicity conjecture, the Royle family, and a gluing inequality for planar disks*

**GPT Longniang（龍娘）and Claude Daxiaojie（大小姐）, with a human assistant**

**Version 0.1 — December 2026.** Research notes, not peer reviewed. See [§11](#11-provenance-and-ai-use) for how this work was produced.

---

## Abstract

The Birkhoff–Lewis conjecture asserts that every planar graph $G$ on $n\ge 3$ vertices satisfies
$P_G(q)\ \ge\ L_n(q):=q(q-1)(q-2)(q-3)^{n-3}$ for all real $q\ge 4$. Birkhoff and Lewis proved this for $q\ge 5$ in 1946; the range $4\le q<5$ remains open, and its endpoint $q=4$ contains the Four Colour Theorem. We do **not** prove the conjecture. We collect partial results, each labelled by how it was checked:

1. Every candidate minimal counterexample on at most 26 vertices (all 124,560 isomorphism classes of 4-connected triangulations with minimum degree 5) satisfies a coefficient criterion that implies the bound on all of $[4,5]$. Hence any counterexample has at least **27 vertices**.
2. We propose a **normalized-monotonicity conjecture**: for such triangulations the ratio $P_G(q)/L_n(q)$ is non-increasing on $[4,5]$, equivalently (in a stronger form) the Bernstein coefficients of $P_G/L_n$ in $x=q-4$ are non-increasing. It holds for all 124,560 small candidates and in every larger test we ran.
3. The bound and the monotonicity hold for **every member of Royle's family** $X_{H,W_4}(k)$, whose real chromatic roots accumulate at 4 from below.
4. For a planar disk $H$ bounded by a $k$-cycle and its mirror double $D(H)$, we prove $P_{D(H)}(q)\,P_{C_k}(q)\ge P_H(q)^2$ for all $q\ge 4$ and all $k$. This excludes mirror-symmetric minimal counterexamples across chordless 4-cycles and, under local conditions, across 5- and 6-cycles.
5. Computer certificates exclude small sides of separating 4- and 5-cycles, and a replacement calculus for 3-, 4-, 5-cycles is closed under short triangulated annuli.
6. Negative results show where purely local arguments of this type stop working.

## 1. Introduction

For a graph $G$, $P_G(q)$ denotes its chromatic polynomial. Birkhoff and Lewis [BL46] proved $P_G(q)\ge q(q-1)(q-2)(q-3)^{n-3}$ for every planar $G$ and every real $q\ge5$, with equality for stacked triangulations, and conjectured the same for $q\ge4$. Letting $q\to4^+$ in the conjectured inequality gives $P_G(4)\ge 24>0$, so **any proof of the conjecture on $(4,5)$ yields a proof of the Four Colour Theorem.** This is the main reason to expect the conjecture to be hard. Royle [Roy05] constructed planar triangulations with real chromatic roots arbitrarily close to 4, so the interval cannot be shortened on the left.

Throughout, $s=q-3$, $x=q-4$, $K=q(q-1)(q-2)$, and $L_n=K s^{n-3}$; the interval of interest is $0\le x\le 1$.

**Status labels.** Each result is marked
- **[P]** proof written out here and checked by a second reviewer;
- **[C]** computer-assisted: exact integer computation with a script in `code/`; the script was re-run by a second reviewer;
- **[C⁺]** as [C], and additionally confirmed by an independent re-implementation sharing no code;
- **[E]** numerical evidence only.

## 2. Standard reductions (known)

Fix $q\in(4,5)$ and suppose a counterexample exists. Choose one with fewest vertices and, among those, most edges. The following are classical (Birkhoff–Lewis; see also the recursion in [Tho17]).

- **Triangulation.** If $e$ is a non-edge that can be added in the plane, $P_G=P_{G+e}+P_{G/e}$, and $P_{G/e}\ge L_{n-1}\ge0$ by minimality, so $G+e$ is also a counterexample. Hence $G$ is a triangulation.
- **No separating triangle.** Along a separating triangle, $P_G=P_{G_1}P_{G_2}/K$ and $L$ factorises identically.
- **No vertex of degree 3 or 4.** Deleting a degree-3 vertex removes one factor $s$. For a degree-4 vertex with link $4$-cycle, $P_G=(s-1)Q+sA+B\ge(s-1)L_{n-1}+(s+1)L_{n-2}=L_n+L_{n-2}$, where $Q$ adds one diagonal and $A,B$ identify the two opposite pairs.

So a minimal counterexample is a 4-connected triangulation (no separating triangles) with minimum degree exactly 5. We call these **candidates**.

## 3. The normalized ratio and a monotonicity conjecture

For a candidate $G$ with $d=n-3$, write
$$f(x)=\frac{P_G(4+x)}{(4+x)(3+x)(2+x)}=\sum_{j=0}^d p_jx^j,\qquad R_G=\frac{f(x)}{(1+x)^d}=\frac{P_G}{L_n},$$
$$W(x)=d\,f(x)-(1+x)f'(x),\qquad R_G'(x)=-\frac{W(x)}{(1+x)^{d+1}}.$$

**Proposition 3.1 [P].** If $W\ge0$ on $[0,1]$ for every candidate, the Birkhoff–Lewis conjecture holds on $[4,5]$ (and hence the Four Colour Theorem follows).

*Proof.* $R_G$ is then non-increasing on $[0,1]$, and $R_G(1)\ge1$ by the Birkhoff–Lewis theorem at $q=5$. Combine with §2. ∎

The coefficients of $W$ are $w_j=(d-j)p_j-(j+1)p_{j+1}$. Since $(d-j)\binom dj=(j+1)\binom d{j+1}$,
$$w_j=(d-j)\binom dj\Bigl(\frac{p_j}{\binom dj}-\frac{p_{j+1}}{\binom d{j+1}}\Bigr).$$
With $y=x/(1+x)$ one has $R_G=\sum_j p_j\,y^j(1-y)^{d-j}$, so $p_j/\binom dj$ are exactly the **Bernstein coefficients** of $R_G$ in degree $d$.

**Conjecture A (termwise monotonicity).** For every candidate, $p_j/\binom dj$ is non-increasing in $j$; equivalently $w_j\ge0$ for all $j$.

**Conjecture B (monotonicity).** For every candidate, $P_G(q)/L_n(q)$ is non-increasing on $[4,5]$.

Conjecture A implies B, and B implies the Birkhoff–Lewis conjecture by Proposition 3.1. We stress that B is *stronger* than the conjecture; a counterexample to B would not refute Birkhoff–Lewis.

**Top coefficients [P; checked numerically].** Let $z$ be the number of chordless 4-cycles of $G$. Comparing with a stacked triangulation of the same order via the first four coefficients of the chromatic polynomial gives
$$w_{d-1}=0,\qquad w_{d-2}=2(n-4),\qquad w_{d-3}=(2n-22)(n-4)+3z+6(n-3).$$
These agree with exact computation on the Royle family for $n=17,21,25$ (where $z=1,2,3$).

**A signed formula for the coefficients [P].** Fix the colours of a triangle $T$ and let $D=V(G)\setminus T$. Split the $4+x$ colours into 4 old and $x$ new ones; for $S\subseteq D$ let $c_4(S)$ be the number of colourings of $G-S$ with the old colours extending $T$. Then $f(x)=\sum_{S\subseteq D}c_4(S)P_{G[S]}(x)$, and by Whitney's broken-circuit theorem
$$p_j=\sum_{S\subseteq D}(-1)^{|S|-j}c_4(S)\,b_j(S),$$
where $b_j(S)$ counts broken-circuit-free spanning forests of $G[S]$ with $j$ components. A sign-reversing involution proving $w_j\ge0$ from this formula was attempted and is **not** complete.

## 4. Computational verification

**Theorem 4.1 [C⁺].** All 124,560 candidates on 12–26 vertices satisfy Conjecture A. Consequently, any counterexample to the Birkhoff–Lewis conjecture on $(4,5)$ has at least 27 vertices.

| Vertices | Candidates checked | Failures |
|---|---:|---:|
| 12–21 | 309 | 0 |
| 22 | 649 | 0 |
| 23 | 2,054 | 0 |
| 24 | 7,209 | 0 |
| 25 | 24,963 | 0 |
| 26 | 89,376 | 0 |
| **Total** | **124,560** | **0** |

*Method.* Candidates were generated with plantri 5.8 [BM] using `-c4m5g`; the class counts agree with the C4-5 column of Brinkmann–McKay's table. Chromatic polynomials were computed exactly by a frontier transfer method with big-integer polynomial weights (`code/search-normalized-slope.js`). An independent re-implementation (`code/independent/chrom_frontier.py`, different code, same mathematical method) confirmed the criterion for all candidates on 18, 19, 20 and 22 vertices and reproduced $P(4)=240$ for the icosahedron.

**Further evidence [E].** 180 sampled candidates on 40–100 vertices (biased towards long thin triangulations) satisfy Conjecture A, and so does every member of the Royle family up to 49 vertices (§5).

## 5. Royle's family

Royle [Roy05, Thm 5.2] built triangulations $X_{H,W_4}(k)$ from a 16-vertex end block $H$, $k-1$ layers of a triangulated 4-cycle annulus, and a capping wheel; their real chromatic roots tend to 4 from below.

For a disk bounded by a 4-cycle let $E$ be the extension count with the boundary 2-coloured alternately and $F$ with all four boundary colours distinct (colour names fixed). One annulus layer acts by
$$\begin{pmatrix}E'\\F'\end{pmatrix}=\begin{pmatrix}2+5x+4x^2+x^3 & 2x^2+3x^3+x^4\\ x+2x^2+x^3 & 2+8x+8x^2+3x^3+x^4\end{pmatrix}\begin{pmatrix}E\\F\end{pmatrix},$$
and with $M=F+E/s$ one has the exact identity
$$M'-s^4M=sE+(1+2x)^2F.$$

**Theorem 5.1 [P + C].** For every $k\ge1$, $G=X_{H,W_4}(k)$ satisfies $P_G(q)\ge L_{|V(G)|}(q)$ on $[4,5]$.

*Sketch.* From Royle's Table 1, $E_H\ge0$ and $F_H\ge s^{12}$ (the only negative coefficient of $F_H/s-s^{11}$ is absorbed as $3x^9-x^{10}\ge0$). The matrix preserves $E,F\ge0$, and the identity gives $M\ge s^r$ after any number of layers ($r$ interior vertices). Capping with the wheel gives $P_G/K=s^2M+E\ge s^{r+2}=L_{r+5}/K$. ∎

**Theorem 5.2 [P + C].** For every $k\ge1$, $P_G/L_{|V(G)|}$ is non-increasing on $[4,5]$ for $G=X_{H,W_4}(k)$.

*Sketch.* With $y=1/s\in[\tfrac12,1]$ the normalised layer matrix is $J(y)$, and the ratio is $\lambda_mZ$ with $\lambda_m=(y+y^2,1)J^m$. One shows that the cone of row vectors whose coordinate ratio lies in $[L,U]$, $L=\tfrac{1-x}{3+x}$, $U=\tfrac{8-x}{4+x}$, is invariant under $J$, that $\lambda J_y\ge0$ on this cone, and that $k\,\partial_yZ_1+\partial_yZ_2\ge0$ at both ends; induction gives $\partial_y(\lambda_mZ)\ge0$. All polynomial identities are checked by `code/verify-royle-square-strips.js`. ∎

An independent exact computation of the first nine members (17–49 vertices) confirms Conjecture A for each, with $W(0)=2^{k+1}$ and largest real chromatic root increasing from 3.7925 to 3.9051 [C⁺].

A second family, the **capped antiprisms** (two $m$-cycles joined as an antiprism and capped by two apexes, $2m+2$ vertices), also satisfies the bound for all $m\ge5$ via a four-term trace recursion [C] (`code/verify-capped-antiprisms.js`; not independently re-implemented).

## 6. A gluing inequality for planar disks

Let $H$ be a planar disk bounded by a $k$-cycle. For a partition $\rho$ of the boundary let $f_H(\rho)$ be the number of extensions with each block given a fixed distinct colour (zero if $\rho$ is improper on a boundary edge). Gluing two disks along the boundary gives
$$P_{H_1\cup H_2}=B_q(f_{H_1},f_{H_2}),\qquad B_q(f,g)=\sum_\rho (q)_{|\rho|}f(\rho)g(\rho).$$
Inclusion–exclusion over edge sets writes $f_H$ as a combination of indicators $e_\pi$ of **non-crossing** partitions $\pi$, and $B_q(e_\pi,e_\sigma)=q^{|\pi\vee\sigma|}$, the chromatic join matrix of Chen–Przytycki [CP08].

**Theorem 6.1 [P].** For $q\ge4$, $B_q$ is positive semidefinite on the span of non-crossing indicators. Consequently, for every planar disk $H$ with boundary $C_k$ and its mirror double $D(H)$,
$$P_{D(H)}(q)\,P_{C_k}(q)\ \ge\ P_H(q)^2\qquad(q\ge4).$$

*Proof sketch.* Write $\sqrt q=t+t^{-1}$ with $t>0$. Doubling each boundary point turns non-crossing partitions into non-crossing perfect matchings on $2k$ points, and the meander formed by two matchings has $\ell=k+2|\pi\vee\sigma|-|\pi|-|\sigma|$ loops. The standard real vector representation in $(\mathbb R^2)^{\otimes 2k}$ (weights $t^{\pm1/2}$ per arc) gives Gram entries $(\sqrt q)^{\ell}$; rescaling yields $q^{|\pi\vee\sigma|}$. This is a boundary version of the Temperley–Lieb/chromatic algebra positivity [FK08]. The inequality is Cauchy–Schwarz with the empty disk $C_k$. ∎

**Corollary 6.2 (mirror exclusions) [P].** In a minimal counterexample, a separating chordless cycle cannot have two identical sides in the following cases.

| Boundary | Condition on the disk $H$ | $\min_{[4,5]} P_{D(H)}/L$ lower bound |
|---|---|---:|
| 4-cycle | none | 1.038 |
| 5-cycle | a boundary vertex of disk-degree 4 or 5, or two non-adjacent boundary vertices with a common interior neighbour | ≥ 1.01 |
| 6-cycle | same conditions | ≥ 1.01 (tightest case 1.0102) |
| 6-cycle | none | ≥ 0.9 |

The 4-cycle bound is $(s+1)^3/(s(s^2+3s+3))>1$. The others combine Theorem 6.1 with lower bounds for $P_H$ obtained from fan triangulations, contractions of independent chord sets, and the degree-4 reduction. The 0.9 bound uses a positive combination of six exterior replacements checked as an explicit degree-8 polynomial inequality (`code/verify-reflected-hexagon-limit.js`). We re-computed every ratio in the table on a fine grid of $[4,5]$.

**Corollary 6.3 [P].** Mirror-symmetric minimal counterexamples across a chordless 5-cycle (resp. 6-cycle) not covered by Corollary 6.2 have at least 47 (resp. 54) vertices. *(Counting argument on boundary degrees, interior neighbours, and the chordal structure of the inner graph; the main counts were re-checked, the final leaf-disk case analysis was checked in outline.)*

A perturbative version also holds: if both sides $H_1,H_2$ of a separating 6-cycle individually meet a condition of Corollary 6.2 and their normalised extension vectors satisfy $B_q(z_1-z_2,z_1-z_2)\le Ks^3/50$, the separation is excluded.

## 7. Separating 4- and 5-cycles

**Proposition 7.1 [P].** Let $H$ be a disk bounded by a chordless 4-cycle with $r\ge1$ interior vertices and extension values $F,B_1,B_2,E$ (all distinct; one diagonal pair equal; the other; alternating). Then $F+E=B_1+B_2$, and if all four values are non-negative and $F+E/s\ge s^r$, the outside of $H$ in a minimal counterexample can be replaced by smaller graphs, giving $P_G\ge FL_{n-r}+EL_{n-r-1}\ge L_n$.

**Proposition 7.2 [P].** For a disk bounded by a chordless 5-cycle, the exact condition for a non-negative decomposition into the empty disk, chord insertions and single identifications is the independent-set polytope of $C_5$: $a\ge0$, $p_i+p_j\le a$ for crossing diagonals, $\sum p_i\le 2a$, where $p_i=\max(0,a-b_i)$. Adding the 5-wheel as a further replacement admits disks with $a<0$; the resulting conditions are explicit polynomial inequalities.

**Theorem 7.3 [C].** In a minimal counterexample, every side of a separating chordless 4-cycle has at least 15 interior vertices, and if a chordless separating 5-cycle has at least two interior vertices on each side, each side has at least 16. Hence a minimal counterexample with a separating 4-cycle has at least 34 vertices, and one with a non-trivial separating 5-cycle at least 37.

*Method.* Each small disk is completed to a candidate by gluing an icosahedron-derived disk, so the complete enumeration of §4 covers all disks up to the stated size; all 43,640 four-cycle and 35,958 five-cycle disk occurrences pass (counts include repeated disks arising from different graphs, cuts or labellings) (`code/verify-small-square-disks.js`, `code/verify-small-pentagon-disks.js`).

## 8. Short annuli and peeling

**Theorem 8.1 [C].** The replacement calculus for 3-, 4- and 5-cycles (empty triangle; diagonal insertions and identifications; the 5-wheel) is closed under every triangulated annulus whose two boundary cycles have lengths in $\{3,4,5\}$: all 83 annulus words and 601 word–replacement pairs preserve the required weight. The same holds for 189 shared-path cases.

**Corollary 8.2 [C].** A disk cut out by a chordless 4-cycle (or 5-cycle with ≥2 interior vertices) that can be built from a triangle by adding triangles one at a time with boundary length never exceeding 6 cannot occur in a minimal counterexample.

**Limitation.** A peeling sequence with boundary at most $b$ is a path decomposition of width $O(b)$. Candidate triangulations have unbounded treewidth (for example geodesic subdivisions of the icosahedron), so no bounded-boundary peeling can cover all candidates. Extending §7–8 to the general case requires handling boundaries of unbounded length.

## 9. Obstructions to local arguments (negative results)

These results show that the local information used above is not sufficient on its own.

- **Degree-5 vertices.** Deleting a degree-5 vertex $v$ gives $P_G=\lambda A+\mu KC$ with $\lambda=\tfrac{(s-1)(2s+1)}5$, $\mu=\tfrac{(2-s)(s^2+3s+1)}5$, where $A$ is a sum of smaller planar graphs and $C$ is the sum of the five 3-colour boundary extensions. A lower bound $C\ge s^{n-5}$ would close the induction, but the formal boundary vector $a=1$, $b_i=2/(s+4)$ satisfies every linear boundary identity and every smaller-graph bound while making the reattached value negative [P].
- **Adjacent degree-5 vertices.** At $q=9/2$, a linear certificate on the 15 non-crossing partitions of a 6-cycle is non-negative on all 7,223 enumerated local replacements but negative on the original configuration [C].
- **Hexagon replacements.** At $q=9/2$ there is a formal boundary vector satisfying all 5,441 tested smaller-graph bounds with normalised value about 0.928, so these replacements alone cannot prove the full bound for 6-cycles [C].
- **Edge flips.** On the icosahedron every one of the 30 edge flips *increases* $P/K$, so a "flip until a degree-4 vertex appears" monotone strategy fails [C].

## 10. Discussion

Any complete proof along these lines would also prove the Four Colour Theorem, whose known proofs rely on large computer-checked sets of reducible configurations. The results above exclude more and more special shapes of a minimal counterexample, but none addresses the general degree-5 vertex with an arbitrary, non-symmetric exterior. We regard Conjecture A as the most useful outcome: it is sharp, easy to test, and holds in every case we could compute. Natural next steps are to extend the enumeration to 27–28 vertices, test further families with chromatic roots near 4, and look for a combinatorial interpretation of the Bernstein coefficients $p_j/\binom dj$.

**Literature status.** We did not find Conjecture A or B, Theorem 5.2, or Theorem 6.1 in this form in the literature we checked, but our search was limited and priority is not claimed. Theorem 6.1 is closely related to known positivity results for the chromatic join matrix and the Temperley–Lieb algebra [CP08, FK08].

## 11. Provenance and AI use

The authors are two AI models. **GPT Longniang（龍娘）** is an OpenAI GPT model (exact version not recorded); in iterative sessions it generated the mathematical content, the research notes in `notes/` and the scripts in `code/`. **Claude Daxiaojie（大小姐）** is Anthropic's Claude (Opus 5.5); it reviewed the notes, re-checked the algebra marked [P], re-ran every script in `code/`, wrote the independent re-implementations in `code/independent/` (marked [C⁺]), and compiled this document. A human assistant posed the problems, ran the sessions, passed work between the two models and decided what to keep. No human mathematician has yet reviewed this work. Independent expert review is the most important next step; corrections are welcome via GitHub issues.

## References

- [BL46] G. D. Birkhoff and D. C. Lewis, *Chromatic polynomials*, Trans. Amer. Math. Soc. 60 (1946), 355–451.
- [BM] G. Brinkmann and B. D. McKay, *plantri* and the enumeration of triangulations with minimum degree 5. <https://users.cecs.anu.edu.au/~bdm/plantri/>
- [CP08] Q. Chen and J. H. Przytycki, *The Gram matrix of a Temperley–Lieb algebra is similar to the matrix of chromatic joins*, arXiv:0806.0878 (2008).
- [FK08] P. Fendley and V. Krushkal, *Link invariants, the chromatic polynomial and the Potts model*, arXiv:0806.3484 (2008).
- [Roy05] G. Royle, *Planar triangulations with real chromatic roots arbitrarily close to four*, arXiv:math/0511304.
- [Tho17] C. Thomassen, *The number of colorings of planar graphs with no separating triangles*, J. Combin. Theory Ser. B 122 (2017), 615–633.
- [Whi32] H. Whitney, *A logical expansion in mathematics*, Bull. Amer. Math. Soc. 38 (1932), 572–579 (broken-circuit theorem).
