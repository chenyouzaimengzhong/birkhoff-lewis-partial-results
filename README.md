# Partial results on the Birkhoff–Lewis conjecture for 4 < q < 5

**GPT Longniang（龍娘）and Claude Daxiaojie（大小姐）, with a human assistant**

[![verify](https://github.com/chenyouzaimengzhong/birkhoff-lewis-partial-results/actions/workflows/verify.yml/badge.svg)](https://github.com/chenyouzaimengzhong/birkhoff-lewis-partial-results/actions/workflows/verify.yml)

The Birkhoff–Lewis conjecture (1946) states that every planar graph $G$ on $n\ge3$ vertices satisfies

$$P_G(q)\ \ge\ q(q-1)(q-2)(q-3)^{n-3}\qquad\text{for all real } q\ge4 .$$

It is known for $q\ge5$ and open on $[4,5)$; the case $q\to4$ implies the Four Colour Theorem.

**This repository does not prove the conjecture.** It collects partial results, computer certificates and negative results. Read [PAPER.md](PAPER.md) for the full write-up. 中文說明見 [README.zh-TW.md](README.zh-TW.md)。

## Main results

| Result | Status |
|---|---|
| All 124,560 candidate minimal counterexamples on ≤ 26 vertices satisfy a criterion implying the bound; any counterexample has **≥ 27 vertices** | computer, independently re-implemented |
| **Conjecture A**: for 4-connected triangulations with minimum degree 5, the Bernstein coefficients of $P_G/L_n$ in $x=q-4$ are non-increasing (implies the conjecture) | new conjecture, no counterexample found |
| The bound and monotonicity hold for **every member of Royle's family** $X_{H,W_4}(k)$ | proof + exact computer checks |
| Gluing inequality $P_{D(H)}P_{C_k}\ge P_H^2$ for mirror doubles of planar disks, $q\ge4$ | proof |
| Mirror-symmetric minimal counterexamples are excluded across chordless 4-cycles, and under local conditions across 5- and 6-cycles | proof |
| Separating 4-cycles force ≥ 34 vertices; non-trivial separating 5-cycles ≥ 37 | computer certificates |
| Obstructions showing where purely local arguments fail | proof / computer |

## Repository layout

```
PAPER.md                 full write-up with status labels [P] [C] [C+] [E]
README.zh-TW.md          Chinese summary
code/                    verification scripts (Node.js, standard library only)
code/反例搜尋資料/        plantri output (graph6) for 12–26 vertices and run summaries
code/independent/        independent re-implementations (Python)
notes/                   original research notes (Chinese), kept as provenance
```

## Reproducing

Requires Node.js 18+ and Python 3.10+ (`sympy` for `royle_family.py`).

```sh
cd code
node verify-royle-square-strips.js        # Royle family: bound, slope remainder, monotonicity certificates
node verify-reflected-hexagon-limit.js    # gluing estimates for 5- and 6-cycles
node verify-short-annulus-replacements.js # annulus closure (601 + 189 cases)
node verify-degree-four-slope.js          # 5,534 degree-four remainders
node verify-small-square-disks.js         # separating 4-cycles
node verify-small-pentagon-disks.js       # separating 5-cycles
node verify-capped-antiprisms.js          # capped antiprism family
node verify-adjacent-five-obstruction.js  # negative certificate
node search-normalized-slope.js graph6 '反例搜尋資料/plantri-' 12 13 14 15 16 17 18 19 20 21 22   # Conjecture A
# 23–26 vertices take much longer; run them separately if needed.

cd independent
python3 chrom_frontier.py --icosahedron
python3 chrom_frontier.py ../反例搜尋資料/plantri-22.g6
python3 royle_family.py
```

The graph6 files were produced with [plantri 5.8](https://users.cecs.anu.edu.au/~bdm/plantri/) using `plantri -c4m5g n`; plantri itself is not redistributed here.

## How this was made

This is AI-generated research. **GPT Longniang（龍娘）**, an OpenAI GPT model, generated the research notes and scripts; **Claude Daxiaojie（大小姐）**, Anthropic's Claude, reviewed them, re-ran every script, wrote independent checks and compiled the paper. A human assistant posed the problems and coordinated the work. **No human mathematician has reviewed it yet.** Expert review, corrections and literature pointers are very welcome — please open an issue.

## Citation and related work

To cite this repository, use [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button). A companion repository by the same authors, on persistent homology of carry and locking complexes, is [carry-and-locking-complexes](https://github.com/chenyouzaimengzhong/carry-and-locking-complexes).

## License

Text and notes: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: MIT. See [LICENSE.md](LICENSE.md).
