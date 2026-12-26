# The least singlet weight at zero mean spin

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST), proposers, 50% each, including supervision and computing resources. 26 December 2026.

[Question and partial results (PDF)](proof.pdf) · [Source](proof.md) · [Rational counterexample checker](check.py) · [Selected technical checks](trace.jsonl)

Among pure product states of 4k spins with total spin expectation zero, do k repeats of a regular tetrahedron uniquely minimize the probability of measuring total spin zero for **every** k ≥ 3, up to rotations and permutations? The projection includes every copy of spin zero. The question is newly posed here. The results in the note are for review.

* Sections 1–2: two evaluation formulas, a general bound, the equal-multiplicity four-direction case and the eight-spin obstruction.
* Sections 3–5: strict local minimum transverse to rotations for every k ≥ 3, including directions that split a cluster.
* Sections 6–13: unique global minimum for all sufficiently large k. No explicit threshold or proof of the remaining finite cases. The argument needs a sign to exclude almost collinear competitors and bounds for **differences** of remainders for arrays very close to the tetrahedron.
* Section 14: the octahedron has the same leading term but a different correction.

![Two isotropic arrays](compare.png)

## Checking an answer

A proof needs both the inequality and the equality classification. A counterexample could be a smaller probability or a tie of a different shape, with unit vectors and balance certified exactly. For rational pairwise dot products put the following example in a JSON file and run `python check.py example.json`:

```json
{
  "counts": [3, 3, 3, 3],
  "gram": [
    [1, "-1/3", "-1/3", "-1/3"],
    ["-1/3", 1, "-1/3", "-1/3"],
    ["-1/3", "-1/3", 1, "-1/3"],
    ["-1/3", "-1/3", "-1/3", 1]
  ]
}
```

Use one row per **distinct** unit direction. Counts are positive integers. Enter dot products as integers or exact fraction strings. The program requires symmetry, diagonal one, distinctness and the counts vector in the kernel. Successive positive diagonal pivots subtract rank-one squares. A zero residual after at most three such pivots is necessary and sufficient for a real positive semidefinite Gram matrix of rank at most three. Membership of the counts vector in its kernel is then equivalent to balance.

The checker sums pairings with one labeled site fixed at each step, counting the number of partner choices. Within a direction all weights vanish. The example returns k = 3, p = 496/8505, gap = 0 and tetrahedral = true. A claimed refutation must return **counterexample = true**. Failure to run or invalid data are not certificates. The recursion can be expensive (up to the product of the counts incremented by one in number of states); it targets small witnesses. A general proof or an irrational example with a separate exact argument is equally welcome.

## Reproduction

Used Python 3.12.3, SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. Run without optimization so assertions are active.

```sh
python check.py
python count.py
python haar.py
python rings.py
python octa.py
python compare.py
OPENBLAS_NUM_THREADS=1 python search.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

The last command uses TeX Live with newtx and Source Sans Pro. The octahedral calculation up to 6144 spins can take a few minutes. The figure only uses the first eight sizes.

| Check | What was compared |
|---|---|
| [check.py](check.py) | Valid tetrahedron, polar trine outside scope and collinear case; rejects a rank-four simplex, imbalance, an indefinite Gram matrix and zero counts. |
| [count.py](count.py) | Labeled pairings and deleted-site sums through k = 14, algebraic telescoping and sign induction, three deliberately wrong values rejected. |
| [haar.py](haar.py) | Independent polynomial integration on the quaternion sphere by normal moments; recovers the eight-spin gap 17/51840 and relative split coefficients 0, 1/124, 1/142 at k = 2, 3, 4. |
| [rings.py](rings.py) | 176 count choices for k = 1 through 8, allowing degeneracies. Only k = 2 beats the tetrahedron within this family. |
| [octa.py](octa.py) | Exact probabilities for 12 times powers of two up to 6144; the displayed scaled ratio difference ends at 0.2500101, consistent with the predicted 1/4. |
| [search.py](search.py) | Floating-point search, with no coverage guarantee. |

In the latitude test there are a north, b south and d spins at each longitude of a regular trine, a ≥ b. For d > 0 balance fixes the height (b−a)/(3d); heights outside [−1,1] are excluded. The inter-trine weight is three quarters of one minus the squared height. At d = 0 the balanced poles give 1/(2k+1) by (2). Count choices need not represent distinct geometries.

For the search, use two polar coordinate pairs on the three-sphere. The squared radius of the first pair is uniform on [0,1]; both angles are independent and uniform. N+1 phases per angle integrate all frequencies through N. After angle averaging, only integer radial powers remain, of degree at most N/2; N/4+1 Gauss–Legendre nodes suffice in exact arithmetic. A preliminary direct pairing optimization was unreliable at twelve spins. The supplied run uses normalized directions in the objective, analytic derivatives and SLSQP with balance and unit constraints. At N = 4, 8, 12, 16, 20, 24 the numbers of successful starts were 5, 24, 16, 8, 5, 3 respectively. Best ratios rounded to eleven decimals were 1 except 0.9966796875 at N = 8. Numerical searches did not certify a global optimum.

## Sources and status search

* [Livine and Speziale, Sections 3.1–3.3](https://arxiv.org/pdf/0705.0674v2): coherent intertwiner norm and fixed-profile determinant asymptotics. A repeated direction corresponds to a higher spin in its coherent state.
* [Bonzom and Livine](https://arxiv.org/abs/1205.5677): generating functions for coherent intertwiner scalar products.
* [Corichi, Section VIII(ix)](https://arxiv.org/pdf/2611.40238v1): maxima along complexified orbits. Our comparison is between balanced preparations across orbits.
* [Amelung and Sahlmann](https://arxiv.org/abs/2601.14964v2): entanglement of invariant tensors, a different observable from the probability of obtaining the invariant projection.
* [Friedland, (1.2) and (2.6)](https://arxiv.org/pdf/1102.2542v2): lower bound for a normalized weighted matching sum with one positive eigenvalue. Section 1 checks the hypotheses and the gap in constants.
* [Darroch (1964)](https://doi.org/10.1214/aoms/1177703287): background for the integer-mean mode property. Bibliographic record checked via Crossref and OpenAlex; Section 6 supplies a proof without relying on access to the original print article.

Screened arXiv materials, metadata retrieved via Crossref, OpenAlex and DataCite, and the Physics Commons catalogs and issue history. Terms included singlet weight/probability/projection, zero mean spin, balanced product states, coherent intertwiners, closure, tetrahedral qubits and hafnian/haffnian bounds. Nearby PC-90047, PC-90145 and PC-90916 concern a qutrit measurement, LOCC implementation and radical-pair estimation respectively. We found no previous statement or resolution of the finite comparison. This search is limited by terminology, indexing, rate limits and some failed queries.

OpenAI Codex (gpt-6.3-astra xhigh) assisted in research, analysis, writing, programming and checking. The trace records selected public technical outputs and timestamps, including checks collected after a calculation ran; it is not a complete transcript. Text, figure and data: CC BY 4.0. Code: Apache-2.0.
