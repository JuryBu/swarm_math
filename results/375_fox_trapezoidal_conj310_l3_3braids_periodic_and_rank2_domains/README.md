# Local Alexander Differences at a Six-Sector Seifert Circle (`arXiv:2612.39215v1`, Conjecture 1.5 / 3.10 Beyond $\ell \le 2$)

## Target Problem, Exact Citation & Scope Boundaries

**David Cimasoni, Livio Ferretti, Matthew Harper, Ben-Michael Kohli, and Guillaume Tahar**, *On the Fox, Stoimenow and Hirasawa-Murasugi conjectures*, [`arXiv:2612.39215v1 [math.GT]`](https://arxiv.org/abs/2612.39215v1) (23 December 2026), **Conjecture 1.5 / Conjecture 3.10** (pp. 4, 22):

> For an alternating link diagram decomposed along a separating type-II Seifert circle of length $\ell \ge 2$ into special alternating domains, does there exist an adjacent crossing-packet swap $L \to L'$ such that the coefficientwise absolute Alexander polynomial difference $|\Delta_L| - |\Delta_{L'}|$ is a strictly symmetric trapezoidal sequence of length $\operatorname{span}(\Delta_L) - 2$?

While the original authors proved $\ell \le 2$ ([1, Prop. 3.13 & Eq. (13)]) and showed via Example 3.17 (`L10a140` vs `10_33`) that *universal* trapezoidality over all swaps fails at $\ell = 3$, the $\ell \ge 3$ regime remained open due to nonprincipal cross-minor terms ([1, Remark 4.1]).

**Honest Scope Statement**:
- All theorems below hold for the **specified standard alternating diagrams** (we do not claim that every specified diagram realizes minimum *link* complexity over all diagrams, nor do we settle arbitrary nonperiodic braids of length $\ell \ge 4$, arbitrary high-rank two-domain circles, or the general Fox / Hirasawa–Murasugi conjectures).
- Prior results of Cimasoni et al. ($\ell \le 2$ Prop. 3.13, weaving tests Ex. 3.15, good/bad examples in Ex. 3.17), Morton (1984, reduced Burau transfer matrices and leading coefficients), and Alrefai–Chbili (2021, original polynomial of short 3-braids) are explicitly credited.

## Main Theorems (in `proof.md`)

1. **Theorem 1 (All Six-Packet Alternating 3-Braids, Arbitrary Positive Multiplicities)**: For the standard cyclic alternating 3-braid diagram $A^p B^q A^a B^b A^c B^d$ ($\ell = 3$, arbitrary integers $p,q,a,b,c,d \ge 1$), every one of the **6** adjacent packet swaps gives a strictly symmetric trapezoidal difference of exact span $N - 4$, governed by the explicit three-term positive centered-progression decomposition
   $$[p][q]\bigl([a][b+c+d] + [c][a+b][d-1] + [a-1][b-1][c][d]\bigr)$$
   together with a spin-interval proof ruling out slope plateaus (including the $d=1$ boundary).
2. **Theorem 2 (All-Length Periodic Alternating 3-Braids, Arbitrary Two Multiplicities)**: For every $a, b \ge 1$ and every $\ell \ge 3$, all **$2\ell$** adjacent swaps on $(A^a B^b)^\ell$ yield strictly symmetric trapezoidal differences $[a]^2[b]^2 C_{\ell-2}(V)$ ($V = [a+b+1] + [a-1][b-1]$) of span $(a+b)\ell - 4$, proved via a subtractive character recurrence preserving highest spins and eliminating gaps (extending [1, Ex. 3.15] from $a=b=1, \ell \le 100$ to all $a,b \ge 1$ and all $\ell \ge 3$).
3. **Proposition 3 & Theorem 4 (General Six-Choice Identity & Rank-2 Two-Domain Existence)**: For any two special alternating domains joined along a length-3 separating circle, the 6 swap differences satisfy $D_{ij} = T - V_i' U_j$ ($j \in \{i, i+1\} \bmod 3$). Whenever both domains have $H_1$-rank $2$ with $3$ distinct boundary terminals (not restricted to single cycles, and explicitly covering genus-1 surfaces such as $5_2$), **at least one** of the 6 swaps gives a trapezoidal difference of span $2$, certified uniformly for all infinite edge multiplicities by an exact 36-chamber × 9-baseline bilinear lower-bound matrix. For `L10a140` ([1, Ex. 3.17]), this yields the complete positional breakdown: **4 good swaps ($2y - 1$) and 2 bad swaps ($-1$)**.

## Independent Blind Referee & Verification Record

- **Independent Zero-Code Blind Referee**: Passed with **`MINOR_REVISION` (`0 P0 / 0 P1 / 3 P2`)**; all 3 P2 clarifications ($\ell \ge 2$ qualification for nonzero endpoints, explicit $t^{1/2}=iz$ / $x^{-Q_0}$ / one-variable normalization, and expanded $d=1$ / periodic-top / Ex. 3.17 rank-before-genus arguments) have been incorporated into `proof.md`. Independent referee verifier confirmed `102` Seifert/Burau models, `4,398` six-packet swaps, `1,954` periodic swaps, `324` cone directions, `294` rank-2 swaps, and killed `19/19` physical mutants per mode (`38/38` dual-mode).
- **Standalone Exact Verifier**: [`verify_fox_conj310_l3.py`](verify_fox_conj310_l3.py) (100% Python 3.9+ stdlib, pure ASCII/LF, zero floats, zero `ast.Div`, zero bare `assert`, `10/10` dual-mode physical mutations killed).

```sh
PYTHONUTF8=0 python -B -S    verify_fox_conj310_l3.py
PYTHONUTF8=0 python -B -S -O verify_fox_conj310_l3.py
PYTHONUTF8=0 python -B -S    verify_fox_conj310_l3.py --mutate
PYTHONUTF8=0 python -B -S -O verify_fox_conj310_l3.py --mutate
```

## Priority & Attribution Note

- **Audited commit**: `9e0c31b97a62bc3094274ebe7df8f717a089bd69` (`2026-12-26T19:52:44Z`), targeting `arXiv:2612.39215v1` (`2026-12-23T14:38:31Z`, Conjecture 1.5 / 3.10).
- **Prior work on alternating 3-braid syllable merges (Theorems 1-2 scope)**: Prior to `arXiv:2612.39215v1`, Draft 01 (`papers/01-three-braids/fox-three-braids.tex`) of the unrefereed public repository `Instanton31/fox-trapezoidal-conjecture` (commit `a54da8f7825296b8f55dcaadd29ee4c81bb02625`, `2026-12-16T04:55:01Z`) already established via $\mathfrak{sl}_2$-character intervals (`Lemma 2` and `Eq. (5)`) that swapping/merging any adjacent syllable pair in an arbitrary alternating 3-braid word of length $k \ge 2$ yields a symmetric trapezoidal Alexander polynomial difference of span $N - 4$. Consequently, no priority is claimed here for the qualitative trapezoidality of 3-braid packet swaps; Theorems 1 and 2 contribute the explicit subtraction-free three-term positive $q$-integer decomposition at $\ell = 3$ and the closed-form two-parameter Chebyshev formula $[a]^2[b]^2 C_{\ell-2}(V)$ for $(A^a B^b)^\ell$ (cf. also M. E. AlSukaiti and N. Chbili, *Heliyon* **10** (2024), e28945, `arXiv:2303.11398` on $(A B)^\ell$ weaving polynomials, and L. Eriksson `10.5281/zenodo.24647841` / W. A. Stanggassinger `10.5281/zenodo.25188557` on trapezoidality/log-concavity of $|\Delta_L|$ itself).
- **Concurrent work on length-3 pretzel models vs. general rank-2 two-domain closure (Proposition 3 & Theorem 4)**: Earlier on the same UTC date, H. C. Jung (*Which Crossing Swaps Keep the Alexander Polynomial Trapezoidal? Murasugi Sums of Odd Pretzel Links*, Zenodo concept `10.5281/zenodo.25643446`, v1.0.0 `25643447` at `2026-12-26T00:10:00Z` through v1.0.2 `25646580` at `2026-12-26T04:05:35Z`) independently analyzed `arXiv:2612.39215v1` Conjecture 1.5/3.10 within a calibrated $4 \times 4$ algebraic matrix model for length-3 odd three-strand pretzel sums (obtaining $\ge 4$ good swaps in that model and the 4-good / 2-bad count on `L10a140`), while explicitly leaving open the geometric derivation of the Seifert and swap matrices from the link diagram (`Open Questions 2(a) & 4`). Proposition 3 and Theorem 4 of the present work derive the exact diagrammatic six-choice Seifert identity $D_{ij} = T - V_i' U_j$ for arbitrary special alternating domains along a length-3 separating circle and unconditionally prove swap existence for **all** pairs of $H_1$-rank-2 special alternating domains with three distinct boundary terminals (covering both $J=0$ genus-0 integer-conductance triangles and $J=1/2$ genus-1 half-integer-conductance surfaces).
