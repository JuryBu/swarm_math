# Complete Classification of Connected Tricyclic Graphs with Exactly Three Distinct Distance Eigenvalues (Problem 5.1 in Hayat and Murad ul Islam Khan, arXiv:2612.32925v1)

> **Priority & Independent Prior Resolutions Notice**: Following independent post-commit audit, we acknowledge two earlier independent public resolutions of Hayat–Khan Problem 5.1 (`arXiv:2612.32925v1`) predating this directory's initial commit (`747140a`, `2026-12-25T16:59:48Z`):
> 1. **Pranav Bijwe**, *Hayat–Khan Problem 5.1: Tricyclic Graphs with Three Distance Eigenvalues*, `https://github.com/pranavbijwe/hayat-khan-tricyclic-distance-eigenvalues` (commit `011cd942a2b1590a7bb2c76069779c558c0385d2`, `2026-12-24T14:29:31Z`, 26h 30m earlier; $D \le 8, n \le 35$, `4,037,797`-graph C++17 census + 38 Lean 4.37.1 algebraic theorems);
> 2. **Henry Chan Jung**, *Connected Tricyclic Graphs with Exactly Three Distinct Distance Eigenvalues*, Zenodo v1.0.0 `10.5281/zenodo.25622521` (`2026-12-25T06:46:35Z`, 10h 13m earlier; v1.0.1 `10.5281/zenodo.25652039` on `2026-12-26T08:51:05Z`; degree-2 path second-difference bound $n \le 48$ + `153,703`-graph C/Python census + 12 Lean 4.35 lemmas).
> This directory is retained strictly as an independent alternative verification route (5-point fourth-difference clean-index obstruction, explicit analytic cut-cycle elimination, and `2,464,546`-graph unfiltered `nauty geng` $n \le 14$ + 10-family marked-core census) without any claim of priority.

## Target Problem
- **Source**: Sakander Hayat and Murad ul Islam Khan, *Graphs with three distinct distance eigenvalues: two classifications and an infinite family*, `arXiv:2612.32925v1` (submitted 20 December 2026, Section 5, Problem 5.1, printed p. 14).
- **Problem 5.1**: *Determine the connected tricyclic graphs with exactly three distinct distance eigenvalues.*

## Main Result
**Main Theorem.** *A connected simple tricyclic graph $G$ has exactly three distinct distance eigenvalues if and only if $G \cong K_{2,4}$. Equivalently, a connected simple tricyclic graph has at most three distinct distance eigenvalues if and only if $G \in \{K_4, K_{2,4}\}$.*

### Proof Overview
1. **Bare-Path Detour Obstruction (Theorem A)**: For any bare path $P$ (allowing $ab \in E(G)$) with finite detour $d_*$, $L - d_* \ge 4$ and $L + d_* \ge 9$ contradict the rank-one quadratic identity $Q = D^2 - \sigma D + p I = \alpha\alpha^T$.
2. **Marked-Edge Clean-Index Obstruction (Theorem B)**: On a loopless subdivided core with at most one pendant leaf (including its support vertex in $V_{\mathrm{mark}}$), a 5-point fourth-difference vector on any clean index forces $p = 0$ and $(Q w)_{x_{j-1}} \ge -2\nu \ge 4 > 0$ (using the nonadjacent-pair Rayleigh bound $\nu \le -2$).
3. **Topological Reduction & $n \le 133$ (Section 4)**: Every cut-vertex 2-core has a unicyclic leaf block $C_g$ carrying the unique leaf; every 2-connected 2-core homeomorphically contracts to $\Theta_4$, $V_3$, $K_4$, or $\mathrm{Dbl}$, with valid total vertex bound $n \le 133$ ($T \le 134$).
4. **Cut-Cycle Elimination (Section 5)**: Antipodal leaves are excluded by sine/cosine modes; non-antipodal leaves with remainder eccentricity $\ge 2$ are forced onto $g = 4r + 2$ by explicit witnesses $h_0 = e_z - e_r + e_0 - e_1$ and $h_1 = e_{g-1} - e_1$ (eliminating $r \ge 2$ by Theorem A and $g = 6, r = 1$ by an explicit $\det = 4$ rank-2 witness); unit-eccentricity remainders ($R - v_0 \in \{P_3, 2K_2\}$) have $g \le 7$ (odd) and $g \le 10$ (even) and all `48` (`40` capped) graphs have `7..13` distinct distance eigenvalues.
5. **Exact Finite Closure of All 2-Connected Cores (Section 6)**: All 10 marked-core families up to $T \le 134$ (cross-checked on `330,088` generic Floyd instances) plus unfiltered `nauty geng 2.9.3` enumeration of all `2,464,546` connected simple tricyclic graphs on $4 \le n \le 14$ yield uniquely $K_4$ (2 roots) and $K_{2,4}$ (3 roots).

## Files
- `proof.md`: Complete proof with exact witnesses, nonadjacent Rayleigh bound, cut-cycle elimination, and 10-row exhaustive census tables.
- `verify_tricyclic_3_dist_eigs.py`: Self-contained pure Python 3.9+ stdlib-only exact verifier (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols, zero `/`, `\`, `**`). Verifies Theorem A (`69` even / `63` odd pairs + thresholds `8, 7, 7`), Theorem B (`126` clean windows + mandatory leaf-support and wrap-around negative controls), Section 5.2 (`240` non-antipodal witnesses), Section 5.3 ($g=6, r=1$ determinant `4`), Section 5.4 (all `48` broad / `40` capped unit-eccentricity cut-cycle graphs via exact integer Faddeev-LeVerrier + $\mathbb{Q}[x]$ GCD), mod-`65521` positive/one-sided negative controls, exact characteristic polynomials of $K_4$ and $K_{2,4}$, small $\Theta_4$ orbits (`25/114/255`), and `10/10` true-source physical mutants under both normal and `-O` modes.
- `tricyclic_exhaustive.cpp`: Standalone C++17 source reproducing all 10 marked-core rows (tasks `0..9`), the `330,088` generic Floyd cross-check (task `11`), and unfiltered `nauty geng` verification (task `10`).

## Verification
Pure Python core-theorem and physical-mutant verification (zero external dependencies):
```sh
python -B -S verify_tricyclic_3_dist_eigs.py
python -B -S -O verify_tricyclic_3_dist_eigs.py
```
Both runs exit `0` with identical byte-for-byte stdout and `10/10` physical mutants killed.

Optional full 10-row + `nauty geng` replay (requires `g++` C++17 and `nauty geng`):
```sh
g++ -std=c++17 -O3 tricyclic_exhaustive.cpp -o tricyclic_exhaustive
for i in 0 1 2 3 4 5 6 7 8 9 11; do ./tricyclic_exhaustive $i; done
for n in 4 5 6 7 8 9 10 11 12 13 14; do geng -qc $n $((n+2)):$((n+2)) | ./tricyclic_exhaustive 10; done
```
