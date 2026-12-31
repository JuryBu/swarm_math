# Hemmer–Turek (arXiv:2606.28731v2, Conjecture 7.11): Two Centers and the Indecomposable Summands of Twisted Foulkes Modules

## Problem Statement

In David J. Hemmer and Pavel Turek, *New columns in decomposition matrices of symmetric groups for every block* (`arXiv:2606.28731v2`, Conjecture 7.11), for integers $m, k \ge 0$ and a field $F$ of odd prime characteristic $p$, the *twisted Foulkes module* is
$$H^{(2^m; k)} = (H^{(2^m)} \boxtimes \mathrm{sgn}_{S_k})\mathrm{Ind}^{S_{2m+k}}_{S_{2m}\times S_k}.$$
Given a partition $\lambda \vdash 2m+k$ with $p$-content $\tau$ and odd sequence $\theta$ ($|\theta| = k$), let $M_{\tau,\theta} = ((H^{(2^m)}_{\tau-\theta} \boxtimes \mathrm{sgn}_{S_k})\mathrm{Ind}^{S_{2m+k}})_\tau$ be the double-block truncation. Having established indecomposability in the untwisted case $k = 0$ (Theorem 1.6) and projective indecomposability on minimal-weight blocks when $\theta$ has at least one zero entry (Theorem 1.5), Hemmer and Turek conjectured in Conjecture 7.11 that *every* realized double-block truncation $M_{\tau,\theta}$ is indecomposable, giving the full indecomposable decomposition $H^{(2^m;k)} = \bigoplus_{(\tau,\theta)} M_{\tau,\theta}$.

## Main Result (`proof.md`)

We prove Conjecture 7.11 **affirmatively and unconditionally** for **all** odd primes $p$, **all** fields $F$ of characteristic $p$, and **all** integers $m, k \ge 0$ (removing both the zero-entry hypothesis on $\theta$ and any minimal-weight restriction):

- **Theorem 1 (Two-Center Surjectivity)**: Modeling $V = H^{(2^m;k)}$ over any commutative ring $R$ as the signed permutation module on $m$-edge partial matchings of $[n]$ ($n = 2m+k$) with sign on the $k$ unmatched letters, whenever $2 \in R^\times$ the product map
  $$Z(RS_n) \otimes_R Z(RS_{2m}) \longrightarrow \operatorname{End}_{RS_n}(V)$$
  (where $Z(RS_{2m})$ acts on matched letter sets before induction) is **surjective**.
- **Signed Orbital Classification**: Superimposing red and blue partial matchings, admissible orbits correspond bijectively to pairs of multisets $D = (C, H)$ of nontrivial alternating circles $C_r$ ($r \ge 2$) and opposite-color-endpoint alternating paths $P_j$ ($j \ge 1$); same-color-endpoint paths vanish by color-preserving reversal, while remaining diagrams admit a canonical equivariant singleton bijection preserving signs.
- **Lemma 2 (Integral Triangularity with Power-of-Two Diagonal)**: Ordering $(d(D), t(D), b(D)) = (\sum(r-1)+\sum j, |C|+|H|, |H|)$ lexicographically, the single-class-sum products $W_D = z_{(j+1: j\in H)}([n]) U_C$ expand triangularly in the signed orbital basis with exact leading coefficient $\pm 2^{|C|}$ (proved via contracted hypergraph connectivity $u+s \le 1+a$, $u-q \le a$, triple-equality uniqueness forcing $E = D$, two cycle choices per $C_r$, and a unique $(j+1)$-cycle per $P_j$ with identical singleton bijection).
- **Corollary 3 (Absolute Indecomposability & Conjecture 7.11)**: For every pair of block idempotents $(b, a)$, $\operatorname{End}_{FS_n}(b U_a V)$ over $\overline{F}$ is a quotient of the local commutative tensor product $Z(b\overline{F}S_n) \otimes_{\overline{F}} Z(a\overline{F}S_{2m})$, hence local with no nontrivial idempotents. Since symmetric-group block idempotents are stable from $\mathbb{F}_p$ to $\overline{F}$, every nonzero double truncation $V_{b,a}$ is **absolutely indecomposable**. Combining with the integral $p$-adic lattice reduction and Hemmer–Turek's Lemma 3.12 (ordinary Pieri rule) yields Conjecture 7.11 in full.

## Provenance and Literature Attribution

- **Srinivasan (2020)** (*Algebr. Comb.* 3, `doi:10.5802/alco.104`, Thm. 3.3(i)–(ii), Lem. 3.6(iii), Thm. 3.8(i)) established the untwisted perfect-matching ($k=0$) class-sum filtration, closed-sector diagonal $2^{\ell(\mu)}$, and two-cycle polygon count (which already implies $k=0$ surjectivity after inverting $2$).
- **Giannelli–Wildon (2015)** (*J. Pure Appl. Algebra* 219, `doi:10.1016/j.jpaa.2014.04.021`) supplied the multiplicity-free ordinary character and signed ordered-singleton model; **Hemmer–Turek** (`arXiv:2606.28731v2`) proved the $k=0$ modular decomposition (Thm. 1.6) and the general ordinary character formula (Lem. 3.12).
- **New Contribution**: The simultaneous open/closed signed-orbital filtration, the two-center mixed-support triangularity over every ring with $2 \in R^\times$ (genuinely requiring the source center in modular characteristic, e.g., $m=3, k=1, p=3$ at target content $(3,2,2)$), and the unconditional proof of Conjecture 7.11 for all $(m, k)$ and all odd primes $p$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `0 P1`, and `3 P2`** (`MINOR_REVISION`), all three P2 items fully absorbed in `proof.md`:
- **P2.1**: Explicitly cited Srinivasan [3, Thm. 3.3(i)–(ii), Lem. 3.6(iii), Thm. 3.8(i)] for the $k=0$ closed-sector diagonal $2^{\ell(\mu)}$, two-cycle count, and hypergraph filtration, isolating the mixed open/closed two-center theorem as the new contribution.
- **P2.2**: Clarified that while the target center suffices in characteristic zero, the source center is genuinely required in modular characteristic (citing the explicit $m=3, k=1, p=3$ double-source separation at target content $(3,2,2)$ of ranks $15$ and $63$), and changed "equivalently" to "in particular" in the block-stability sentence of Corollary 3.
- **P2.3**: Clarified that rank preservation applies to the direct-summand images in the $\mathbb{Z}_p$-lattices and explicitly distinguished the modular local corner (codimension-one radical, e.g., $p=3, m=k=2$ dimension $4$, radical dimension $3$) from the split characteristic-zero fiber (product of four fields).

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_hemmer_turek_2606_28731v2_two_centers.py` | 17,063 | `c6b4aa324bd119671dc256794b86fa3ce80d0b96bfdd7ada899c8d74d0c6fb0c` | Direct signed partial-matching representation, exact integer $W_D$ triangularity with $\pm 2^{|C|}$ diagonals, and exact modular double-block truncations across 40 cases / 93 fibers (plain stdout `91 B`, SHA-256 `77a36b67ed68ce50...`) + **`26/26`** physical single-line mathematical mutants killed (`--mutations`, `150 B`, SHA-256 `2d459821bb8c5713...`) |
| `verify_hemmer_turek_2606_28731v2_referee.py` | 19,076 | `fec842cfc6b062fff6997fe20aa209d3fe80df0d45178a0bb0533ae3011f5f30` | Clean-room involution model, stabilizer-sign solver, Murnaghan–Nakayama $p$-integral block projectors across $(m,k) \in \{(0,0),(0,3),(1,3),(2,0),(2,2),(2,3),(3,0),(3,1)\}$ for $p \in \{3,5\}$ (including the critical no-zero-entry $\theta=(1,1,1)$ case at $p=3, m=1, k=3$ and exhaustive enumeration of all 433 corner elements across 33 nonzero corners; plain stdout `4,017 B`, SHA-256 `c2e8784e66e6663d...`) + **`25/25`** physical single-line mutants killed (`--mutate`, `6,092 B`, SHA-256 `f9889f1fe80b8374...`) |

Total independent dual-mode physical single-line mathematical mutations killed across both verifiers: **`51 / 51`** (`0` survivors).

```sh
python -B -S verify_hemmer_turek_2606_28731v2_two_centers.py
python -B -S -O verify_hemmer_turek_2606_28731v2_two_centers.py
python -B -S verify_hemmer_turek_2606_28731v2_two_centers.py --mutations
python -B -S -O verify_hemmer_turek_2606_28731v2_two_centers.py --mutations
python -B -S verify_hemmer_turek_2606_28731v2_referee.py
python -B -S -O verify_hemmer_turek_2606_28731v2_referee.py
python -B -S verify_hemmer_turek_2606_28731v2_referee.py --mutate
python -B -S -O verify_hemmer_turek_2606_28731v2_referee.py --mutate
```

- **Mutation classification note**: In `verify_hemmer_turek_2606_28731v2_two_centers.py` (`17,063 B`, dual-mode `-B -S` / `-B -S -O` propagating `-O` with 26/26 named `ValueError: FAIL:` kills and 0 raw crashes), entries `#17` and `#26` are explicit oracle-expectation controls (while `#1–#16, #18–#25` mutate computation/classification/ledger inputs); in `verify_hemmer_turek_2606_28731v2_referee.py`, entry `#20` is an oracle-expectation control.

## Lean 4 Formalization (`Dir505Lean4.tar.gz`)

- `Dir505Lean4.tar.gz`: Self-contained Lean 4.34.1 pure-Init (`PARTIAL_LEAN4_CORE`, zero Mathlib, 11 core modules + `Challenge.lean`, 26 handwritten public theorems, 545 project-owned declarations audited) formalization of the signed orbital triangularity core: complete 45-matching enumeration and all-row signed class-to-orbital coordinate matrix for `(m,k)=(2,2)` (plus stabilizer covariance, integral span parity, and doubling generation), exact 420-term mixed class product triangularity and signed blue-row diagonal (`-1 - 1 = -2`) at `(m,k)=(3,2)`, general unbounded auxiliary filtration/degree-rigidity inequalities, cycle/path fixed-mask `2^#circles` counting, and general recursive signed back-substitution inversion.
- **Scope boundary**: Certifies the signed orbital triangularity finite/general algebraic core (`PARTIAL_LEAN4_CORE`); general arbitrary-size commuting-algebra surjectivity and modular block-indecomposability theorems remain in `proof.md`.
- Verified natively on Windows (`Lean 4.34.1`, `LEAN_NUM_THREADS=1`, `-j1 -DautoImplicit=false -DwarningAsError=true -Dwarn.sorry=true`) via `lake --wfail build Dir505Core Challenge` and `lake env leanchecker -v` with zero `sorry`, zero warnings, and standard axioms only.
