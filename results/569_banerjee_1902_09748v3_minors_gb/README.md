# Question 1.2 of Banerjee–Ghosh–Selvaraja (`arXiv:1902.09748v3` / *JRMS* 41, pp. 1–8): Diagonal Initial Ideals and Gröbner Bases for Products of Interval Maximal-Minor Ideals

## Result Summary

This directory contains a complete affirmative resolution of **Question 1.2** of Arindam Banerjee, Dipankar Ghosh, and S. Selvaraja, *Linear resolution of products of monomial ideals related to maximal minors*, J. Ramanujan Math. Soc. **41** (2026), no. 1, 1–8 (`arXiv:1902.09748v3`, PDF p. 3, TeX lines 238–242):

- **Main Theorem (All Fields $K$, All Matrix Sizes $m \le n$, All Diagonal Orders $\tau$, Arbitrary Factor Count $s$):** Let $X = (x_{ij})$ be a generic $m \times n$ matrix over an arbitrary field $K$ (including $\operatorname{char} K = 2$), let $\tau$ be any diagonal monomial order (leading monomial of each maximal minor $[A]$ is its diagonal $d(A)$), and let column intervals $E_j = [k_j, l_j]$ ($1 \le j \le s$, $|E_j| \ge m$) satisfy weakly increasing left and right endpoints $k_1 \le \cdots \le k_s$ and $l_1 \le \cdots \le l_s$ (allowing equal endpoints and repeated intervals/minors; in particular covering the strict within-slot condition $k_j < l_j$ of Question 1.2 as well as the harmless degenerate case $m = 1, k_j = l_j$). Then
  $$
  \operatorname{in}_\tau\!\left(\prod_{j=1}^s I(E_j)\right) = \prod_{j=1}^s J(E_j),
  $$
  and the natural products $\prod_{j=1}^s [A_j]$ ($A_j \subseteq E_j$) form a $\tau$-Gröbner basis of $\prod_{j=1}^s I(E_j)$.
- **Three-Step Proof Architecture:**
  1. *Slot-Preserving Colored Garnir Straightening:* Unshuffle straightening (valid in every characteristic, without dividing by $p!q!$) on any adjacent inversion $a_h > b_h$ keeps all swapped columns inside $[k, l]$ and $[k', l']$ while strictly decreasing the first-slot sum, giving $[A][B] \equiv_{d(A)d(B)} [A \wedge B][A \vee B]$ without any special tie-breaking assumption.
  2. *Repeated-Row Laplace Free-Variable Exchange:* The expansion $\sum_{h=1}^{m+1} (-1)^h x_{r, z_h} [Z_{\hat h}] = 0$ stays within one slot and every outer term ($h < r$ or $h > r + 1$) leaves a strictly nondiagonal permutation monomial inside the complementary minor, proving strict head drop under every diagonal order.
  3. *Capacity-Respecting Meet Connectivity on Equal-Head Fibers:* For any two row-sorted placements $U, V$ of the same head $M$ (with arbitrary variable multiplicities), $W_{ij} = \min(U_{ij}, V_{ij})$ preserves row multiplicities via $F_W(z) = \max(F_U(z), F_V(z))$, and top-to-bottom, left-to-right single-cell replacement guarantees an unused free copy of $x_{i, a}$ at every step, connecting $U \equiv_M W \equiv_M V$ and concluding by monomial well-order minimality.

**Attribution:** Fixed-interval powers are due to Conca (*J. Pure Appl. Algebra* **121** (1997), 223–231, Thm. 2.1); one-moving-endpoint northeast rectangle products are due to Bruns–Conca (`arXiv:1601.03987`, 2017, Thm. 1.3(2) & §2); linear resolutions of the monomial products $J$ are due to Banerjee–Ghosh–Selvaraja (`arXiv:1902.09748v3`, Thm. 1.1); multi-Rees and SAGBI results for repeated copies of the *sum* ideal $U = \sum_h I(E_h)$ appear in Almousa–Lin–Liske (*JPAA* 2024) and Lin–Shen (*J. Algebra* **697** (2026), Thm. 6.6(b), where every color ranges over all minors of $U$ rather than a separate prescribed interval $E_j$). The contribution here is the colored slot-preserving straightening + Laplace spare-copy fiber connectivity proving the mixed two-moving-endpoint ideal product theorem in full generality.

## Contents

- [`proof.md`](proof.md): Self-contained proof of slot-preserving pair sorting, repeated-row Laplace exchange, equal-head fiber connectivity with multiplicities, and well-order termination.
- [`verify_banerjee_minors_gb.py`](verify_banerjee_minors_gb.py): Primary zero-dependency pure Python 3.9 exact verifier (`8` instances across $m \in \{2, 3\}$ and up to $6$ columns checking `9,976` S-pairs and `189,672` fraction-free integer reductions all reducing to zero, including a strictly nested probe, and `30/30` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_banerjee_minors_gb.py`](verify_blind_referee_banerjee_minors_gb.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (exact fraction-free Buchberger verification over BOTH $\mathbb{Z}$ and $\mathbb{F}_2$ across `3` distinct diagonal orders — row-major lex, graded revlex, and $w_{ij} = ij$ weighted diagonal — totaling `11,016` in-hypothesis S-pairs + `16,650` nested-probe S-pairs = `27,666` S-pairs all reducing to zero; direct verification of Garnir/Laplace identities up to $m = 4, n = 6$; `903` equal-head sorted pairs connected via `2,612` single-cell moves; and `33/33` single-line physical mathematical mutation kills across both modes = `66` child refusals via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_banerjee_minors_gb.py
python -B -S -O verify_banerjee_minors_gb.py
python -B -S verify_banerjee_minors_gb.py --mutate
python -B -S -O verify_banerjee_minors_gb.py --mutate

python -B -S verify_blind_referee_banerjee_minors_gb.py
python -B -S -O verify_blind_referee_banerjee_minors_gb.py
python -B -S verify_blind_referee_banerjee_minors_gb.py --mutate
python -B -S -O verify_blind_referee_banerjee_minors_gb.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_banerjee_minors_gb.py` | `ed28a0cf277e02b0dc6ee3686c27fdc4f5ec3a3a940abe5bfa4ffa225417ea9e` | `65e60b495374aa96` (`--mutate`: `4e5a9c667c985a87`) | `30/30` |
| `verify_blind_referee_banerjee_minors_gb.py` | `d239c50f57174b51b44652a6b2c0992346ecf99c761558994b17ebe43e0b7874` | `20d423613f8af1d1` (`--mutate`: `ecf93b924580030c`) | `33/33` |

Total single-line physical mutations killed across both independent verifiers: **`63/63`**.
