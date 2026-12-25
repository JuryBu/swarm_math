# Normal Subset Squaring in Finite Classical Groups: Unitary, Centerless Orthogonal, and Binary Linear Bounds for Larsen's ICM 2022 Section 4 Problem

## Target Problem, Main Results Overview, Attribution, and Scope

- **Target Problem**: **M. Larsen**, *Character estimates for finite simple groups and applications* (ICM 2022 Lecture; *Proc. ICM 2022*, Vol. 3, EMS Press, **§4, *Products of conjugacy classes***, pp. 1629–1630). For a finite simple group $G$ and a normal (conjugacy-invariant) subset $S \subseteq G$, Larsen asks whether sufficiently high density $|S|/|G|$ forces $S^2 \cup \{1\} = G$. We work in the **fixed-field, unbounded-rank** regime and explicitly distinguish inverse-closed ($S = S^{-1}$) from non-inverse-closed ($S \neq S^{-1}$) normal subsets.
- **Overview of Quantitative Bounds and Exact Extremal Densities**:

| Classical Group Family | Parameters | Inverse-Closed? | Omitted Target $h$ | Proven Lower Bound / Exact Value |
|---|---|---|---|---|
| **Projective unitary** $\mathrm{PSU}_n(q)$ | Any prime power $q$, $n \ge 2$, $q + 1 \nmid n$ (simple for $n \ge 4$) | Yes ($S = S^{-1}$) | $\operatorname{diag}(\omega, \dots, \omega, \omega^{1-n}) Z$ ($\omega \in \mu_{q+1} \setminus Z$) | $\min\{L_q/(2|U_{q+2}|),\, 1/|U_{M+q+2}|\} > 0$ (all-$q$ explicit rational bound) |
| **Binary unitary** $\mathrm{PSU}_n(2)$ | $q = 2$, $n \ge 2$, $3 \nmid n$ (simple for $n \ge 4$; $n = 2$ non-simple) | Yes ($S = S^{-1}$) | Same ($\omega \in \mu_3 \setminus \{1\}$) | $s_n \ge 1/99$ for all $n \ge 2, 3 \nmid n$; $\lim_{3 \nmid n} s_n = F_2(1)\sum_{j \ge 2} a_j \ge F_2(1)/18 > 1/98$ |
| **Centerless odd-$q$ orthogonal** $\Omega(V)$ | $\Omega_{2n+1}$ ($n \ge 4$); $\Omega^+_{2n}$ ($q \equiv 3(4)$, odd $n \ge 5$); $\Omega^-_{2n}$ ($q \equiv 3(4)$, even $n \ge 6$); $\Omega^-_{2n}$ ($q \equiv 1(4)$, $n \ge 5$) | Yes ($S = S^{-1}$) | $I_L \perp (-I_W) \in \Omega(V)$, $\dim L \le 2$ | $c_\Omega(q) = b_W(q)/(4 q^6) > 0$, $b_W(q) = \min\{(4 q^{28})^{-1},\, (19/(864|O_4^+(q)|))^2 / q^{100}\}$ |
| **Binary linear (small rank)** $\mathrm{GL}_n(2)$ | $n = 3, 4, 5, 6$ | No (unrestricted normal $S$) | Global maximum over all $h \neq 1$ | $\alpha = \mathbf{25/168},\; \mathbf{1457/20160},\; \mathbf{6607/1249920},\; \mathbf{7367077/447971328}$ (strict jump at $n = 6$) |
| **Binary linear (all ranks)** $\mathrm{GL}_n(2)$ | $q = 2$, every $n \ge 6$ | No ($S \neq S^{-1}$) | Entire transvection class ($\operatorname{rank}(t - I) = 1$) | $\alpha(\mathrm{GL}_n(2)) \ge \mathbf{5/24696}$ (family limit $\prod_{j \ge 1}(1 - 8^{-j})^2 / 3528$) |

- **Three-Tier Prior-Art Attribution**:
  1. *Counting, cycle-index, determinant-coset, and derangement precedents*: **Fulman** (`arXiv:math/9712239`, Thms. 10, 18), **Fulman–Neumann–Praeger** (*Mem. AMS* **176**(830)), **Neumann–Praeger** (*JLMS* **58**, 1998, 564–586), **Britnell** (*J. Group Theory* **9**, 2006, 547–569, determinant Fourier structure for $\mathrm{SU}$), **Fulman–Garzoni–Guralnick** (`arXiv:2403.17291`, Thms. 2.4, 2.6, §5, Appendix: $\mathrm{SU}$ coset sieve and $q = 2, t = 1$ limit matching $F_2(1)$), **Fulman–Guralnick** (`subspace04_13_2015v2.pdf`, Thm. 9.24(1): odd-$q$ $\Omega^\pm$ regular semisimple eigenvalue-avoidance asymptotic limit $\ge 0.348$), **Burness–Fusari** (`arXiv:2409.01043`, Thm. E, Rem. 1.8), **Larsen–Shalev–Tiep** (*Forum Math. Sigma*, Thm. A), and **Nielsen** (`arXiv:2606.17885v2`, Thm. 1.4, immediately yielding $D_n^2 = \mathrm{GL}_n(2)$ for all $n \ge 5$).
  2. *Polynomial-rank Lipschitz obstruction and reciprocal companion-block mechanism*: **O. Sheinfeld** (`arXiv:2609.22004v1`, §§2.5, 5–8; Lemma 6.1, Thm. 6.2, Thm. 8.2, Rem. 8.3).
  3. *Delimited contributions of this monograph*: (a) the inverse-closed $\mathrm{PSU}_n(2)$ density bound $s_n \ge 1/99$ for all $n \ge 2, 3 \nmid n$ (simple for $n \ge 4$) with exact $C_3$ convolution $s_2, \dots, s_{20}$, endpoint-corrected domination ($D_0 = 3$), exact $B_{18}$ tail gap, and explicit all-$q$ rational bounds; (b) uniform finite-dimensional explicit rational bounds $c_\Omega(q) > 0$ across all four centerless odd-characteristic orthogonal families via Cayley transform, a self-contained $4$-dimensional dual-spinor calibrator, and Burnside/Witt-extension second moment (with explicit degenerate-span Witt extension inside non-degenerate $W_0$); (c) exact extremal non-covering densities $\alpha(\mathrm{GL}_n(2))$ for $n = 3, 4, 5, 6$ (verified by both bit-matrix enumeration and lossless splitting-prime Frobenius reconstruction from CTblLib 1.3.4) and the six-line first-moment all-$n \ge 6$ bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$.
- **Honest Scope Boundaries**:
  - For $\mathrm{GL}_n(2)$, the lower bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$ answers the specialization of Larsen's ICM 2022 §4 question to **non-inverse-closed** normal subsets negatively; it does **not** prove existence of $\lim_{n \to \infty} \alpha(\mathrm{GL}_n(2))$, does **not** claim to be the first counterexample to Larsen's general problem, and leaves the **inverse-closed** ($S = S^{-1}$) variant in $\mathrm{GL}_n(2)$ open.
  - The projective rank barriers for $q + 1 \mid n$ in $\mathrm{PSU}_n(q)$, for central $\mathrm{P}\Omega_{2n}^\epsilon(q)$ ($q^n \equiv \epsilon \pmod 4$), and for odd-$q$ $\mathrm{PSp}_{2n}(q)$ reflect limitations of this rank-obstruction mechanism rather than impossibility proofs.
  - Existential covering results such as **Larsen–Tiep** (`arXiv:2403.09047v2`, *Character estimates for finite classical groups and the asymptotic Thompson Conjecture*; v1 *Thompson's Conjecture for Large Unitary Groups*) carry the opposite quantifier and do not conflict with the constructions here.

## Main Result Summary

1. **Projective Unitary Groups $\mathrm{PSU}_n(q)$ ($q + 1 \nmid n$) and $\mathrm{PSU}_n(2)$ (`proof.md`, §2)**:
   - Taking $h = \operatorname{diag}(\omega, \dots, \omega, \omega^{1-n})$ ($\omega \in \mu_{q+1} \setminus Z$) and center-saturated $\widetilde{S} \subset \mathrm{SU}_n(q)$ (geometric eigenspace $\dim \ker(g - \alpha I) \ge 2$ for some $\alpha \in Z$, avoiding $\mu_{q+1} \setminus \{\alpha\}$) excludes **every** projective lift $z h$ from $\widetilde{S}^2$.
   - The exact scalar-block stratum formula $d B_m / |U_k|$ holds specifically when **$\gcd(m, q + 1) = 1$** (sharp counter-stratum $(q, n, k, m) = (2, 5, 2, 3)$: $\mathrm{GU}_5(2)$ density $1/81$ vs. $\mathrm{SU}_5(2)$ density $0$, matching $\mathrm{GU}_3(2)$ determinant-coset avoidance counts `0, 72, 72` out of `216, 216, 216`).
   - For $q = 2, 3 \nmid n$, exact $C_3$ Fourier deconvolution yields $s_n = \sum_{j=0}^n a_j D_{n-j}$ with $D_m = B_m + 2 b_m$, where **$D_0 = 1 + 2 = 3$** (giving $s_2 = 3 a_2 = 1/6$ and boundary term $3 a_n \to 0$) while $0 \le D_m \le 1$ for $m > 0$. Uniform domination $0 \le D_m \le 3$, exact evaluation of $s_2, \dots, s_{20}$ ($s_4 = 107/3240$, $s_5 = 3019/213840$), and the positive tail gap $B_{18} - 2 \cdot 3^{-10} - 2 \cdot 7^{-6} - 18/98 = 38345177122866843624550381823223023 / 188506175172462206666453420581791601125 > 0$ prove $s_n \ge 1/99$ for all $n \ge 2, 3 \nmid n$ and $\lim_{n \to \infty, 3 \nmid n} s_n = F_2(1) \sum_{j \ge 2} a_j \ge F_2(1)/18 > 1/98$.

2. **Centerless Odd-Characteristic Orthogonal Groups (`proof.md`, §3)**:
   - Across all four centerless families ($\Omega_{2n+1}$ for $n \ge 4$; $\Omega^+_{2n}$ for $q \equiv 3 \pmod 4$, odd $n \ge 5$; $\Omega^-_{2n}$ for $q \equiv 3 \pmod 4$, even $n \ge 6$; $\Omega^-_{2n}$ for $q \equiv 1 \pmod 4$, $n \ge 5$), fixing a non-degenerate $k$-space $U$ ($k = 3$ odd dim; $k = 4$ plus-type even dim) and avoiding $\pm 1$ on $W_0 = U^\perp$ excludes $h = I_L \perp (-I_W)$ ($\dim L \le 2$).
   - The Cayley transform on skew-adjoint operators gives $b \ge 19/864$ on $O_{2r}^\epsilon(q)$ ($2r \ge 6$); the $4$-dimensional hyperbolic calibrator $P = D \oplus D^\vee$ provides both spinor classes via $\theta(\operatorname{diag}(M, M^{-T})) = \det(M) \bmod (\mathbb{F}_q^\times)^2$; Burnside's lemma and Witt extension (justified for possibly degenerate spans inside non-degenerate $W_0$) bound the second moment by $q^{100}$; and trace-norm models cover $3 \le s \le 4$, yielding the explicit finite-dimensional lower bound $c_\Omega(q) > 0$.

3. **Binary Linear Groups $\mathrm{GL}_n(2)$ (`proof.md`, §4)**:
   - Derangements cover every element ($D_n^2 = \mathrm{GL}_n(2)$) for all $n \ge 3$ (Nielsen Thm. 1.4 for $n \ge 5$, exact minima `12`, `1568`, `807168` for $n = 3, 4, 5$, plus elementary transvection induction).
   - Exact per-target independent-set optimization across all non-identity targets gives $\alpha(\mathrm{GL}_3(2)) = 25/168$, $\alpha(\mathrm{GL}_4(2)) = 1457/20160$, $\alpha(\mathrm{GL}_5(2)) = 6607/1249920$ (all $8$ derangement classes optimal), and $\alpha(\mathrm{GL}_6(2)) = 7367077/447971328$ (unique optimal target `2A` of size $1953$, strict non-monotone jump; $216,000$-entry tensor SHA-256 `1884edca...` verified across two splitting primes from CTblLib 1.3.4 `ctoline5.tbl`, SHA-256 `d8645054...`).
   - Fixing two companion blocks $C \oplus C$ of $p(X) = X^3 + X + 1$ (centralizer $|\mathrm{GL}_2(8)| = 3528$) with a $(p, p^\vee)$-avoiding complement $W \in \mathrm{GL}_{n-6}(2)$ excludes all transvections by Sheinfeld's polynomial-rank Lipschitz bound, and a six-line first-moment bound on simple-module embeddings ($\mathbb{E}[N_p(W)] = 1$, each occurrence giving $\ge 7$ embeddings) yields $\alpha(\mathrm{GL}_n(2)) \ge (5/7)/3528 = 5/24696$ for every $n \ge 6$.

## Files & Reproducible Verification

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained research monograph (Sections 1–6), three-tier prior-art attribution, complete proofs across unitary, centerless orthogonal, and binary linear families, exact rational tables for $s_2, \dots, s_{20}$ and $\mathrm{GL}_3(2)$–$\mathrm{GL}_6(2)$, literature comparison table, and 24-entry primary bibliography |
| [`verify_larsen_s4_classical_groups.py`](verify_larsen_s4_classical_groups.py) | Standalone Python 3.9+ stdlib-only exact integer/`Fraction` verifier (offline, pure 7-bit ASCII, pure LF, $\le 115$ cols, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`) with 30 physical temporary-file source-mutation tests executed in both `-B -S` and `-B -S -O` modes |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_larsen_s4_classical_groups.py
PYTHONUTF8=0 python -B -S -O verify_larsen_s4_classical_groups.py
# Optional direct check against the unpacked CTblLib 1.3.4 file:
python -B -S verify_larsen_s4_classical_groups.py --source ctoline5.tbl
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13, `PYTHONUTF8=0` and `PYTHONUTF8=1`)**:
- Source file `verify_larsen_s4_classical_groups.py`: `29,343` bytes, SHA-256 `d67dd788bfd73e2bd2ff192c4438dd4c8780ef9ff7c2376c4a1794c0c87795b2` (max line width `107 <= 115`, pure 7-bit ASCII, pure LF, Python 3.9 AST validated).
- Across all $4$ flag/encoding combinations (`-B -S` and `-B -S -O` $\times$ `PYTHONUTF8=0` and `1`): runtime `13.5s`–`17.2s`, exit code `0`, `0` bytes on `stderr`, `30/30` physical semantic source mutants killed cleanly in both `-B -S` and `-B -S -O` modes ($60$ child process rejections), and byte-identical `2,463`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `78a5a750163bcbac981ad280f936d11ad40c1258f0e7399ff4ffab93cb8e4f4d`.
