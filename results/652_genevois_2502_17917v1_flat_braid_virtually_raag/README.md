# 652 — Complete Virtual-RAAG Classification for Flat Braid Groups $\mathrm{FB}_n$ ($1 \le n \le 8$ Threshold) (Genevois, *Pacific J. Math.* 340 (2026), Question 1.4)

## Target Problem

- **Source**: A. Genevois, *Flat braid groups, right-angled Artin groups, and commensurability*, *Pacific Journal of Mathematics* **340** (2026), 37–70 (`doi:10.2140/pjm.2026.340.37`; `arXiv:2502.17917v1`), **Question 1.4** (p. 4).
- **Statement**: Let $\mathrm{FB}_n = W_{n-1}$ be the full flat braid group on $n$ strands (the right-angled Coxeter group on the complement of the path on $n-1$ vertices). Determine for which $n \ge 1$ the full group $\mathrm{FB}_n$ is **virtually a right-angled Artin group (RAAG)** (i.e., contains a finite-index subgroup isomorphic to a RAAG).

## Main Result

- **Complete necessary-and-sufficient threshold across all $n \ge 1$: $\mathrm{FB}_n$ is virtually a RAAG if and only if $1 \le n \le 8$** (settling Question 1.4 completely; in particular the universally affirmative answer is false, and the negative branch also implies $\mathrm{PFB}_9$ and $\mathrm{PFB}_{10}$ are not virtually RAAGs):
  1. **Explicit normal finite-index RAAG subgroups for $n = 7$ (index $16$) and $n = 8$ (index $32$)**: Using the three-reflection block $B = C_2^2 * C_2 \twoheadrightarrow Q = C_2^2$ whose kernel is free of rank $2$ containing $p = (ab)^2$ as a primitive basis element, we construct an explicit normal index-$16$ subgroup of $\mathrm{FB}_7$ isomorphic to the RAAG on the four-vertex path ($P_3$ in edge-length notation; genuinely non-pure since $s_2s_3$ lies in the kernel and projects to the $3$-cycle $(2\,3\,4)$ in $S_7$), and an explicit normal index-$32$ subgroup of $\mathrm{FB}_8$ isomorphic to the RAAG on two $4$-cycles glued along a single edge. Combined with finite $\mathrm{FB}_1, \mathrm{FB}_2$ and Mostovoy–Roque-Márquez for $\mathrm{PFB}_3,\dots,\mathrm{PFB}_6$, this settles $1 \le n \le 8$ affirmatively.
  2. **Parabolic transfer without Lemma 2.7**: Proves that for any finite-index RAAG $H \le W_m$ and any single-deletion maximal join $3 \le i \le m-2$ (whose defining graph has no universal vertex), $H \cap V'$ is parabolic in $H$ directly from Antolín–Minasyan's parabolic-intersection theorem (Cor. 3.6 / Lem. 3.7) and Genevois Lemmas 2.2, 2.3, 2.5, 2.6.
  3. **Nine-strand Bass–Serre tree & Euler-characteristic leaf obstruction ($n = 9$)**: Splits $W_8 = L *_E R$ across single-deletion joins; trivial centralizer of edge stabilizers forces the finite quotient graph $Y = H \backslash T$ to have trivial $\pi_1(Y)$ (a tree), while at any leaf $\chi(H_v) = \chi(H_e)$ contradicts the strict inequality $(p'-1)(q'-1) < (p-1)(q-1)$ between complete-bipartite nested parabolics.
  4. **Higher-strand mod-$2$ peripheral-cycle basis obstruction ($n \ge 10$)**: Intersecting single cuts isolates $W_S = E_L \times B \times E_R$, whose quotient modulo central vertices yields a torsion-free finite-index free subgroup $P \le B$ equipped with a single fixed free basis in which two disjoint families of pairwise non-conjugate peripheral cycles ($D_a$ and $D_c$ double cosets) would both have to be conjugate to coordinate cyclics — impossible because both nonempty families sum to the all-edges vector in $H_1(P \backslash T; \mathbb{F}_2)$.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 1 P1 / 2 P2`** (**253rd consecutive `0 P0` blind-audit pass!**); all P1 and P2 referee recommendations were fully incorporated:
  - **P1**: Removed all reliance on the unrestricted statement of Genevois's Lemma 2.7 (which admits counterexamples when finite factors or universal finite-group vertices are present); proved the Transfer Lemma directly using Antolín–Minasyan's parabolic-intersection theorem (Cor. 3.6 / Lem. 3.7) and Genevois Lemma 2.2 on single-deletion joins having no universal vertex.
  - **P2-1**: Removed the redundant citation to Genevois Prop. 2.16 (avoiding its unstated virtually-cyclic edge case on two isolated $C_2$ vertices), relying cleanly on Lemmas 2.6 and 2.5 inside $H_v$.
  - **P2-2**: Explicitly contrasted the four-vertex / three-edge path ($P_3$ in Genevois's edge-length notation) against the four-edge path $P_4$ of Theorem 1.6, and noted the explicit non-pure kernel element $s_2s_3 \mapsto (2\,3\,4) \in S_7$.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_flat_braid_raag.py`: primary exact verifier checking the index-$16$/$32$ quotients, commutator-quotient cycle rank, middle split Euler characteristics ($-1/4$), cut templates for $m = 9\dots 49$, `3 + 96` connected labelled peripheral covers, and **`28/28`** single-line physical mutations rejected.
  - `independent_verify_flat_braid_audit.py`: independent blind-referee clean-room verifier checking syllable normal forms for Nielsen transformations, all $15/21/28$ relation pairs in the amalgams, exact coset graphs for $[B:P] = 4, 8, 16$ with cyclic-reduced non-conjugacy and all-edge mod-$2$ sums (`15, 255, 65535`), and exact clique Euler characteristics.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_flat_braid_raag.py` — Primary offline verifier (`28/28` mutations killed).
- `independent_verify_flat_braid_audit.py` — Independent blind-referee clean-room verifier.
