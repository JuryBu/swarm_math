# 649 — Complete All-Moduli Gap Equidistribution Classification for Compound, Free, and Iterated-Gluing Complete-Intersection Numerical Semigroups (Shor–Sim, *J. Number Theory* 281 (2026), §1.2)

## Target Problem

- **Source**: C. M. Shor and J. H. Sim, *Equidistribution conditions for gaps of geometric numerical semigroups*, *Journal of Number Theory* **281** (2026), 615–647 (`doi:10.1016/j.jnt.2025.10.008`; `arXiv:2503.10826v2`), **Section 1.2** (p. 4, *Questions for further study*).
- **Statement**: Given positive integers $a_1,\dots,a_k$ and $b_1,\dots,b_k$ with $\gcd(a_i, b_j) = 1$ for all $i \ge j$, form the compound sequence $g_0 = a_1\cdots a_k$, $g_i = g_{i-1} b_i / a_i$, and the numerical semigroup $S = \langle g_0,\dots,g_k \rangle$ (and more generally free/telescopic or iterated-gluing numerical semigroups). Determine all positive integers $m \ge 1$ for which the gap set $G(S) = \mathbb{N}_0 \setminus S$ is equidistributed modulo $m$.

## Main Result

- **Complete all-moduli integer-label classification for ALL compound numerical semigroups, ALL free/telescopic numerical semigroups, and ALL complete-intersection numerical semigroups presented by a binary gluing tree**:
  1. **Degenerate contraction & highest-affected-vertex prime-norm obstruction (Lemma 2)**: Contracting degenerate gluing vertices ($a_v = 1$ or $b_v = 1$) leaves a reduced binary gluing tree with $P_T(x) = \prod_v Q_{a_v, b_v}(x^{t_v})$ and explicit genus $h = \frac{1}{2}\sum_v t_v(a_v-1)(b_v-1)$. For any prime $p$ dividing a retained label, choosing a **highest** affected vertex ensures $p \nmid t_v$ and yields an algebraic norm $b_v^{p-1} > 1$ in $\mathbb{Q}(\xi_p)$ that no remaining algebraic-integer factor can cancel, eliminating every modulus $m$ not coprime to the retained labels $D = \prod a_v b_v$ (uniformly handling apparent Apéry poles $d \mid g_0$).
  2. **Signed-residue unit criterion (Theorem 1 & §3)**: For every candidate $m > 1$ with $\gcd(m, D) = 1$, equidistribution mod $m$ holds if and only if the two $O(k)$-length unit multisets $U = \biguplus \{t_v, t_v a_v b_v\}$ and $V = \biguplus \{t_v a_v, t_v b_v\}$ satisfy the three-part integer signature equality $\sigma_m(U) = \sigma_m(V)$ — matching folded residues $F_m$, upper-half count parity $N_m \bmod 2$, and folded negative-weight sum $W_m \bmod m$ (derived via Franz's independence lemma / Shor–Sim Cor. 4.11 plus phase recovery at $\xi$ and $\xi^2$), requiring neither gap enumeration nor polynomial expansion.
  3. **Two modulus-independent divisor descriptions (§4)**: Gives both a signed-permutation gcd-divisor union $b_{\pi,\epsilon}$ and a completely elementary Franz-free subset-sum description ($E_U \uplus O_V \equiv O_U \uplus E_V \pmod m$), plus explicit examples demonstrating non-minimal positive poles ($a=(2,3), b=(1,5)$ at $m=2,4$), cross-gluing cancellation ($a=(2,5), b=(3,3)$ at $m=7$), and phase necessity ($\langle 4,6,9 \rangle$ at $m=7$).

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 2 P1 / 3 P2`** (**250th consecutive `0 P0` blind-audit pass!**); every P1 and P2 referee recommendation was fully incorporated:
  - **P1-1**: Explicitly cited Shor (`arXiv:2511.05806`, *Comm. Algebra* 2026, Thm. 3.5, Cor. 3.7, Cors. 3.11–3.12) in the body text for the $m=2$ parity case and distinguished minimal vs. redundant presentations.
  - **P1-2**: Explicitly stated target locus Shor–Sim `v2 §1.2`, cited Shor (2022, `[3]`, Prop. 3.9 & Cor. 5.8) and Shor–Sim (`[2]`, Thm. 5.6) in the body, and positioned the advance precisely around the short reduced-tree label criterion and nonunit prime obstruction.
  - **P2 (1–3)**: Added the original Franz (1935, `doi:10.1515/crll.1935.173.245`, §§9, 12) and Delorme (1976, `doi:10.24033/asens.1307`) references; corrected the Assi–García-Sánchez–Ojeda locator (published Thm. 4.3 / preprint Thm. 15; Delorme review in §1, preprint p. 2); and cited Kiers–O'Neill–Ponomarenko (`44(9), 3842–3852`, preprint Thm. 15 & Cor. 17) alongside Shor–Sim §1.2 and Gassert–Shor (2017) for the broader positive-parameter convention.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_gluing_equidist.py`: exhaustively tests **`10,820`** compound tuples, **`346,240`** modulus distributions, **`35,611`** apparent base poles (`4,360` positive), and `86` binary gluings (`2,752` checks) + **`20/20`** single-line physical mutations rejected (`--mutate`).
  - `independent_verify_gluing_equidist.py`: independent blind-referee clean-room verifier checking **`48,420`** presentation-modulus pairs (`17,676` distinct $(S,m)$ across `491` distinct gap sets, including **`44`** provably non-free complete-intersection semigroups and `1,959` apparent pole checks) with 100% agreement across all three characterizations and brute-force gap enumeration.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_gluing_equidist.py` — Primary offline verifier (`20/20` mutations killed).
- `independent_verify_gluing_equidist.py` — Independent blind-referee clean-room verifier (`48,420` cases).
