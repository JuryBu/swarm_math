# 648 — Complex Symmetry on a Two-Level Infinite Broom with Nondensely Defined Square (Budzyński, *Ann. Funct. Anal.* 16 (2025), Example 6)

## Target Problem

- **Source**: P. Budzyński, *On complex symmetric weighted shifts. II*, *Annals of Functional Analysis* **16** (2025), no. 3, article 46 (`doi:10.1007/s43034-025-00429-1`; `arXiv:2503.10583v1`), **Section 4, Example 6** (eq. (21) / journal eq. (4.6)).
- **Statement**: Let $S$ be the maximal densely defined weighted shift on the two-level infinite broom tree ($0 \to (1,j) \to (2,j)$, $j \ge 1$) with positive weights $a = (a_n) \in \ell^2(\mathbb{N})$ and $D = \operatorname{diag}(d_n)$ satisfying $\sum_{n=1}^\infty d_n^2 a_n^2 = \infty$ (so $a \notin \mathcal{D}(D)$ and $\mathcal{D}(S^2)$ is not dense). Budzyński proved $S$ cannot be complex selfadjoint ($S \neq CS^*C$ for every conjugation $C$) and left open whether $S$ can be complex symmetric ($S \subseteq CS^*C$ for some conjugation $C$).

## Main Result

- **Complete affirmative resolution for EVERY admissible weight sequence (without any lower bound on $d_n > 0$) + two independent exact-domain proofs + explicit elementary sine-basis model + full codimension spectrum $m \in \mathbb{Z}_{\ge 0}$**:
  1. **Projected-inverse polar factor with unbounded inverse (Lemma 2 & Theorem 1)**: For $B = D^{-1}$ (allowed to be unbounded) and any finite-dimensional $J$-invariant complex subspace $F$ with $F \cap \mathcal{D}(D) = \{0\}$, the projected inverse $A = (I - P_F)B$ is closed (since $\operatorname{graph}(B) + (0 \oplus F)$ is closed), injective, and has dense range in $F^\perp$. Its polar factor $V$ is a real isometry onto $F^\perp$ satisfying $BVx = A^*Vx = |A|x$ on $\mathcal{D}(B)$, making $VD$ symmetric on $\mathcal{D}(D)$ without ever applying $D$ to $F$. Taking $F = \mathbb{C}g$ ($g = a/\|a\|$) yields an explicit conjugation $C$ with $S \subsetneq CS^*C$ for every admissible positive weight sequence (and every nonzero complex weight sequence via recursive diagonal unitary phase absorption).
  2. **Independent 1D closed-graph nilpotent extension proof**: Adjoining the single vector $((0, g, 0), 0)$ to $\operatorname{graph}(S)$ yields a closed, densely defined square-zero extension $N$ with $\ker N = K = \mathbb{C}g \oplus H_{\mathrm{leaf}}$ and polar unitary $U: K^\perp \to K$, giving $S \subsetneq N = C_N N^* C_N \subseteq C_N S^* C_N$ directly on exact domains.
  3. **Elementary sine-basis model without operator square roots (§3)**: On $L^2(0,1)$ with Dirichlet sine basis $s_n(t) = \sqrt{2}\sin(n\pi t)$, $d_n = \sqrt{(n\pi)^2 + c^2}$, and $a_n = \langle e^{-ct}, s_n \rangle$, the reflected differential operator $T = R(\partial_t + c)$ on $H_0^1(0,1)$ gives an explicit closed-form isometry $V s_n = T s_n / d_n$ with $\operatorname{ran}(V) = f^\perp$.
  4. **Arbitrary leaf-image codimension (§4)**: Every finite positive codimension $m \ge 1$ of $C(H_{\mathrm{leaf}})$ inside $\ker S^*$ is realized for *every* admissible shift by partitioning $\mathbb{N}$ into $m$ divergent blocks; moreover, codimension $0$ ($C(H_{\mathrm{leaf}}) = \ker S^*$) also occurs under $h = D^{-1}a \in \ell^2 \setminus \operatorname{ran} D$ (explicit alternating sequence $d_{2n}=n, d_{2n-1}=n^{-1}$) while still keeping $S \subsetneq CS^*C$, proving kernel matching does not imply complex selfadjointness.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 2 P1 / 2 P2`**; every P1 and P2 referee recommendation was fully incorporated:
  - **P1-1**: Explicitly credited P. Niemiec (*Adv. Oper. Theory* 5 (2020), `10.1007/s43036-020-00058-6`, Prop. 1) for the bounded-inverse ($B$ bounded) missing-subspace isometry correspondence, R. T. W. Martin (`arXiv:2205.15925v1`, Thm. D), and Garcia–Wogen (`arXiv:0907.3761`, `arXiv:1206.5523`) for bounded square-zero block ancestors, clearly explaining why unbounded $B = D^{-1}$ and unbounded $S, N$ require our closed-graph domain arguments.
  - **P1-2**: Quantified the abstract precisely to *"with nonzero edge weights"* (matching Theorem 1).
  - **P2-1 & P2-2**: Clarified *"a $J$-invariant complex subspace $F$ of complex dimension $m$, spanned by real vectors"* in §4, and explicitly wrote out the polar projection identities $UU^* = Q$, $U^* = U^*Q$, and $WD = VU^*D = VU^*QD = VL$ on $\mathcal{D}(D)$.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_broom_complex_sym.py`: exact Gaussian-rational broom Gram/involution/intertwining checks, rational projected-inverse polar block with 1D defect, exact Dirichlet-polynomial integrations (49 pairs) + **`36/36`** single-line physical mutations rejected (`--mutate`).
  - `independent_verify_broom_audit.py`: independent blind-referee clean-room verifier executing **`4,672`** exact rational checks across non-invariant positive $B$, tilted rectangular graph sections ($m=1,2,3,5$), codimension-0 double polar decomposition ($UU^*=Q, U^*=U^*Q, WD=VL$), and exact trigonometric/exponential sine-basis integrations (verified against 12 negative-control mutations).

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_broom_complex_sym.py` — Primary offline verifier (`36/36` mutations killed).
- `independent_verify_broom_audit.py` — Independent blind-referee clean-room verifier (`4,672` exact checks).
