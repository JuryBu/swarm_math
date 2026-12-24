# Sharp Vertex-Merged Hypermetric Constants & Two Subvarieties of Tang–Wang (`arXiv:2612.38194v1`) Conjecture 1.6

## Target Problem & Scope

**Hao Tang and Larry X.W. Wang (`arXiv:2612.38194v1`, 23 Dec 2026), Conjecture 1.6 / Proposition 1.7** (*Sharp optimal bounding constants of bounded ratios for Lorentzian matrices*):
Let $\mathcal{L}_n^+$ be the cone of entrywise positive real symmetric $n \times n$ Lorentzian matrices (at most one positive eigenvalue). Conjecture 1.6 asks whether $C(h) = \sup_{P\in\mathcal{L}_n^+} R_h(P) \le 2^{d(h)}$ for every hypermetric vector $h\in\mathbb{Z}^n$ ($\sum h_i = 1, d(h)>0$), equivalently $C(u_s) = 2^s$ for $u_s = (1^{s+1}, (-1)^s)$, i.e. $\sup \mathcal{F}_s(a,b,q) = 1$ in the light-cone Möbius representation.

**Exact scope**: General non-coinciding, non-collapsed configurations for $s \ge 4$ remain open. The results below unconditionally settle three infinite structural families of Conjecture 1.6 across **all** $s \ge 1$ and isolate the pre-normalization boundary trap.

## Main Results (Independently Zero-Code-Shared Audited)

1. **Theorem 1 — Sharp Optimal Constant & Extremal Matrix Inertia for the Vertex-Merged Hypermetric Family $h = (-s, 1^{s+1})$ ($\forall s \ge 1$)**:
   Via inverse stereographic projection onto the unit sphere $S^{d_E}$ and AM–GM on $\sum_{i<j}(1-\langle v_i, v_j\rangle) \le \frac{(s+1)^2}{2}$ (attained uniquely by a centered regular simplex $\langle v_i, v_j\rangle = -1/s$),
   $$C\bigl((-s, 1^{s+1})\bigr) = \left(1 + \frac{1}{s}\right)^{\binom{s+1}{2}} \quad (\forall s \ge 1),$$
   yielding the exact doubling bridge $C_B(s+2) = 2\cdot C((-s,1^{s+1}))$ to Tang–Wang Theorem 1.5. The explicit boundary witness $P_* \in \partial\mathcal{L}_{s+2}^+$ ($p_{00}=s$, $p_{0i}=s$, $p_{ii}=0$, $p_{ij}=s+1$) has Schur complement $S = J_{s+1} - (s+1)I_{s+1}$ with exact inertia $(n_+, n_-, n_0) = (1, s, 1)$.

2. **Theorem 2 — Strict Subvariety Bounds for All $s \ge 2$ (and Exact Equality at $s = 1$)**:
   - **Coinciding-center subvariety ($a_i = b_i$)**:
     $$\mathcal{F}_s(a, a, q) = \prod_{1\le i<j\le s}\left(1 - \frac{q_i q_j}{(|a_i-a_j|^2+q_i)(|a_i-a_j|^2+q_j)}\right) < 1 \quad (\forall s \ge 2),$$
     with exact boundary equality $\mathcal{F}_1(a_1,a_1,q_1) = 1$ at $s = 1$.
   - **Collapsed-negative equal-radius subvariety ($b_1=\cdots=b_s=b$, $q_1=\cdots=q_s=q>0$)**:
     $$\mathcal{F}_s(a, b\mathbf{1}, q\mathbf{1}) \le 2^{-s}\left(1 + \frac{1}{s}\right)^{\binom{s+1}{2}} < 1 \quad (\forall s \ge 2),$$
     since $\varphi(s) = \frac{s+1}{2}\ln(1+1/s)$ is strictly decreasing with $\varphi(1) = \ln 2$ (equality $\mathcal{F}_1 = 1$ at $s=1, a_1=b$). Symmetric block-collapsed orbits satisfy the corresponding block-product bound $\le 1$.

3. **Remark — Light-Cone Möbius Pre-Normalization Requirement**:
   Projecting negative centers into the affine hull of positive points before sending $\tilde{a}_{s+1}\to\infty$ on the Minkowski light cone produces a spurious strict bound $8/9 < 1$ even at $s=1$ ($a_1=0, a_2=2, b_1=1, q_1=1$), confirming the exact order of reduction required for valid upper bounds.

## Independent Verification

- Script: `verify_tang_wang_38194_families.py` (pure 7-bit ASCII, zero floating-point arithmetic, zero division operators, Python 3.9+ stdlib only).
- Verifies exact rational constants $C((-s,1^{s+1}))$, witness evaluation $R(P_*)$, strict $2^{-s}C < 1$ for $s\ge 2$ and exact equality at $s=1$ across $s=1\ldots 8$, exact Schur-complement eigenstructure $(1,s,1)$ for all $s=1\ldots 8$, coinciding-center and block-collapsed grids, the $8/9$ pre-normalization trap, and **18** self-contained source-mutation negative controls.
- Verified byte-for-byte identical under both `python -B -S` and `python -B -S -O` on native Windows with empty `stderr`.
