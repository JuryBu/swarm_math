# Zero Simons Gap for Higher-Codimension Regular Complex Minimal Cones via Unitary Veronese Cones (`arXiv:2612.38914v1`, Question 6.3)

## Target Problem & Exact Scope

In **Bryan Dimler** (`arXiv:2612.38914v1`, submitted 23 Dec 2026), Question 6.3 asks whether non-flat higher-codimension regular minimal cones satisfy a uniform positive gap below the flat ceiling $a^2$ for the stability constant $d_0(C)$. We answer the **complex higher-codimension cone** part of Question 6.3 in the negative (without claiming to resolve the remaining quadratic hypercone, coassociative, or Cayley subquestions):

- **Unitary $SU(2)$-Equivariant Veronese Cones**: Let $C_{\nu_d}^2 \subset \mathbb{C}^{d+1}$ ($d \ge 2$) be the affine cone over the $SU(2)$-equivariant degree-$d$ rational normal curve with unitary homogeneous coordinates $\sqrt{\binom{d}{k}} s^{d-k} t^k$ (real dimension $4$, so $a^2 = 1$; complex codimension $d - 1 \ge 2$ for $d \ge 3$).
- **Exact Spectrum Formula (Verified by Both Peter–Weyl Homogeneous Blocks and Direct Affine-Coordinate Quotient-Metric Ritz Integration)**: By Dimler's Lemma 4.1 and Theorem 4.2, $d_0(C_{\nu_d}^2) = \min(1, 2\lambda_{-1})$, where $2\Box$ decomposes into integer-spin $S \ge 0$ tridiagonal blocks $(4/d) G_{d,S}$ ($p = d - 2$, diagonal $A_j + B_j$, off-diagonal squared $B_j A_{j+1}$ with $A_j = (S+j)(S-j+1)$, $B_j = (d-j)(j+1)$ for $j < p$, $B_p = 0$).
  - For $S < p$, embedding into the untwisted ambient bundle yields $2\Box \ge 4$.
  - For $S \ge p \ge 1$, entrywise monotonicity of $|D^{-1}|$ shows $\|D^{-1}\|_2$ is non-increasing in $S$, so the minimum eigenvalue is attained at $S = p$.
- **Complete Classification Across All Degrees $d \ge 2$**:
  - $d = 2$: $d_0(C_{\nu_2}^2) = 0$.
  - $d = 3$: $d_0(C_{\nu_3}^2) = (14 - 2\sqrt{33})/3 < 1$.
  - **Every $d \ge 4$**: $2\lambda_{-1} > 1$ and hence **$d_0(C_{\nu_d}^2) = 1 = a^2$** (zero gap). In particular, the fixed dimension/codimension pair $(n, m) = (2, 5)$ ($d = 4$, real codimension $6$) already rules out any dimension-dependent positive Simons gap. Proved via exact Sylvester minors for $p \in \{2, 3, 4, 5\}$ (and all $S \ge 0$ at $d = 4$) and an exact rational weighted diagonal-dominance identity with positive residual $(3k^2 p + 6k^2 + 5kp + 10k + 4p + 24)/[4(k+3)(k+4)] > 0$ covering every integer $p \ge 6$.

## Verification

Run `python -B -S verify_dimler_2612_38914_veronese_zero_gap.py` and `python -B -S -O verify_dimler_2612_38914_veronese_zero_gap.py` (standard library only, exact integer/rational arithmetic, 10 physical source-level mutations verified and rejected).
