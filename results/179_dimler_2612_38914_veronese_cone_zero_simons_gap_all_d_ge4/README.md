# Zero Simons Gap for Higher-Codimension Regular Complex Minimal Cones via Unitary Veronese Cones (`arXiv:2612.38914v1`, Question 6.3)

## Target Problem & Exact Scope

In **Bryan Dimler** (`arXiv:2612.38914v1`, submitted 23 Dec 2026), Question 6.3 asks whether non-flat higher-codimension regular minimal cones satisfy a uniform positive gap below the flat ceiling $a^2$ for the stability constant $d_0(C)$. We answer the **complex higher-codimension cone** part of Question 6.3 in the negative (without claiming to resolve the remaining quadratic hypercone, coassociative, or Cayley subquestions):

- **Unitary $SU(2)$-Equivariant Veronese Cones**: Let $C_{\nu_d}^2 \subset \mathbb{C}^{d+1}$ ($d \ge 2$) be the affine cone over the $SU(2)$-equivariant degree-$d$ rational normal curve with unitary homogeneous coordinates $\sqrt{\binom{d}{k}} s^{d-k} t^k$ (real dimension $4$, so $a^2 = 1$; complex codimension $d - 1 \ge 2$ for $d \ge 3$).
- **Exact Spectrum Formula (Verified by Both Peter--Weyl Homogeneous Blocks and Direct Affine-Coordinate Quotient-Metric Ritz Integration)**: By Dimler's Lemma 4.1 and Proposition 4.5 (`arXiv:2612.38914v1`, pp. 23--25) together with Dimler and Lee's Theorem 4.2 (*Proc. Amer. Math. Soc.* **153** (2025), 4411--4422), $d_0(C_{\nu_d}^2) = \min(1, 2\lambda_{-1})$, where $2\Box$ decomposes into integer-spin $S \ge 0$ tridiagonal blocks $(4/d) G_{d,S}$ ($p = d - 2$, diagonal $A_j + B_j$, off-diagonal squared $B_j A_{j+1}$ with $A_j = (S+j)(S-j+1)$, $B_j = (d-j)(j+1)$ for $j < p$, $B_p = 0$).
  - For $S < p$, embedding into the untwisted ambient bundle yields $2\Box \ge 4$.
  - For $S \ge p \ge 1$, entrywise monotonicity of $|D^{-1}|$ shows $\|D^{-1}\|_2$ is non-increasing in $S$, so the minimum eigenvalue is attained at $S = p$.
- **Complete Classification Across All Degrees $d \ge 2$**:
  - $d = 2$: $d_0(C_{\nu_2}^2) = 0$.
  - $d = 3$: $d_0(C_{\nu_3}^2) = (14 - 2\sqrt{33})/3 < 1$.
  - **Every $d \ge 4$**: $2\lambda_{-1} > 1$ and hence **$d_0(C_{\nu_d}^2) = 1 = a^2$** (zero gap). In particular, the fixed dimension/codimension pair $(n, m) = (2, 5)$ ($d = 4$, real codimension $6$) already rules out any dimension-dependent positive Simons gap. Proved via exact Sylvester minors for $p \in \{2, 3, 4, 5\}$ (and all $S \ge 0$ at $d = 4$) and an exact rational weighted diagonal-dominance identity with positive residual $(3k^2 p + 6k^2 + 5kp + 10k + 4p + 24)/[4(k+3)(k+4)] > 0$ covering every integer $p \ge 6$.

## Verification

Run `python -B -S verify_dimler_2612_38914_veronese_zero_gap.py` and `python -B -S -O verify_dimler_2612_38914_veronese_zero_gap.py` (standard library only, exact integer/rational arithmetic, 10 physical source-level mutations verified and rejected).

## Priority & Attribution Note

- **Primary source verification**: Verified against **Bryan Dimler**, *A strict stability framework for minimal cones*, `arXiv:2612.38914v1` (`2026-12-23T11:48:13Z`; `StrictStabilityFramework_Dec26.tex`, Lemma 4.1 on p. 23, Proposition 4.5 & reference to `[24, Theorem 4.2]` on p. 25, Proposition 4.7 twisted-cubic $\nu_3$ degeneration on p. 28, and Question 6.3 on p. 48; lines `L743--745` on p. 8 disclose ChatGPT Edu GPT-6.2 and Claude Opus-5.5 assistance).
- **External priority status**: Timestamped in commit `11016dff767f994f28d1526af30ccd70d1456f1d` (`2026-12-25T02:43:35Z`) with `0/15` external collisions across all B656 registries.

## References

1. Bryan Dimler, *A strict stability framework for minimal cones*, `arXiv:2612.38914v1` [math.DG] (2026), Lemma 4.1 (p. 23), Proposition 4.5 (p. 25), and Question 6.3 (p. 48). https://arxiv.org/abs/2612.38914v1
2. Bryan Dimler and Jooho Lee, *Strict stability of calibrated cones*, Proceedings of the American Mathematical Society **153** (2025), no. 10, 4411--4422, DOI: `10.1090/proc/17296`.
3. James Simons, *Minimal Varieties in Riemannian Manifolds*, The Annals of Mathematics **88** (1968), no. 1, 62--105, DOI: `10.2307/1970556`.
4. H. B. Lawson and R. Osserman, *Non-existence, non-uniqueness and irregularity of solutions to the minimal surface system*, Acta Mathematica **139** (1977), 1--17, DOI: `10.1007/bf02392232`.
5. William K. Allard and Frederick J. Almgren, *On the Radial Behavior of Minimal Surfaces and the Uniqueness of their Tangent Cones*, The Annals of Mathematics **113** (1981), no. 2, 215--265, DOI: `10.2307/2006984`.
6. Reese Harvey and H. Blaine Lawson, *Calibrated geometries*, Acta Mathematica **148** (1982), 47--157, DOI: `10.1007/bf02392726`.
