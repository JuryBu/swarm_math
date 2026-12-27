# Vanishing of the Noncommutative Residue for Zero-Order Idempotents on Noncommutative Tori (`arXiv:2612.36693v1`, Question 5.10)

## Target Problem & Exact Scope

In **Gihyun Lee and Raphael Ponge** (*Spectral Geometry on Noncommutative Tori, I. Canonical Trace, Zeta Functions, and Determinants*, `arXiv:2612.36693v1`, submitted 22 Dec 2026; Section 5.4, Question 5.10, printed p. 26 / PDF p. 26), Question 5.10 asks whether $\mathrm{Res}[\Pi] = 0$ holds for every zero-order classical pseudodifferential idempotent $\Pi \in \Psi^0(\mathbb{T}^n_\theta)$ satisfying $\Pi^2 = \Pi$ (without requiring self-adjointness; note that Section 6 of `arXiv:2612.36693v1` establishes this only in odd dimension for sectorial projections of even-order odd-class elliptic operators). We answer Question 5.10 affirmatively for every $n \ge 2$ and every skew-symmetric deformation matrix $\theta$, together with an elementary Wodzicki-free independent verification in dimension $n = 2$ and precise analytic boundaries:

1. **Reduction to Principal Symbol**: In the finite-order formal symbol quotient of orders $0$ through $-n$ (with negative-order ideal $I^{n+1} = 0$), any smooth principal idempotent $p$ ($p^2 = p$) admits the canonical lift $E(p) = \frac{1}{2}[1 + (2p-1)\#(1+4H)^{-1/2}]$ where $H = p\#p - p \in I$, truncated at $H^n$. Any other lift $F$ with the same principal symbol satisfies $Fv = vE$ for $v = FE + (1-F)(1-E) \in 1 + I$, so $\mathrm{Res}[F] = \mathrm{Res}[E(p)]$.
2. **Rational Parameters**: For rational $\theta$ with common denominator $q$, the twisted left-regular representation on $G = (\mathbb{Z}/q)^n$ embeds $\mathbb{T}^n_\theta$ trace- and derivation-compatibly into matrix-valued functions on the commutative torus $\mathbb{T}^n$. A Riesz contour integral around $1$ of an elliptic parametrix produces a genuine matrix pseudodifferential idempotent with principal symbol $p$; Wodzicki's vanishing theorem for projections on closed manifolds gives $\mathrm{Res}[E(p)] = 0$.
3. **Irrational Parameters (Strong Continuity Only)**: For fixed smooth $p$, weighted $\ell^1 \times C^n$ Fourier tail truncation yields strong continuity of multiplication in $\theta$ (we explicitly exhibit the frequency-$q$ phase-reversal obstruction showing multiplication is *not* operator-norm continuous in $\theta$). For $\theta'$ near $\theta$, $h = p *_{\theta'} p - p \to 0$ in weighted norm, $p' = \frac{1}{2}[1 + (2p-1) *_{\theta'} (1+4h)^{-1/2}]$ remains smooth by Leibniz-order control, and $R_{\theta'}(p') \to R_\theta(p)$, forcing $\mathrm{Res}[\Pi] = 0$. Consequently, for positive-order self-adjoint elliptic $P$, $\eta(P; z)$ is regular at $z = 0$ (which does not assert $\eta(P; 0) = 0$).
4. **Elementary 2D Verification**: On $T_x^2 \times S_\xi^1$, stable vector-bundle classification via $H^2(T^3; \mathbb{Z}) = \mathbb{Z}^3$ reduces the residue to three generators; two are $\xi$-independent and vanish trivially, while the mixed generator evaluates to $\int_{S^1} \partial_j g = 0$ by the annulus divergence theorem, bypassing Wodzicki's theorem in $n = 2$.

## Verification

Run `python -B -S verify_lee_ponge_2612_36693_nc_torus_residue.py` and `python -B -S -O verify_lee_ponge_2612_36693_nc_torus_residue.py` (standard library only, zero floating-point arithmetic, 8 physical source-level mutations verified and rejected).

## Priority & Attribution Note

- **Primary source verification**: Verified against **Gihyun Lee and Raphael Ponge**, *Spectral Geometry on Noncommutative Tori, I. Canonical Trace, Zeta Functions, and Determinants*, `arXiv:2612.36693v1` (`2026-12-22T10:04:47Z`; `Zeta16.tex`, Section 5.4, Question 5.10, printed p. 26 / PDF p. 26; zero generative-AI disclosure in source).
- **External priority status**: Timestamped in commit `11016dff767f994f28d1526af30ccd70d1456f1d` (`2026-12-25T02:43:35Z`) with `0/15` external collisions across all B656 registries.

## References

1. Gihyun Lee and Raphael Ponge, *Spectral Geometry on Noncommutative Tori, I. Canonical Trace, Zeta Functions, and Determinants*, `arXiv:2612.36693v1` [math.OA] (2026), Question 5.10 (printed p. 26 / PDF p. 26). https://arxiv.org/abs/2612.36693v1
2. M. Wodzicki, *Local invariants of spectral asymmetry*, Inventiones Mathematicae **75** (1984), no. 1, 143--177, DOI: `10.1007/bf01403095`.
3. Mariusz Wodzicki, *Noncommutative residue Chapter I. Fundamentals*, Lecture Notes in Mathematics **1289**, Springer, Berlin, 1987, pp. 320--399, DOI: `10.1007/bfb0078372`.
4. Farzad Fathizadeh and M. W. Wong, *Noncommutative residues for pseudo-differential operators on the noncommutative two-torus*, Journal of Pseudo-Differential Operators and Applications **2** (2011), no. 3, 289--302, DOI: `10.1007/s11868-011-0030-9`.
5. Cyril Levy, Carolina Neira Jimenez, and Sylvie Paycha, *The canonical trace and the noncommutative residue on the noncommutative torus*, Transactions of the American Mathematical Society **368** (2016), no. 2, 1051--1095, DOI: `10.1090/tran/6369`.
6. Hyunsu Ha, Gihyun Lee, and Raphael Ponge, *Pseudodifferential calculus on noncommutative tori, I. Oscillating integrals*, International Journal of Mathematics **30** (2019), no. 08, 1950033, DOI: `10.1142/s0129167x19500332`.
7. Gihyun Lee and Raphael Ponge, *Functional calculus for elliptic operators on noncommutative tori, I*, Journal of Pseudo-Differential Operators and Applications **11** (2020), no. 3, 935--1004, DOI: `10.1007/s11868-020-00337-z`.
8. Gihyun Lee and Raphael Ponge, *Functional calculus on noncommutative tori, II. Complex powers, logarithms, and sectorial projections*, Journal of Pseudo-Differential Operators and Applications **17** (2026), no. 4, 97, DOI: `10.1007/s11868-026-00843-6`.
