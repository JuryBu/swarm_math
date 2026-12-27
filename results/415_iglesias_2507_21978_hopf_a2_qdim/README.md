# Garcia Iglesias-Rodriguez (arXiv:2507.21978v2) Question 7.6: Quantum Dimensions of Indecomposable Modules for Pointed Liftings of Type A2

## Source Problem

A. Garcia Iglesias and A. A. Rodriguez, *Irreducible representations of pointed Hopf algebras of type $A_2$*, [arXiv:2507.21978v2](https://arxiv.org/abs/2507.21978v2) (19 November 2026), Section 7 (`paperA2.tex:1658-1663`, `Question 7.6`, `\label{question:zero}`):

> Let $M$ be an indecomposable $H_\lambda$-module of even dimension. Is $\operatorname{qdim} M = 0$?

Here $H_\lambda$ is the lifting over $\Gamma = C_{2N} \times C_{2M}$ ($N$ odd; under the paper's standing convention $N \ge 3, M \ge 2$, and the same presentation also extends to $N=1$ or $M=1$) with spherical pivot $\omega = g_1^N$ and $\operatorname{qdim} X = \operatorname{tr}_X(g_1^N)$. Prior results in [1] settled $\mathcal{O}_2 \cup \mathcal{O}_4$ (Corollary 7.3), all indecomposables of dimensions $2$ and $4$ (Corollary 7.4), and constructed chain families (Remark 7.5).

## Main Result

- **Theorem (Complete parity law for all finite-dimensional indecomposables)**: Over an algebraically closed field of characteristic zero, for every finite-dimensional indecomposable $H_\lambda$-module $X$ (arbitrary Loewy length, arbitrary continuous band parameters, and arbitrary admissible $\lambda, N, M$ with $N$ odd),
  $$\operatorname{qdim} X = 0 \quad (\dim X \text{ even}), \qquad \operatorname{qdim} X \in \{1, -1\} \quad (\dim X \text{ odd}).$$
  In particular, Question 7.6 has an affirmative answer, and the surviving simple objects in the spherical semisimplification $\underline{\mathrm{Rep}}\, H_\lambda$ are precisely the odd-dimensional indecomposables.
- **Proof Architecture**:
  1. **Deformed orbits** ($\mathcal{O}_2 \cup \mathcal{O}_4$): Whenever $(\alpha_1, \alpha_2, \alpha_3) \ne (0,0,0)$, either $x$, $y$, or $x+y$ (satisfying $(x+y)^4 = c\cdot 1$ when $a=b=0, c\ne 0$) is an explicit invertible odd operator anticommuting with $\omega = g_1^N$, giving a unified operator proof of $\operatorname{qdim} X = 0$.
  2. **Undeformed orbit block** ($\mathcal{O}_1$): Using explicit central character idempotents, the $32$-dimensional orbit component is explicitly isomorphic to $A = kQ/\langle x^2, y^2, xyxy+yxyx \rangle$, whose four $8$-dimensional projective covers $P_w = Ae_w$ have essential simple socle $kz_w$ and an explicit nondegenerate signed-symmetric Frobenius form $\ell_s(z_w)=s(w)$. Thus $J^4 X \ne 0$ forces $X \cong P_w$ ($\dim 8$, $4+4$ split, $\operatorname{qdim} = 0$).
  3. **String-band classification**: If $J^4 X = 0$, then $X$ factors over the monomial quotient $B = A/J^4$, which satisfies all Butler-Ringel (1987) string-algebra axioms. Since every arrow (and its inverse) flips the pivot sign $s(w)=u^N$, every band module (even closed walk length $L$) and every even-dimensional string module has $\operatorname{qdim} = 0$, while every odd-dimensional string module has $\operatorname{qdim} = \pm 1$.

## Files and Verification

- `paper_iglesias_2507_21978_hopf_a2_qdim.md`: Complete self-contained English proof with exact original citations.
- `verify_iglesias_2507_21978_hopf_a2_qdim.py`: Zero-float, stdlib-only Python 3.9 exact algebraic verification script checking $27$ deformed scalar fibres, $6$ cyclotomic group lifts over $\mathbb{Z}[t]/(t^4-t^2+1)$, the $32$-path signed-symmetric Frobenius pairing, $32{,}484$ oriented strings, and $13{,}200$ closed band walks, passing both `python -B -S` and `python -B -S -O` with `32/32` physical source mutants killed.
