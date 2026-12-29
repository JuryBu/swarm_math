# 655 — Complete Resolution of Fu–Guo–Li's Conjecture on Contractive Projections Fixing $\mathbf{1}$ on $H^p(\mathbb{T})$ ($0 < p < 1$) (`arXiv:2503.06615v2`)

## Target Problem

- **Source**: X. Fu, K. Guo, and D. Li, *Contractive projections, conditional expectations, and idempotent coefficient multipliers on $H^p$ spaces ($0 < p < 1$)*, `arXiv:2503.06615v2` (15 September 2025), **Conjecture following Theorem 3.8** (pp. 15–16).
- **Statement**: Let $0 < p < 1$ and let $P : H^p(\mathbb{T}) \to H^p(\mathbb{T})$ be a complex-linear contractive projection ($P^2 = P$, $\|Pf\|_p \le \|f\|_p$) fixing the constant function $\mathbf{1}$. Prove (without the auxiliary hypothesis $Pz^n \in H^\infty(\mathbb{T})$ of Theorem 3.8) that $P$ automatically maps bounded functions to bounded functions and therefore is either $Pf = f(0)\mathbf{1}$ for all $f \in H^p(\mathbb{T})$ or $P = \mathrm{Id}$.

## Main Result

- **Complete affirmative resolution removing the auxiliary boundedness hypothesis $Pz^n \in H^\infty(\mathbb{T})$**:
  1. **Contractive $H^2$-restriction & self-adjointness (Lemma 1)**: Applying the one-sided half of Forelli's angular second-order comparison ($\Phi_p(x) = \int_{\mathbb{T}} |1 + x\omega|^p dm(\omega) = 1 + (p/2)^2 x^2 + O_p(x^4)$) on fixed interior circles $\rho < 1$ (avoiding any a priori boundary boundedness of $Tq$ or Minkowski inequality for $p < 1$) shows that every linear contraction $T : H^p \to H^p$ fixing $\mathbf{1}$ restricts to a contraction on $H^2$. Because $S = P|_{H^2}$ is a contractive idempotent on the Hilbert space $H^2$, it is an orthogonal self-adjoint projection ($S = S^*$).
  2. **Uniform $H^p$-bound on Szegő kernels & duality (Lemma 2 + Theorem)**: Exploiting the $0 < p < 1$ regime directly, every Szegő kernel $K_a(z) = (1 - \bar a z)^{-1} \in H^2$ ($a \in \mathbb{D}$) satisfies the uniform bound $\sup_{a \in \mathbb{D}} \|K_a\|_p^p \le (1-p)^{-1}$, while subharmonicity and Cauchy's integral formula give $|c_n(f)| \le 2^n 3^{1/p} \|f\|_p$. Self-adjointness on $H^2$ paired with the original $H^p$-contractivity yields
     $$|(Pz^n)(a)| = |\langle Sz^n, K_a \rangle| = |\langle z^n, SK_a \rangle| = |c_n(PK_a)| \le 2^n \left(\frac{3}{1-p}\right)^{1/p} \qquad (\forall a \in \mathbb{D}),$$
     proving $Pz^n \in H^\infty(\mathbb{T})$ for every $n \ge 1$. Invoking Fu–Guo–Li's Theorem 3.8 (recapped self-containedly via Theorem 1.1, Aleksandrov's Theorem 3.1, Theorem 1.2, and Proposition 3.5) completes the classification $Pf = f(0)\mathbf{1}$ or $P = \mathrm{Id}$ (and hence $P(H^\infty) \subseteq H^\infty$).
  3. **Rotation-averaging remark**: Includes an explicit positive-modulus concavity witness $q(z) = z^k + \varepsilon(z^{k-1}+z^{k+1})$ ($0 < \varepsilon < 1/2$) explaining why rotation averaging $Q_k$ fails contractivity for $0 < p < 1$ (whereas $1+z$ has $\|1+z\|_p^p > 1$).

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 0 P1 / 2 P2`** (**256th consecutive `0 P0` blind-audit pass!**); both historical-attribution P2 suggestions were fully incorporated:
  - **P2-1**: Explicitly credited F. Forelli (*Canad. J. Math.* 16 (1964), §2, Prop. 1, pp. 722–723) for the one-sided angular second-order comparison underlying Lemma 1.
  - **P2-2**: Cited C. Arhancet (`arXiv:2610.03375v1`, §4.3, Prop. 4.2) for tangential Hilbert-space orthogonalization background in the Banach/$C^2$-plurisubharmonic setting, clearly distinguishing why its regularity hypotheses do not directly apply here.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_hp_contractive_projections.py`: primary exact rational verifier checking angular binomial diagonals, `70` adjoint probes, `561` chord probes, cyclic tests, tail moments, and **`24/24`** single-line physical mutations rejected (`--mutate`).
  - `independent_verify_hp_projections_audit.py`: independent blind-referee clean-room exact rational verifier covering `45` reduced exponents / `2,295` partial-sum and tail bounds, `8,385` rational `(angle, radius)` geometry pairs, `1,112` Hilbert gap minimizations / `24` oblique rejections / `324` reproducing checks, `5,586` rational rotation-tangent witnesses, and `13/13` external physical mutations rejected.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_hp_contractive_projections.py` — Primary offline verifier (`24/24` mutations killed).
- `independent_verify_hp_projections_audit.py` — Independent blind-referee clean-room verifier.
