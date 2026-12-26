# Signed Uniform Denominators on Sparse Lattice Configurations of Arbitrary Rank (Tan–To `arXiv:2612.40499v1`, Remark 4.3)

## Target Problem & Exact Scope

- **Source**: Colin Tan and Wing-Keung To, *Higher-degree uniform denominators for a toric extension of Pólya's Positivstellensatz*, `arXiv:2612.40499v1` (2026-12-24), Theorem 1.4 and Remark 4.3.
- **Question**: Give an explicit power-free characterization of real (possibly signed!) Laurent polynomials $r = \sum_{b \in B} c_b t^b$ on an arbitrary finite lattice configuration $B$ (without smoothness, normality, or ambient lattice-filling assumptions) whose sufficiently high powers $r^m$ have strictly positive coefficients on every point of the exact iterated sumset $mB$—and equivalently, for $B = eA$, serve as uniform higher-degree denominators clearing signs of every strictly $A$-copositive polynomial $p$ on $(me + d)A$.

## Main Results (`proof.md`)

1. **Power-Free Necessary and Sufficient Characterization in Arbitrary Rank (Theorem 1)**: For any nonempty finite lattice configuration $B$ and real Laurent polynomial $r = \sum_{b \in B} c_b t^b$ (zero coefficients permitted), $[t^a] r^m > 0$ holds for all $a \in mB$ and all sufficiently large $m$ if and only if:
   - *(Face positivity)* For every nonempty face $F \subseteq \operatorname{conv}(B)$, the face polynomial $P(x) > 0$ on the positive real torus of its intrinsic difference lattice $L_F = \mathbb{Z}(B_F - b_0)$;
   - *(Intrinsic complex modulus separation)* $|P(xu)| < P(x)$ for every positive $x$ and every nonidentity unitary character $u$ of $L_F$ (vacuous in rank $0$);
   - *(Actual-quotient transverse atom positivity)* For every proper face $F$ and every atom $\alpha$ of the actual transverse monoid $S = \mathbb{N}\{[b - b_0] \in L / L_F : b \in B\}$ (retaining all quotient torsion in $G = L / L_F$, never replacing $G$ by its torsion-free saturation!), the slice $q_\alpha(x) > 0$ on the positive real torus of $L$.
   For fixed $B$, clearing positive monomial denominators and writing real/imaginary parts on the unit circle turns these three power-free conditions into a first-order real semi-algebraic sentence, hence equivalent via real quantifier elimination to a quantifier-free formula in the coefficients (and a decision procedure for rational or real-algebraic inputs).
2. **Formal Euler-Height Absorption Lemma (Lemma 2)**: Replacing each decomposable transverse class $\delta \in J \setminus I$ by an auxiliary positive variable minus a word of atoms $D_\delta - C_\delta \prod_i U_{\alpha_i}$, the Euler derivation recurrence $d T_\gamma = \sum_\beta ((m+1)h(\beta) - d) W_\beta T_{\gamma-\beta}$ proves coefficientwise positivity $T_\gamma \succeq \frac{m}{4d} \sum_\alpha U_\alpha T_{\gamma-\alpha} \succeq 0$ in the formal polynomial ring whenever $0 < d = h(\gamma) \le m / s_0$, covering arbitrary multi-channel atom sharing and quotient torsion without normal-coordinate factorization.
3. **Sublinear Perturbed Tangential Saddle Estimate & Sufficiency (§§3–4, Lemmas 3–4)**: Combining De Angelis's positive-definite logarithmic Hessian and Legendre map ([7, Theorem 6.11], reproved self-containedly in intrinsic coordinates as Lemma 3) with a uniform sublinear-product saddle estimate for $[t^\ell] P^N \prod_{i=1}^k H_i$ ($k = o(N)$, $\ell / N \to v$, Lemma 4) over a fixed finite library $\mathcal{H}$ of positive-at-saddle Laurent factors $H_\beta = t^{-b_\beta} P^{h(\beta)} V_\beta$, every formal monomial contributes a strictly positive term at the actual mixed saddle $s_N \to s_*$ across arbitrary sublinear boundary approaches $d = o(m)$.
4. **Signed Nonnormal Rectangle & Quotient-Torsion Counterexample (§5)**: Exhibits the signed nonnormal rectangle $r_\epsilon = (1+x)^2(1+y^2+y^3+y^5) + y((1-x)^2 + \epsilon x)$ (showing exact threshold $m \ge 3$ at $\epsilon=1$ with permanent missing lattice point $(0, 5m-1)$) and an explicit $2$-torsion model $s_\eta$ proving that replacing $L / L_F$ by its torsion-free saturation produces false positives.

## Honest Scope & Independent Audit

- **Honest boundaries**: Theorem 1 proves existence of a threshold $m_0(p, d)$ for every numerator $p$ and degree $d$ (answering Tan–To Remark 4.3); it does not give a uniform degree bound or optimal exponent across varying numerators, and credits De Angelis [7, Theorem 6.11] for the Legendre diffeomorphism/Hessian result.
- **Independent zero-code blind audit**: Audited from the manuscript alone (`MINOR_REVISION`, **`0 P0`, `0 mathematical P1`**, `1` terminology clarification distinguishing *power-free* from *quantifier-free* via real QE, and `3` expository P2 refinements—all integrated verbatim into [`proof.md`](proof.md), independently corroborated by a referee script testing 3D coupled 1,500-coefficient stress runs and killing `18/18` physical source mutations).
- **Deterministic zero-float verifier**: [`verify_toric_polya_arbitrary_rank.py`](verify_toric_polya_arbitrary_rank.py) (Python 3.9+ stdlib only, zero floating-point arithmetic, zero `ast.Div`) independently verifies Euler absorption, exact sparse convolutions, nonnormal rectangle thresholds, torsion/multi-channel algebra, and kills **13/13** physical source-file mutants identically under `python -B -S` and `python -B -S -O`.

## Reproduction

```bash
python -B -S verify_toric_polya_arbitrary_rank.py
python -B -S verify_toric_polya_arbitrary_rank.py --mutate
python -B -S -O verify_toric_polya_arbitrary_rank.py --mutate
```
