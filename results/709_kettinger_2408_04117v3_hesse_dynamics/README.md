# Three Questions on the Hessian Map of the Elliptic $j$-Line

## Target Paper & Open Problems

- **Source:** Jake Kettinger, *The dynamics of the Hesse derivative on the $j$-invariant*, *Journal of Computational Algebra* **17** (2026), 100043 (`doi:10.1016/j.jaca.2026.100043`, `arXiv:2408.04117v3`, Section 5).
- **Problems Resolved:**
  1. **Conjecture 1** (Kettinger--Peterson): Real equidistribution of generic orbits of $H(j) = (6912 - j)^3 / (27 j^2)$ across $(-\infty, 0)$, $(0, 6912)$, and $(6912, \infty)$ with equal limiting frequencies $1/3$.
  2. **Question 3** (Kettinger--Peterson): Complete classification of rational initial values $j \in \mathbb{Q}$ and primes $p$ for which $H^n(j)$ converges in $\mathbb{Q}_p$ (both affinely and projectively on $\mathbb{P}^1(\mathbb{Q}_p)$).
  3. **Question 2** (Kettinger): Complete classification in characteristic zero of smooth elliptic curves with $\operatorname{End}(E) \cong \operatorname{End}(H(E))$ (for geometric endomorphism rings).

## Summary of Main Results

1. **Real Ergodic Density & Exact $(1/3, 1/3, 1/3)$ Equidistribution (Theorem 1):**
   In the normalized coordinate $u = j/6912$ ($c = 1/4$, $f(u) = (1-u)^3/(27u^2)$), combining the known real $3$-to-$1$ / $1$-to-$1$ branch geometry (Catanese--Sernesi, Dutta--Halbeisen--Hungerbühler) and flat-orbifold $\sqrt{3}$ metric expansion (Buff--Chéritat via Popescu-Pampu, Milnor, Mula--Pintore--Taufer) with the exact sixth-power rational identity $f'(u)^6 G(f(u)) = -27 G(u)$ for $G(u) = u^{-4}(1-4u)^{-3}$, we construct the unique absolutely continuous invariant probability density
   $$\rho(u) = C |u|^{-2/3} |1 - 4u|^{-1/2} \cdot \begin{cases} 1, & u < 1/4, \\ \sqrt{3}, & u > 1/4, \end{cases} \qquad C = \frac{4^{1/3}}{2\,[B(1/3, 1/6) + B(1/3, 1/2)]}.$$
   The return map $f^2$ on $(-\infty, 1/4)$ conjugates in normalized cumulative length to three full affine branches of slope $\pm 3$, yielding ergodicity, uniqueness, and exact interval masses $\mu((-\infty, 0)) = \mu((0, 1)) = \mu((1, \infty)) = 1/3$.

2. **Exact $p$-Adic Classification for Every Prime $p$ (Theorem 2):**
   - For every prime $p \neq 3$, all fixed-point multipliers ($-3$, $\zeta - 1$ of norm $3$, and $-27$) are $p$-adic units; finite convergence in $\mathbb{Q}_p$ occurs if and only if $j \in \{1728, -13824\}$ (limit $1728$), while projective convergence to $\infty$ adds only $j \in \{0, 6912, \infty\}$.
   - For $p = 3$, finite convergence in $\mathbb{Q}_3$ occurs if and only if $j \in \mathbb{Q} \cap (1728 + 243\mathbb{Z}_3)$ (limit $1728$, contracting by at least $+1$ in $v_3$ per iterate); every other rational starting point diverges to $\infty$ in $\mathbb{P}^1(\mathbb{Q}_3)$.

3. **Geometric Complex Multiplication Uniqueness (Theorem 3):**
   Over any algebraically closed field of characteristic zero, $\operatorname{End}(E) \cong \operatorname{End}(H(E))$ holds if and only if $j \notin \mathcal{S} \cup H^{-1}(\mathcal{S})$ or $j = 1728$, established via Galois equivariance on ring class orbits $\mathcal{S}_D$ and the Bilu--Masser--Zannier / Bilu--Luca--Pizarro-Madariaga fundamental-domain estimate for principal vs. non-principal reduced quadratic forms.

## Files & Independent Verification

- `manuscript.md`: Complete English manuscript incorporating all mathematical proofs and full historical attributions.
- `verify_hesse_dynamics.py`: Self-contained pure Python 3.9+ exact rational/integer verifier checking pencil/cube semi-conjugacies, the sixth-power density identity, branch monotonicity and interval masses, $p$-adic valuation transitions and rational inverse trees, and CM discriminant bounds (`30/30` single-line mutations killed).
- `independent_verify_hesse_dynamics.py`: Zero-shared-code second independent verifier checking exact polynomial identities via symbolic polynomial arithmetic, Milnor's $g(2/u) = 2/f(u)$ conjugacy, direct $j$-coordinate $3$-adic basin $1728 + 243\mathbb{Z}_3$ and $p \neq 3$ preimage trees, and small-discriminant class-number-one enumeration (`22/22` single-line mutations killed).

### Reproducing Verification

```bash
python3 -B -S verify_hesse_dynamics.py
python3 -B -S -O verify_hesse_dynamics.py
python3 -B -S verify_hesse_dynamics.py --mutate
python3 -B -S independent_verify_hesse_dynamics.py
python3 -B -S -O independent_verify_hesse_dynamics.py
python3 -B -S independent_verify_hesse_dynamics.py --mutate
```
