# Ternary Covering Amplification and a Sharp One-Progression Bound for Erdős Problem #339

## Problem & Context

Let $A \subseteq \mathbb{N}_0$ be an asymptotic additive basis of **exact order $r$** (the least $r$ for which the unrestricted $r$-fold sumset $rA$ is cofinite), and let $r^{\wedge} A$ denote the restricted sumset of sums of exactly $r$ pairwise distinct elements of $A$. Write $c_r$ for the infimum of the lower asymptotic density $\underline{d}(r^{\wedge} A)$ over all exact-order-$r$ bases $A$.

Positivity $c_r > 0$ (Erdős–Graham 1980, p. 52; Erdős Problem #339) was established by Hegyvári, Hennecart, and Plagne (*J. Reine Angew. Math.* 560, 2003, pp. 199–220; see also Hegyvári's dissertation, Theorem 4.8). Recently, C. M. Hong ([hexagonmath.org/2612.08634v1](https://hexagonmath.org/pdf/2612.08634v1); [Zenodo 25666052](https://zenodo.org/records/25666052)) established the root-limit $\lim_{r \to \infty} c_r^{1/r} = 1/2$ via the bounds
$$\frac{1}{2^{r-1} - F_{r-1}} \le c_r \le 1024\, r^{5/2}\, 2^{-r} \qquad (r \ge 10),$$
together with $1/3 \le c_3 \le 2/3$ and the elementary $2/r$ benchmark.

## Main Contributions

We establish two sharp quantitative improvements (neither claiming a new solution of positivity or of the unrestricted equality $c_3 = 3/5$):

1. **All-order quantitative improvement (Theorem 1)**:
   - Adjoining **two independent uniform translates** per unit of additive order amplifies the missing fraction cubically ($\delta \mapsto \delta^3$ rather than $\delta^2$), reducing the polynomial prefactor exponent in Hong's exponential upper bound from $5/2$ to $1/2 + \log_3 8 \approx 2.392789$ and the leading constant from $1024$ to $64 \cdot 2^{\log_3 8} < 256$:
     $$c_r \le \min\!\left\{\frac{9}{2r^2 - 2r + 1},\; \frac{2^{k+2L+1}}{\binom{2k}{k}}\right\} \qquad (r \ge 4), \qquad c_3 \le \frac{3}{5},$$
     where $L = \lceil \log_3(2r) \rceil$ and $k = r - 1 - L$.
   - The minimum beats $2/r$ at every $r \ge 3$ (the Lee 2D Cayley term—applying the classical cyclic Lee graph of radius $s = r-1$, order $Q_r = 2s^2+2s+1$, generators $\{\pm 1, \pm(2s+1)\}$ of Dougherty–Faber Thm 11—strictly beats Hong for $4 \le r \le 29$, while the exponential term alone beats $2/r$ for all $r \ge 21$ and beats Hong's $1024\,r^{5/2}2^{-r}$ for all $r \ge 10$).
2. **Sharp one-progression minimum & uniqueness at order 3 (Theorem 2)**:
   - For every nonnegative basis $A = (q\mathbb{N}_0 \setminus F_0) \cup S_{\mathrm{off}}$ ($q \ge 2$, finite $F_0 \subset q\mathbb{N}_0$, finite off-tail set $S_{\mathrm{off}} \subset \mathbb{N}_0 \setminus q\mathbb{N}_0$, or any integer translate after absorbing tail-congruent elements into the edited tail) with $3A$ cofinite, the natural density $d(3^{\wedge} A)$ satisfies
     $$d(3^{\wedge} A) \ge \frac{3}{5},$$
     with equality **if and only if $q = 5$** and $S_{\mathrm{off}}$ consists of exactly two integers representing an opposite nonzero residue pair $\{u, -u\} \bmod 5$ (each with multiplicity 1).
   - For $q \ge 28$, we give the explicit lower bound $17/28 > 3/5$ using the tabulated interval constant $r_3(28) = 11$ (Gasarch–Glenn–Kruskal Table 1) and exhaustive branch-and-bound over all $2 \le q \le 27$. We explicitly note that the uniform limit $d(3^{\wedge} A) \to 1$ as $q \to \infty$ (with a stronger logarithmic rate) is already a corollary of Hegyvári's dissertation Theorem 4.9 (and qualitatively of Hong Theorem 2 at $r=2$), while prime moduli $p \ge 11$ follow from Valiyaparampil (`hexagon:2612.06677v1`) / Lev (2005); our contribution is the sharp all-modulus (including composite) minimum $3/5$, multiplicity-aware saturation identity, and exact equality classification.

## Files & Verification

- [proof_erdos339_sharp_density_bounds.md](proof_erdos339_sharp_density_bounds.md): Complete self-contained proof, attribution boundaries, finite multi-tail diagnostics, and mixed-radix deterministic family.
- [verify_erdos339_sharp_density_bounds.py](verify_erdos339_sharp_density_bounds.py): Pure Python 3.9 stdlib zero-float exact integer/rational verification suite (`-B -S` and `-B -S -O` byte-identical, covering exact finite lifts, signed/tail-absorbed off-tail reduction, mod-6 double-root center check, $r_3(28)=11$, $q=2..27$ center maxima, Lee diamonds $r=4..31$, ternary averaging & padding $r=4..400$, multi-tail scan $q=3..10$, and 20 real physical source mutations killed in both modes).

Run verification:
```bash
python3 -B -S verify_erdos339_sharp_density_bounds.py --mutate
python3 -B -S -O verify_erdos339_sharp_density_bounds.py --mutate
```
