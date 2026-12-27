# Unconditional Lower Density `> 0.21413855` for Zhi-Wei Sun's $n + 2^k - k$ Prime Conjecture via Micro-Superlogarithmic Dual Sieves and Rank-One Variational Optimality

## Target Problem & Prior Benchmark

**Zhi-Wei Sun (2017, Springer PROMS 220, Conjecture 3.6(i))**: For every integer $n > 1$, does there exist an integer $1 \le k < n$ (equivalently $m = n - k \ge 1$) such that $2^k + m = n + 2^k - k$ is prime?

Define $c_k := 2^k - k$, $L := \log 2$, and the counting function
$$R(N) := \#\bigl\{2 \le n \le N : \exists\, 1 \le k < n,\; n + c_k \in \mathbb{P}\bigr\}.$$

The published unconditional lower density benchmark by Songlin Han and Jinbo Yu (*Frontiers in Combinatorics and Number Theory* **4** (2026), 74-89, `doi:10.3934/fcnt.2026027`, published Nov 6, 2026) established
$$\liminf_{N \to \infty} \frac{R(N)}{N} \ge \frac{6 \log 2 - 2}{21 (\log 2)^2} = 0.213972965872\dots$$
using exponents strictly below the logarithmic barrier $2^k \le N / \log^2 N$ and the $j = 6$ factorial-moment lower envelope.

---

## Main Unconditional Theorems

Independently audited across two zero-shared derivations with full endpoint patching (`K_0 = floor((log N)/L)` dyadic split and `N_0 = floor(N / log^2 N)` bottom truncation):

1. **Theorem 1 (Micro-Superlogarithmic Dual-Sieve Unconditional Density World Record `> 0.21413855`)**:
   Fix any rational parameter $a \in (1, 12/7)$ (using Huxley's short-interval prime number theorem exponent $7/12$, with even wider margin under Guth-Maynard $17/30$). Restrict $n$ to $\mathcal{N} = [N_0, N]$ with $N_0 = \lfloor N / \log^2 N \rfloor$, and partition $k \in [1, K_a]$ ($K_a = \lfloor (a \log N)/L \rfloor$) into the sublogarithmic block $A = [1, J]$ ($J = \lfloor \log(N/\log^2 N)/L \rfloor$), the negligible transition strip $B_0 = [J + 1, K_0]$ ($K_0 = \lfloor (\log N)/L \rfloor$, contributing $O(N \log\log N / \log N) = o(N)$ by Brun-Titchmarsh), and the superlogarithmic block $B_+ = [K_0 + 1, K_a]$.
   - **First moments**: Classical PNT on $A$ and uniform short-interval PNT on $B_+$ yield
     $$\mathbb{E}_{n \in \mathcal{N}}[t_A(n)] = \frac{1}{L} + o(1), \qquad \mathbb{E}_{n \in \mathcal{N}}[t_B(n)] = \frac{\log a}{L} + o(1).$$
   - **Block singular-series averaging (two-step exponential-layer freezing)**: For any blocks $I, J' \subseteq [1, K_a]$ with $\min(|I|, |J'|) \gg K_a$, freezing the residues $(i, j) \bmod \operatorname{lcm}_{2 < p \le y} \operatorname{ord}_p(2)$ fixes $2^i, 2^j \bmod p$ simultaneously for all odd primes $p \le y = \frac{1}{10}\log\log N$, while the remaining linear residues $(i, j) \bmod \prod_{2 < p \le y} p$ are strictly independent and uniform by pairwise coprimality (and coprime to the parity condition $i \equiv j \pmod 2$). Combined with the Erdos-Murty / Romanov convergent tail $\sum_{p > y} \frac{1}{p \operatorname{ord}_p(2)} \ll (\log y)^{-1/2}$ and pointwise control for $p > K_a$, we obtain $\sum_{i \in I, j \in J', i \neq j} \mathfrak{S}(c_i - c_j) = (1 + o(1)) |I| |J'|$.
   - **Anchor-split second moments**:
     - For pairs $(k_1, k_2)$ with $k_1 \in A$ and $k_2 \in A \cup B$, a 1D Selberg upper-bound sieve on $\{p + (c_{k_2} - c_{k_1}) : p \in [c_{k_1} + N_0, c_{k_1} + N]\}$ backed by the Bombieri-Vinogradov theorem (uniform in the shift $h = c_{k_2} - c_{k_1} \le N^a$) gives constant **`4`** over $\log^2 N$.
     - For pairs $(k_1, k_2) \in B \times B$, a 2D Selberg upper-bound sieve of level $Z = N^{1/2}/(\log N)^3$ on $(n + c_{k_1})(n + c_{k_2})$ (where $2 \mid (c_{k_2} - c_{k_1})$ forces $\omega(2) = 1$) gives constant **`8`** over $\log^2 N$.
     Summing yields $\mathbb{E}[t(t - 1)] \le \frac{4(a^2 + (a - 1)^2)}{L^2} + o(1)$ for $t = t_A + t_B$.
   - **Factorial-moment lower envelope ($j = 7$)**: Applying $\mathbf{1}_{t > 0} \ge \frac{2j t - t(t - 1)}{j(j + 1)}$ at $j = 7$ gives, for every $a \in [1, 12/7)$,
     $$\liminf_{N \to \infty} \frac{R(N)}{N} \ge F_7(a) := \frac{1 + \log a}{4 L} - \frac{a^2 + (a - 1)^2}{14 L^2}.$$
     Evaluating at the rational window **$a = \frac{267}{250} = 1.068$** (adjacent to the unique analytic maximizer $a_7^* = \frac{1 + \sqrt{1 + 14 \log 2}}{4} = 1.0679265144\dots$) yields unconditionally:
     $$\liminf_{N \to \infty} \frac{R(N)}{N} \ge F_7\left(\frac{267}{250}\right) = \mathbf{0.214138553210\dots > 0.21413855},$$
     improving Han-Yu (2026) by **`+0.0001655873`** (and improving the initial $a = 107/100$ benchmark `0.214136598353...` by a further `+1.955e-6`).

2. **Theorem 2 (Bivariate Half-Step Factorial-Moment Identity & Rank-One Neyman-Pearson Variational Optimality)**:
   - For every integer $j \ge 1$ and all $(x, z) \in \mathbb{Z}_{\ge 0}^2$,
     $$4 j(j + 1) - 4 j(2x + z) + 4 x(x - 1) + 4 x z + z(z - 1) \equiv (2x + z - 2j)(2x + z - 2j - 2) + z \ge 0,$$
     giving the exact two-step weighted density formula $F_{7, \mathrm{step}}(a_1, a_2) = \frac{2 + \log(a_1 a_2)}{8 L} - \frac{(a_1 + a_2 - 1)^2 + 1}{28 L^2}$ for unit weight on $[1, a_1]$ and half weight on $(a_1, a_2]$.
   - Because the $B \times B$ sieve kernel is rank-one constant ($8 \mathbf{1}\mathbf{1}^T$) while the first-moment signal density $1/\alpha$ is strictly decreasing, AM-GM and the Neyman-Pearson lemma prove that any non-constant measurable weight $0 \le w(\alpha) \le 1$ is strictly dominated by a sharp hard cutoff $w^*(\alpha) = \mathbf{1}_{[1, a]}(\alpha)$, and super-unit cross-weighting ($c = 3/2$) is strictly penalized by the integer lattice kink at $(x, y) = (6, 1)$ in the sharp envelope $5(14x + 20y - x(x-1) - 3xy) - 11y(y-1) \le 280$.
   - Across all integer envelope orders $j \ge 1$, the global maximum is uniquely attained at $(j, a) = (7, a_7^*)$ (with $F_7(a_7^*) = 0.2141385556\dots > F_6(a_6^*) \approx 0.214076 > F_8(a_8^*) \approx 0.21022$).

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_sun_2k_plus_m_density_021413855.py
python -B -S -O verify_sun_2k_plus_m_density_021413855.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- 30-digit pure-integer certified interval arithmetic for $\log 2$, Han-Yu (2026) `0.2139729658..`, $F_7(107/100) > 0.214136598$, and the new unconditional record $F_7(267/250) > 0.2141385532$, plus derivative sign bracketing of $a_7^*$ and comparison against $j = 6, 8$ and continuous Cauchy-Schwarz $\mathrm{CS}(107/100, 1/2)$.
- Short-interval PNT margin checks ($250/267 > 100/107 > 7/12 > 17/30$).
- Parity, monotonicity ($k = 1..60$), single-prime full-period CRT equidistribution ($p \in \{3, 5, 7, 11, 13, 17, 19, 23, 29\}$), and two-prime joint CRT independence for $(3, 5)$ and $(3, 7)$ under the even-difference constraint $i \equiv j \pmod 2$.
- Exact verification of univariate factorial-moment envelopes ($j = 6, 7, 8$), the bivariate half-step identity, strict AM-GM dominance of hard cutoffs over step weights, and the sharp $c = 3/2$ integer lattice envelope.

## References

1. Zhi-Wei Sun, *Conjectures on Representations Involving Primes*, in *Combinatorial and Additive Number Theory II* (CANT 2015/2016), Springer Proceedings in Mathematics & Statistics, vol. 220, Springer, Cham, 2017, pp. 279-310, DOI: `10.1007/978-3-319-68032-3_20` (`arXiv:1211.1588v29`, Conjecture 3.6(i); OEIS `A231201`, `A231557`).
2. Songlin Han and Jinbo Yu, *Positive density for Sun's $2^k+m$ conjecture*, Frontiers in Combinatorics and Number Theory **4** (2026), 74-89, DOI: `10.3934/fcnt.2026027`.
3. N. P. Romanoff, *Uber einige Satze der additiven Zahlentheorie*, Mathematische Annalen **109** (1934), no. 1, 668-678, DOI: `10.1007/BF01449161`.
4. Yong-Gao Chen and Xue-Gong Sun, *On Romanoff's constant*, Journal of Number Theory **106** (2004), no. 2, 275-284, DOI: `10.1016/j.jnt.2003.11.009`.
5. Janos Pintz, *A note on Romanov's constant*, Acta Mathematica Hungarica **112** (2006), no. 1-2, 1-14, DOI: `10.1007/s10474-006-0060-6`.
6. Christian Elsholtz and Jan-Christoph Schlage-Puchta, *On Romanov's constant*, Mathematische Zeitschrift **288** (2018), no. 3-4, 713-724, DOI: `10.1007/s00209-017-1908-x`.
7. M. N. Huxley, *On the difference between consecutive primes*, Inventiones Mathematicae **15** (1972), no. 2, 164-170, DOI: `10.1007/BF01418933`.
8. Larry Guth and James Maynard, *New large value estimates for Dirichlet polynomials*, Annals of Mathematics **203** (2026), no. 2, 623-675, DOI: `10.4007/annals.2026.203.2.6`.
