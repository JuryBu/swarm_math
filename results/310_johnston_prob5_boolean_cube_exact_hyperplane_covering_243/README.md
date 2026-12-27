# Improved Asymptotic Constant $< 243$ for Exact Real Affine Hyperplane Covers of the Boolean Cube via Asymmetric Dependent Random Choice and Residual-Density Integration (Johnston `arXiv:2612.40891v1`, Problem 5)

## Target Problem & Exact Scope

**Tom Johnston (*Exact hyperplane covers using $O(2^n/n^2)$ hyperplanes*, `arXiv:2612.40891v1`, p. 2, Problem 5 & Theorem 3)**:
Let $ec(n)$ be the maximum over all subsets $T \subseteq \{0, 1\}^n$ of the minimum number of real affine hyperplanes whose union intersected with $\{0, 1\}^n$ equals $T$ exactly. Problem 5 asks whether there exists a constant $c > 0$ such that $ec(n) = (c + o(1)) 2^n / n^2$ (and whether $c = 1$). Johnston Theorem 3 establishes the upper bound $ec(n) \le 2000 \cdot 2^n / n^2$ for $n \ge 3000$ (with underlying asymptotic integral constant $1722$).

*(Exact scope & boundary: We strengthen the asymptotic upper constant by more than 7x, proving unconditionally
$$\limsup_{n \to \infty} \frac{n^2\, ec(n)}{2^n} \le 200 + \frac{320}{3 \ln 2}\, 2^{-15/8} \in (241.953869, 241.953870) < 243,$$
along with a self-contained secondary-order counting lower bound $ec(n) \ge 2^n / (n^2 - n \log_2 n + O(n))$. We explicitly credit the canopy, product-pattern, and dependent-random-choice framework to Johnston `2612.40891v1`; our improvement stems from asymmetric cube splitting $(a, b) = (\lfloor n/3 \rfloor, n - a)$, density-adaptive decoupled DRC, tighter entropy threshold $H(3/20) < 5/8$, and exact residual-density potential integration. We do not claim the asymptotic constant $< 243$ holds at $n = 3000$, nor do we resolve existence of the limit or $c = 1$.)*

## Complete Proof

Write $N = 2^n$. Call a nonempty intersection of $\{0, 1\}^n$ with a real affine hyperplane a *pattern*.

1. **Private-coordinate patterns, Cartesian products, and Sauer-Shelah entropy threshold**:
   - If a set of 0/1 vectors has a distinct private coordinate per vector (where only that vector takes value $1$), assigning distinct powers of $2$ to non-private bits (giving tail code $C(x) \in [0, M-1]$) and weight $2M - C(x_i)$ to the $i$-th private bit with target sum $2M$ realizes the set exactly as an integer affine hyperplane pattern. For two integer patterns $f(x) = 0, g(y) = 0$, picking $K > \max |f(x)|$ gives $f(x) + K g(y) = 0$ realizing their Cartesian product exactly.
   - Any family $\mathcal{F} \subseteq \{0, 1\}^d$ of size $\ge 2^{5d/8}$ shatters at least $\lfloor 3d/20 \rfloor$ coordinates (for all $d \ge 1$), since $\sum_{j \le pd} \binom{d}{j} \le 2^{d H(p)}$ and $H(3/20) < 5/8 \iff 20^{160} < 2^{100} 3^{24} 17^{136}$. Selecting unit-vector traces on $r \le \lfloor 3d/20 \rfloor$ shattered coordinates yields $r$ members with private coordinates.
2. **Asymmetric density-adaptive DRC extraction lemma**:
   Set $a = \lfloor n/3 \rfloor$, $b = n - a$, $x = |T|/N$, $L = \log_2(1/x)$, $D = \max(1, L)$, and assume $0 \le L \le 3\log_2 n$. Put $\eta = n^{-1/4}$, $t = \lfloor (3/8 - \eta)a / D \rfloor$, $r = \lfloor \min(3a/20, (3/8 - \eta) bt / a) \rfloor$. Viewing $T$ as a bipartite graph between $Q_a$ and $Q_b$ and sampling $t$ vertices of $Q_b$ independently with replacement, let $U$ be their common neighborhood in $Q_a$:
   - By Jensen convexity, $\mathbb{E}|U| = \sum_u (\deg(u)/2^b)^t \ge 2^a x^t = 2^{a - Lt} \ge 2^{(5/8 + \eta)a}$.
   - Bad $r$-sets $R \subseteq Q_a$ with $|N(R)| < 2^{5b/8}$ number $\le 2^{ar}$, each entering $U$ with probability $< 2^{-3bt/8}$, giving expected bad count $\mathbb{E}[X] \le 2^{ar - 3bt/8} \le 2^{-\eta bt}$.
   - Hence there exists a sample with $|U| - X \ge 2^{5a/8}$. Deleting one vertex per bad set leaves $U' \subseteq Q_a$ of size $\ge 2^{5a/8}$ with NO bad $r$-sets. Applying the shattering bound to $U'$ picks $r$ private-coordinate left points whose $\ge 2^{5b/8}$ common right neighbors contain $\lfloor 3b/20 \rfloor$ private-coordinate right points, yielding a product pattern inside $T$ of size
     $$r \lfloor 3b/20 \rfloor = (1 - o(1)) \frac{n^2}{\max(200, \frac{320}{3} L)}$$
     uniformly for $0 \le L \le 3\log_2 n$ (since $(3a/20)(3b/20) \sim n^2/200$, $(\frac{9b}{64D})(\frac{3b}{20}) \sim \frac{3n^2}{320D}$, and $320/3 < 200$).
3. **Residual-density potential integration**:
   Iteratively peel the pattern given by the lemma until $|T| < N / n^3$, then cover remaining vertices individually by single-point Hamming hyperplanes ($< N/n^3 = o(N/n^2)$). Let $W(u) := \max(200, \frac{320}{3} \log_2(1/u))$, which is non-increasing in $u$. A step reducing density from $x$ to $x'$ costs $1 \le (1 + o(1)) \frac{N}{n^2} (x - x') W(x) \le (1 + o(1)) \frac{N}{n^2} \int_{x'}^x W(u)\,du$. Summing over disjoint intervals up to $1$ and integrating across the crossover $x_0 = 2^{-15/8}$ yields
   $$\int_0^1 W(u)\,du = 200 + \frac{320}{3 \ln 2}\, 2^{-15/8} < 200 + \frac{320}{3} \cdot \frac{11}{40} \cdot \frac{16}{11} = \frac{728}{3} < 243,$$
   using the exact integer bounds $40^8 < 2^{15} 11^8$ ($2^{-15/8} < 11/40$) and $\ln 2 > 2(1/3 + 1/81) = 56/81 > 11/16$.
4. **Secondary-order counting lower bound**:
   Each nonempty pattern is determined by $\le n$ affinely independent vertices, so total patterns (including empty) satisfy $M \le \sum_{j=0}^n \binom{N}{j} \le (n+1) N^n / n!$, whence $M^k \ge 2^N$ forces $ec(n) \ge 2^n / (n^2 - n\log_2 n + O(n))$. $\square$

## Independent Zero-Float Verification

`verify_johnston_prob5_cube_covering_243.py` certifies with exact integer/rational arithmetic (zero floats): exact integer inequalities $20^{160} < 2^{100} 3^{24} 17^{136}$ and $40^8 < 2^{15} 11^8$, exact Sauer-Shelah truncated binomial sums for $d = 1, \dots, 120$, strict rational bracketing of $200 + \frac{320}{3\ln 2} 2^{-15/8} \in (2419538/10000, 2419539/10000) < 728/3 < 243$, exhaustive 2048-point private-coordinate and 512-point Cartesian product hyperplane exactness checks, exhaustive 512-sample replacement DRC verification on asymmetric bipartite graphs, counting lower-bound checks for $n = 1, \dots, 16$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. Tom Johnston, *Exact hyperplane covers using $O(2^n/n^2)$ hyperplanes*, arXiv:2612.40891v1 (2026), DOI: `10.48550/arXiv.2612.40891`.
2. Noga Alon and Zoltán Füredi, *Covering the cube by affine hyperplanes*, *European Journal of Combinatorics* **14**(2) (1993), 79–83, DOI: `10.1006/eujc.1993.1011`.
3. James Aaronson, Carla Groenland, Andrzej Grzesik, Tom Johnston, and Bartłomiej Kielak, *Exact hyperplane covers for subsets of the hypercube*, *Discrete Mathematics* **344**(9) (2021), 112490, DOI: `10.1016/j.disc.2021.112490`.
4. Norbert Sauer, *On the density of families of sets*, *Journal of Combinatorial Theory, Series A* **13**(1) (1972), 145–147, DOI: `10.1016/0097-3165(72)90019-2`.
5. Saharon Shelah, *A combinatorial problem; stability and order for models and theories in infinitary languages*, *Pacific Journal of Mathematics* **41**(1) (1972), 247–261, DOI: `10.2140/pjm.1972.41.247`.
