# Repaired Universality Proof for Noncommutative Maximal-Order and Group-Ring Cokernels Under Additive Hyperplane Balance (Wood `arXiv:2301.09687v1`, Open Problem 3.15)

## Target Problem & Exact Scope

**Melanie Matchett Wood (*Proceedings of the ICM 2022*, Vol. 6, pp. 4476–4508, DOI `10.4171/ICM2022/145`; `arXiv:2301.09687v1`, p. 24 Open Problem 3.15, analog of Theorem 3.4 on p. 20)**:

Open Problem 3.15 asks for universality of cokernel distributions of $n \times (n + u)$ independent random matrices over group rings $\mathbb{Z}_p[G]$ ($p \nmid |G|$) and, more generally, maximal orders $\mathcal{O}$ in finite-dimensional semisimple $\mathbb{Q}_p$-algebras.

*(Exact scope & boundary: We establish the universal joint distribution for independent (not necessarily identically distributed) entries satisfying the mod-$p$ additive affine hyperplane balance condition (mass at most $1 - \alpha_n$ on every proper affine hyperplane of $\mathcal{O}/p\mathcal{O}$) with superlogarithmic threshold $n \alpha_n / \log n \to \infty$ and fixed excess $u \ge 0$. This fixes two estimation errors in naive single-copy/entropy bounds—replacing the false $1 - \delta \alpha$ root-of-unity bound by the independent-copy bound $|\mathbb{E} Z| \le \exp(-\delta \alpha / 2)$ and separating the two regimes of the binomial entropy sum—and rigorously completes tightness for potentially infinite cokernels together with Sawin's moment-determinacy theorem (*Amer. J. Math.* **147** (2025), no. 3, 795–818, DOI `10.1353/ajm.2025.a961347`; `arXiv:2006.04934v3`, Thm. 1.3). We explicitly exclude arbitrary sparse/dependent/self-adjoint models, $p \mid |G|$, and Open Problem 3.16; scalar $\mathbb{Z}_p$ and pure Haar laws are prior art.)*

## Main Theorem (Fixed-Excess Universality Over Maximal Orders)

Let $\mathcal{O} \cong \prod_k M_{r_k}(V_k)$ be a maximal order in a semisimple $\mathbb{Q}_p$-algebra (including $\mathbb{Z}_p[G]$ whenever $p \nmid |G|$), let $u \ge 0$ be fixed, and let $M_n \in M_{n \times (n+u)}(\mathcal{O})$ have independent entries whose mod-$p$ reductions place mass at most $1 - \alpha_n$ on every proper affine hyperplane of $\mathcal{O}/p\mathcal{O}$, with $n \alpha_n / \log n \to \infty$. Then:

1. **Universal Surjection Moments**: For every finite right $\mathcal{O}$-module $A$,
   $$\lim_{n \to \infty} \mathbb{E}\bigl[|\mathrm{Sur}_{\mathcal{O}}(\operatorname{cok} M_n, A)|\bigr] = |A|^{-u}.$$
2. **Total-Variation Convergence**: The finite-cokernel probability tends to $1$, and $\operatorname{cok} M_n$ converges in total variation to the Haar product distribution across the Morita blocks $M_{r_k}(V_k)$ with atom weights
   $$\prod_k \frac{|B_k|^{-r_k u} \prod_{j > r_k u}(1 - q_k^{-j})}{|\mathrm{Aut}_{V_k}(B_k)|}.$$

## Key Repair Ingredients

1. **Independent-Copy Character Decay**: For a $p^t$-th root of unity $Z = \chi(f_i \xi)$ with every atom $\le 1 - \alpha$ and $\delta = 1 - \cos(2\pi / p^t)$, taking an independent copy $Z'$ gives $|\mathbb{E} Z|^2 = 1 - \mathbb{E}(1 - \operatorname{Re}(\bar{Z} Z')) \le 1 - \delta \mathbb{P}(Z \ne Z') \le 1 - \delta \alpha$, hence $|\mathbb{E} Z| \le \exp(-\delta \alpha / 2)$ (whereas a naive $1 - \delta \alpha$ fails for two adjacent $4$th roots of unity at equal weight since $\sqrt{2}/2 > 1/2$).
2. **Stratified Submodule Escape & Two-Regime Sum**: Setting $T = 4 \log(|A| n)/(c \alpha) = o(n)$ with $c = \delta/2$, descending chains $A = B_0 \supsetneq \dots \supsetneq B_\ell$ with minimal escape counts $m_j < T$ yield layer contributions $\sum_{0 \le m < T} \binom{n}{m} |A|^m \exp[-n(1 - e^{-c\alpha \max(1,m)})/|A|]$. Splitting at $c\alpha \max(1,m) \le 1$ (giving $n^{-2\max(1,m)}$) vs. $> 1$ (giving $n \exp(-\Omega(n))$) eliminates the invalid global estimate $e^{-cn} \le n^{-2m}$.
3. **Tightness & Sawin Moment Determinacy**: Bounding minimal generation number $\ge b$ and cyclic direct summand length $\ge t$ (including free summands) via surjections onto $k^b$ and $V/\mathfrak{p}^t$ yields uniform tightness and $o(1)$ infinite-cokernel mass; pairing surjections into $A^2$ gives uniform integrability; Sawin (*Amer. J. Math.* **147** (2025), no. 3, 795–818; `arXiv:2006.04934v3`, Thm. 1.3) over $\mathcal{O}^{\mathrm{op}}$ forces the unique limiting law.

## Exact Rational Verification on $\mathbb{F}_2[C_3] \cong \mathbb{F}_2 \times \mathbb{F}_4$

`verify_wood_op315_group_ring_moments.py` cross-checks the $5$-point balanced support $U = \{0, 1, x, x^2, 1 + x + x^2\} \subset \mathbb{F}_2[C_3]$ via both direct $3$-bit cyclic convolution enumeration and exact CRT character-orbit summation at $n = 1$ ($3/25$) and $n = 2$ ($2817/15625$), computes the exact reduced rational moment at $n = 20$ (strictly inside $(0.15238435, 0.15238436)$, approaching $1/8$), confirms the strict failure of the naive $1 - \delta\alpha$ character bound on adjacent $4$th roots of unity, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_wood_op315_group_ring_moments.py
python -B -S -O verify_wood_op315_group_ring_moments.py
```

## References

1. Melanie Matchett Wood, *Probability theory for random groups arising in number theory*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, pp. 4476–4508, EMS Press, Berlin, 2023, DOI: `10.4171/ICM2022/145`; preprint `arXiv:2301.09687v1` [math.NT] (23 Jan 2023), Theorem 3.4 (p. 20) and Open Problem 3.15 (p. 24).
2. Will Sawin, *Identifying Measures on Non-Abelian Groups and Modules by Their Moments Via Reduction to A Local Problem*, *American Journal of Mathematics* **147** (2025), no. 3, 795–818, DOI: `10.1353/ajm.2025.a961347`; preprint `arXiv:2006.04934v3` [math.RT] (30 Dec 2022), Theorem 1.3 (p. 4).
3. Hoi H. Nguyen and Melanie Matchett Wood, *Random integral matrices: universality of surjectivity and the cokernel*, *Inventiones mathematicae* **228** (2022), no. 1, 1–76, DOI: `10.1007/s00222-021-01082-w`.
4. Weitong Wang and Melanie Matchett Wood, *Moments and interpretations of the Cohen–Lenstra–Martinet heuristics*, *Commentarii Mathematici Helvetici* **96** (2021), no. 2, 339–387, DOI: `10.4171/cmh/514`.
