# Disproof of the Equality and Upper-Bound Claims Between Local Volume Algebraic Degree and Minimizer Rational Rank (ICM 2026 Ziquan Zhuang `10.1137/25M1804133`, §5 Question 5.3)

## Target Problem & Exact Scope

**Ziquan Zhuang (ICM 2026 Vol. 3, pp. 690-710, DOI `10.1137/25M1804133`, §5 Question 5.3, p. 706)**:
For a klt singularity $x \in X$ and a normalized volume minimizer $v_0 \in \mathrm{Val}_{X, x}$, Question 5.3 asks whether
$$[\mathbb{Q}(\widehat{\mathrm{vol}}(x, X)) : \mathbb{Q}] = \operatorname{rat.rank}(v_0),$$
immediately followed by the assertion: *"From the proof that the local volume $\widehat{\mathrm{vol}}(x, X)$ is algebraic, it is not hard to see that its degree is at most the rational rank of the minimizer $v_0$."*

*(Exact scope & honest prior-literature attribution: Both the equality in Question 5.3 and the immediately following upper bound $[\mathbb{Q}(\widehat{\mathrm{vol}}(x, X)) : \mathbb{Q}] \le \operatorname{rat.rank}(v_0)$ are **FALSE**. We give two fully certified counterexamples with zero floating-point arithmetic:
1. **Explicit 6-dimensional biquadratic toric product counterexample**: $X = X_1 \times X_2 = \mathrm{Cone}(\mathrm{Bl}_p \mathbb{P}^2, -K) \times \mathrm{Cone}(\mathrm{Bl}_p(\mathbb{P}^1 \times \mathbb{P}^1), -K)$ has unique normalized volume minimizer $v_0$ with exact value group $\mathbb{Z} + \mathbb{Z}a + \mathbb{Z}b$ of **rational rank $3$**, whereas $\widehat{\mathrm{vol}}(x, X) = \frac{8}{27}(2714 + 767\sqrt{13} + 506\sqrt{33} + 143\sqrt{429})$ generates the biquadratic field $\mathbb{Q}(\sqrt{13}, \sqrt{33})$ of **algebraic degree $4 > 3$**.
2. **Prior-literature 3-dimensional quartic counterexample (explicitly credited)**: Even in dimension $3$ without taking products, combining the explicit Sasaki-Einstein link volume formula of Cvetič-Lü-Page-Pope (`hep-th/0505223`, 2005, §2 (2.24)-(2.26)) for $L^{1,5,2}$ (toric Gorenstein 3-fold cone with weights $(1, 5, -2, -4)$) with the Li-Liu (`1602.05094`) global minimization theorem produces a 3-dimensional toric minimizer of $\operatorname{rat.rank}(v_0) \le 3$ whose normalized local volume is a nonzero rational multiple of a root $W$ of $177147 W^4 + 157464 W^3 - 35325 W^2 - 5598 W - 40 = 0$, certified irreducible via $\mathbb{F}_7$ factorization, hence degree $4 > 3$.
We credit the individual 3-fold factor computations to Blum / Zhuang Ex. 2.7 and Martelli-Sparks-Yau (`hep-th/0603021`, (7.40)-(7.42)), and the $L^{1,5,2}$ link formula to CLPP 2005 + Li-Liu 2016; we do not claim any unproved $2^k$ infinite product generalization here.)*

## Complete Proof

### 1. Explicit 6-Dimensional Toric Product ($\operatorname{rat.rank}(v_0) = 3 < 4 = [\mathbb{Q}(\widehat{\mathrm{vol}}) : \mathbb{Q}]$)

Take the anticanonical moment polygons with counterclockwise vertices:
- $P_1 = [(-1,0), (0,-1), (2,-1), (-1,2)]$ ($\mathrm{Bl}_p \mathbb{P}^2$, dual cone rays at height $1$);
- $P_2 = [(-1,0), (0,-1), (1,-1), (1,1), (-1,1)]$ ($\mathrm{Bl}_p(\mathbb{P}^1 \times \mathbb{P}^1)$, dual cone rays at height $1$).

Both affine toric cones $X_1, X_2$ are $3$-dimensional Gorenstein klt singularities with log discrepancy $A(x, y, h) = h$. By toric minimization and global uniqueness (Xu-Zhuang `2005.08303`), the minimizer on each factor is a toric valuation; fixing $h = 1$ and using diagonal swap symmetry forces $\xi_1 = (a, a, 1)$ and $\xi_2 = (b, b, 1)$. Fanning $P_i$ from $(0, 0)$ into triangles with vertices $(0,0), P, Q$, each simplicial 3-cone contributes $\det(P, Q) / [(1 + a(u+v))(1 + a(s+t))]$ to $3! \operatorname{Vol}\{\langle \xi, m \rangle \le 1\}$, giving exact rational volume functions
$$f(a) = \frac{4(2 - a)}{(1 - a^2)^2} \quad (-1 < a < 1), \qquad g(b) = \frac{7 - 4b}{(1 - b)^2(1 + 2b)} \quad (-1/2 < b < 1),$$
with derivatives $f'(a) = -4(3a^2 - 8a + 1)/(1 - a^2)^3$ and $g'(b) = -2(8b^2 - 19b + 2)/[(1-b)^3(1+2b)^2]$. Each derivative vanishes uniquely in the domain at
$$a = \frac{4 - \sqrt{13}}{3}, \quad F := f(a) = \frac{46 + 13\sqrt{13}}{12}; \qquad b = \frac{19 - 3\sqrt{33}}{16}, \quad G := g(b) = \frac{59 + 11\sqrt{33}}{18},$$
with primitive minimal polynomials $48T^2 - 368T - 27$ and $81T^2 - 531T - 128$.

**Exact product scaling (no independent irrational rescaling)**:
For any positive Reeb vector $\xi$, the Laplace integral $I(\xi) = \int_{\sigma^\vee} e^{-\langle \xi, m \rangle} dm = n! \operatorname{Vol}\{\langle \xi, m \rangle \le 1\}$ separates cleanly on the product cone $\sigma_1^\vee \times \sigma_2^\vee$, while $A(\xi_1, \xi_2) = u + v$. Minimizing $(u + v)^6 F G / (u^3 v^3)$ over $u, v > 0$ gives, by AM-GM, the sharp minimum $64 F G$ uniquely at $u = v$. Thus the unique normalized volume minimizer $v_0$ on $X_1 \times X_2$ is represented (at total discrepancy $2$) by $\xi = (a, a, 1, b, b, 1)$ (or $3\xi$ at discrepancy $6$).
- **Rational rank $= 3$**: Characters generate the function field monomials, so the value group is $\Gamma_{v_0} = \mathbb{Z} + \mathbb{Z}a + \mathbb{Z}b$, whose $\mathbb{Q}$-span is $\mathbb{Q} + \mathbb{Q}\sqrt{13} + \mathbb{Q}\sqrt{33}$ of dimension **$3$** (not $4$, because $1$ is shared across both factors and $\sqrt{429} \notin \Gamma_{v_0} \otimes \mathbb{Q}$).
- **Algebraic degree $= 4$**: The local volume is
  $$V = 64 F G = \frac{8}{27}\bigl(2714 + 767\sqrt{13} + 506\sqrt{33} + 143\sqrt{429}\bigr).$$
  Since $13, 33, 429$ represent distinct nontrivial square classes in $\mathbb{Q}^\times / (\mathbb{Q}^\times)^2$, the four Galois automorphisms $(\sqrt{13}, \sqrt{33}) \mapsto (\pm\sqrt{13}, \pm\sqrt{33})$ produce four distinct conjugates of $V$, whose primitive minimal polynomial is
  $$729 T^4 - 2344896 T^3 - 354838784 T^2 - 8537505792 T + 9663676416.$$
  Hence $[\mathbb{Q}(V) : \mathbb{Q}] = 4 > 3 = \operatorname{rat.rank}(v_0)$.

### 2. Prior-Literature 3-Dimensional Counterexample ($L^{1,5,2}$, CLPP 2005 + Li-Liu 2016)

For the 3-fold affine toric cone over the Sasaki-Einstein link $L^{1,5,2}$ (weights $(1, 5, -2, -4)$), CLPP (`hep-th/0505223`, (2.24)-(2.26)) gives $\operatorname{Vol}(L^{1,5,2})/\pi^3 = 27W/40$ where $(f, g, h_+, h_-) = (2/3, -1/3, 5/9, 1/3)$ makes $W$ satisfy
$$P(W) := 177147 W^4 + 157464 W^3 - 35325 W^2 - 5598 W - 40 = 0.$$
Reducing modulo $7$ and making monic yields $T^4 + 4T^3 + 5T^2 + 6T + 6 \in \mathbb{F}_7[T]$, which has no root in $\mathbb{F}_7$ and no monic quadratic factor among all $49$ candidates in $\mathbb{F}_7[T]$. Thus $P(W)$ is irreducible over $\mathbb{Q}$, so by Li-Liu (`1602.05094`), $\widehat{\mathrm{vol}} = 27 \operatorname{Vol}(L^{1,5,2})/\pi^3$ has degree $4$, whereas any toric valuation on a 3-fold has $\operatorname{rat.rank}(v_0) \le 3 < 4$. $\square$

## Independent Zero-Float Verification

`verify_zhuang_q53_local_volume_degree_gt_rat_rank.py` certifies with exact integer/rational arithmetic (zero floats): exact lattice triangulation of $P_1, P_2$ deriving $f(a), g(b)$ and their derivatives, exact biquadratic field $\mathbb{Q}(\sqrt{13}, \sqrt{33})$ arithmetic verifying $f'(a) = 0, g'(b) = 0$, $F, G, V = 64FG$, distinctness of all 4 Galois conjugates, exact vanishing and irreducibility of the primitive degree-4 minimal polynomial $729T^4 - \dots + 9663676416$, $\mathbb{Q}$-dimension $3$ of $\Gamma_{v_0} \otimes \mathbb{Q}$, exact CLPP $L^{1,5,2}$ quartic coefficient verification and exhaustive $7 + 49$ irreducibility certificate in $\mathbb{F}_7[T]$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

Verified through `2026-12-27` against commit `58099d4c2d34cc348bd20ec69683e3044518feff` (`2026-12-25T11:29:17Z`) with zero external collisions or open pose cards. Published journal references for cited preprints: H. Blum, *Compos. Math.* **154**, no. 4 (2018), 820–849, DOI `10.1112/S0010437X17008016`; M. Cvetič, H. Lü, D. N. Page, and C. N. Pope, `hep-th/0505223`, *J. High Energy Phys.* **2009**, no. 7, 082, DOI `10.1088/1126-6708/2009/07/082`; D. Martelli, J. Sparks, and S.-T. Yau, `hep-th/0603021`, *Comm. Math. Phys.* **280**, no. 3 (2008), 611–673, DOI `10.1007/s00220-008-0479-4`; C. Li and Y. Liu, `arXiv:1602.05094`, *Adv. Math.* **341** (2019), 440–492, DOI `10.1016/j.aim.2018.10.038`; C. Xu and Z. Zhuang, `arXiv:2005.08303`, *Camb. J. Math.* **9**, no. 1 (2021), 149–176, DOI `10.4310/cjm.2021.v9.n1.a2`.
