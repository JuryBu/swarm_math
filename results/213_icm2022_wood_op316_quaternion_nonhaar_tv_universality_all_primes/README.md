# Non-Haar Total-Variation Universality for Self-Adjoint Random Matrices over Ramified Quaternion Maximal Orders at All Primes Including $p = 2$ (ICM 2022 Wood Open Problem 3.16 Extension)

## Target Problem, Exact Scope & Prior-Art Boundary

**Melanie Matchett Wood (ICM 2022, *Proc. ICM 2022*, Vol. 6, pp. 4476–4508, DOI `10.4171/icm2022/145`, Open Problem 3.16 on p. 4501; `arXiv:2301.09687v1`, p. 24)**:

Open Problem 3.16 asks for the limiting cokernel distributions and non-Haar universality of random symmetric / $\sigma$-self-adjoint matrices over maximal orders $\mathcal{O}$ of semisimple $\mathbb{Q}_p$-algebras (stated in `v1` with a degree-2 automorphism and entrywise action; in the noncommutative division-algebra setting the natural self-adjoint model uses an anti-involution).

Here we establish the **complete non-Haar total-variation universality theorem** for the unique ramified quaternion division algebra maximal order $\mathcal{O}_D = \mathcal{O}_L \oplus \mathcal{O}_L \Pi$ over $\mathbb{Q}_p$ ($\Pi^2 = p$, $\Pi a = \bar{a}\Pi$, $\mathfrak{m} = \Pi \mathcal{O}_D$, $q = p^2$) equipped with the **standard symplectic anti-involution** $\sigma(a + b\Pi) = \bar{a} - b\Pi$, valid for **all primes $p$, including $p = 2$**.

*(Exact boundary & prior-art attribution: This builds directly on earlier repository sibling [`results/206_icm2022_wood_op316_noncommutative_maximal_order_haar_moments`](../206_icm2022_wood_op316_noncommutative_maximal_order_haar_moments/README.md) (committed `2,234 s` earlier in `46aa046a`), which established the Haar-measure finite-$n$ and limiting surjection moments for the same ramified quaternion maximal order $\mathcal{O}_D$ under $\sigma(a + b\Pi) = \bar{a} - b\Pi$ and split $M_d(\mathbb{Z}_p)$. For odd primes $p$, the Haar local self-density block factors $U_d, J_d$ and exponent $E(\lambda)$ match Yumiko Hironaka, *Int. J. Number Theory* **18**(3) (2022), 575–612, DOI `10.1142/S1793042122500324` (`arXiv:2001.04636v3`, Theorem 2.2). The new contributions here are all-prime including $p = 2$ non-Haar exponential moment universality without dividing by $2$, Sawin–Wood truncated well-behavedness plus two-tail tightness giving total-variation convergence, and the $\mathcal{O}_L$-subring separation; the general semisimple Open Problem 3.16 remains open.)*

## Main Theorem (All Primes $p$, Including $p = 2$)

Let $H_n = (h_{ij})_{1 \le i,j \le n} \in \mathrm{Herm}_n(\mathcal{O}_D, \sigma)$ be a random self-adjoint matrix ($h_{ji} = \sigma(h_{ij})$, $h_{ii} \in \mathbb{Z}_p$) satisfying:
1. The upper-triangular entries $\{h_{ij} : 1 \le i < j \le n\}$ are independent and $\delta$-balanced modulo $p \mathcal{O}_D$ in the 4-dimensional $\mathbb{F}_p$-space $\mathcal{O}_D / p\mathcal{O}_D$: for every proper affine $\mathbb{F}_p$-hyperplane $W \subsetneq \mathcal{O}_D / p\mathcal{O}_D$, $\Pr(h_{ij} \bmod p\mathcal{O}_D \in W) \le 1 - \delta$ (fixed $\delta > 0$).
2. The diagonal vector $(h_{11}, \dots, h_{nn}) \in \mathbb{Z}_p^n$ is **independent as a whole** from the off-diagonal family $\{h_{ij}\}_{i < j}$ (its coordinates may have arbitrary internal dependence or be any deterministic constants, e.g. $h_{ii} = 0$).

Let $X_n := \mathrm{coker}(H_n)$ (as a right $\mathcal{O}_D$-module) and let $Y_n := \mathrm{coker}(H_n^{\mathrm{Haar}})$ be the corresponding additive Haar model. Then:
1. **(Exponential fixed-target moment universality)** For every finite right $\mathcal{O}_D$-module $A = \bigoplus_{i=1}^k \mathcal{O}_D / \mathfrak{m}^{m_i}$ ($m_1 \ge \dots \ge m_k > 0$, conjugate column lengths $\ell_j$), there exist $C, c > 0$ depending on $(A, p, \delta)$ such that
   $$\left| \mathbb{E}[\#\mathrm{Sur}(X_n, A)] - \mathbb{E}[\#\mathrm{Sur}(Y_n, A)] \right| \le C e^{-c n}, \qquad \lim_{n \to \infty} \mathbb{E}[\#\mathrm{Sur}(X_n, A)] = M_A := p^{\sum_j \ell_j^2 + \sum_{j \text{ even}} \ell_j}.$$
2. **(Sawin–Wood truncated uniqueness and total-variation convergence)** Working in the opposite truncated category $(\mathcal{O}_D / \mathfrak{m}^t)^{\mathrm{op}}\text{-mod}$ (which satisfies Sawin–Wood `arXiv:2210.06279v2` Lemma 6.1 and Proposition 6.2 with $Z(\pi)^3 \le 8$), the extension net $p$-exponent is strictly $-e + O_N(1)$ for every prime including $p = 2$. Combining this with Markov tail bounds on maximum block length ($\le p^{-\lceil t/2 \rceil}/(1 - q^{-1})$) and generator rank ($\le p^{-s^2}/P_s$) yields **total-variation convergence**
   $$d_{\mathrm{TV}}(X_n, \mu_p^{\mathrm{quat}}) \longrightarrow 0 \qquad (n \to \infty)$$
   to the explicit all-prime probability law supported on finite right $\mathcal{O}_D$-modules with even multiplicities $d_j$ for every odd part $j$:
   $$\mu_p^{\mathrm{quat}}(A_\lambda) = \frac{P_\infty}{U_\infty} \frac{p^{-E(\lambda)}}{\prod_{j \text{ odd}} J_{d_j} \prod_{j > 0 \text{ even}} U_{d_j}}, \qquad E(\lambda) = \sum_{j \text{ odd}} \ell_j^2 + \sum_{j > 0 \text{ even}} \ell_j(\ell_j - 1),$$
   where $P_l = \prod_{i=1}^l (1 - q^{-i})$, $U_l = \prod_{i=1}^l (1 - (-p)^{-i})$, $J_{2a} = \prod_{i=1}^a (1 - q^{-2i})$.
3. **(Exact sharpness boundaries)**
   - *Off-diagonal mod-$\mathfrak{m}$ uniformity is insufficient*: Taking off-diagonal entries Haar in the commutative subring $\mathcal{O}_L \subset \mathcal{O}_D$ is uniformly distributed mod $\mathfrak{m}$ yet fails 4-dimensional balance mod $p\mathcal{O}_D$; its limiting moment for $A = \mathcal{O}_D / p\mathcal{O}_D$ is **$p^4 + p^3 \ne p^3$** (for $p = n = 2$: $75/4$ vs $15/2$), and its cokernels have only even block lengths so $\Pr(\lambda = (1, 1)) = 0 < (P_\infty / U_\infty)/(p^4 - 1)$.
   - *Overall independence of the diagonal is necessary*: If the diagonal may inspect the off-diagonal entries, sequentially setting the first $n-1$ Schur pivots mod $\mathfrak{m}$ to $1$ and the last to $0$ forces singular reduction with probability $1$.
   - *4-dimensional balance is sufficient but not entrywise necessary*: Setting a single entry $h_{12} = 0$ removes at most one nontrivial edge in the code-distance count and preserves the same universal limit.

## Proof Mechanism (Zero Division by 2 at $p = 2$)

Writing $F : \mathcal{O}_D^n \twoheadrightarrow A$ as words over the joint alphabet $V = A \oplus \widehat{A}$ with twisted right action $(cr)(y) = c(y \sigma(r))$ and perfect hyperbolic pairing $B((x,c), (y,d)) = d(x) + c(y) \in \mathbb{Q}/\mathbb{Z}$:
- Off-diagonal entries produce phases $B(z_i r, z_j)$; diagonal entries produce $c_i(x_i s)$ ($s \in \mathbb{Z}_p$).
- **All-prime diagonal absorption without dividing by 2**: $B(z r, z) = c(x(r + \sigma(r)))$ where $r + \sigma(r) = \operatorname{Tr}_{L/\mathbb{Q}_p}(a_0)$ surjects onto $\mathbb{Z}_p$ at **every prime including $p = 2$** (since residue trace $\mathbb{F}_{p^2} \to \mathbb{F}_p$ is surjective). Thus every isotropic right span $K \subset K^\perp$ forces all diagonal phases to vanish identically, so arbitrary independent diagonals contribute factor $1$ to isotropic words and $|D| \le 1$ to non-isotropic words.
- Splitting non-isotropic words by frequent letters ($\ge \epsilon n$ occurrences) with right span $K$ handles: (i) non-isotropic $K$ ($\ge \epsilon^2 n^2/4$ nontrivial edges $\Rightarrow O(a^{-n} v^n \rho^{\epsilon^2 n^2 / 4})$), (ii) isotropic $|K| = b < a$ (pure counting $(b/a)^n \sum_{j \le v\epsilon n} \binom{n}{j}(v/b)^j$ via binary entropy), and (iii) self-orthogonal $|K| = a$ with $j \ge 1$ outliers ($\ge j \epsilon n$ disjoint nontrivial edges $\Rightarrow (1 + (v/a)\rho^{\epsilon n})^n - 1 = O(e^{-cn})$).

## Independent Exact Verification

`verify_wood_op316_quaternion_nonhaar.py` verifies with pure Python standard library (`fractions.Fraction`, zero floats):
- Exact noncommutative multiplication and standard symplectic anti-involution in $\mathcal{O}_D / p\mathcal{O}_D$ for $p = 2$ (mod $4$) and $p = 3$ (mod $9$), including exact surjectivity of $r + \sigma(r)$ onto $\mathbb{Z}/p\mathbb{Z}$ at $p = 2$ without dividing by $2$;
- Exhaustive $p = 2, n = 2$ exact moment counts for target $\mathcal{O}_D / 2\mathcal{O}_D$: full quaternion Haar $15/2$ (`480/64`) vs commutative subring $\mathcal{O}_L$ model $75/4$ (`300/16`), plus exact asymptotic $p^4 + p^3$ vs $p^3$;
- Exhaustive $\mathbb{F}_4$ matrix enumeration over all $64$ ($n=2$) pairs $(A, B)$ with $A$ Hermitian and $B$ strictly alternating (zero diagonal at $p=2$), matching the exact block-transition PMF $T_{\mathrm{even}}, T_{\mathrm{odd}}$, plus row-sum normalization of $T_{\mathrm{even}}, T_{\mathrm{odd}}$ across $p \in \{2, 3, 5\}$, $0 \le \ell \le 4$, exact Sawin–Wood extension exponent $-e$, and 8 physical source-level mutations in both `-B -S` and `-B -S -O` modes. *(Verifier scope note: an earlier description mentioned $n = 3$ (`32,768` pairs) and 726-target moment matching inside the shipped script; those are not executed inside `verify_wood_op316_quaternion_nonhaar.py`, though independent $n = 3$ enumeration confirms the exact histogram `(0,0): 17920, (1,1): 13440, (2,0): 1008, (2,2): 336, (3,1): 63, (3,3): 1` matching $T_{\mathrm{even}} T_{\mathrm{odd}}$.)*

```sh
python -B -S verify_wood_op316_quaternion_nonhaar.py
python -B -S -O verify_wood_op316_quaternion_nonhaar.py
```

## References

1. Melanie Matchett Wood, *Probability theory for random groups arising in number theory*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press, Berlin, 2023, pp. 4476–4508, DOI: `10.4171/icm2022/145` (`arXiv:2301.09687v1`, Open Problem 3.16, p. 4501).
2. Yumiko Hironaka, *Spherical functions and local densities on the space of $p$-adic quaternion hermitian matrices*, International Journal of Number Theory **18** (2022), no. 3, 575–612, DOI: `10.1142/S1793042122500324` (`arXiv:2001.04636v3`, Theorem 2.2).
3. Will Sawin and Melanie Matchett Wood, *The moment problem for random objects in a category*, `arXiv:2210.06279v2` (2024), Lemma 6.1 and Proposition 6.2.
