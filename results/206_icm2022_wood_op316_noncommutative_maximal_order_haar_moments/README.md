# Noncommutative Maximal-Order Haar Surjection Moments for ICM 2022 Wood Open Problem 3.16

- **Target problem**: Melanie Matchett Wood, *Probability theory for random groups arising in number theory*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press (2023), pp. 4476--4508 (Open Problem 3.16, p. 4501), doi:10.4171/ICM2022/145 (`arXiv:2301.09687v1`, Open Problem 3.16, p. 24): generalize random symmetric matrix cokernel distributions (stated in Open Problem 3.16 for maximal orders $\mathfrak{o}$ over $\mathbb{Z}_p$ in a semisimple $\mathbb{Q}_p$-algebra equipped with an order-two automorphism $\sigma$ and $\sigma$-Hermitian matrices $\sigma(M) = M^t$) to noncommutative maximal orders equipped with an order-$2$ anti-automorphism (ring involution).
- **Status & honest scope**:
  - **Exact Haar-model resolution for the two fundamental local noncommutative maximal orders** (all primes $p$, including $p = 2$):
    1. **Split maximal order** $\mathcal{O} = M_d(\mathbb{Z}_p)$ with matrix anti-involution $H \mapsto U H^t U^{-1}$ ($U^t = \varepsilon U$, $\varepsilon = \pm 1$): exact measure-preserving bijection to symmetric/alternating $\mathbb{Z}_p$-matrices of size $nd$ and exact Morita cokernel equivalence.
    2. **Anisotropic ramified quaternion division algebra maximal order** $\mathcal{O}_D = \mathcal{O}_L \oplus \mathcal{O}_L \Pi$ ($\Pi a = a^\varphi \Pi, \Pi^2 = p$, standard conjugate anti-involution $\overline{a + b\Pi} = a^\varphi - b\Pi$): exact finite-$n$ and limiting surjection moments for every finite right $\mathcal{O}_D$-module $A = \bigoplus_{i=1}^k \mathcal{O}_D/\mathfrak{m}^{m_i}$ ($m_1 \ge \dots \ge m_k \ge 1$, $n \ge k$):
       $$\mathbb{E}\,[\#\operatorname{Sur}_{\mathcal{O}_D}(\operatorname{coker} H, A)] = p^{\sum_{i=1}^k (2i m_i - \lceil m_i/2\rceil)} \prod_{j=0}^{k-1} (1 - p^{-2(n-j)}).$$
       In particular, for a cyclic module of length $2$ ($A = \mathcal{O}_D/\mathfrak{m}^2$), the finite-$n$ moment is $p^3(1 - p^{-2n})$ and the $n \to \infty$ limit is $p^3$.
  - **Caveats**: In the noncommutative setting, Hermitian matrices require an **anti-automorphism** (not a literal ring automorphism) so that congruence $H \mapsto B H B^*$ preserves Hermitianity. This entry proves the exact **Haar-measure** model moments; it does not claim moment-determinacy or non-Haar universality for arbitrary independent entry distributions.

## Proof Overview

1. **Split case ($\mathcal{O} = M_d(\mathbb{Z}_p)$)**: Flattening block matrices via $\iota$ and setting $V = \operatorname{diag}(U, \dots, U)$, the map $H \mapsto M = \iota(H)V$ is a continuous isomorphism of compact additive groups onto the integral symmetric ($\varepsilon = 1$) or integral alternating ($\varepsilon = -1$, requiring $M_{ii} = 0$ in $\mathbb{Z}_p$ before reducing modulo $2^s$, forcing $d$ and $nd$ even) lattice, pushing forward normalized Haar measure with no factor-of-$2$ distortion. Under the Morita equivalence $P \mapsto P E_{11}$, right multiplication by invertible $V$ changes domain coordinates only, hence $\operatorname{im} M = \operatorname{im} \iota(H)$ and the cokernels agree.
2. **Quaternion division maximal order ($\mathcal{O}_D$)**: Since $\operatorname{char}(\mathbb{Q}_p) = 0$, the fixed subring of $\overline{a + b\Pi} = a^\varphi - b\Pi$ in $\mathcal{O}_D$ is $\mathbb{Z}_p$ for every prime $p$ (including $p = 2$). Crucial $p = 2$ subtlety: fixed points must be taken in the integral lattice **before** reducing modulo $\mathfrak{m}^m$ (modulo $\Pi^2$ at $p = 2$, the quotient ring has $8$ fixed classes while the image of $\mathbb{Z}_2$ has only $2$). Because $v_D(\Pi) = 1$ and $v_D(p) = 2$, $\mathbb{Z}_p \cap \mathfrak{m}^m = p^{\lceil m/2\rceil} \mathbb{Z}_p$.
3. **Complete-local-ring basis change & congruence invariance**: Any surjection $F: \mathcal{O}_D^n \twoheadrightarrow A$ is brought to the standard coordinate projection $F_0$ by an invertible matrix $B \in \operatorname{GL}_n(\mathcal{O}_D)$ (lifted from modulo $\mathfrak{m}$ via Nakayama and geometric series, avoiding commutative Smith normal form). Congruence $H \mapsto B H B^*$ preserves Haar measure on the integral Hermitian lattice, reducing $FH = 0$ to $F_0 H = 0$, whose probability is $p^{-\sum_{i=1}^k (\lceil m_i/2\rceil + 2(n-i)m_i)}$. Multiplying by $|\operatorname{Sur}(\mathcal{O}_D^n, A)| = |A|^n \prod_{j=0}^{k-1}(1 - p^{-2(n-j)})$ with $|A| = p^{2\sum m_i}$ yields the closed formula.

## Independent Verification

Run with Python 3.9+ (pure standard library, offline):

```sh
python -B -S verify_wood_op316_noncomm_haar_moments.py
python -B -S -O verify_wood_op316_noncomm_haar_moments.py
```

Verified byte-identically in both `-B -S` and `-B -S -O` modes on native Windows CPython 3.9 (`rc = 0`, `stderr = 0 B`, `stdout = 73 B`, `SHA-256 = 9a064ecfb6ac7100c6fa9a2c441151b627fefd9dc0965f83dceb546887294443`): checks split maximal-order bijections modulo $2$ and $4$ (including the quotient-vs-integral fixed-point factor $4$ for alternating forms), exhaustively enumerates all $64$ reduced $2 \times 2$ integral Hermitian matrices over $\mathcal{O}_D/\mathfrak{m}^2$ at $p = 2$ using noncommutative multiplication (confirming exact surjection totals $120, 480, 720, 2880, 46080$ for shapes $(1), (2), (1,1), (2,1), (2,2)$), and rejects all $9/9$ physical source-code mutations.

## Priority & Attribution Note

An external-priority and primary-source bibliography audit as of 2026-12-27 UTC verified zero external collisions on the noncommutative maximal-order Haar surjection moment formulas proved above (commutative $\sigma$-Hermitian matrices over quadratic extensions of $\mathbb{Z}_p$ were treated by Jungin Lee, *Trans. Amer. Math. Soc.* **376** (2023), 8683--8720). The published EMS Press proceedings citation (Vol. 6, pp. 4476--4508, p. 4501) and the verbatim Open Problem 3.16 wording ("order two automorphism") have been added for bibliographic precision.

## References

- Melanie Matchett Wood, *Probability theory for random groups arising in number theory*, in *Proceedings of the International Congress of Mathematicians 2022*, Vol. 6, EMS Press (2023), pp. 4476--4508 (Open Problem 3.16, p. 4501), doi:10.4171/ICM2022/145; preprint `arXiv:2301.09687v1` (`2023-01-23`, p. 24).
- Melanie Matchett Wood, *Random integral matrices and the Cohen--Lenstra heuristics*, *American Journal of Mathematics* **141** (2019), no. 2, 383--398, doi:10.1353/ajm.2019.0008.
- Jungin Lee, *Joint distribution of the cokernels of random $p$-adic matrices*, *Transactions of the American Mathematical Society* **376** (2023), no. 12, 8683--8720, doi:10.1090/tran/9031 (`arXiv:2208.13476`).
