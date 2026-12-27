# Self-Dual Cone Seminorm-Supremum Proof of $L^p$ Spectral Norm Subadditivity ($p \ge 2$) for the 27-Dimensional Exceptional Albert Factor (Arhancet-Li `arXiv:2604.23232v2`, Question 10.1)

> **PRIORITY PREEMPTION & ERRATUM NOTICE (`PREEMPTED`, `-11,478,024 s` / `-132.85 d`)**: Question 10.1 of `arXiv:2604.23232v2` was **completely resolved for all $1 \le p < \infty$** (covering both $H_3(\mathbb{O}_{\mathbb{C}})$ and $L^\infty(\Omega, H_3(\mathbb{O}_{\mathbb{C}}))$) prior to our commit (`2026-12-25T08:24:45Z`) by the first author **Cédric Arhancet**, *Spectral nonassociative $\mathrm{L}^p$-spaces for $\mathrm{JBW}^*$-algebras*, `arXiv:2608.14231` (`v1`: `2026-08-14T12:04:21Z`, `-132.85 days`; `v2`: `2026-09-29T12:52:44Z`, `-86.81 days`; Proposition 3.1, Theorem 3.10, Theorem 4.2, and Theorem 5.1), which also notes that the $p \ge 2$ subcase follows from Bruno Iochum's (1984, 1986) real $\mathrm{JBW}$ $L^{p/2}$-norm. An earlier version of this file omitted the second author's given name (**Lei Li**) and erroneously stated that $1 \le p < 2$ remained open. This directory is retained strictly as an expository, self-contained alternative proof of the known $p \ge 2$ subcase via bistochastic self-dual cone duality.

## Target Problem & Exact Scope

**Cédric Arhancet and Lei Li (*Spectral versus interpolation norms in tracial nonassociative $\mathrm{L}^p$-spaces*, `arXiv:2604.23232v2`, p. 3 eq. (1.8) & p. 38 Question 10.1)**:

For nonassociative JBW*-algebras—specifically the 27-dimensional exceptional Albert factor $H_3(\mathbb{O}_{\mathbb{C}})$ and its direct integrals, which admit no associative $C^*$-algebra embedding (so classical $JW^*$-algebra results do not cover them)—verifying that the spectral $L^p$ functional $\|x\|_p = (\tau((x^* \circ x)^{p/2}))^{1/p}$ defines a true norm (satisfies the triangle inequality) requires a genuinely nonassociative proof.

*(Exact scope & boundary: This note gives a short, self-contained, associative-embedding-free alternative proof of the triangle inequality for the known subcase $p \ge 2$ on every finite-dimensional Euclidean Jordan algebra $V$ (including $H_3(\mathbb{O})$ of rank $3$ and arbitrary rank) via self-dual positive-cone seminorm duality, extending to direct integrals over localizable measure spaces on the natural domain of bounded $p$-integrable sections. As noted above, the full range $1 \le p < \infty$ was already settled by Arhancet in `arXiv:2608.14231`.)*

## Main Theorem ($p \ge 2$ Spectral $L^p$ Norm for Exceptional Albert Factors)

Let $V$ be any finite-dimensional Euclidean Jordan algebra with spectral trace $\tau$ (assigning weight $1$ to each primitive idempotent), and let $V_{\mathbb{C}} = V + i V$ be its complexification with $A_x := x^* \circ x = u^2 + v^2$ for $x = u + i v$. Then for every $p \ge 2$,
$$\|x\|_p := \big(\tau(A_x^{p/2})\big)^{1/p}$$
is a norm on $V_{\mathbb{C}}$, and the corresponding $L^p$-integrated functional is a norm on $p$-integrable sections of any direct integral of $H_3(\mathbb{O}_{\mathbb{C}})$ over a localizable measure space.

## Proof Summary (Self-Dual Cone Seminorm Supremum)

1. **Positive-Cone Seminorms**: Because the cone $V_+$ is self-dual under $\langle u, v \rangle = \tau(u \circ v)$, every $z \in V_+$ defines a positive semidefinite Hermitian sesquilinear form $B_z(x, y) := \tau(z \circ (x^* \circ y))$ on $V_{\mathbb{C}}$, so $x \mapsto B_z(x, x)^{1/2} = \tau(z \circ A_x)^{1/2}$ is a seminorm.
2. **Bistochastic Spectral Duality ($q = p/2 \ge 1$)**: For any $A \in V_+$ and $q > 1$ (conjugate exponent $q'$),
   $$(\tau(A^q))^{1/q} = \sup\bigl\{\tau(A \circ z) : z \in V_+,\; (\tau(z^{q'}))^{1/q'} \le 1\bigr\}.$$
   Indeed, expanding $A = \sum_i \alpha_i e_i$ and $z = \sum_j \beta_j f_j$ in spectral frames, the matrix $P_{ij} := \tau(e_i \circ f_j)$ is entrywise nonnegative (self-duality of $V_+$) and bistochastic ($\sum_j P_{ij} = \tau(e_i) = 1$, $\sum_i P_{ij} = \tau(f_j) = 1$). Scalar Jensen and Hölder inequalities give $\tau(A \circ z) = \sum_{i,j} P_{ij} \alpha_i \beta_j \le (\sum_i \alpha_i^q)^{1/q}(\sum_j \beta_j^{q'})^{1/q'}$, with equality when $z \propto A^{q - 1}$ in the same frame ($q = 1$ takes $0 \le z \le 1$ with equality at $z = 1$).
3. **Subadditivity & Direct Integrals**: Consequently $\|x\|_p = \sup_z B_z(x, x)^{1/2}$ is a supremum of seminorms, hence subadditive; faithfulness of $\tau$ gives positive definiteness. Fiberwise application plus scalar Minkowski completes direct integrals on $p$-integrable bounded sections.

## Independent Zero-Float Verification

`verify_albert_exceptional_lp_norm.py` constructs the explicit octonion multiplication table over $\mathbb{Z}^8$ and $3 \times 3$ Hermitian octonionic matrices in $H_3(\mathbb{O})$ using exact `Fraction` arithmetic, verifies non-associativity of $\mathbb{O}$, the Jordan identity $(a^2 \circ (a \circ b)) = a \circ (a^2 \circ b)$, trace associativity $\tau((a \circ b) \circ c) = \tau(a \circ (b \circ c))$, exact rational midpoint convexity $\tau(A_{x+y}^r) \le 2^{2r - 1}(\tau(A_x^r) + \tau(A_y^r))$ for $p = 2, 4, 6$ ($r = 1, 2, 3$), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_albert_exceptional_lp_norm.py
python -B -S -O verify_albert_exceptional_lp_norm.py
```

## References

1. Cédric Arhancet and Lei Li, *Spectral versus interpolation norms in tracial nonassociative $\mathrm{L}^p$-spaces*, preprint (`v1` 25 Apr 2026; `v2` 5 May 2026), `arXiv:2604.23232v2` [math.OA], DOI: `10.48550/arXiv.2604.23232` (eq. (1.8), p. 3; Question 10.1, p. 38).
2. Cédric Arhancet, *Spectral nonassociative $\mathrm{L}^p$-spaces for $\mathrm{JBW}^*$-algebras*, preprint (`v1` 14 Aug 2026; `v2` 29 Sep 2026), `arXiv:2608.14231v2` [math.FA], DOI: `10.48550/arXiv.2608.14231` (Proposition 3.1, p. 8; Theorem 3.10, p. 14; Theorem 4.2 & Theorem 5.1, p. 18 — resolves Question 10.1 for all $1 \le p < \infty$).
3. Bruno Iochum, *Cônes autopolaires et algèbres de Jordan*, Lecture Notes in Mathematics, Vol. 1049, Springer, Berlin, 1984, DOI: `10.1007/BFb0071358`; and *Nonassociative $L^p$-spaces*, *Pacific Journal of Mathematics* **122** (1986), no. 2, 417–433, DOI: `10.2140/pjm.1986.122.417`.
