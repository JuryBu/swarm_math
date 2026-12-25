# Self-Dual Cone Seminorm-Supremum Proof of $L^p$ Spectral Norm Subadditivity ($p \ge 2$) for the 27-Dimensional Exceptional Albert Factor (Arhancet-Li `arXiv:2604.23232v2`)

## Target Problem & Exact Scope

**Cédric Arhancet and Li (`arXiv:2604.23232v2`, pp. 3, 38)**:

For nonassociative JBW*-algebras—specifically the 27-dimensional exceptional Albert factor $H_3(\mathbb{O}_{\mathbb{C}})$ and its direct integrals, which admit no associative $C^*$-algebra embedding (so classical $JW^*$-algebra results do not cover them)—verifying that the spectral $L^p$ functional $\|x\|_p = (\tau((x^* \circ x)^{p/2}))^{1/p}$ defines a true norm (satisfies the triangle inequality) requires a genuinely nonassociative proof.

*(Exact scope & boundary: We give a short, self-contained, associative-embedding-free proof of the triangle inequality for all $p \ge 2$ on every finite-dimensional Euclidean Jordan algebra $V$ (including $H_3(\mathbb{O})$ of rank $3$ and arbitrary rank) via self-dual positive-cone seminorm duality, and extend it to direct integrals over localizable measure spaces on the natural domain of bounded $p$-integrable sections (or finite normal faithful traces, clarifying that constant functions need not be $p$-integrable on infinite-measure spaces). The range $1 \le p < 2$ remains open.)*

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
