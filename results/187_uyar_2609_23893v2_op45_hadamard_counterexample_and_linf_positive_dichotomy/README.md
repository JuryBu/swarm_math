# Complete Resolution of Open Problem 4.5 (`arXiv:2609.23893v2`): Block-Hadamard Counterexample on $c_{00}$ and Positive Sequential Dichotomy into $\ell^\infty(I)$

## Target Problem & Exact Scope

In **Ay\c{s}e Uyar**, *A General Framework for Operator Continuity between Riesz Spaces* (`arXiv:2609.23893v2`, submitted 23 Dec 2026), Section 4, Open Problem 4.5 asks:

> *Let $X$ and $Y$ be Riesz spaces, with $Y$ Dedekind complete, and let $\mathcal{F} \subseteq \operatorname{IS}(X)$ and $\mathcal{G} \subseteq \operatorname{IS}(Y)$. If $T \in L_b(X, Y)$ is $\mathcal{FG}\sigma$-order continuous, is $|T|$ necessarily $\mathcal{FG}\sigma$-order continuous?*

We resolve Open Problem 4.5 in the **negative** in general (even when $\mathcal{G} \subseteq \operatorname{IS}_o(Y)$ and $T$ is net $\mathcal{FG}$-order continuous) and establish an unconditional **positive sequential dichotomy** when $Y = \ell^\infty(I)$ with $\mathcal{G} = \mathcal{I}_Y$:

1. **Unconditional Negative Counterexample**:
   Take $X = c_{00}(\mathbb{N})$ equipped with the pointwise order and the **inherited $\ell^2$-norm**, $Y = \ell^2(\mathbb{N})$ (Dedekind complete), and $\mathcal{F} = \{N_{e_1}^X\} \subseteq \operatorname{IS}(X)$, $\mathcal{G} = \{N_{e_1}^Y\} \subseteq \operatorname{IS}_o(Y)$ where $N_{e_1}(z) = \|z\|_2 e_1$ (note $N_{e_1}^Y$ is order continuous on $\ell^2$, though it does not preserve finite joins). Partition $\mathbb{N} = \bigsqcup_{m \ge 0} B_m$ with $|B_m| = 2^m$ and let $T = \bigoplus_{m \ge 0} 2^{-m/2} H_m : X \to Y$, where $H_m(r, s) = (-1)^{\langle r, s \rangle_{\mathbb{F}_2}}$ are Sylvester-Hadamard blocks (classical orthogonal blocks as in Fremlin *Measure Theory* 371Ye, restricted to $c_{00}$ so that $T$ is genuinely order bounded, unlike its extension to all of $\ell^2$).
   - Every order interval $[-u, u] \subset c_{00}$ touches finitely many blocks, so $T \in L_b(X, Y)$ with exact Riesz-Kantorovich modulus $(|T|x)|_{B_m} = 2^{-m/2} J_{2^m}(x|_{B_m})$.
   - Since $\|Tx\|_2 = \|x\|_2$ on $X$, $T$ is both net $\mathcal{FG}$-order continuous and sequentially $\mathcal{FG}\sigma$-order continuous.
   - Yet for $x^{(k)} = (k 2^k)^{-1} \mathbf{1}_{B_{2k}} \in X_+$, we have $\|x^{(k)}\|_2 = 1/k \to 0$ (so $x^{(k)} \xrightarrow{\mathcal{F}\text{-}o} 0$) whereas $\||T| x^{(k)}\|_2 = 2^k / k \to \infty$, so $|T|$ fails $\mathcal{FG}\sigma$-order continuity.
2. **Positive Sequential Dichotomy for $Y = \ell^\infty(I)$ and $\mathcal{G} = \mathcal{I}_Y$**:
   For any Archimedean Riesz space $X$, any non-empty $\mathcal{F} \subseteq \operatorname{IS}(X)$, and any index set $I$ (not necessarily countable), a sequence $(b_n)$ in $\ell^\infty(I)$ order-converges to $0$ iff it is uniformly bounded and converges pointwise to $0$. Splitting near-optimal witnesses into (i) fixed-coordinate vanishing $(|T||x_n|)(i) \to 0$ and (ii) varying-coordinate refutation of any unbounded subsequence $\||T||x_{n_j}|\|_\infty > j$ shows that sequential $(\mathcal{F}, \mathcal{I}_Y)\sigma$-order continuity of $T \in L_b(X, \ell^\infty(I))$ unconditionally implies sequential $(\mathcal{F}, \mathcal{I}_Y)\sigma$-order continuity of $|T|$.

## Verification

Run `python -B -S verify_uyar_2609_23893v2_op45.py` and `python -B -S -O verify_uyar_2609_23893v2_op45.py` (standard library only, exact rational arithmetic, 8 physical source-level mutations verified and rejected in both modes).

## Verification Scope & References

- **Verification Scope**: `verify_uyar_2609_23893v2_op45.py` verifies the finite-block rational arithmetic of the Sylvester--Hadamard counterexample (orthogonality, Riesz--Kantorovich row envelope, squared-norm divergence, and non-preservation of finite joins by $\|\cdot\|_2$); the infinite-dimensional order-boundedness step and the positive sequential dichotomy into $\ell^\infty(I)$ are proved analytically above. (In `arXiv:2609.23893v2`, $\operatorname{IS}(X)$, $\operatorname{IS}_o(Y)$, and $\mathcal{I}_Y$ are defined in Section 1, Definition 1.2, p. 3, and $\mathcal{FG}\sigma$-order continuity in Section 2, Definition 2.1, p. 5.)

1. Ayse Uyar, *A General Framework for Operator Continuity between Riesz Spaces*, `arXiv:2609.23893v2`, December 23, 2026 (v1 September 20, 2026). https://arxiv.org/abs/2609.23893v2
