# Complemented-$\ell^1$ Sufficient Class, Sharp Step Norm $3m$, and Completion Coordinate Retraction for Neyt's Regular Incomplete $(LB)$-Space (`arXiv:2612.37844v1`)

## Target Problem & Exact Scope

In **Lenny Neyt**, *A negative answer to Grothendieck's completeness problem for regular $(LB)$-spaces* (`arXiv:2612.37844v1`, submitted 22 Dec 2026), Section 1 constructs a regular but sequentially incomplete $(LB)$-space $E = \varinjlim E_n$ with every step $E_n \cong \ell^1(\mathbb{N})$ and asks for which Banach spaces $X$ there exists a regular but (sequentially) incomplete $(LB)$-space with all steps isomorphic to $X$.

We establish a broad **sufficient class** (explicitly not claiming a full necessary-and-sufficient classification of all non-reflexive Banach spaces, nor claiming codimension-one completion or first algebraic decomposition, noting parallel independent constructions in `arXiv:2612.35460v2` and `arXiv:2612.38577v1`):

1. **Complemented-$\ell^1$ Sufficient Class**:
   For every Banach space $X$ over $\mathbb{R}$ or $\mathbb{C}$ containing a complemented isomorphic copy of $\ell^1(\mathbb{N})$ (so $X \simeq \ell^1(\mathbb{N}) \oplus_1 Y$), the inductive limit $F = \varinjlim_{n \ge 1} (E_n \oplus_1 Y)$ has every step isomorphic to $X$, is topologically isomorphic to $E \times Y$, and is **regular** yet **not sequentially complete**.
   - Self-contained consequences cover all $\ell^1(\Gamma)$ ($\Gamma$ infinite), all infinite-dimensional $L^1(\Omega, \Sigma, \mu)$, all regular Borel measure spaces $\mathcal{M}(K) \cong C(K)^*$ on infinite compact Hausdorff $K$, and all dual spaces $Z^*$ of Banach spaces $Z$ containing an isomorphic copy of $c_0(\mathbb{N})$.
2. **Exact Linking-Map Norm**:
   In Neyt's canonical step norms $\|\cdot\|_n$, for every $1 \le n < m$, the continuous injection $E_n \hookrightarrow E_m$ (and hence $F_n \hookrightarrow F_m$) has operator norm **exactly $3m$**, attained on the edge basis vector $e_{1,2}^m$ ($\|e_{1,2}^m\|_n = 1/m$, $\|e_{1,2}^m\|_m = 3$).
3. **Completion Coordinate Retraction & Algebraic Decomposition for Neyt's Model**:
   Defining the uniform lower edge weight $k(i, j, \alpha) = 1/\max(i, \alpha)$ yields a norm-$\le 1$ global contraction $K(c) = (\tau(c), c|_{I_{\mathrm{off}}}) : E \to \mathbb{K} \oplus_1 \ell^1(I_{\mathrm{off}}, k)$, which justifies commuting fixed-row incidence sums with completion limits. Using the finite-prefix seminorms $p_{n, N}$ shows that the coordinate map $J : \widehat{E} \to \mathbb{K}^I$ lands back in $E$, giving an **algebraic** direct-sum decomposition $\widehat{E} = \iota(E) \oplus \ker(J)$ with $0 \neq \lim_{\widehat{E}} e_i \in \ker(J)$ and discontinuous $J$ (making no claim that $\ker(J)$ is one-dimensional or topologically complemented).

## Verification

Run `python -B -S verify_neyt_2612_37844v1_lb_steps.py` and `python -B -S -O verify_neyt_2612_37844v1_lb_steps.py` (standard library only, exact rational arithmetic, 8 physical source-level mutations verified and rejected in both modes).
