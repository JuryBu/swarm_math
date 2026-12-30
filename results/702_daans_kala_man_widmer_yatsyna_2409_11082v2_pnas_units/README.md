# Unit Values and Reflecting Lines of a Definite Quadratic Lattice

## Target Problem

- **Source:** N. Daans, V. Kala, S. H. Man, M. Widmer, and P. Yatsyna, *Most totally real fields do not have universal forms or the Northcott property*, *Proceedings of the National Academy of Sciences (PNAS)* **122**(20) (2025), `e2419414122`, DOI [`10.1073/pnas.2419414122`](https://doi.org/10.1073/pnas.2419414122) (preprint [arXiv:2409.11082v2](https://arxiv.org/abs/2409.11082v2)), **Question 3.4** (`ques:2n-2`).
- **Status:** Complete negative resolution over **all** totally real algebraic extensions $K/\mathbb Q$ (finite or infinite) and **all** positive definite integral quadratic lattices (free or non-free, classical or nonclassical).

## Main Result

Let $K$ be any totally real algebraic extension of $\mathbb Q$, $R = \mathcal O_K$, and $(L, Q)$ a finitely generated torsion-free $R$-module of rank $n$ with a totally positive definite integral quadratic form $Q: L \to R$ (only $2B$ is required integral). Then $Q$ represents **at most $n$** classes in $U^+/R^{\times 2} = \mathcal O_K^{\times,+}/\mathcal O_K^{\times 2}$, and the exact maximum for fixed $K$ and $n\ge 1$ is $\min(n, |U^+/R^{\times 2}|)$ (attained diagonally and also by explicit nonclassical lattices over $\mathbb Q(\sqrt 3, \sqrt{35})$ in ranks $2,3,4$).

- **Key mechanism:** Even when a nonclassical unit vector $v \in L$ ($Q(v)=\epsilon \in U^+$) fails to split off orthogonally ($B(x,v)/\epsilon \notin R$), the hyperplane reflection $s_v(x) = x - (2B(x,v)/\epsilon)v$ **still preserves $L$** because $2B(x,v) = Q(x+v)-Q(x)-Q(v) \in R$ and $\epsilon \in R^\times$.
- **Trace finiteness + single-embedding dimension $n$:** Over a number field $K$, $\operatorname{Tr}_{K/\mathbb Q} Q$ is positive definite on $L \cong \mathbb Z^{n[K:\mathbb Q]}$, forcing $\operatorname{Aut}_R(L,Q)$ to be finite, while fixing a single real embedding realizes it faithfully inside $O(n,\mathbb R)$.
- **Conjugacy invariant + real reflection bound:** Internal conjugacy $s_w = g s_v g^{-1}$ forces $g(v)=cw$ with $c^2=Q(v)/Q(w)\in R^\times$, hence $c\in R^\times$ by integral closure; distinct unit classes give distinct reflection conjugacy classes, of which any finite real reflection group on $\mathbb R^n$ has at most $n$. A finite-witness descent extends the bound to infinite totally real extensions.

## Files and Reproducibility

| File | Description |
|---|---|
| `manuscript.md` | Self-contained proof of the finite reflection lemma, number-field & infinite-extension theorems, nonclassical sharpness examples, and attribution ledger. |
| `verify_pnas_unit_lattices.py` | Primary exact arithmetic verifier covering three real cyclic cubics and $\mathbb Q(\sqrt 3,\sqrt{35})$ across 24 boxes (128,744 vectors, 768 unit hits), intertwining identities, and $B_2$ group structure (25/25 physical single-line mutations rejected). |
| `independent_verify_pnas_unit_lattices.py` | Zero-shared-code independent verifier implementing: (i) exact non-crystallographic reflection group $I_2(5)$ ($H_2$) over $\mathbb Q(\sqrt 5)$ and 3D crystallographic $B_3, A_3$ with direct extreme-ray simple-root extraction and positive-root height descent; (ii) $4\times 4$ regular-representation matrix arithmetic for $\mathbb Q(\sqrt 3,\sqrt{35})$ with exact `Fraction` Sylvester inertia $(8,0,0)$ on the trace form $\operatorname{Tr}_{K/\mathbb Q}(q)$; (iii) explicit nonclassical integral reflections $S_u, S_v \in \mathrm{GL}_2(\mathcal O_K)$ generating $D_4$ with 2 conjugacy orbits and exact non-splitting proof $b/2 \notin \mathcal O_K$; (iv) 22/22 physical single-line mutations rejected. |

Run offline with Python 3.9+ standard library only:

```bash
python -B -S verify_pnas_unit_lattices.py
python -B -S verify_pnas_unit_lattices.py --mutate
python -B -S independent_verify_pnas_unit_lattices.py
python -B -S independent_verify_pnas_unit_lattices.py --mutate
```
