# Root-Wall Congruences for Grassmannian Spanning Lines

## Target Problem

- **Source:** R. Chou, T. Matsumura, and B. Rhoades, *Equivariant cohomology of Grassmannian spanning lines*, *Transformation Groups* **31**(4) (2026), 3595–3634, DOI [`10.1007/s00031-026-09968-w`](https://doi.org/10.1007/s00031-026-09968-w) (preprint [arXiv:2410.02105v2](https://arxiv.org/abs/2410.02105v2)), **Problem 5.4** (v2 Problem 5.5).
- **Status:** Complete solution over $\mathbb Q$ (the published question) and extension of the exact same criterion to integral coefficients $\mathbb Z$.

## Main Result

Let $X_{n,k,d}$ ($n \ge k \ge d \ge 1$) be the variety of ordered $n$-tuples of lines in $\mathbb C^k$ with $d$-dimensional span, with diagonal torus fixed locus $W$ consisting of words $w:[n]\to[k]$ of image size $d$. A tuple $f \in A[t_1,\ldots,t_k]^W$ ($A \in \{\mathbb Q, \mathbb Z\}$) lies in the image of $H_T^*(X_{n,k,d};A)$ if and only if for every color pair $a \ne b$ (with $h = t_a - t_b$), every nontrivial merged-word block $C$ (either a 2-point endpoint pair or a punctured Boolean cube $2^P \setminus \{\varnothing, P\}$ of dimension $s = |P|$), and every $1 \le r \le s$,
$$
h^r \mid \sum_{S \in C} \lambda_S f_S
$$
for all $\lambda \in \mathbb Z^C$ annihilating Boolean polynomials of degree $< r$ on $C$.

- **Global sufficiency without higher-codimension walls:** Because the restriction image $M$ is free over the UFD $R = A[t_1,\ldots,t_k]$ of full generic rank $|W|$, $M = \bigcap_{p} M_{(p)}$ over height-one primes; all primes not dividing a root difference $t_a - t_b$ (including all rational integer primes when $A=\mathbb Z$) yield full local interpolation.
- **Exact root-wall blocks and filtrations:** Over $O = R_{(h)}$, CRT decomposes the localized algebra into independent merged-word blocks whose exact lattice is $\sum_{J \subseteq P} O h^{|J|} u_J$; nonzero integers are units in $O$, so adapting a rational basis to the Boolean filtration $V_0 \subseteq \cdots \subseteq V_s$ settles both $\mathbb Q$ and $\mathbb Z$.
- **Explicit higher-order obstructions:** Already at $s=3$ (in $X_{3,2,2}$ and $X_{3,3,2}$), two independent order-2 congruences separate the true image from all blockwise first-order GKM conditions; at $s=4$ (in $X_{4,2,2}$), a genuine order-3 congruence emerges.

## Files and Reproducibility

| File | Description |
|---|---|
| `manuscript.md` | Self-contained proof, version crosswalk, attribution, and explicit examples. |
| `verify_spanning_lines_gkm.py` | Primary exact integer verifier (sparse primitive row reduction and jet tables; 26/26 physical single-line mutations rejected). |
| `independent_verify_spanning_lines_gkm.py` | Zero-shared-code independent verifier using full $k$-variable multivariate polynomial exact linear-factor division, rational RREF Boolean filtration adapted bases and dual functionals, integral basis reconstruction via exact specialization, explicit order-2 ($X_{3,2,2}, X_{3,3,2}$) and order-3 ($X_{4,2,2}$) obstruction checks, and 22/22 physical single-line mutations rejected. |

Run both verifiers offline with Python 3.9+ standard library only:

```bash
python -B -S verify_spanning_lines_gkm.py
python -B -S verify_spanning_lines_gkm.py --mutate
python -B -S independent_verify_spanning_lines_gkm.py
python -B -S independent_verify_spanning_lines_gkm.py --mutate
```
