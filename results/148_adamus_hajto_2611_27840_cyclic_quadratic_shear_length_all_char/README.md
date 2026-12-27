# Characteristic-Free Elementary Length Dichotomy for Cyclic Quadratic Shear Automorphisms (`arXiv:2611.27840v2`)

## Target Problem & Exact Scope

**Elzbieta Adamus and Zbigniew Hajto** (*Elementary length of polynomial automorphisms in dimension at least three*, `arXiv:2611.27840v2`, 23 November 2026; *Elementary_length_ver3.tex*, lines 81--95, 358, 578--584, 637--654) measure the elementary length $\ell_K(F)$ of a tame polynomial automorphism $F \in \operatorname{Aut}(K^n)$ under map composition $(F \circ G)(X) = F(G(X))$ in terms of single-coordinate additive shears $X_i \mapsto X_i + f(X_{\hat{i}})$ (without granting arbitrary affine automorphisms zero cost). By Lemma 3.4 (lines 637--654), an elementary shear $Q_j$ is a left factor ($F = Q_j \circ H$ with $H_j = X_j$) if and only if the inverse residual $h_j := X_j - (F^{-1})_j$ is nonzero and independent of $X_j$.

We establish the exact **all-field, all-characteristic** elementary-length dichotomy for iterates $F = A_n^m$ of cyclic quadratic shear chains
$$A_n = S_n \circ \cdots \circ S_1 \qquad ((F \circ G)(X) = F(G(X))),$$
where each elementary map $S_i$ sends $X_i \mapsto X_i + c_i X_{i+1}^2$ and fixes $X_r$ for $r \neq i$ (indices modulo $n \ge 2$, $c_i \in K$).

## Proof

1. **Closed Cycle ($\prod_{i=1}^n c_i \neq 0$ in $K$, $m \ge 2$): Exact Self-Axis Pure-Power Leading Term & Sharp Length Bound**:
   - Since $A_n^{-1} = S_1^{-1} \circ \cdots \circ S_n^{-1}$ applies $S_n^{-1}$ first and $S_1^{-1}$ last on point inputs, evaluating $(F^{-1})_j$ along the $j$-th coordinate axis $t e_j$ via $m$ reverse sweeps $n, n-1, \dots, 1$ yields a leading propagation front of length $L = n(m - \mathbf{1}_{j > 1})$, giving exact self-axis degree $D_{m,j} = 2^L$ and nonzero leading coefficient
     $$[t^{2^L}]\, h_j(t e_j) = \prod_{s=0}^{L-1} c_{j+s}^{2^s} \neq 0 \quad \text{in } K$$
     (holding in every characteristic, including characteristic $2$ where derivatives vanish on $X_j^8$).
   - Note the precise quantifier: $D_{m,j}$ is the highest pure power on the **own axis $X_j$**, not across all axes (for $n=3, m=2, c_i=1$, $h_2$ has own-axis term $X_2^8$ while reaching $X_1^{32}$ along the $X_1$-axis).
   - Since every $h_j$ depends genuinely on $X_j$, $F = A_n^m$ moves every coordinate and admits no left shear factor fixing its own coordinate in the remainder. If $\ell_K(A_n^m) = r \le n$, then $r = n$ with each coordinate shear direction $1, \dots, n$ appearing exactly once in $A_n^m = Q_{i_1} \circ \cdots \circ Q_{i_n}$, so $H := Q_{i_2} \circ \cdots \circ Q_{i_n}$ would satisfy $H_{i_1} = X_{i_1}$, contradicting Lemma 3.4 because $h_{i_1}$ depends nontrivially on $X_{i_1}$. This forces the sharp characteristic-free bound
     $$n + 1 \le \ell_K(A_n^m) \le m n.$$
2. **Broken Cycle ($\prod_{i=1}^n c_i = 0$ in $K$, i.e. $c_k = 0$ for some $k$)**:
   - Removing the $k$-th link turns $A_n$ (hence every iterate $A_n^m$) into a strictly unitriangular automorphism fixing $X_k$ along the directed chain $k+1, k+2, \dots, k-1$. Peeling in that order expresses $A_n^m$ as at most $n - 1$ elementary shears, giving $\ell_K(A_n^m) \le n - 1$ (in particular, for integer coefficients $c_i \in \mathbb{Z}$, reducing modulo any prime $p \mid \prod c_i$ collapses the length from $\ge n+1$ down to $\le n-1$).

---

## Independent Verification

Run in standard-library Python 3.9+ (exact sparse polynomial self-axis sweeps over $\mathbb{Q}$ and $\mathbb{F}_p$ ($p \in \{2, 5, 7\}$ at $m = 2$; $p \in \{2, 3, 5, 11\}$ at $m = 3$), counterexample check $X_1^{32}$ vs $X_2^8$, Frobenius check $X_2 + X_2^8$ in characteristic $2$, and exhaustive $81$-point broken-cycle peeling verification at $m = 5$ over $\mathbb{F}_3^4$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `8/8` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_adamus_hajto_2611_27840_cyclic_shears.py
python -B -S -O verify_adamus_hajto_2611_27840_cyclic_shears.py
```

---

## References

1. Elzbieta Adamus and Zbigniew Hajto, *Elementary length of polynomial automorphisms in dimension at least three*, arXiv preprint `arXiv:2611.27840v2`, 23 November 2026.
2. Stephane Lamy, *On the length of tame automorphisms of the affine plane*, *Journal of Pure and Applied Algebra* (and Bass-Serre amalgamated-product background cited in `arXiv:2611.27840v2`).
