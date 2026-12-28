# The First Cohomological Koszul Module of an Elliptic Configuration Space (Resolution of Suciu Conjecture 22.11 & Problem 22.8)

## Problem Statement

Let $E$ be a complex elliptic curve and $\operatorname{Conf}(E,n)$ ($n \ge 2$) its ordered configuration space. In *Koszul modules, holonomy Lie algebras, and resonance of groups and CDGAs* ([arXiv:2604.24986v2](https://arxiv.org/abs/2604.24986v2)), Alexander I. Suciu posed **Problem 22.8** and **Conjecture 22.11**: determine the complete graded $S$-module and $\mathrm{GL}(W) \times \mathrm{GL}(U_0)$-equivariant structure of the first cohomological Koszul module $\mathfrak{B}_1(H^*(\operatorname{Conf}(E,n); k))$ for all $n \ge 2$ and all degrees $d \ge 0$ (previously verified by Macaulay2 only for $d \le 9$ and small $n$).

## Main Results (`proof.md`)

1. **Resolution of Conjecture 22.11 in all degrees and arbitrary characteristic (Theorem 1)**:
   - Using relative Poincaré–Alexander duality on $(E^n, \bigcup_{i<j} D_{ij})$ (without invoking degree-$2$ cup surjectivity, which in fact fails at $n \ge 3$ since $12 \ne 14 = b_2(\operatorname{Conf}(E,3))$), we identify the exact cup-product kernel over **every** field $k$ as $\det W \otimes_k \Gamma^2 U_0$ (resolving the characteristic-$2$ distinction between divided powers $\Gamma^2 U_0$ and naive symmetric squares $\operatorname{Sym}^2 U_0$).
   - Identifying the projected third Koszul differential with index exchanges $X_i g_{jk} = X_j g_{ik}$, $Y_i g_{jk} = Y_j g_{ik}$ connects every monomial fiber without division by $2$ or $n$, yielding a natural rational $\mathrm{GL}(W) \times \mathrm{GL}(U_0)$-isomorphism for all $n \ge 2$, $d \ge 0$, and arbitrary fields $k$:
     \[
     \mathfrak{B}_1\bigl(H^*(\operatorname{Conf}(E,n); k)\bigr)_d \;\simeq\; \bigwedge^2 W^\vee \otimes_k \operatorname{Sym}^d W^\vee \otimes_k \operatorname{Sym}^{d+2} U_0^\vee.
     \]
2. **Complete structural resolution of Problem 22.8 (Corollary 2)**:
   - Exact scheme-theoretic annihilator $J = \operatorname{Ann}_S(B) = (\sum x_i, \sum y_i) + I_2(M)$ and normal Segre coordinate domain $R = S/J$ of Krull dimension $n$;
   - Direct proof of $P^{(h)} = P^h$ (consistent with Bruns–Vetter Cor. 7.10(b)) and graded $S$-module isomorphism $B \cong P^2(2)$ (rank-$1$ reflexive over $R$, free over the polynomial plane at $n=2$);
   - Exact Hilbert series $H_B(t) = \frac{(1-t)^n - 1 + nt}{t^2 (1-t)^n}$, Castelnuovo–Mumford regularity $0$, projective dimension $2n-2$ over $S$, and complete linear graded Betti table $\beta_{i,i}^S(B) = \binom{2n}{i+2} - \binom{n}{i+2} - n\binom{n}{i+1}$.
3. **Clarification and prior-art attribution for Conjecture 12.24 (§6)**:
   - Credits prior constructions of Aprodu–Farkas–Raicu–Suciu (`arXiv:2512.10160`, Examples 2.1 and 3.4, refuting reducedness via the $6$-dimensional $2$-step nilpotent Lie algebra $\mathfrak{h}_4$) and Măcinic–Papadima + Dimca–Papadima–Suciu (refuting finite-component linearity), supplemented by an explicit annihilator computation $\operatorname{Ann} = ((C')^2, C'D, D^2, B'C'-AD)$ and a $7$-dimensional centered quadric representative.

## Verification Artifacts

Two independent, zero-shared-code pure Python 3.9 standard-library exact verifiers are included:

- `verify_suciu_2604_24986v2_elliptic_conf_koszul.py`: Verifies the diagonal cup kernel, Koszul exactness, projected ranks, central annihilation, section-word graph connectivity (`3,618` nodes / `710` weights), Segre minors, primary row powers, Hilbert series, Betti numbers, and CE two-step examples over $\mathbb{Q}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$, plus `--mutations` (`34/34` single-line mutations killed identically in `-B -S` and `-B -S -O`).
- `verify_suciu_2604_24986v2_referee.py`: Independent clean-room verifier computing uncentered cup pairings, full projected third Koszul matrices, degree-$2$ annihilators, symbolic/ordinary row powers, signed Koszul $\operatorname{Tor}$ groups across all internal degrees $0,\dots,2n-2$ (including off-diagonals), and CE bracket dualizations over $\mathbb{Q}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$, plus `--mutations` (`32/32` single-line mutations killed identically in `-B -S` and `-B -S -O`).

### Reproduction

```sh
python -B -S verify_suciu_2604_24986v2_elliptic_conf_koszul.py
python -B -S -O verify_suciu_2604_24986v2_elliptic_conf_koszul.py
python -B -S verify_suciu_2604_24986v2_elliptic_conf_koszul.py --mutations

python -B -S verify_suciu_2604_24986v2_referee.py
python -B -S -O verify_suciu_2604_24986v2_referee.py
python -B -S verify_suciu_2604_24986v2_referee.py --mutations
```
