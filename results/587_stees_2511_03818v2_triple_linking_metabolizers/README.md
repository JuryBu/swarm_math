# Affirmative Solution to Stees's Question 4.4: Sharp Odd-Prime Triple Linking Obstruction on Every Metabolizer

## Problem Statement

Let $p$ be an odd prime and $M$ an oriented rational homology $3$-sphere with elementary abelian torsion homology $H_1(M;\mathbb{Z}) \cong \mathbb{F}_p^{2g}$ and split (hyperbolic) torsion linking form $b = \lambda_2$, so that $M$ is algebraically nullbordant and admits metabolizers (Lagrangians) $L = L^\perp$.

Question 4.4 of Ryan Stees (*Triple linking and rational homology cobordism*, [arXiv:2511.03818v2](https://arxiv.org/abs/2511.03818v2), p. 7) asks whether there exists an algebraically nullbordant rational homology $3$-sphere $M$ whose Freedman--Krushkal triple torsion linking invariant $\lambda_3$ is nonzero on **every** metabolizer $L$ of $(H_1(M;\mathbb{Z}), \lambda_2)$ (i.e., $\lambda_3|_L \not\equiv 0$ for every individual metabolizer $L$, not merely excluding complementary pairs of null metabolizers).

## Main Results

1. **Sharp rank threshold ($g \ge 4$ for every odd prime $p$):** Over $\mathbb{F}_p$ ($p$ odd), a split $2g$-dimensional linking space admits an alternating three-form $\omega \in \Lambda^3 V^*$ that is non-identically-zero on every Lagrangian $L = L^\perp$ **if and only if $g \ge 4$** (Theorem 4 and Section 2).
   - For $g \le 2$, $\Lambda^3 L^* = 0$ identically.
   - For $g = 3$, the Klein quadric identification $V = \Lambda^2 \mathbb{F}_p^4$ reduces the vanishing locus of any three-form on the first ruling $x \wedge \mathbb{F}_p^4$ to a homogeneous quadric in $\mathbf{P}^3(\mathbb{F}_p)$ (cf. Niu [arXiv:2606.12094v1](https://arxiv.org/abs/2606.12094v1), §6.2 & Appendix A), which always has a rational point. (Niu's Theorem E resolves the distinct question of excluding *complementary pairs* of null Lagrangians at $g=3$, where individual null Lagrangians still form nonempty projective lines.)
   - For $g = 4$, we construct an explicit deterministic obstruction $(V, B_V, \omega)$ for every odd prime $p$, strictly beating the probabilistic first-moment threshold $N_g < p^{\binom{g}{3}}$ which begins only at $g = 6$ (Section 4). For all $g > 4$, orthogonal projection from $V \perp H^{g-4}$ onto $V$ preserves the obstruction.

2. **Explicit $8$-dimensional construction & attribution:**
   - Let $k = \mathbb{F}_p$ and $K = k(i)$ with $i^2 = d$ a nonsquare. We pull back the alternating three-form $\Re\det_K$ on $U = K^3$ (which already appears as $\frac{1}{2}\operatorname{Tr}_{K/k}(\det_K)$ in Draisma--Shaw, *Some noteworthy alternating trilinear forms*, [arXiv:1102.4768](https://arxiv.org/abs/1102.4768) / *J. Geom.* 105 (2014), §3, eqs. (14)--(23), Theorem 5, where its singular lines form a Desarguesian spread) along the projection $\mathrm{pr}_U : V = (U, B_U) \perp A \to U$, where $A = (K, N)$ is the anisotropic binary norm space.
   - The new geometric ingredient is a compatible nonsingular **nonsplit** quadratic form $Q(X,Y,Z) = \Re(X^2 - \delta Y^2) + cN(Y) + N(Z)$ on $U^*$ (with $\delta \in K^\times$ nonsquare and $\chi(c^2 - N(\delta)) = \chi(-1)$) having **no totally isotropic $K$-line** (Lemma 3). Its intrinsic inverse form $B_U$ on $U$ (matrix $G^{-1}$ in evaluation-dual bases, and $D^T G^{-1} D$ with $D = \operatorname{diag}(1,-d,1,-d,1,-d)$ in real/imaginary $K$-coordinates) pairs with $A$ to make $V$ split, and forces any null Lagrangian $L$ to project to a $K$-plane $W \subset U$ whose annihilator is a totally $Q$-isotropic $K$-line, a contradiction.

3. **Explicit $3$-manifold realization for $p = 3, g = 4$:**
   - Extending the arbitrary-$n$ surgery realization of Niu [arXiv:2606.12094v1](https://arxiv.org/abs/2606.12094v1) (Theorems 3.3 and 3.6, Proposition 3.5, §4) via **six signed Borromean pure-string-link insertions** into an $8$-component unlink with framings $(+3,+3,+3,+3,-3,-3,-3,-3)$ produces an explicit closed oriented rational homology $3$-sphere $M$ with $H_1(M;\mathbb{Z}) \cong \mathbb{F}_3^8$, split linking form, and $\lambda_3^3|_L \not\equiv 0$ on **all $2{,}240$ Lagrangians** ($0$ null Lagrangians).
   - **Scope boundary:** By Stees's Theorem 3.1, $M$ does not bound any oriented topological rational homology $4$-ball $W$ with $H_2(W;\mathbb{Z}) = 0$ (in particular, $M$ bounds no **ribbon** rational homology $4$-ball). Unrestricted rational homology balls with nontrivial torsion in $H_2(W;\mathbb{Z})$ are not excluded, and the Kim--Livingston conjecture is not decided.

## Verification Artifacts

Two independent, zero-shared-code, offline Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical output under `-B -S` and `-B -S -O`, killing **58/58** physical single-line mathematical mutations in total):

- `verify_stees_triple_linking_lagrangians.py` (`30/30` physical mutations killed): verifies all $120$ first-moment pairs ($p \le 31, g \le 12$), $91$ dual $\mathbb{F}_9$-lines, $56$ surgery coordinates and $6$ signed Borromean blocks, and exhaustive Schubert enumeration of all $2{,}240$ Lagrangians in $O^+(8,3)$ with $0$ null Lagrangians.
- `verify_independent_stees_triple_linking.py` (`28/28` physical mutations killed): clean-room verifier checking the general coordinate formula $D^T G^{-1} D$ across $p \in \{3,5,7,11,13\}$, exhaustive projective $K$-line anisotropy for $p=3,5,7$ ($91, 651, 2{,}451$ lines), Klein quadric Appendix A correspondence across $464$ three-forms $\times 40$ first-ruling spaces, and all $2{,}240$ Lagrangians across three independent RREF coordinate systems (meridian, ambient, hyperbolic).

### Reproducibility Commands

```bash
python -B -S verify_stees_triple_linking_lagrangians.py
python -B -S -O verify_stees_triple_linking_lagrangians.py
python -B -S verify_stees_triple_linking_lagrangians.py --mutate
python -B -S -O verify_stees_triple_linking_lagrangians.py --mutate

python -B -S verify_independent_stees_triple_linking.py
python -B -S -O verify_independent_stees_triple_linking.py
python -B -S verify_independent_stees_triple_linking.py --mutate
python -B -S -O verify_independent_stees_triple_linking.py --mutate
```
