# Compactly Embedded Fixed Algebras and Two Boundary Phenomena in the Symplectic Cover

## Problem Source
- **Paper**: Jakob Hedicke and Karl-Hermann Neeb, *Elliptic domains in Lie groups*, *Transformation Groups* **31** (2026), no. 3, 3025--3075, DOI: `10.1007/s00031-026-09952-4`, `arXiv:2410.08083v1`.
- **Target**:
  1. **Problem 2.10** (published p. 3033, v1 p. 7) — asking whether, for an arbitrary connected real Lie group $G$ and element $g \in G$ (not assumed to lie in $\exp(\mathfrak{g})$), compact embeddedness of $\operatorname{Fix}_{\mathfrak{g}}(\operatorname{Ad}(g))$ implies ellipticity (hence stable ellipticity by [1, Theorem 2.9]).
  2. **Problem 7.3** (published p. 3073, v1 p. 37) — asking, for a simple Hermitian tube-type Lie group with maximal invariant cone $W$ and closed Lie semigroup $S = S_W$, (a) whether $\partial S = \exp(\partial W)$, and (b) whether every boundary order interval $[e, s] = S \cap s S^{-1}$ ($s \in \partial S$) is compact.

## Main Results
1. **Complete Affirmative Resolution of Problem 2.10 (Arbitrary Finite-Dimensional Connected Real Lie Groups)**:
   - Choosing a maximal abelian subalgebra $\mathfrak{t} \subseteq \mathfrak{f} = \ker(\operatorname{Ad}(g) - 1)$, the centralizer $H = Z_G(\mathfrak{t})$ is connected ([2, Corollary 14.3.10(i)] via the general connected decomposition [2, Theorem 14.3.8]) and contains $g$.
   - A real-analytic minor rank bound shows that every inner automorphism of a nonabelian connected real Lie group satisfies $\dim \ker(\operatorname{Ad}_H(u) - 1) \ge \dim \mathfrak{z}(\mathfrak{h}) + 1$. Since $\mathfrak{t} \subseteq \mathfrak{z}(\mathfrak{h}) \subseteq \ker(\operatorname{Ad}_H(g) - 1) = \mathfrak{t}$, $\mathfrak{h}$ must be abelian, forcing $g \in H = \exp_G(\mathfrak{t})$, ellipticity, and stable ellipticity—extending [1, Lemma 5.7 & Remark 5.8(a)] from semisimple/complete algebras to all connected real Lie groups (no linearity, finite center, or Jordan lifting needed).
2. **Simultaneous Negative Resolution of Both Questions in Problem 7.3 in $\widetilde{\mathrm{Sp}}(4, \mathbb{R})$**:
   - **7.3(a) (No, $\exp_G(\partial W) \not\subseteq \partial S$)**: For orthogonal symplectic planes $P_1 \oplus P_2$ and compatible complex structures $J_1, J_2$, a lifted unitary swap shows $s_1^2 = s_2^2$ in $\ker p \subseteq Z(G)$, hence $\exp_G(4\pi J_1) = s_1^4 = s_1^2 s_2^2 = \exp_G(2\pi J) \in S^\circ$ despite $4\pi J_1 \in \partial W$.
   - **7.3(b) (No, noncompact boundary order interval)**: The distinct element $s_1 = \exp_G(\pi J_1)$ lies on $\partial S$ (if $s_1 \in S^\circ$ then $s_1 = c s_2^{-1} \in G^{se}(0)$ by [1, Theorem 5.21], contradicting that $\mathfrak{sp}(P_2) \subseteq \ker(\operatorname{Ad}(s_1) - 1)$ is not compactly embedded), yet the continuous lifted squeeze conjugates $a_r = d_r \exp_G(\frac{\pi}{2} J_1) d_r^{-1} \in [e, s_1]$ project to matrices with entry $-r^2 \to -\infty$.

## Contents & Independent Verification
- `manuscript.md`: Complete short note incorporating all independent referee refinements (explicit attribution of [1, Lemma 5.7, Remark 5.8(a,b), Lemma 5.6(f), Prop. 5.20], Abbondandolo--Benedetti--Polterovich [4], Hedicke [3], and Neeb--Russo [5]; explicit journal-vs-v1 numbering note on Eq. (20) and sign normalization; and clear separation between Lie-algebra boundary $\partial W$ and semigroup boundary $\partial S$).
- `verify_elliptic_lie_boundary.py`: Primary offline pure Python 3.9+ standard-library exact rational verifier checking $14{,}641$ lifted $\mathrm{U}(2)$ diagonal torus comparisons, $32$ exact squeeze matrices, positive semidefiniteness/adjoint weights, $\mathrm{SL}_2$ centralizer bounds, and `20/20` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_elliptic_lie.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md`, verifying cubic adjoint identities across all $10$ Hamiltonian basis coordinates, noncompact rank $6$, quarter-turn covering winding, Heisenberg ($49$ cases), affine$\times$center ($20$ cases), outer-automorphism counterexample, exact squeeze intervals, and `27/27` physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_elliptic_lie_boundary.py
python -B -S -O verify_elliptic_lie_boundary.py
python -B -S verify_elliptic_lie_boundary.py --mutate
python -B -S independent_verify_elliptic_lie.py
python -B -S -O independent_verify_elliptic_lie.py
python -B -S independent_verify_elliptic_lie.py --mutate
```
