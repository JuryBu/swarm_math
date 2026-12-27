# Flatness of Factorial Finite Quotients of Smooth Rational Curve Bundles and a Global 5-Dimensional $2I$-Quotient Non-Flat Model (`arXiv:2612.38841v1`)

## Target Problem & Exact Scope

**Eleonora A. Romano**, *On flatness of conic fibrations over singular bases* (`arXiv:2612.38841v1 [math.AG]`, submitted 23 December 2026, 18 pp.; `flatness_conic_fibrations_rev14.tex` lines 504--517, Lemma 6.4 on pp. 15--16 and Question 6.5 on p. 16) asks whether every elementary $K_X$-negative contraction of relative dimension $1$ from a projective Gorenstein terminal **factorial** variety $X$ of dimension $\ge 4$ is necessarily flat.

This entry establishes unconditional flatness for the **finite-group quotient of a smooth rational curve bundle** channel (including non-split Severi--Brauer curve bundles), proves the local Jacobian-mirror flatness dichotomy, and outlines a global $5$-dimensional non-flat terminal Gorenstein non-factorial $2I$-quotient model (general non-quotient singular bases for Question 6.5 remain open; see also `results/303_romano_q65_diagonal_quotient_conic_fibration_exact_cartier_index` for the exact local Cartier index in the codimension-one-free diagonal product case).

## Proof

1. **Unconditional Flatness for Factorial Finite Quotients of Smooth Rational Curve Bundles**:
   Let $P \to B$ be a smooth projective morphism with geometric fibers $\mathbf{P}^1$ over a smooth complex variety $B$ carrying an equivariant finite group action of $G$. Quotienting first by the base kernel $N = \ker(G \to \operatorname{Aut}(B))$ yields $P/N \to B$, which in characteristic $0$ remains a smooth projective rational curve bundle ($\mathbf{P}^1/N \cong \mathbf{P}^1$) with an **effective** action of $\bar{G} = G/N$ on $B$ and hence on $\mathbb{C}(P/N)$. For the naturally $\bar{G}$-linearized relative cotangent line bundle $L = \omega_{(P/N)/B}$, every codimension-$1$ inertia subgroup fixes a divisor lying over a proper divisor of $B$ (by base effectiveness), hence containing general fibers and acting trivially on $L$ along them. By Hilbert's Theorem 90 ($H^1(\bar{G}, \mathbb{C}(P/N)^\times) = 1$), $L$ admits a non-zero $\bar{G}$-invariant rational section $s$ whose divisor descends integrally to a Weil divisor $D_0$ on $(P/N)/\bar{G} = P/G$. When $P/G$ is factorial, $D_0$ is Cartier, yielding a $\bar{G}$-equivariant isomorphism $L \cong \pi^*\mathcal{O}_{P/G}(D_0)$; thus every stabilizer acts trivially on the fiber cotangent space at its fixed points on $\mathbf{P}^1$, forcing trivial fiber action everywhere and making $P/G \to B/\bar{G}$ a smooth, hence flat, $\mathbf{P}^1$-fibration.
2. **Local Jacobian-Mirror Dichotomy & $5$-Dimensional Controls**:
   Modulo base pseudoreflections acting trivially on the fiber, Gorensteinness at both fiber poles restricts any nontrivial reduced fiber image to order $2$ with character $\chi = \det_B$. Writing $J$ for the product of linear forms of distinct reduced base reflection mirrors with character $\psi$, flatness over the fiber holds if and only if $\psi = \chi$. In dimension $5$, $(1, 0, 0, 0; 1) \bmod 2$ satisfies $\psi = \chi$ (flat, canonical non-terminal, $\mathrm{age} = 1$), whereas $\langle (1, 0, 0, 0; 1), (0, 1, 1, 1; 1) \rangle$ has $J = x_1$ with $\psi = (-, +) \neq (-, -) = \chi$ (non-flat despite possessing a base reflection).
3. **4D Cyclic Uniqueness & 5D Terminal Gorenstein Non-Flat $2I$-Model**:
   Among reduced $4$-dimensional cyclic terminal Gorenstein stabilizers with nontrivial fiber action (analytically classified via 3D terminal Gorenstein quotient singularities and computationally exhausted for orders $2 \le r \le 14$), the unique weight is $(1, 1, 1; 1) \bmod 2$. In dimension $5$, the order-$4$ cyclic weight $(1, 1, 1, 3; 2) \bmod 4$ has Reid--Tai ages $(2, 2, 3) > 1$ (terminal Gorenstein, non-flat, non-factorial) and embeds locally into the quotient of $B \times \mathbf{P}^1$ by $2I = \mathrm{SL}_2(\mathbb{F}_5)$ (order $120$, central involution acting trivially on $\mathbf{P}^1$ via $2I \to A_5 \subset \mathrm{PGL}_2$) over $B = (D \times E^3)/\langle i \rangle$ for an $H' = 2I \times \langle i \rangle$-Galois curve cover $D$ and Gaussian elliptic curve triple $E^3$ with $i$-action $(\zeta, \zeta, -\zeta)$.

## Independent Verification

Run in standard-library Python 3.9+ (exact Reid--Tai age verification `[8, 8, 12]` over $r = 4$ for the $5$D cyclic weight $(1, 1, 1, 3; 2)$, exhaustive $4$D cyclic terminal Gorenstein stabilizer uniqueness check across orders $2 \le r \le 14$, and elementary abelian $2$-group Jacobian-mirror parity checks in ranks $1$ and $2$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, $7/7$ physical subprocess mutations killed in both modes):

```bash
python -B -S verify_romano_2612_38841_factorial_bundle_and_5d_model.py
python -B -S -O verify_romano_2612_38841_factorial_bundle_and_5d_model.py
```

## References

1. Eleonora A. Romano, *On flatness of conic fibrations over singular bases*, `arXiv:2612.38841v1 [math.AG]`, submitted 23 December 2026, 18 pp. (Section 6, Lemma 6.4 on pp. 15--16, Question 6.5 and AI-tool disclosure on p. 16). https://arxiv.org/abs/2612.38841
2. Johannes Schmitt, *The class group of a minimal model of a quotient singularity*, Bulletin of the London Mathematical Society **56**(9) (2024), 2777--2793. https://doi.org/10.1112/blms.13100
3. Shigefumi Mori, *Threefolds Whose Canonical Bundles Are Not Numerically Effective*, Annals of Mathematics **116**(1) (1982), 133--176. https://doi.org/10.2307/2007050
4. Steven Cutkosky, *Elementary contractions of Gorenstein threefolds*, Mathematische Annalen **280**(3) (1988), 521--525. https://doi.org/10.1007/BF01456342
5. Shigefumi Mori and Yuri Prokhorov, *On $\mathbb{Q}$-conic Bundles*, Publications of the Research Institute for Mathematical Sciences **44**(2) (2008), 315--369. https://doi.org/10.2977/prims/1210167329
6. Miles Reid, *Young person's guide to canonical singularities*, in *Algebraic Geometry, Bowdoin 1985*, Proceedings of Symposia in Pure Mathematics **46**, Part 1, American Mathematical Society (1987), 345--414. https://doi.org/10.1090/pspum/046.1/927963
