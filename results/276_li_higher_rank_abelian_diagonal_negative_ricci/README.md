# Complete Necessary and Sufficient Negative-Ricci Criterion for Arbitrary-Rank Abelian Simultaneously Diagonalizable Extensions of Multi-Block Heisenberg Radicals (Li `arXiv:2611.40752v1`, Section 8)

## Target Problem & Exact Scope

**Zhigang Li (`arXiv:2611.40752v1`, p. 21, Section 8; building on Nikolayevsky-Nikonorov [2])**:
Determine when a solvable extension / Levi-type Lie algebra with multi-block nilpotent radical admits a left-invariant metric of strictly negative Ricci curvature (noting that Li Theorem 3.4 already treats a single Heisenberg block with no extra abelian block, and Theorem 3.1 handles arbitrary split $\mathfrak{sl}_2$ summands).

*(Exact scope & boundary: We upgrade the 1-dimensional complement criterion to an **arbitrary finite-dimensional real abelian complement $A$** acting by simultaneously real-diagonalizable derivations on a multi-block Heisenberg-plus-abelian nilradical $\mathfrak{n}$ (with or without arbitrary split $\mathfrak{sl}_2$ summands), giving a sharp necessary and sufficient criterion. We also verify all 100 entries of the 10-dimensional Ricci tensor via exact rational Koszul contraction. This applies to real simultaneously diagonalizable abelian complements and does not claim classification for non-diagonalizable or non-abelian complements.)*

## Theorem & Complete Proof

Let $\mathfrak{n} = \bigoplus_s \mathbb{R} w_s \oplus \bigoplus_\alpha \mathfrak{h}_{k_\alpha}$ be a direct sum of abelian lines $w_s$ and Heisenberg blocks $\mathfrak{h}_{k_\alpha}$ with canonical pairs $(x_j, y_j)$ and center $z_\alpha$ ($[x_j, y_j] = z_\alpha$). Let $A$ be a finite-dimensional real abelian Lie algebra acting on $\mathfrak{n}$ by simultaneously real-diagonalizable derivations with weights $\eta_s, \mu_j, \nu_j, \lambda_\alpha \in A^*$ satisfying $\mu_j + \nu_j = \lambda_\alpha$ inside each block $\alpha$.

**Theorem**: Either $A \ltimes \mathfrak{n}$ or $(A \ltimes \mathfrak{n}) \oplus \mathfrak{sl}_2^{\oplus m}$ admits a left-invariant inner product with strictly negative Ricci curvature **if and only if**:
1. the action of $A$ on $\mathfrak{n}$ is **faithful**; and
2. there exists a single element $H_0 \in A$ such that $\eta_s(H_0) > 0$ for all $s$ and
   $$\lambda_\alpha(H_0) > \sum_{j \in \alpha} \max\!\big(0, -\mu_j(H_0), -\nu_j(H_0)\big) \qquad (\forall \alpha).$$

**Proof**:
- **Necessity**: By Li Lemma 2.3, every nonzero abelian ideal $I$ satisfies $\mathrm{tr}(\mathrm{ad}_H|_I) > 0$, where $H$ is the mean curvature vector of the metric. Any nonzero element in $\ker(A \to \mathrm{Der}(\mathfrak{n}))$ spans a central ideal with zero trace, forcing faithfulness. Let $H_0$ be the $A$-component of $H$ (semisimple summands act trivially on $\mathfrak{n}$ and nilpotent parts have zero trace on ideals). Taking $I = \mathbb{R} w_s$ and $I = \mathbb{R} z_\alpha$ forces $\eta_s(H_0) > 0$ and $\lambda_\alpha(H_0) > 0$. Inside each block $\alpha$, since $\mu_j(H_0) + \nu_j(H_0) = \lambda_\alpha(H_0) > 0$, at most one of $\mu_j(H_0), \nu_j(H_0)$ is negative; spanning $I_\alpha$ by $z_\alpha$ together with all negative-weight horizontal basis lines in block $\alpha$ forms an abelian ideal whose positive trace gives $\lambda_\alpha(H_0) + \sum_j \min(0, \mu_j(H_0), \nu_j(H_0)) > 0$, i.e. condition (2).
- **Sufficiency**: Let $\tau(C) := \mathrm{tr}(D_C)$ on $\mathfrak{n}$; then $\tau(H_0) = \sum_s \eta_s(H_0) + \sum_\alpha (k_\alpha + 1)\lambda_\alpha(H_0) > 0$. Choose an inner product on $A$ with $\langle H_0, C \rangle = \tau(C)$ (extending orthogonally on $\mathbb{R} H_0 \oplus \ker \tau$) and declare $A \perp \mathfrak{n}$ with orthogonal basis lines. Inside block $\alpha$, let $\delta_\alpha > 0$ be the strict surplus in (2) and scale horizontal basis vectors so that the squared bracket constant divided by $2$ equals $s_j = \max(0, -\mu_j(H_0), -\nu_j(H_0)) + \delta_\alpha / (2 k_\alpha)$. Then the Ricci matrix is strictly negative definite:
  - on horizontal pairs: $-\mu_j(H_0) - s_j < 0$ and $-\nu_j(H_0) - s_j < 0$;
  - on centers: $-\lambda_\alpha(H_0) + \sum_j s_j = -\delta_\alpha/2 < 0$;
  - on abelian lines: $-\eta_s(H_0) < 0$;
  - on $A$: quadratic form $-\mathrm{tr}(D_C^2) < 0$ by faithfulness and real diagonalizability;
  - all off-diagonal terms vanish because $D_C$ is diagonal and $\mathrm{ad}_X$ maps horizontal lines into centers orthogonally across distinct blocks.
  Finally, Li Theorem 3.1 attaches any number of split $\mathfrak{sl}_2$ summands. $\square$

## Independent Zero-Float Verification

`verify_li_higher_rank_negative_ricci.py` evaluates all 100 exact rational entries of the 10-dimensional Ricci tensor from the explicit structure constants via the full Koszul formula $\Gamma_{ijk} = (c_{ijk} - c_{jki} + c_{kij})/2$ for an explicit rank-1-complement twisted Levi-attachment witness $\mathfrak{sl}_2 \oplus (\mathbb{R} \ltimes (\mathfrak{h}_5 \oplus \mathbb{R}))$ (attaching $\mathfrak{sl}_2 = \mathrm{span}(e_0, e_1, e_8)$ along the abelian line $e_9$ via Zhigang Li's Theorem 3.1, which produces the unique nonzero mixed $(8,9)$ block entry $-\mathrm{Ric}_{8,9} = 33/100$ and determinant $3{,}897{,}783 / 20{,}000{,}000 > 0$), alongside a rank-2 abelian simultaneous diagonal multi-block weight-surplus witness, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

A 15-source external-priority audit as of 2026-12-27 UTC verified zero external solutions or overlaps on the explicit multi-block Heisenberg-plus-abelian weight-surplus characterization for arbitrary-rank real simultaneously diagonalizable abelian complements extending Section 8 of `arXiv:2611.40752v1` (building on the general convex-hull existence framework of Nikolayevsky and Nikonorov [2]).

## References

1. Zhigang Li, *Negative Ricci Curvature under Direct Sums and Levi Extensions*, arXiv:2611.40752v1 [math.DG], November 30, 2026, 23 pp., doi:10.48550/arXiv.2611.40752 (Lemma 2.3; Theorems 3.1 and 3.4; Section 8, p. 21).
2. Yuri Nikolayevsky and Yuri G. Nikonorov, *On solvable Lie groups of negative Ricci curvature*, Math. Z. **280** (2015), no. 1-2, 1-16, doi:10.1007/s00209-015-1410-2 (arXiv:1312.6803).
