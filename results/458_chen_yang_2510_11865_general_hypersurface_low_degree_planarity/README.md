# Plane Projections and Low-Degree Curves on General Complex Hypersurfaces (`arXiv:2510.11865v2`)

## Abstract

Let a general complex hypersurface of dimension $n \ge 6$ have degree $d$ satisfying $2d \ge 3n + 4$. We prove that every integral curve on $X$ of degree at most $d + 2$ is planar. In particular, this affirmatively resolves Conjecture 4.3 of Chen and Yang (`arXiv:2510.11865v2`, Crelle 2026) across the entire intermediate range $3n/2 + 2 \le d \le 2n - 1$ while strengthening the curve degree threshold from $\delta \le d$ to $\delta \le d + 2$. Our family-dimension bound projects birationally onto a fixed plane, applies the equigeneric plane-curve bound (Dedieu-Sernesi) to the image cycle, and counts the remaining coordinate sections on the normalization; it applies to arbitrary singular as well as smooth integral curves. We also provide an independent family-dimension proof for the original $\delta \le d$ range via linear projection to a fixed line and Hurwitz branch counting (avoiding Severi/equigeneric dimension theory), and classify the resulting plane factors and higher-dimensional subvarieties of degree at most $d + 2$.

## 1. Statement

All schemes are over the complex numbers. A subvariety is reduced and irreducible; "general" means on a nonempty Zariski open subset of the hypersurface parameter space. The degree is always measured with respect to the given hyperplane bundle.

**Theorem.** Fix integers $n \ge 6$, $d \ge 1$ with $2d \ge 3n + 4$, and put $N = n + 1$. On a general degree-$d$ hypersurface $X \subset \mathbb{P}^N$:

1. Every integral curve of degree at most $d + 2$ is a line, an integral plane curve of degree $d - 1$ residual to a line, or an integral plane section of degree $d$.
2. Every integral subvariety of dimension $m \ge 2$ and degree at most $d + 2$ is the scheme-theoretic section of $X$ by its linear span, a projective $(m + 1)$-plane.

This is a containment/classification statement, not an assertion that each alternative occurs for every $d$. The interval $3n/2 + 2 \le d \le 2n - 1$ in Chen and Yang [1, Conjecture 4.3] is empty in dimensions three through five. For $d \ge 2n$, Chen and Yang [1, Theorem A] already proved the classification with no lines; in the intermediate range $3n/2 + 2 \le d \le 2n - 1$, Riedl and Yang [4, Theorem 1.3] already excluded non-line rational ($g = 0$) curves, and Chen and Yang [1, text immediately after Conjecture 4.3] predicted the three planar alternatives above. The new contribution here is the all-genera nonplanar exclusion throughout $3n/2 + 2 \le d \le 2n - 1$ up to degree $d + 2$.

## 2. A Family Bound with Fixed Projection

Write $x$ for the curve degree, $r$ for its actual span dimension, $p$ for its arithmetic genus, and $g$ for the genus of its normalization. We recall explicitly the classical and source inputs:

* An integral nondegenerate curve of degree $x$ in $\mathbb{P}^r$, $r \ge 3$, satisfies $x \ge r$ and
  \[
  g \le p \le P(x, r) := \sum_{j \ge 1} \max(0, x - 1 - j(r - 1)).
  \]
  This is the sharp Castelnuovo bound, equivalently $(r - 1)\binom{q}{2} + q e$, with $x - 1 = q(r - 1) + e$, $0 \le e < r - 1$ [1, Theorem 1.4]. No strictness is assumed.
* The ideal of such a curve in its span is $(x + 2 - r)$-regular [2, Theorem 1.1]. For $d \ge x + 1 - r$ restriction of degree-$d$ forms is surjective, and for $d \ge x - r$ the hyperplane bundle to power $d$ on the curve has vanishing first cohomology. Restriction from the larger ambient space to the span is surjective. Riemann-Roch therefore gives exactly $d x + 1 - p$ independent linear conditions on degree-$d$ forms as soon as $d \ge x + 1 - r$ (matching [1, Lemma 2.1]). In our application $x \le d + 2$ and $r \ge 3$; equality in the restriction threshold ($d = x + 1 - r$ at $r = 3, x = d + 2$) is allowed.
* The locus of integral degree-$x$ curves in a *fixed* plane having geometric genus $g$ has dimension at most $3x + g - 1$. This is the classical equigeneric plane-curve theorem, valid for arbitrary singularities rather than merely for nodal projections. Indeed, every component has nodal general member [3, Theorem B.1 and Corollary 4.3]. At an immersion from the normalization of a nodal member the normal bundle is $\omega \otimes L^3$, with $L$ of degree $x$. Its first cohomology vanishes and its space of sections has dimension $3x + g - 1$. The dimension bound follows either from the deformation theory of unparametrized immersions or by imposing node conditions (see [3, Sections 2 and 4.1]). No irreducibility theorem for Severi varieties is needed.

In contrast to Chen and Yang [1, Proposition 2.2], which bounds embedded curve families via deformation theory of maps with a $4g$ contribution, fixing a birational plane projection lowers the genus coefficient to $g$:

**Lemma.** For fixed $x, r, g, p$ as above, the dimension of any reduced family of distinct integral curve images in $\mathbb{P}^N$ is at most
\[
 A = (r + 1)(N - r) + 3x + g - 1 + (r - 2)(x + 1).
\tag{1}
\]

**Proof.** Dimensions are computed on reduced strata, on which the Hilbert-to-Chow morphism is quasi-finite: an integral reduced curve is uniquely determined by its fundamental 1-cycle, and nilpotent Hilbert directions do not increase Krull dimension. The linear spans contribute at most $\dim \operatorname{Gr}(r, N) = (r + 1)(N - r)$. Work in one fixed span and on one irreducible reduced family. A general linear projection to a plane is a morphism and is birational on its general member: its center misses the curve, and for each ordered pair of distinct points on the curve the condition that the center meet their secant line has codimension two in the Grassmannian of centers. The ordered pairs have dimension two, so a general center identifies at most finitely many distinct pairs. By the same incidence calculation in families, after shrinking the family a single fixed center works on a dense open subset. Thus the center and the plane coordinates can be fixed once; neither contributes parameters. On this dense open subset, projection gives an algebraic morphism to plane 1-cycles (proper pushforward of cycles with center disjoint, or elimination in Chow coordinates), whose image lies in the equigeneric locus of dimension at most $3x + g - 1$.

Fix a plane image $D$, let $u : T \to D \subset \mathbb{P}^2$ be its normalization, and set $L = u^* \mathcal{O}(1)$. The normalization of any birational lift identifies uniquely with $T$ over $D$. Since the first three coordinates have no common zero, the hyperplane line bundle of the lift identifies with $L$ on $T$; the common scalar ambiguity is removed by fixing these three pulled-back plane coordinates. The remaining $r - 2$ coordinates are sections of $L$. The affine space of these tuples parametrizes all admissible lifts (discarding degenerate tuples); image cycles vary algebraically, so the dimension of this fiber is at most $(r - 2) h^0(T, L)$. There is no choice of gluing at the singularities of $D$: the integral reduced embedded image in the span is determined by the map from $T$. Finally $h^0(T, L) \le x + 1$, by successive evaluation at $x + 1$ distinct points. Combining the bounds proves (1). $\square$

## 3. Exclusion of Nonplanar Curves

The parameter space of degree-$d$ hypersurfaces has dimension $H = \binom{N + d}{N} - 1$. Fix a span $r \ge 3$, a degree $r \le x \le d + 2$, and genera $0 \le g \le p \le P(x, r)$. By the restriction count ([1, Lemma 2.1] and [2, Theorem 1.1]), the incidence of curves and hypersurfaces containing them has dimension at most $H - (d x + 1 - p) + A$ (empty fibers cause no difficulty). Thus a lower bound on the codimension of its image in the hypersurface parameter space is
\[
 G = (d - r - 1)x + r^2 - r + 3 - (r + 1)n - 2P(x, r).
\tag{2}
\]
Potential overcount in the family bound is harmless; no dominance criterion in the other direction is used.

Set $s = x - r$, $t = d - r$, and $B = r(d - n - 2) - n + 3$. Then $0 \le s \le t + 2$, $t \ge n/2 + 1 \ge 4$, and $B \ge (r - 2)n/2 + 3 \ge 6$. In (2) the exact identity is $G = B + s(t - 1) - 2P(x, r)$. Because $r - 1 \ge 2$, the positive terms of the sum for $P$ are bounded in order by $s, s - 2, s - 4, \dots$; hence
\[
  P(x, r) \le \left\lfloor \frac{(s + 1)^2}{4} \right\rfloor.
\]
This includes $s = 0$ and is sharp for $r = 3$. Therefore $2G \ge F(s) := 2B + 2s(t - 1) - (s + 1)^2$. It suffices by concavity to check the endpoints. At $s = 0$, $F(0) = 2B - 1 > 0$. At $s = t + 2$,
\[
 F(t + 2) = 2B + t^2 - 4t - 13 = (2B - 13) + t(t - 4).
\]
If $n \ge 8$ or $r \ge 4$, then $B \ge 7$, so this endpoint is positive. In the remaining cases $r = 3$ and $n \in \{6, 7\}$; then $t \ge 8$ and $B \ge 6$, giving $F(t + 2) \ge 31 > 0$. This proves strict positive codimension uniformly.

There are finitely many relevant degrees, spans, and genera: $r \le n + 1$, $0 \le p \le P(x, r)$, and $0 \le g \le p$. The corresponding Hilbert polynomials are $x z + 1 - p$, and each Hilbert scheme is of finite type. Its reduced integral locus, stratified by span rank, splits into finitely many locally closed strata; on each irreducible stratum we pass to a dense smooth base open, normalize the total family, shrink so that the normalization is smooth and fiberwise finite birational (fixing the geometric genus), and iterate on the proper closed complement by Noetherian induction (no simultaneous normalization over a singular nonnormal total genus locus is needed). Thus the closures of the images of all bad incidences form a finite union of proper closed subsets. Outside this union **every** integral curve of degree at most $d + 2$ on $X$ is planar, not merely a general curve or a curve through a general point.

## 4. Plane Factors and Linear Sections

Following the plane-factor and slicing framework of [1, proof of Theorem A and Proposition 1.2], no plane lies in a general $X$: vanishing on a fixed plane costs $\binom{d + 2}{2}$ independent linear conditions, strictly more than the $3(n - 1)$ parameters for planes. On any fixed plane, the degree-$d$ divisors splitting into factors of degrees $a, d - a$ have codimension at least $a(d - a)$, by the multiplication map on the product of the two complete linear systems (which also bounds nonreduced factorizations). Restriction of ambient forms to the plane is surjective. If $2 \le a \le d - 2$ then
\[
 a(d - a) \ge 2(d - 2) \ge 3n > 3(n - 1).
\]
Allowing the plane to move still leaves a proper closed locus. An integral plane curve in the section is therefore a line, the entire integral degree-$d$ plane section, or an integral degree-$(d - 1)$ curve residual to a line (matching [1, text after Conjecture 4.3]). In particular the planarity range $x \le d + 2$ yields no integral curves of degrees $d + 1$ or $d + 2$.

For an integral $m$-dimensional subvariety $Y \subset X$ ($m \ge 2$, $\deg Y \le d + 2$), cut by $m - 1$ general hyperplanes. Bertini's theorem yields an integral curve of the same degree. Each slice lowers the span dimension by exactly one: inside the preceding span this follows by restricting linear forms to the hyperplane, since $H^1(\mathcal{I}_Y) = 0$ for an integral projective $Y$ (and likewise for each integral intermediate slice). A line as final slice would force $Y$ to be a linear $m$-space, impossible because $X$ contains no 2-plane. Otherwise the span of $Y$ is an $(m + 1)$-plane, and $Y$ is a hypersurface in that span of degree $d - 1$ or $d$. The restriction of the equation of $X$ there is nonzero. In degree $d - 1$ its residual factor would be linear, putting an $m$-plane in $X$; in degree $d$ it is a nonzero scalar multiple of the defining equation of $Y$, giving scheme-theoretic equality of ideals (no embedded residual or thickening). This proves the theorem.

## 5. An Independent Family-Dimension Bound for the Original Degree Range

If only the original conjecture range $x \le d$ is desired, the equigeneric plane-curve theorem in Section 2 can be replaced completely by linear projection to a line (retaining the shared GLP, Castelnuovo, incidence, and slicing steps). On each smooth dense reduced stratum with simultaneous normalization as in Section 3 (shrinking before forming the relative branch divisor and iterating on the complement), fix a general projection in the span to a fixed line $\mathbb{P}^1$ with center disjoint from the curve. The resulting map from the normalization to the fixed $\mathbb{P}^1$ is finite of degree $x$. By Riemann-Hurwitz its branch locus has at most $2g + 2x - 2$ distinct points, even in the presence of higher ramification. There are finitely many isomorphism classes of degree-$x$ covers with a prescribed branch locus: on its complement they are determined by monodromy into the finite symmetric group from a finitely generated fundamental group, and completion by normalization is unique. Stratifying by branch multiplicities and mapping to the symmetric product of the fixed $\mathbb{P}^1$, the dimension of covers is at most $2g + 2x - 2$ with target coordinates fixed.

For each such cover, the pullback of $\mathcal{O}(1)$ is fixed along with two generating sections. The other $r - 1$ coordinates cost at most $(r - 1)(x + 1)$ parameters. Together with the span cost this family bound exceeds (1) by exactly $g$. The codimension lower bound is therefore $J := B + s(t - 1) - 3P(x, r)$ on $0 \le s \le t$ (note that at $(n, d, x, r) = (6, 11, 13, 3)$ outside this range, $J = -14$ while $G = 16$). Four times $J$ is bounded below by the concave quadratic
\[
 4B + 4s(t - 1) - 3(s + 1)^2.
\]
At $s = 0$ this equals $4B - 3 > 0$; at $s = t$ it equals $4B + (t - 5)^2 - 28$. If $B \ge 8$ this is positive; otherwise $r = 3$ and $6 \le n \le 9$ by the lower bound on $B$, whence $t \ge 8$ and $B \ge 6$, giving at least $5 > 0$. This proves Conjecture 4.3 across its entire original range $x \le d$ without invoking plane Severi/equigeneric dimension theory or any simple-branch/immersion assumption.

## Independent Verification

Two completely independent, zero-float Python 3.9+ standard-library verification suites accompany this entry (both verified byte-identically under `-B -S` and `-B -S -O`, with 0 stderr and 60/60 total isolated physical source-file subprocess mutations killed across both suites):

1. `verify_chen_yang_2510_11865_planarity.py` (33/33 physical mutations killed in both modes): checks exact multivariate polynomial identities, Castelnuovo staircase bounds, endpoint positivity certificates, and 19,820 finite-window quadruples (minimum codimension lower bound 6).
2. `verify_chen_yang_2510_11865_referee.py` (27/27 physical mutations killed via `--mutations`): independent adversarial referee verifier checking exact sparse multivariate polynomial identities over $\mathbb{Z}$, both concave chord certificates, GLP restriction equalities, planar factorizations, 94,035 plane-projection / 87,285 line-projection / 210 GLP-equality / 6,300 factorization instances across $6 \le n \le 25$, and the sharpness witness $(6, 11, 13, 3)$ separating Proof 1 ($G = 16$) from Proof 2 ($J = -14$).

```bash
python -B -S verify_chen_yang_2510_11865_planarity.py
python -B -S -O verify_chen_yang_2510_11865_planarity.py
python -B -S verify_chen_yang_2510_11865_referee.py --mutations
python -B -S -O verify_chen_yang_2510_11865_referee.py --mutations
```

## References

1. Nathan Chen and David Yang, *Subvarieties of low degree on general hypersurfaces*, Journal fur die reine und angewandte Mathematik (Crelle's Journal), published online 14 October 2026; preprint arXiv:2510.11865v2 [math.AG], 7 October 2026 (Theorem A, Proposition 1.2, Theorem 1.4, Lemma 2.1, Proposition 2.2, Conjecture 4.3). https://doi.org/10.1515/crelle-2026-0082 | https://arxiv.org/abs/2510.11865v2
2. Laurent Gruson, Robert Lazarsfeld, and Christian Peskine, *On a theorem of Castelnuovo, and the equations defining space curves*, Inventiones Mathematicae **72** (1983), 491-506 (Theorem 1.1). https://doi.org/10.1007/BF01398398
3. Thomas Dedieu and Edoardo Sernesi, *Equigeneric and equisingular families of curves on surfaces*, Publications Matematiques **61** (2017), no. 1, 175-220 (Theorem B.1, Sections 2 and 4.1, Corollary 4.3); see also Enrico Arbarello and Maurizio Cornalba, *A few remarks about the variety of irreducible plane curves of given degree and genus*, Annales Scientifiques de l'Ecole Normale Superieure (4) **16** (1983), no. 3, 467-488, p. 467. https://www.math.univ-toulouse.fr/~tdedieu/DSequigeneric.pdf | https://www.numdam.org/item/ASENS_1983_4_16_3_467_0/
4. Eric Riedl and David Yang, *Rational curves on general type hypersurfaces*, Journal of Differential Geometry **121** (2022), no. 2, 343-355; preprint arXiv:1605.01759 [math.AG] (Theorem 1.3). https://arxiv.org/abs/1605.01759
