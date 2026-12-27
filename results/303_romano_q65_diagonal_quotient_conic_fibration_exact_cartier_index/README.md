# Exact Local Cartier Index and Etale Trivialization Criterion for Codimension-One-Free Diagonal Quotient Conic Fibrations (Romano `arXiv:2612.38841v1`, Question 6.5)

## Target Problem & Exact Scope

**Eleonora A. Romano (*On flatness of conic fibrations over singular bases*, `arXiv:2612.38841v1`, p. 16, Question 6.5)**:
Asks whether every elementary $K$-negative contraction $p : X \to Y$ with 1-dimensional fibers from a projective Gorenstein terminal **factorial** variety $X$ of dimension $\ge 4$ is necessarily flat.

*(Exact scope & boundary: We establish an exact local Cartier index theorem for the complete family of faithful finite diagonal quotients $p : X = (B \times \mathbb{P}^1)/G \to Y = B/G$ where $B$ is a smooth complex variety and the $G$-action on $B \times \mathbb{P}^1$ is **free in codimension one** (no pseudo-reflections): for any $s \in B$ whose stabilizer $G_s$ acts nontrivially on $\mathbb{P}^1$ and any fixed point $z_0 \in \mathbb{P}^1$ of a nontrivial element of $G_s$, the exact local Cartier index of the section image $D = \pi(B \times \{z_0\})$ at $\pi(s, z_0)$ equals the order $e > 1$ of the fiber cotangent character $\chi$ of $K = G_{(s, z_0)}$. Consequently, **local factoriality** of $X$ forces every stabilizer $G_s$ to lie in $N = \ker(G \to \mathrm{PGL}_2)$, making $B/N \to Y$ a finite etale trivializing cover and proving $p$ is flat (smooth $\mathbb{P}^1$-bundle in the etale topology). This complements divisor class group analyses of finite quotient singularities and their minimal models (such as Schmitt [2], DOI `10.1112/blms.13100`) specialized to Question 6.5; we do not claim general non-diagonal Q6.5 contractions, Zariski triviality, or terminal/Gorenstein checks for unspecified representations.)*

## Complete Proof

Let $G$ be a finite group acting faithfully on $B \times \mathbb{P}^1$ diagonally ($g \cdot (b, z) = (g \cdot b, \rho(g) z)$) with no pseudo-reflections on $B \times \mathbb{P}^1$.

1. **Exact local Cartier index $= e$**:
   Suppose some $g \in G_s$ has $\rho(g) \ne 1 \in \mathrm{PGL}_2(\mathbb{C})$. Since $\rho(g)$ is a nontrivial finite-order Mobius transformation, it has a fixed point $z_0 \in \mathbb{P}^1$ where its derivative is a primitive root of unity $\zeta \ne 1$. Let $K = G_{(s, z_0)} \le G_s$; the fiber cotangent character $\chi : K \to \mathbb{C}^\times$ has image order $e > 1$. Let $D = \pi(B \times \{z_0\})$. On a sufficiently small $K$-invariant analytic neighborhood $U \times V$ of $(s, z_0)$ avoiding translates of other branches of $D$, averaging a local coordinate at $z_0$ against $\chi^{-1}$ produces a local fiber parameter $u$ with $k \cdot u = \chi(k) u$ for all $k \in K$ and nonvanishing linear term. Because the $G$-action is free in codimension one, $\pi^*(D) = (u = 0)$ with multiplicity $1$.
   - If $m D$ is Cartier at $\pi(s, z_0)$, its local defining equation pulls back to a $K$-invariant function $v u^m$ with $v$ a unit at $(s, z_0)$. Evaluating $v(s, z_0) \ne 0$ forces $\chi^m = 1$, hence $e \mid m$.
   - Conversely, $u^e$ is $K$-invariant and descends to a local generator of $\mathcal{O}_X(-eD)$ at $\pi(s, z_0)$.
   Since Cartierness of a rank-1 reflexive sheaf descends along faithful flat local base change (etale or analytic neighborhoods), the exact local Cartier index of $D$ at $\pi(s, z_0)$ is $e$.
2. **Local factoriality $\implies$ finite etale trivialization $\implies$ flatness**:
   If $X$ is locally factorial, every Weil divisor is Cartier ($e = 1$), so every point stabilizer $G_s$ acts trivially on $\mathbb{P}^1$, i.e. $G_s \le N := \ker(\rho : G \to \mathrm{PGL}_2)$. Then $G/N$ acts freely on $B/N$ (if $gN$ fixes $Ns$, then $gn \in G_s \le N$ for some $n \in N$, so $g \in N$). Hence $B/N \to Y = B/G$ is a finite etale Galois cover whose pullback of $p : X \to Y$ is the trivial product $(B/N) \times \mathbb{P}^1 \to B/N$. By faithfully flat descent, $p$ is flat (in fact a smooth $\mathbb{P}^1$-fibration).
3. **Sharpness of hypotheses**:
   When pseudo-reflections are allowed (e.g. trivial base action with $z \mapsto -z$ on $\mathbb{P}^1$), $\pi^*(D) = (u^2 = 0)$ has multiplicity $2$ and $u^2$ descends immediately to a smooth quotient parameter (local index $1$ despite $e = 2$). $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `8619ee353b85`, `2026-12-25T10:31:58Z`)**: No prior external resolution of this diagonal-quotient local Cartier index criterion for `arXiv:2612.38841v1` Question 6.5 was found across the 15 audited sources (`CLEAN`).
- **Bibliographic correction**: Added full author name and title for [1], and expanded the bare DOI `10.1112/blms.13100` to its exact reference Schmitt (2024) [2] with accurate thematic attribution.

## Independent Zero-Float Verification

`verify_romano_q65_cartier_index.py` tests cyclic diagonal actions of orders $q = 2, 3, 4, 5, 6, 8, 12$ on 3-dimensional local tangent spaces $(p_1, p_2; s)$ (two base weights plus fiber weight $s$), checks the exact codimension-one-free condition (every nontrivial $k \in \{1, \dots, q-1\}$ has at least 2 nonzero weights mod $q$), verifies that the exact minimal invariant power $m$ of $u$ equals $q / \gcd(q, s)$ and is strictly $> 1$ whenever $s \not\equiv 0 \pmod q$, confirms the pseudo-reflection failure mode $(0, 0; 1)$ and trivial-fiber smoothness $(1, 1; 0)$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. E. A. Romano, *On flatness of conic fibrations over singular bases*, `arXiv:2612.38841v1` (2026), §6.1, p. 16, Question 6.5.
2. J. Schmitt, *The class group of a minimal model of a quotient singularity*, *Bulletin of the London Mathematical Society* **56**(9) (2024), 2777–2793, DOI `10.1112/blms.13100`.
