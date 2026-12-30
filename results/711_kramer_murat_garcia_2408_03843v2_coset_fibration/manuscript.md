# Homotopy lifting for discrete-fibre coset projections

## Abstract

Let $K$ be an open subgroup of a locally compact subgroup $L$ of a Hausdorff topological group $G$. The projection $G/K\to G/L$ is a local homeomorphism with the unique homotopy lifting property, without any paracompactness or metrizability assumption. This answers Problem 3.13 of Kramer and Murat García. Restricting the fibre action to an open almost connected subgroup produces finite orbits, though there need not be a single neighbourhood trivializing all of them. A shift of an infinite torus gives a coset projection that is not a covering, even for locally compact $G$.

## 1. Local decomposition and homotopy lifting

All groups are Hausdorff. Cosets are left cosets and carry the quotient topology. Write $q_D(g)=gD$.

**Theorem.** Suppose $K$ is open in a closed subgroup $L\le G$. If some open subgroup $H\le L$ acts on $L/K$ by left multiplication with finite orbits, then $p:G/K\to G/L$ is a Hurewicz fibration with unique homotopy lifting.

**Corollary.** The conclusion holds if $L$ is locally compact.

Indeed, a locally compact subgroup is closed: choose a relatively open identity neighbourhood in the subgroup with compact closure $C$, and write it as the trace of an ambient open set. In the closure of the subgroup that ambient open set has trace contained in $C$, by density and closedness of $C$. Thus the subgroup is open, hence closed, in its closure. Every locally compact group has an open almost connected subgroup $H$, so $H/H^\circ$ is compact [1, §3, immediately after Definition 3.9]. Since $L/K$ is discrete, $H^\circ$ fixes every point: the orbit map on the connected group $H^\circ$ is constant. Every $H$-orbit is therefore a continuous image of $H/H^\circ$ in a discrete space, hence is finite.

*Proof of the theorem.* The subgroup $K$ is closed in $G$, so both coset spaces are Hausdorff. The quotient maps are open by right saturation; $p$ is continuous and open. Take an open identity neighbourhood $W$ in $G$ with $W^{-1}W\cap L\subseteq K$, using openness in $L$ and continuity of division. If $w_1L=w_2L$ for $w_i\in W$, then $w_2^{-1}w_1\in K$. Hence $p$ maps $q_K(W)$ homeomorphically onto $q_L(W)$. Left translation supplies a chart at every point of $G/K$, not an evenly covered base neighbourhood.

Choose an open identity neighbourhood $V$ in $G$ with $V^{-1}V\cap L\subseteq H$. Set $U=q_L(V)$. For each $H$-orbit $O$ in $L/K$, put
$$
E_O=\{v\ell K:v\in V,\ \ell K\in O\}.
$$
These sets cover $p^{-1}(U)$ and are open, each being a union of open sets $q_K(V\ell)$. If $v_1\ell_1 K=v_2\ell_2 K$, then $h=v_2^{-1}v_1\in L\cap V^{-1}V\subseteq H$ and $\ell_2 K=h\ell_1 K$. Thus distinct orbit pieces are disjoint. For fixed $v\in V$, the fibre of $E_O$ over $vL$ is exactly $vO$: replacing $v$ by another representative in $V$ changes labels by an element of $H$. Thus its fibre cardinal is constant and finite, equal to $|O|$.

A local homeomorphism from a Hausdorff space with constant finite fibre size $d\ge 1$ is a covering. Around the $d$ points of one fibre take disjoint chart neighbourhoods and intersect their open images; over the intersection the charts already account for all $d$ points of every fibre. Hence $E_O\to U$ is a covering. The same description applies over every translate of $U$. These individual coverings need not have a *common* evenly covered neighbourhood.

A path can be subdivided into finitely many closed intervals each mapping to a single translated $U$, by the Lebesgue number lemma on the interval. Starting at a prescribed point, lift each segment in the covering piece selected by the preceding endpoint and concatenate. Lifts of the same path with the same initial point agree: the coincidence set is closed by Hausdorffness and open by local injectivity.

Let $Y$ be any topological space, and let $F:Y\times I\to G/L$ and $s:Y\to G/K$ be continuous maps satisfying $ps(y)=F(y,0)$. Lift each $F(y,-)$ from $s(y)$; call the result $T$. To prove joint continuity, fix $y_0$. Subdivide $I$ into finitely many closed intervals $J_i=[t_{i-1},t_i]$ so the already lifted path $T(y_0,J_i)$ lies in a single chart $A_i$ of $p$. By the tube lemma applied to $F^{-1}(p(A_i))$, there is a neighbourhood $N$ of $y_0$ such that $F(N\times J_i)\subseteq p(A_i)$ for all these finitely many $i$. Shrink $N$ so $s(N)\subseteq A_1$, and use $(p|_{A_1})^{-1}F$ on the first interval. Its endpoint depends continuously on $y$ and belongs to $A_2$ at $y_0$; shrink $N$ so all endpoint values belong to $A_2$. Iterate. On the final $N\times I$ these continuous pieces paste, and by path uniqueness they coincide with $T$. No separation, compactness, or paracompactness assumption on $Y$ was used. This proves the theorem.

## 2. A homogeneous non-covering

Put $A=\mathbb T^{\mathbb Z}$, $C=\{1,-1\}^{\mathbb Z}$ with product topologies and $(\sigma x)_j=x_{j-1}$. With the integers discrete define
$$
 G=A\rtimes_\sigma\mathbb Z,\qquad L=C\rtimes_\sigma\mathbb Z,\qquad
 K=\{(c,0):c\in C,\ c_0=1\}.
$$
The groups $G,L$ are locally compact, $L$ is closed, and $K$ is compact and open in $L$. Identify $G/L$ with $A/C$ by $(a,n)L\mapsto aC$, then $A/C$ with $A$ by coordinatewise squaring. These are homeomorphisms: the first is induced by the open projection onto the coordinate $a$ followed by an open quotient; the second is a continuous bijection from compact to Hausdorff.

The layer of $G/K$ at $n$ is $A/C_n$, with $C_n=\{c\in C:c_n=1\}$, since right multiplication by $(k,0)$ translates $a$ by $\sigma^nk$. Each layer is open and closed, and maps to $A/C$ as a two-sheeted cover. In all but the distinguished coordinate one is already dividing by both signs; at the distinguished coordinate the remaining map is squaring on $\mathbb T$.

Any neighbourhood of the identity in the squared coordinates contains a product cylinder restricting only a finite set $D$. Choose $n\notin D$. The loop which is constant $1$ off $n$ and equals $\exp(2\pi i t)$ at $n$ stays in that cylinder. In layer $n$ its lift from $(1,n)K$ is represented by $(a(t),n)$, with $a_n(t)=\exp(\pi i t)$ and all other coordinates $1$. It does not close: its endpoint sign is $-1$ precisely at $n$ and hence is not in $C_n$. Any loop inside an evenly covered neighbourhood lifts as a loop from each point over its base point, by inverting the sheet. Thus no evenly covered identity neighbourhood exists, and the projection is not a locally trivial bundle. For a non-locally compact ambient group take $G\times\mathbb R^{\mathbb N}$ with the same subgroups embedded at zero in the second factor. The new map is a product with the identity; an evenly covered neighbourhood would pull back to one on the zero slice. The real sequence space is not locally compact: a basic neighbourhood has unrestricted real coordinates and cannot have compact closure.

## 3. Relation to prior results

Kramer and Murat García [1, Theorem 3.10] prove Serre homotopy lifting when $L$ is a locally compact pro-Lie group, and Hurewicz homotopy lifting if in addition $G$ is paracompact; Theorem 3.11 (following Skljarenko) proves Hurewicz homotopy lifting when the ambient group $G$ is locally compact, for arbitrary closed subgroups. In [1] spaces are assumed Hausdorff throughout, whereas our theorem imposes no separation or paracompactness condition on the parameter space $Y$. Problem 3.13 asks specifically about an open subgroup of an arbitrary locally compact structure group. Wigner [2, proof of Proposition 2] asserted that the discrete-fibre step was a covering without proving it. The example above disproves this step, not the lifting conclusion in the open-subgroup case.

Goodwillie's argument [3] gives a covering if the core of $K$ is open in $L$: one identity neighbourhood then controls the action on the entire fibre. The decomposition above instead allows different trivializing neighbourhoods for distinct finite orbits. The failure of a coproduct of coverings to be a covering over an infinite product is classical; see Brazas [4, Corollary 2.11 and Example 2.12], following Spanier. Our example realizes the obstruction by nested subgroups. Neither the coproduct phenomenon nor the passage from path lifting for a local homeomorphism to homotopy lifting is being claimed as new; compare the proof of Brazas and Mitra [5, Theorem 7.5], which we include here to avoid path-connectedness assumptions on the coset spaces.

## References

1. L. Kramer and R. Murat García, *Fibrations and coset spaces for locally compact groups*, Transformation Groups **31**(3) (2026), 3167–3177. [Version of record](https://doi.org/10.1007/s00031-025-09903-5).
2. D. Wigner, *Algebraic cohomology of topological groups*, Trans. Amer. Math. Soc. **178** (1973), 83–93, pp. 88–89. [Article](https://egg.epfl.ch/~nmonod/bonn/Wigner_1973.pdf).
3. T. Goodwillie, answer to *In a topological group, is $G/A\to G/B$ a covering map if $A$ is open in $B$?*, MathOverflow, 23 March 2024. [Answer](https://mathoverflow.net/a/467586).
4. J. Brazas, *Semicoverings, coverings, overlays, and open subgroups of the quasitopological fundamental group*, Topology Proc. **44** (2014), 285–313. [Paper](https://topology.nipissingu.ca/tp/reprints/v44/tp44024.pdf).
5. J. Brazas and A. Mitra, *On maps with continuous path lifting*, Fund. Math. **261**(3) (2023), 201–234. [Version of record](https://doi.org/10.4064/fm977-3-2023); [arXiv:2006.03667](https://arxiv.org/abs/2006.03667).
