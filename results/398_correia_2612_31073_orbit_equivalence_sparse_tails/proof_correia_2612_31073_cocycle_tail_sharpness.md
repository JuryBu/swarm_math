# Sparse tails of orbit-equivalence cocycles between integer lattices

**Abstract.** Let $d,\ell$ be positive integers and $N=d+\ell$. Question 1.8 (inside Example 1.7(2), p. 4 of Correia, arXiv:2612.31073v1) asks whether every measure subgroup coupling from $\mathbb Z^N$ to $\mathbb Z^d$ has generator tail at least of order $k^{-d/N}$ at every large scale. The answer is no in every dimension pair. An explicit ergodic orbit equivalence can have arbitrarily deep sparse valleys, down to the critical power $k^{-d/\ell}$ times an arbitrarily slowly diverging loss. The loss itself cannot be bounded: for each fixed coupling, its tail multiplied by $k^{d/\ell}$ tends to infinity. We give a direct lattice proof of this endpoint, as well as its short derivation from Correia's averaged inequality. No regularity of the prescribed divergent loss is necessary.

## 1. Statements and conventions

Fix finite symmetric generating sets $S,D$ of $\Gamma=\mathbb Z^N$ and $\Lambda=\mathbb Z^d$, and write
$$
 T(k)=\sum_{s\in S}\mu\{x\in X_\Lambda:|c(s,x)|_D\ge k\},\qquad
 a=d/N,\qquad p=d/\ell=a/(1-a).
$$
A measure subgroup coupling is a standard Borel measure space with commuting free, smooth, measure-preserving actions of both groups and a finite-measure fundamental domain $X_\Lambda$ for the target. Smooth means admitting a measurable transversal, modulo null sets. We assume nonzero measure and may normalize this domain to mass one. A measure equivalence also has a finite-measure source transversal; an orbit equivalence has a *common* transversal. We use additive notation; the correcting element in Correia's convention sends $s*x$ back to $X_\Lambda$. His word metric is right invariant; on the present groups this makes no difference.

**Theorem 1 (sharp sparse tail).** For every positive function $\omega(k)\to\infty$, there is an explicitly defined mixed-radix construction (with each radix chosen as the least admissible integer for $\omega$, without requiring computability of a black-box $\omega$) of a free ergodic orbit equivalence such that
$$
 \liminf_{k\to\infty}\frac{k^pT(k)}{\omega(k)}=0.
$$
The same coupling can be taken to satisfy $k_j^\alpha T(k_j)\to0$ for every $\alpha<p$ along a single sequence. In particular no uniform-in-scale bound by a positive multiple of $k^{-a}$ holds for this coupling. Here and below $k$ ranges over the positive integers.

**Theorem 2 (strict endpoint for each coupling).** Every nonzero measure subgroup coupling as above satisfies
$$
                   \lim_{k\to\infty}k^p T(k)=+\infty .
$$
Thus no single coupling attains $O(k^{-p})$ even along an unbounded subsequence. There is nevertheless no prescribed divergent multiplier, even up to a multiplicative constant, giving a lower bound for all couplings at all large integers. This is an order-of-quantifiers assertion: the construction is allowed to depend on the multiplier. In particular it does not assert a pointwise-optimal coupling.

## 2. A finite grid with controlled edges

The existence of a bijection from the $N$-dimensional mesh $[q]^N$ to the $d$-dimensional mesh $[Q]^d$ ($Q=q^{N/d}$) with exact maximum adjacent-vertex $\ell^1$ dilation $b=q^{\ell/d}$ is an established finite combinatorial result due to E. Ma and L. Tao (UPenn Tech. Rep., 1988, Def. 1 and Thms. 48, 51; L. Tao, PhD dissertation, 1988, §3.5, Thms. 3.5.1–3.5.3; see also *J. Parallel Distrib. Comput.* **18** (1993), 44–55). We record below a compact coordinate formula and self-contained proof tailored to our mixed-radix infinite product; note also that for the exponent in Theorem 1 alone, any bijection on the micro-blocks already yields adjacent displacement at most $d(b-1)$, whereas the reflected encoding achieves the exact constant $b$ and explicit per-coordinate step lengths.

Write $[h]=\{0,\ldots,h-1\}$. Choose an arbitrary integer $r\ge2$, and put
$$
 q=r^d,\quad b=r^\ell,\quad Q=qb=r^N .
$$
We build a bijection $F_r:[q]^N\to[Q]^d$. For clarity, let $G_j:[r^j]\to[r]^j$ be the reflected $r$-ary grid path. Set $G_0(0)=()$. For $t=u r^{j-1}+v$ with $0\le v<r^{j-1}$, write
$$
 G_j(t)=\begin{cases}(u,G_{j-1}(v))&u\text{ even},\\
 (u,G_{j-1}(r^{j-1}-1-v))&u\text{ odd}.
 \end{cases}
$$
Each first-coordinate slab occurs once, and reversal is a permutation within a slab. Between consecutive slabs the suffix at the end of the first is the suffix at the beginning of the next. Induction proves bijectivity and that consecutive indices differ by one unit in exactly one coordinate, for even *and* odd $r$.

For $x=(u_1,\ldots,u_d,v_0,\ldots,v_{\ell-1})$, set
$$
 F_r(x)=b(u_1,\ldots,u_d)+\sum_{h=0}^{\ell-1}r^h G_d(v_h).
$$
Recovery is exact: divide each output coordinate by $b$ to recover its macrocoordinate $u_i$; collect the $h$-th digits of all remainders into $G_d(v_h)$ and invert the path. Thus all target cells occur once. A unit step in $u_i$ has target length $b$; one in $v_h$ has length $r^h$, including steps crossing a reflected slab boundary. In particular the exact maximal internal edge length in the target $\ell^1$ metric is $b=q^{\ell/d}$. There are no torus wrap edges in this finite lemma.

## 3. Mixed radices and the orbit coupling

Choose radices $r_1,r_2,\ldots\ge2$, setting $q_i=r_i^d$, $b_i=r_i^\ell$, $Q_i=r_i^N$, $L_0=B_0=1$,
$$
 L_m=\prod_{i=1}^m q_i,\qquad B_m=\prod_{i=1}^m Q_i=L_m^{N/d}.
$$
Take the source compact space $X=\prod_{i\ge1}[q_i]^N$ with independent uniform digits. The ordinary residues $x^{[m]}=\sum_{i\le m} L_{i-1}x_i\in[L_m]^N$ identify it with the inverse limit of the finite coordinate tori. The source acts by integer addition in each finite quotient. This action preserves Haar probability and is free: no nonzero integer vector vanishes modulo every $L_m$. It is ergodic: any invariant indicator has constant conditional expectation on each transitive finite quotient; projection onto all finite digit levels converges to the indicator. Define $Y=\prod_{i\ge1}[Q_i]^d$ with the analogous free ergodic target action. The product of $F_{r_i}$ is a measure-preserving Borel isomorphism $H:X\to Y$, carrying tail equivalence (agreement after some digit level) to tail equivalence.

Here are the null sets in the orbit identification. For each fixed integer displacement $g$, the chance that adding $g$ leaves the ordinary cube at level $m$, before modular reduction, is at most $\|g\|_1/L_m$. The series of these bounds converges; hence almost surely every sufficiently large prefix absorbs $g$, and no higher digit changes. The same argument on $Y$ has $B_m$ in place of $L_m$. Conversely, if two digit strings agree beyond level $m$, the signed difference of their ordinary prefix vectors gives an integer displacement relating them, with no carry out of that level. Take the conull sets on both sides furnished by all countably many displacements, intersect after pulling back by $H$, and take the intersection of all translates of this set by the countable group generated by the source action and the conjugated target action. This gives a conull invariant standard Borel subset on which each orbit of either action is exactly one tail class (relative to that subset). Both actions stay free and ergodic.

There is consequently a unique $c(g,x)\in\Lambda$ such that $H(gx)=H(x)+c(g,x)$. Its level sets are Borel, and uniqueness gives the cocycle identity. For each $x$ the orbit map $g\mapsto c(g,x)$ is a bijection, not only finite-to-one. On $\Omega=X_0\times\Lambda$, $X_0$ denoting the invariant subset just constructed, let
$$
 g*(x,t)=(gx,t-c(g,x)),\qquad \lambda*(x,t)=(x,t+\lambda).
$$
These actions commute, are free, and preserve probability times counting measure. For the source this follows by summing over the fibers before using invariance on $X_0$. The section $X_0\times\{0\}$ is a transversal for *both* actions by the orbit-map bijection. Its mass is one, and the correcting element is $+c(g,x)$. Joint ergodicity follows because a target-invariant set is a union of fibers and source ergodicity applies on the base.

## 4. The scale estimate and the choice of radices

A level-$m$ tile in an orbit consists of points with identical digits above $m$. Inside it their target differences are ordinary differences of the vectors
$$
 P_m(x)=\sum_{i\le m}B_{i-1}F_{r_i}(x_i)\in[B_m]^d .
$$
An internal source unit edge has either equal highest digits or adjacent highest digits in one coordinate. Its top term in the target has length at most $B_{m-1}b_m$, by Section 2. The two lower prefixes lie in the same *range* $[B_{m-1}]^d$, but may be far apart; their difference costs at most $d(B_{m-1}-1)$. Hence the rigorous, non-asymptotic bound
$$
 M_m=B_{m-1} b_m+d(B_{m-1}-1)
       \le (d+1)L_{m-1}L_m^{\ell/d} .
$$
The last equality underlying this comparison is $B_{m-1}b_m=L_{m-1} L_m^{\ell/d}$. No diameter $B_m$ is substituted for the edge bound; no cancellation between prefix and top terms is required. In the benchmark $d=\ell=1$ the bound is $L_{m-1}L_m+L_{m-1}^2-1\le 2L_{m-1}L_m-1$. For the standard source and target generating sets, at threshold $M_m+1$ the sum of exceptional probabilities for the four signed unit directions is at most $4/L_m$ (for arbitrary finite generating sets $S, D$, the general threshold $EA M_m+1$ below applies).

For general $S,D$ put $A=\max(1,\max_{s\in S}\|s\|_1)$, $E=\max_{i\le d}|e_i|_D$, $C_S=\sum_{s\in S}\|s\|_1$. Follow a coordinate-monotone unit path to $s$. If both ordinary prefixes of the source endpoints (start plus $s$, before modular reduction) are in the cube, the whole path stays inside it. For uniform starting prefix the bad probability is
$$
 1-\prod_{i=1}^{N}\frac{(L_m-|s_i|)_+}{L_m}\le \|s\|_1/L_m .
$$
For a signed unit direction it is exactly $1/L_m$; this is an exact *boundary* probability, not necessarily an exact *tail*. On every good path the target word length is at most $EA M_m$. Consequently for the integer $k_m=EA M_m+1$,
$$
 T(k_m)\le C_S/L_m,\qquad
 k_m\le C L_{m-1}L_m^{1/p},\qquad
 k_m^pT(k_m)\le C_S C^p L_{m-1}^{p},
$$
where $C=EA(d+1)+1$ is independent of the radices.

Set $w(t)=\min\{\log(t+2),\,\inf_{j\ge\max(1,\lfloor\sqrt t\rfloor)}\omega(j)\}$, for integers $t\ge1$. The infimum is over positive integers; in particular $w(t)$ tends to infinity and never exceeds $\omega(t)$. With earlier radices fixed, $k_m\to\infty$ as the integer $r_m\to\infty$; hence we can choose $r_m$ so that $k_m>2 k_{m-1}$ (start with $k_0=1$) and $w(k_m)\ge m(1+C_S C^p L_{m-1}^p)$. For definiteness take the least admissible integer. Then $k_m^pT(k_m)/w(k_m)\le 1/m$. This proves both assertions of Theorem 1, since $\log(k+2)k^{\alpha-p}\to0$ for every $\alpha<p$. The construction requires no monotonicity or computational description of $\omega$. In Correia's notation $f\preccurlyeq g$ means $f(t)\le Cg(Dt)$ eventually for some $C,D>0$; reversing this relation against a pure power is precisely an eventual ordinary positive-constant lower bound. Constant rescaling therefore cannot remove the counterexample. The lower envelope used in $w$ also handles any fixed dilation in the divergent factor: eventually $w(k)\le\omega(\lfloor ck\rfloor)$ for each $c>0$.

## 5. Why the divergent loss is unavoidable

We first record the familiar averaged estimate in its lattice form, giving a short proof to make the endpoint independent of any external regularity hypothesis on profiles. For any coupling let $X_\Lambda=X'$. Let $H'$ be a fundamental domain for the source (guaranteed by smoothness, without assuming $\mu(H')<\infty$), translated by a source element so $J=H'\cap X'$ has positive measure by countable covering (as in the proof of Lemma 2.3 in Correia, arXiv:2612.31073v1). Let $U=[n]^d\subset\Lambda$, $V=U*X'$, and section $V$ on the source orbits parametrized by $H'$; write $V_y=\{g:g*y\in V\}$. Using the restricted measure $\mu|_{H'}$ on $H'$, any measurable $A\subset\Omega$ satisfies $\int_{H'}|A_y|\,d\mu(y)=\sum_{g\in\Gamma}\mu(gH'\cap A)=\mu(A)$. Almost all sections $V_y$ are therefore finite since $\mu(V)<\infty$. Let $W=U*J\subset V$. Each translate $\lambda*J$ meets any source orbit at most once by commutation and transversality. Thus $|W_y|\le |U|$, while $\int_{H'}|W_y|\,d\mu(y)=\mu(W)=|U|\mu(J)$ by target transversality.

For finite nonempty $K\subset\mathbb Z^N$ one has $|\partial_S K|\ge c|K|^{1-1/N}$, counting outgoing generator edges. Indeed among translation vectors in $[h]^N$, with $h=\lceil(2|K|)^{1/N}\rceil$, at least one translate has overlap with $K$ at most $|K|/2$, since the sum of all translation overlaps is $|K|^2$. Its translation vector has $S$-length at most a constant times $h$; telescoping along that word bounds the missing overlap above by its word length times $|\partial_S K|$. Apply this to $V_y$, observing $|V_y|^{1-1/N}\ge |W_y|/|U|^{1/N}$, with zero sections contributing zero. The integral of the boundary is at least $c\mu(J)|U|^{1-1/N}$.

On the other hand, a point of $V$ has the unique form $\lambda*x$ with $x\in X'$, $\lambda\in U$. Its $s$-image exits $V$ exactly when $\lambda-c(s,x)\notin U$. For a displacement $z$ the fraction exiting the cube is at most $\min(1,\|z\|_1/n)\le C_D\min(1,|z|_D/n)$, by the coordinate union bound. Integration and summation over $s$ bound the same boundary above by $C_D|U|\sum_s\int\min(1,|c(s,x)|_D/n)\,d\mu(x)$. Dividing both bounds by $|U|=n^d$ and using the integer layer-cake formula gives
$$
 H(n):=\sum_{j=1}^n T(j)\ \ge c_0 n^{1-a}\qquad(n\ge1).
$$
This is the specialized content of Correia's Theorem A; that theorem can instead be used directly.

Because $T$ is a finite sum of genuine tails on a finite-measure space, $T(k)\downarrow0$, hence $H(k)=o(k)$. For fixed $\eta>0$ take $n=\lceil(\eta k)^{1/(1-a)}\rceil$; eventually $n\ge k$. Monotonicity gives
$$
 n T(k)\ge H(n)-H(k-1)\ge c_0 n^{1-a}-o(k) .
$$
For large enough $k$ (depending on $\eta$) the right side is at least $c_0 n^{1-a}/2$. As $k^p/n^a\to\eta^{-p}$, the lower limit of $k^pT(k)$ is at least $c_0\eta^{-p}/2$. Letting $\eta\downarrow0$ proves Theorem 2. Thus a coupling-dependent divergent improvement is forced, but no particular logarithm or slower divergent function is universally forced.

## 6. Relation to preceding work

* [Correia, *On tail behaviour of cocycles in measure subgroup couplings between amenable groups*, v1](https://arxiv.org/abs/2612.31073v1): Question 1.8 appears inside Example 1.7(2) on p. 4 of the typeset PDF (source lines 212–216); the transversal translation in Section 5 follows Lemma 2.3 (source line 390). Lines 114–132 and 163 specify the actions, cocycle and metrics; line 147 defines asymptotic domination. Theorem A, lines 170–173, is an *averaged* lower bound. Corollary B and the example at lines 180–194 guarantee at least a constant times $n^{1-a}$ good integers up to $n$; they do **not** assert positive lower density. Corollary C and line 212 supply the uniform critical power $k^{-p}$. Proposition D (lines 227–235) gives the *existence* of a coupling bounded above at all scales by order $k^{-a}$, including polynomial-growth examples. That existence statement cannot yield a uniform lower bound for arbitrary couplings. Our construction preserves the applicability of Theorem A and allows separated drops, not a global upper estimate of order $k^{-p+\epsilon}$.
* [Delabie, Koivisto, Le Maître and Tessera, *Quantitative measure equivalence between amenable groups*, Ann. Henri Lebesgue 5 (2022), 1417–1487](https://doi.org/10.5802/ahl.155): see Def. 2.4, Thm. 4.4, Props. 6.4 and 6.6 (cofinite tail relations and profinite models), Prop. 6.9 and Thm. 6.12. Equal-cardinality tilings, their cofinite orbit relations, and integrable lattice orbit equivalences are precedents, not new constructions in themselves. Controlling **adjacent top digit blocks** rather than the full image-tile diameter makes the sparse scales work here.
* [Chang-Hua Jiao, *Sharp iterated-logarithmic thresholds for quantitative measure and orbit equivalence between integer lattices*](https://arxiv.org/abs/2609.15816) proves integrability obstructions across scales (Thm. 1.3); the fixed-prime digit identification and carry bound in §5, especially Lemma 5.3 and (18), are explicit odometer precedents. Those are not estimates for sparse valleys of the present adjustable-radix maps. [Kravaris and Recke, *On random spanning line and spanning tree approximations*](https://arxiv.org/abs/2612.25887) study expected distortion and related equivalences. Sparse tail valleys neither prove the existence of critical moments nor contradict their obstructions.
* [E. Ma and L. Tao, *Embeddings among toruses and meshes*, Technical Report MS-CIS-88-26, Univ. of Pennsylvania (1988), Def. 1, Thms. 48 and 51](https://repository.upenn.edu/server/api/core/bitstreams/802fa610-6006-4a3b-b642-818cf06c77d1/content); [L. Tao, PhD dissertation (1988), §3.5, Thms. 3.5.1–3.5.3](https://csis.pace.edu/~lixin/doc/lixinTao1988PhD-CS-dissertation.pdf); and [*J. Parallel Distrib. Comput.* 18 (1993), 44–55](https://doi.org/10.1006/jpdc.1993.1043): these works already establish the finite equal-cardinality mesh-to-mesh bijection with exact maximum dilation $q^{\ell/d}=b$. Accordingly, our contribution lies not in the finite mesh dilation itself, but in embedding these finite bijections into a variable mixed-radix profinite orbit equivalence to construct sparse cocycle tail valleys below any prescribed divergent loss $\omega(k)\to\infty$ (Theorem 1), paired with the strict per-coupling endpoint $\lim_{k\to\infty} k^{d/\ell}T(k)=+\infty$ (Theorem 2).
