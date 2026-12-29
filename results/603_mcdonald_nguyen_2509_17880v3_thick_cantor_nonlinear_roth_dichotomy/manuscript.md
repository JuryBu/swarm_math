# Endpoint clearance, convention dichotomy, and nonlinear three-point patterns in thick Cantor sets

## Abstract

We establish a sharp convention dichotomy for Conjecture 4.1 of McDonald and Nguyen [3] on nonlinear three-point patterns \(\{x-t,x,x+f(t)\}\) (\(t>0\)) in real Cantor sets of Newhouse thickness greater than one. Under classical Newhouse thickness \(\tau_c\) (in which equal-length gaps act as barriers), every Cantor set with \(\tau_c(K)>1\) contains a triple \(x-t,x,x+f(t)\) (\(t>0\)) for every continuously differentiable germ fixing zero with positive derivative, with no upper or lower bound on \(f'(0)\). More generally, a local secant-slope ratio \(U/l<\tau_c(K)^2\) suffices without differentiability, and a residual set of centers supports arbitrarily small patterns. The proof rests on a one-sided endpoint clearance lemma that rules out bad gap nesting even at arbitrarily large slopes, paired with local inversion and reflection. A separate concavity argument yields an explicit sufficient condition for singular powers \(f(t)=t^p\) (\(p>1\)), establishing the quadratic pattern \(t^2\) at \(\tau_c(K)\ge 6/5\). Conversely, under the explicit endpoint-constrained interpretation \(\tau_>\) retaining the printed non-strict tie comparison \(|G'|\le |G|\) of [3, Definition 1.2], both the gap lemma and the three-point assertion fail: we exhibit a disjoint Cantor pair violating the gap lemma and a self-similar Cantor set of thickness \(\tau_>(F)=2\) whose set of realized three-point slope ratios has Lebesgue measure zero, missing almost every linear slope \(m\in(1/2,2)\) (and, after rescaling, singular power patterns as well). Here "dichotomy" refers strictly to this contrast between the two thickness conventions, not to a sharp numerical threshold on slopes or powers.

## 1. Classical versus tie-permissive thickness and endpoint clearance

Let \(K\subset\mathbb R\) be a Cantor set (nonempty, compact, perfect, totally disconnected). Its bounded complementary intervals are its bounded gaps, and its convex hull is \(\mathrm{conv}(K)=[\min K,\max K]\). In classical Newhouse thickness [1] (see also the initial sorted-removal construction in [2, Section 2]), remove the bounded gaps in nonincreasing order of length; at each removal record the ratios of the two remaining adjacent component lengths to the removed gap length, and let \(\tau_c(K)\) be the infimum of these ratios. Equivalently, \(\tau_c(K)\) is the supremum of these infima over all orderings (presentations) of the bounded gaps, and also equals the infimum of all separation ratios: the distance from a bounded gap to either hull endpoint divided by its length, and the distance between any two distinct bounded gaps divided by the smaller of their two lengths. Indeed, in any presentation the later-removed gap of a pair sees a bridge no longer than the separation to the earlier gap, while in nonincreasing order every recorded bridge terminates at a hull endpoint or at a previously removed gap at least as long as the current gap (so different tie-breaking orders among equal-length gaps yield the same infimum). Note that an individual bridge in a sorted presentation may cross a not-yet-removed gap of equal length, whereas the *infimum* over all endpoints agrees with the symmetric nearest-barrier rule in which a bridge at a bounded gap \(G\) stops at the hull edge or at the nearest gap \(G'\) satisfying \(|G'|\ge |G|\), crossing only strictly shorter gaps \(|G'|<|G|\).

By contrast, [3, Definition 1.2] prints the admissibility condition for a gap \(G'\) inside a maximal closed bridge \(B=[u,v]\) at an endpoint \(u\) of \(G\) as \(|G'|\le |G|\). (An analogous strictly-longer-gap phrasing already appears earlier in a component-based definition in Berger and De Simoi [7, Appendix A]; we do not attribute the historical origin of this phrasing to [3].) Taken completely literally without endpoint constraints, testing only whole-gap containment \(G'\subset B\) allows \(v\) to move arbitrarily close to the far endpoint of the next longer gap \((c,d)\) without attaining a maximum, or to extend past \(\mathrm{conv}(K)\) when no longer gap lies ahead, and denominators must use bounded gaps \(G\). To make the printed tie sign mathematically well-defined, we adopt the **endpoint-constrained interpretation retaining the printed tie sign**, denoted \(\tau_>(K)\): starting from each endpoint \(u\) of a *bounded* gap \(G\), the outward bridge \(B\subset\mathrm{conv}(K)\) is the maximal closed interval with far endpoint in \(K\) containing no gap \(G'\) with \(|G'|>|G|\) (equivalently, \(B\) stops upon first meeting the hull edge or the interior of a strictly longer gap, taking its near endpoint), and \(\tau_>(K)=\inf_u |B|/|G|\). Clearly \(\tau_c(K)\le \tau_>(K)\) for every Cantor set, with equality whenever all bounded gap lengths are distinct. Section 4 shows that under this explicit reading \(\tau_>\), both the gap lemma and the three-point theorem fail decisively; this neither refutes their classical \(\tau_c\)-versions nor assigns truth values to an unconstrained literal reading with undefined maxima.

Throughout Sections 1–3 we use classical Newhouse thickness \(\tau_c\) and the classical Newhouse gap lemma [1, 2]: two Cantor sets with \(\tau_c(K_1)\tau_c(K_2)>1\) intersect if neither is contained in a single complementary interval (bounded or unbounded) of the other. We use two direct consequences of the separation characterization of \(\tau_c\):

* If \(\min E=e\) and \((c,d)\) is a bounded gap of \(E\), then
  \[
                       \tau_c(E)(d-c)\le c-e,                     \tag{1}
  \]
  because the left bridge at \((c,d)\) cannot extend beyond \(e\).
* If an increasing map \(P\) on the hull of \(E\) has all secant slopes in \([l,U]\), \(0<l\le U<\infty\), then
  \[
                         \tau_c(P(E))\ge (l/U)\tau_c(E).          \tag{2}
  \]
  Indeed, \(P\) is an increasing bi-Lipschitz homeomorphism onto the hull of \(P(E)\), mapping bounded gaps to bounded gaps. Every separation distance in the numerator is multiplied by at least \(l\), while every gap length is multiplied by at most \(U\), so the smaller of two image gap lengths is at most \(U\) times the smaller of the two original gap lengths even when \(P\) reverses the relative order of gap lengths. Equivalently, transporting a presentation in its original (possibly unsorted) order directly gives the bound via the supremum over presentations.

**Lemma 1 (Endpoint clearance).** Let \(E,B\subset\mathbb R\) be Cantor sets with convex hulls \([e,z]\) and \([g,g+R]\). If \(e<g<z\), \(R\,\tau_c(E)>g-e\), and \(\tau_c(E)\tau_c(B)>1\), then \(E\cap B\ne\varnothing\).

*Proof.* Since \(e,z\in E\) straddle \(g\in B\), \(E\) cannot lie in any complementary interval of \(B\) (bounded or unbounded). Since \(g\in(e,z)\), neither unbounded complementary interval of \(E\) contains \(B\). Suppose a bounded open gap \((c,d)\) of \(E\) contained \(B\). Because both closed hull endpoints \(g\) and \(g+R\) belong to \(B\), we must have \(c<g<g+R<d\), hence \(d-c>R\) and \(c-e<g-e\). Note that \(\tau_c(E)>0\) by the product hypothesis; applying (1) gives \(\tau_c(E)R<\tau_c(E)(d-c)\le c-e<g-e\), contradicting \(R\,\tau_c(E)>g-e\). By the Newhouse gap lemma, \(E\cap B\ne\varnothing\). In particular, alternating hull endpoints are not required. ∎

After any finite stage of a nonincreasing presentation of \(K\), the section of \(K\) inside any surviving closed component is itself a Cantor set with classical thickness at least \(\tau_c(K)\), since its subsequent internal splits have the same bridges as in the global presentation. Nested surviving components containing a given point have diameters tending to zero (otherwise their intersection would be a nondegenerate interval containing some gap removed at a finite stage). Hence every nonempty open interval meeting \(K\) contains a full thickness-preserving Cantor section of arbitrarily small diameter. Performing the first internal split of such a section removes a gap of length \(g>0\) and produces two Cantor sections of classical thickness at least \(T\) and hull lengths \(L,R\ge Tg\) whenever \(T\le\tau_c(K)\).

## 2. Positive slopes under classical thickness, without a slope-size restriction

Prior work establishes important special cases and proof ingredients: Sandberg-Clark and Taylor [4, Proposition 2.1] proved the affine case \(f(t)=mt\) (\(m>0\)) at classical thickness \(\ge 1\); Yavicoli [2, Proposition 20] analyzed variable centers for ordinary three-term arithmetic progressions; McDonald and Taylor [5] established a robust nonlinear gap lemma for configurations in products of thick Cantor sets; Sandberg-Clark, Taylor, and Yavicoli [6] obtained results controlling scales of fixed affine patterns under stronger gap and thickness hypotheses; and McDonald and Nguyen [3, Theorem 1.3, Lemmas 2.2–2.4] proved the nonlinear theorem under the derivative restriction \(1/\tau<f'(0)<\tau\) using local thickness-preserving sections, distortion bounds, inversion, and reflection. The new ingredient below is the one-sided endpoint clearance bound (Lemma 1), which controls nested hulls without bounding distorted gaps globally and thereby removes the slope-size restriction completely for arbitrary positive nonlinear derivatives.

**Theorem 2 (Arbitrary positive slopes and residual centers).** Let \(K\subset\mathbb R\) be a Cantor set with classical Newhouse thickness \(\tau_c(K)>1\). Let \(f\) be an increasing right germ fixing zero whose secant slopes on some interval \([0,\delta]\) (\(\delta>0\)) lie in \([l,U]\), where
\[
                    0<l\le U<\infty,\qquad U/l<\tau_c(K)^2.      \tag{3}
\]
Then there exist \(x\in K\) and \(t>0\) such that \(x-t,x,x+f(t)\in K\). Moreover, a residual (dense \(G_\delta\)-containing) set of centers \(x\in K\) supports such triples of arbitrarily small diameter. Consequently, under classical Newhouse thickness, Conjecture 4.1 of McDonald and Nguyen [3] holds for every \(C^1\) function with \(f(0)=0\) and \(f'(0)>0\).

*Proof.* Choose \(T\) satisfying \(\max(1,\sqrt{U/l})<T<\tau_c(K)\), so \(U/l<T^2\).

*Case 1: \(lT>1\).* Select a thickness-preserving Cantor section \(K_{\mathrm{loc}}\subset K\) of diameter strictly less than \(\delta\), and translate its first splitting gap to \((0,g)\) (without rescaling \(f\)). Set
\[
 A=-(K_{\mathrm{loc}}\cap[-L,0]),\qquad B=K_{\mathrm{loc}}\cap[g,g+R].
\]
Then \(A\) and \(B\) are Cantor sets with hulls \([0,L]\) and \([g,g+R]\), classical thicknesses \(\tau_c(A),\tau_c(B)\ge T\), and lengths \(L,R\ge Tg\) with \(L<\delta\). Set \(E=f(A)\) and \(\theta=Tl/U\). By (2), \(\tau_c(E)\ge\theta\), and
\[
 \min E=0,\quad \max E=f(L)\ge lL\ge lTg>g,\quad
 \theta R\ge T^2(l/U)g>g,\quad \theta\tau_c(B)\ge T^2l/U>1.     \tag{4}
\]
By Lemma 1, there exists \(t\in A\) with \(f(t)\in B\). Since \(f(t)\ge g>0\) and \(f(0)=0\), we have \(t>0\), giving the nontrivial triple \(-t,0,f(t)\in K_{\mathrm{loc}}\) in the translated coordinates.

*Case 2: \(lT\le 1\).* Together with \(U/l<T^2\), this forces \(U<lT^2\le T\), so \(T/U>1\). Because \(f\) is continuous and strictly increasing with secant slopes in \([l,U]\), its local inverse \(h=f^{-1}\) on \([0,f(\delta)]\) (\(f(\delta)\ge l\delta>0\)) fixes zero and has all secant slopes in \([1/U,1/l]\), with the same distortion ratio \((1/l)/(1/U)=U/l<T^2\) and lower slope bound \((1/U)T>1\). Applying Case 1 to the reflected Cantor set \(-K\) (which has \(\tau_c(-K)=\tau_c(K)\)) inside a thickness-preserving section of diameter strictly less than \(f(\delta)\) yields \(y\in -K\) and \(s>0\) with \(y-s,y,y+h(s)\in -K\). Reflecting back gives \(-y-h(s),-y,-y+s\in K\); setting \(x=-y\) and \(t=h(s)>0\) yields \(f(t)=s\) and \(\{x-t,x,x+f(t)\}\subset K\).

*Moving centers and Baire category.* Extend \(f\) to \((-\infty,0)\) by \(f(u)=lu\). For \(u_1<u_2\le 0\) the secant slope is \(l\); for \(u<0<w\le\delta\) the cross-zero secant slope is the convex combination
\[
 \frac{f(w)-f(u)}{w-u}=\frac{(-u)l + w\,(f(w)/w)}{w-u}\in[l,U],
\]
so the extended map maintains global secant bounds \([l,U]\) on \((-\infty,\delta]\). In Case 1 above, for \(v\in\mathbb R\) with \(|v|<\delta-L\), consider \(E_v=v+f(v+A)\). Since \(v+a\in(-\infty,\delta]\) for all \(a\in A\), translation invariance and (2) yield \(\tau_c(E_v)\ge\theta\), while the hull endpoints \(e_v=v+f(v)\) and \(z_v=v+f(v+L)\) depend continuously on \(v\). Hence there exists \(\eta\in(0,\min(\delta-L,g))\) such that for every \(v\in(-\eta,\eta)\), the strict inequalities \(e_v<g<z_v\) and \(\theta R>g-e_v\) persist. By Lemma 1, for each \(v\in K_{\mathrm{loc}}\cap(-\eta,\eta)\) there exists \(a\in A\) with \(v+f(v+a)\in B\). Because \(K_{\mathrm{loc}}\) is disjoint from the open gap \((0,g)\) and \(v<g\), any \(v\in K_{\mathrm{loc}}\cap(-\eta,\eta)\) satisfies \(v\le 0\), whence \(f(v+a)\ge g-v\ge g>0\). Since \(f(u)\le 0\) for all \(u\le 0\), this forces \(t:=v+a>0\); therefore the negative extension is never evaluated at the witness, and \(\{v-t,v,v+f(t)\}=\{-a,v,v+f(v+a)\}\subset K_{\mathrm{loc}}\). Extending \(h\) on \((-\infty,0)\) by slope \(1/U\) and reflecting gives the same relatively open center neighborhood in Case 2.

Now fix any \(\varepsilon>0\) and any nonempty relatively open subset \(W\subset K\). Choose a thickness-preserving section \(K_{\mathrm{loc}}\subset W\) of diameter less than \(\min(\varepsilon,\delta)\) (or \(\min(\varepsilon,f(\delta))\) in Case 2). The resulting relatively open neighborhood of centers lies inside \(W\), and both outer points of every witness lie inside \(K_{\mathrm{loc}}\), so the triple has diameter less than \(\varepsilon\). Thus the set of centers supporting patterns of diameter \(<\varepsilon\) has dense relative interior in \(K\). Intersecting these open dense subsets over \(\varepsilon=1/n\) (\(n\ge 1\)) inside the compact (hence Baire) space \(K\) yields a dense \(G_\delta\) set of centers supporting arbitrarily small patterns. Taking a further countable intersection extends the residual-center statement to any countable family of germs obeying (3) (with separate steps \(t\) for each germ).

Finally, for any \(C^1\) function with \(f(0)=0\) and \(m=f'(0)>0\), choose \(T\in(1,\tau_c(K))\) and \(0<\eta<m\) with \((m+\eta)/(m-\eta)<T^2\). Continuity of \(f'\) and the mean value theorem yield secant bounds \([m-\eta,m+\eta]\) on a sufficiently small \([0,\delta]\), proving Conjecture 4.1 under classical Newhouse thickness. ∎

## 3. A singular power under classical thickness

**Theorem 3 (Singular powers \(f(t)=t^p\)).** Let \(K\subset\mathbb R\) be a Cantor set with classical thickness \(\tau_c(K)\ge T>1\), and let \(p>1\), \(\alpha=1/p\in(0,1)\). Define
\[
 D_\alpha(T)=\frac{(2T+1)^\alpha-(T+1)^\alpha}{(T+1)^\alpha-T^\alpha}.
\]
If \(T\,D_\alpha(T)>1\), then every nonempty relatively open subset of \(K\) contains a triple \(\{x-t,x,x+t^p\}\) with \(t>0\). In particular, for \(p=2\) and \(\tau_c(K)\ge 6/5\), every nonempty relatively open subset of \(K\) contains a quadratic triple \(\{x-t,x,x+t^2\}\) with \(t>0\).

*Proof.* Work in \(-K\) with the concave inverse germ \(h(u)=u^\alpha\) on \([0,\infty)\). Inside any prescribed nonempty relatively open subset of \(-K\), choose a thickness-preserving Cantor section of diameter strictly less than \(1\) before splitting it, and translate its first splitting gap to \((0,g)\) to form \(A\) (hull \([0,L]\)) and \(B\) (hull \([g,g+R]\)) with \(\tau_c(A),\tau_c(B)\ge T\) and \(L,R\ge Tg\). Because the section had diameter \(<1\), we have \(L<1\), so \(h(L)=L^\alpha\ge L\ge Tg>g\).

We bound \(\tau_c(h(A))\) by transporting a nonincreasing presentation of \(A\). For any removed gap \((u,u+d)\) of \(A\), both adjacent surviving bridges have length at least \(Td\); in particular the left endpoint satisfies \(u\ge Td\) and the left bridge has length \(b_L\ge Td\), while the right bridge contains \([u+d,u+d+Td]\). Since \(h\) is strictly increasing and concave on \([0,\infty)\) with \(h(0)=0\), its average slope on \([u-b_L,u]\) is at least its average slope on \([u,u+d]\), giving transformed left bridge-to-gap ratio
\[
 \frac{h(u)-h(u-b_L)}{h(u+d)-h(u)}\ge \frac{b_L}{d}\ge T
\]
(valid even when \(u-b_L=0\)). For the right bridge, scaling by \(d^{-\alpha}\) and setting \(\xi=u/d\ge T\) gives transformed ratio at least
\[
 H(\xi)=\frac{(\xi+1+T)^\alpha-(\xi+1)^\alpha}{(\xi+1)^\alpha-\xi^\alpha}
       =\frac{\int_1^{1+T}(\xi+s)^{\alpha-1}\,ds}{\int_0^1(\xi+s)^{\alpha-1}\,ds}.
\]
For any \(b>0\), replacing \(\xi\) by \(\xi+b\) multiplies the integrand by \((1+b/(\xi+s))^{\alpha-1}\), which is a strictly increasing function of \(s\) since \(\alpha-1<0\). Thus the weighted average of this multiplier over \([1,1+T]\) is at least its weighted average over \([0,1]\), so \(H(\xi+b)\ge H(\xi)\). Since \((\xi+s)^{\alpha-1}\) decreases in \(s\), \(H(T)\le T\), and hence every transformed ratio in the transported presentation is at least \(\min(T,H(T))=D_\alpha(T)\). Therefore \(\tau_c(h(A))\ge D_\alpha(T)\).

Consequently, with \(E=h(A)\), we have \(\min E=0\), \(\max E=h(L)>g\), \(R\,\tau_c(E)\ge g\,T D_\alpha(T)>g\), and \(\tau_c(E)\tau_c(B)\ge T D_\alpha(T)>1\). Lemma 1 gives \(s\in A\) with \(h(s)\in B\), hence \(s>0\); reflecting back to \(K\) and setting \(t=h(s)>0\) yields \(t^p=s\) and a triple \(\{x-t,x,x+t^p\}\subset K\) inside the prescribed open portion.

For \(p=2\) and \(T=6/5\), rationalizing both differences gives
\[
 T\,D_{1/2}(T)=T^2\frac{\sqrt{T+1}+\sqrt{T}}{\sqrt{2T+1}+\sqrt{T+1}}.
\]
Direct squaring verifies \(7/5<\sqrt{11/5}<3/2\), \(1<\sqrt{6/5}\), and \(\sqrt{17/5}<19/10\), yielding
\[
 T\,D_{1/2}(T)>\frac{36}{25}\cdot\frac{7/5+1}{19/10+3/2}=\frac{36}{25}\cdot\frac{12/5}{17/5}=\frac{432}{425}>1.
\]
(Note that [3, Theorem 4.2] constructs examples avoiding quadratic triples anchored specifically at the two endpoints of the global largest gap near thickness \(1\), which does not conflict with Theorem 3.) ∎

## 4. Refutation under the endpoint-constrained tie-permissive convention \(\tau_>\)

We now prove that under the explicit endpoint-constrained interpretation \(\tau_>\) defined in Section 1 (retaining the printed non-strict tie comparison \(|G'|\le |G|\) of [3, Definition 1.2]), the gap lemma, the unrestricted three-point conjecture, the derivative-window theorem, and the singular-power assertion all fail.

**Proposition 4 (Disjoint Cantor pair defeating the \(\tau_>\) gap lemma).** Let \(C_{2/5}\subset[0,1]\) be the standard middle-fifth Cantor set (two affine copies of ratio \(2/5\), classical thickness \(\tau_c(C_{2/5})=2\)). Define
\[
 A_0 = \bigl(20\,C_{2/5}\bigr)\cup\bigl(30+C_{2/5}\bigr)\cup\bigl(41+20\,C_{2/5}\bigr),
 \qquad
 B_0 = \bigl(25+4\,C_{2/5}\bigr)\cup\bigl(32+4\,C_{2/5}\bigr).
\]
Then \(A_0\) and \(B_0\) are disjoint Cantor sets such that neither lies in a single complementary interval of the other, yet \(\tau_>(A_0)=2\) and \(\tau_>(B_0)=\tau_c(B_0)=4/3\), so \(\tau_>(A_0)\tau_>(B_0)=8/3>1\).

*Proof.* The two top-level gaps of \(A_0\) are \((20,30)\) and \((31,41)\), both of length \(10\). Every gap inside the three scaled copies of \(C_{2/5}\) has length at most \(4<10\) and has classical bridge-to-gap ratio at least \(2\) inside its own component (hence also under \(\tau_>\)). Under \(\tau_>\), a bridge at either length-\(10\) gap may cross the other length-\(10\) gap, stopping only at the outer hull endpoints \(0\) and \(61\); the minimum ratio at these gaps is therefore \(20/10=2\), so \(\tau_>(A_0)=2\) (whereas \(\tau_c(A_0)=1/10\) from the separation \(31-30=1\) between the two equal gaps). For \(B_0\), the unique largest gap is \((29,32)\) of length \(3\) with bridges of length \(4\), and all subgaps have ratio \(2>4/3\), so \(\tau_>(B_0)=\tau_c(B_0)=4/3\). Clearly \(A_0\cap B_0=\varnothing\) since \([25,29]\subset(20,30)\) and \([32,36]\subset(31,41)\). Finally, \(A_0\) has points \(0<25\) and \(61>36\) straddling \(25\in B_0\), while \(B_0\) meets both \((20,30)\) and \((31,41)\) on opposite sides of the intervening point \(30\in A_0\), so neither set is contained in a single complementary interval of the other. ∎

**Theorem 5 (Failure of the three-point theorem under \(\tau_>\)).** There exists a self-similar Cantor set \(F\subset[0,1]\) with endpoint-constrained tie-permissive thickness \(\tau_>(F)=2\) whose set of realized three-point slope ratios
\[
 \mathcal{Q}(F):=\left\{\frac{c-b}{b-a}:a,b,c\in F,\ a<b<c\right\}
\]
has one-dimensional Lebesgue measure zero. Consequently, for Lebesgue-almost every \(m>0\)—in particular, for almost every \(m\in(1/2,2)\)—\(F\) contains no triple \(\{x-t,x,x+mt\}\) with \(t>0\), refuting both Conjecture 4.1 and Theorem 1.3 of [3] under the explicit convention \(\tau_>\). Moreover, for every fixed \(p>1\), there exists \(\lambda>0\) such that \(\lambda F\) has \(\tau_>(\lambda F)=2\) and contains no triple \(\{x-t,x,x+t^p\}\) with \(t>0\).

*Proof.* Set \(M=1024\), \(e=2^{-42}\), and \(D=M+4+(M-1)e\). Inside \([0,D]\), remove \(M\) open gaps of length \(1\) so as to leave two outer closed intervals of length \(2\) and \(M-1\) inner closed intervals of length \(e\). Rescale by \(1/D\) to obtain \(M+1\) disjoint closed subintervals of \([0,1]\) of lengths \(r=2/D\) (twice) and \(u=e/D\) (\(M-1\) times), and let \(F\subset[0,1]\) be the attractor of the corresponding affine iterated function system. Since the \(M+1\) pieces are pairwise positively separated and \(u<r<1\), \(F\) is a Cantor set whose bounded gaps are precisely the affine images of the \(M\) template gaps at all finite stages.

*Exact thickness \(\tau_>(F)=2\).* Consider any bounded gap \(G\) of length \(d\) created inside a stage-\(k\) surviving interval \(I\) (of length \(Dd\)). The two endpoints of \(I\) belong to \(F\) and lie at distance at least \(2d\) from \(G\). Every other gap inside \(I\) born at the same stage has the same length \(d\), and every gap inside \(I\) born at a later stage has length at most \(r d<d\). Thus every gap strictly longer than \(G\) lies outside \(I\), so both outward \(\tau_>\)-bridges of \(G\) extend at least to the corresponding endpoints of \(I\), giving length at least \(2d\) and ratio at least \(2\). At stage \(0\), the leftmost gap has left endpoint \(2/D\) and length \(1/D\), attaining ratio \(2\). Hence \(\tau_>(F)=2\) (whereas \(\tau_c(F)\le e\)).

*Zero measure of realized slopes.* Take \(s=1/4\). Since \(D>1028>512=2\cdot 4^4\), we have \(r=2/D<(1/4)^4\), so \(r^{1/4}<1/4\). Since \(D>1024=2^{10}\) and \(e=2^{-42}\), we have \(u=e/D<2^{-52}=(2^{-13})^4=(1/8192)^4\), so \(u^{1/4}<1/8192\). Therefore the \(s\)-pressure satisfies
\[
 P(1/4):=2r^{1/4}+(M-1)u^{1/4}<\frac{2}{4}+\frac{1023}{8192}=\frac{5119}{8192}<1.
\]
For any \(\delta\in(0,1)\), stop each branch of the construction tree at the first surviving interval \(J\) with \(|J|\le\delta\). Because \(r<1\), this stopping frontier \(\mathcal{J}_\delta\) is finite and covers \(F\). Each \(J\in\mathcal{J}_\delta\) has parent length \(>\delta\), hence \(|J|>u\delta\). Since replacing an interval by its \(M+1\) children multiplies its \(s\)-power by \(P(1/4)<1\), induction gives \(\sum_{J\in\mathcal{J}_\delta}|J|^s\le 1\), whence
\[
 \#\mathcal{J}_\delta \le (u\delta)^{-s}=(u\delta)^{-1/4}.
\]
For each integer \(j\ge 1\), set \(\Omega_j:=\{(a,b,c)\in F^3:a<b<c,\ b-a\ge 1/j\}\) and \(\mathcal{Q}_j(F):=q(\Omega_j)\), where \(q(a,b,c)=(c-b)/(b-a)\). Fix any product box \(B=J_1\times J_2\times J_3\) with \(J_1,J_2,J_3\in\mathcal{J}_\delta\) such that \(B\cap\Omega_j\ne\varnothing\). For any two triples \((a,b,c)\) and \((a',b',c')\) belonging to the intersection \(B\cap\Omega_j\), both numerators \(c-b,c'-b'\) lie in \([0,1]\), both denominators \(b-a,b'-a'\) are at least \(1/j\), and each numerator or denominator changes by at most \(2\delta\); hence
\[
 |q(a,b,c)-q(a',b',c')|
 \le \frac{|(c-b)-(c'-b')|}{b-a}+\frac{(c'-b')|(b'-a')-(b-a)|}{(b-a)(b'-a')}
 \le (2j+2j^2)\delta.
\]
Thus \(q(B\cap\Omega_j)\) is contained in an interval of length at most \((2j+2j^2)\delta\). Summing over all boxes \(B\in\mathcal{J}_\delta^3\) with \(B\cap\Omega_j\ne\varnothing\) bounds the outer Lebesgue measure of \(\mathcal{Q}_j(F)\) by
\[
 (\#\mathcal{J}_\delta)^3\,(2j+2j^2)\delta \le u^{-3/4}(2j+2j^2)\,\delta^{1/4} \xrightarrow{\delta\to 0^+} 0.
\]
Taking the countable union \(\mathcal{Q}(F)=\bigcup_{j=1}^\infty\mathcal{Q}_j(F)\) shows that \(\mathcal{Q}(F)\) has Lebesgue measure zero. Choosing any \(m\in(1/2,2)\setminus\mathcal{Q}(F)\) yields a linear function \(f(t)=mt\) satisfying \(1/\tau_>(F)<f'(0)<\tau_>(F)\) for which \(F\) contains no triple \(\{x-t,x,x+mt\}\) with \(t>0\).

Finally, for any fixed \(p>1\), on each slice \(B\cap\Omega_j\) the map \(q_p(a,b,c)=(c-b)/(b-a)^p\) has oscillation at most \(2(j^p+pj^{p+1})\delta\) (since \(d\mapsto d^{-p}\) has derivative magnitude at most \(pj^{p+1}\) on \([1/j,1]\)), so the realized ratio set \(\mathcal{Q}^{(p)}(F):=\{(c-b)/(b-a)^p:a,b,c\in F,\ a<b<c\}\) also has Lebesgue measure zero. Choosing \(\lambda>0\) with \(\lambda^{p-1}\notin\mathcal{Q}^{(p)}(F)\) gives a rescaled set \(\lambda F\) with \(\tau_>(\lambda F)=\tau_>(F)=2\) containing no triple \(\{x-t,x,x+t^p\}\) (\(t>0\)). ∎

## References

1. S. E. Newhouse, *The abundance of wild hyperbolic sets and non-smooth stable sets for diffeomorphisms*, Publ. Math. IHÉS **50** (1979), 101–151. [Article](https://www.numdam.org/item/PMIHES_1979__50__101_0/).
2. A. Yavicoli, *A survey on Newhouse thickness, fractal intersections and patterns*, Math. Comput. Appl. **27** (2022), 111. [Article](https://doi.org/10.3390/mca27060111).
3. A. McDonald and M. Nguyen, *A non-linear Roth theorem for thick Cantor sets*, [arXiv:2509.17880v3](https://arxiv.org/abs/2509.17880v3). Definition 1.2, Theorem 1.3, Theorem 2.1, Lemmas 2.2–2.4, Conjecture 4.1, Theorem 4.2.
4. S. Sandberg-Clark and K. Taylor, *Triangles in the plane and arithmetic progressions in thick compact subsets of* \(\mathbb R^d\), Canad. J. Math. (2026), [article](https://doi.org/10.4153/S0008414X25101958), Proposition 2.1.
5. A. McDonald and K. Taylor, *Finite point configurations in products of thick Cantor sets and a robust nonlinear Newhouse Gap Lemma*, Math. Proc. Cambridge Philos. Soc. **175** (2023), 285–301, [article](https://doi.org/10.1017/S0305004123000130).
6. S. Sandberg-Clark, K. Taylor, and A. Yavicoli, *Patterns in thick Cantor sets*, [arXiv:2608.14998v1](https://arxiv.org/abs/2608.14998v1).
7. P. Berger and J. De Simoi, *On the Hausdorff dimension of the set of wild parameters*, Ann. Henri Poincaré **16** (2015), 2553–2582, [article](https://doi.org/10.1007/s00023-015-0404-2), Appendix A.
