# Effective descent for continuously labelled spaces

## Abstract

For a map of spaces carrying lax labels in an ordered topological meet-semilattice, we separate effective descent into three tests. The first is ordinary effective descent of the underlying map. The second reconstructs labels from continuous matching functions on individual fibres. The third detects continuity by testing ultrafilters on two explicitly specified sets. These tests require neither distributivity nor a rule for commuting meets with least ultrafilter limits. They cover every base in the descent problem of Clementino, Hofmann and Prezado. Forgetting the topology preserves effective descent for bases with the lower topology, but not in general: the upper Vietoris hyperspace of a compact convergent sequence supplies a counterexample.

## 1. The three tests

We work in classical set-based topology (using the ultrafilter lemma throughout). Use the order \(x\le y\) when \(y\in\overline{\{x\}}\). Thus open sets are lower sets and continuous maps are monotone. Let \(X\) be \(T_0\), have a least element, and admit binary infima with continuous operation \(X\times X\to X\). Write \(\mathcal C_X\) for the category whose objects are continuous maps \(\alpha:A\to X\) and whose arrows \(f:(A,\alpha)\to(B,\beta)\) are continuous with \(\alpha\le\beta f\). The assumptions include all the topological complete meet-semilattices considered in [1, §3]. No sobriety assumption is needed here.

Fix such an arrow \(f\). Write \(A_b=f^{-1}(b)\) with the subspace topology. Let \(M_b\) be the poset, ordered pointwise, of **continuous** functions \(t:A_b\to X\) satisfying
\[
 t(a)\le\alpha(a),\qquad
 \alpha(a')\wedge t(a)=\alpha(a)\wedge t(a')\quad (a,a'\in A_b).
\]
Let \(R_b:\downarrow\beta(b)\to M_b\) send \(w\) to \(a\mapsto\alpha(a)\wedge w\).

For the last test form the following sets, with no choice of topology required on either:
\[
 W=\{(b,w):w\le\beta(b)\},\qquad
 L=\{(a,w):w\le\beta(fa)\}.
\]
Write \(p,s\) for the first and second projections on \(W\); write \(r(a,w)=a\), \(k(a,w)=(fa,w)\), and \(m(a,w)=\alpha(a)\wedge w\) on \(L\). Denote ultrafilter image by \(h_*\) and convergence by \(\to\).

**Theorem 1.** The map \(f\) is effective for descent in \(\mathcal C_X\) if and only if all three conditions below hold.

1. **Underlying space.** \(f:A\to B\) is effective for descent in ordinary topological spaces.
2. **Fibre reconstruction.** \(R_b\) is an order isomorphism for each \(b\in B\).
3. **Limit detection.** For each \((b,w)\in W\) and each ultrafilter \(u\) on \(W\) with \(p_*u\to b\), the following implication holds:
   \[
   \left[
   \begin{array}{l}
   \text{for every ultrafilter }v\text{ on } L\text{ with }k_*v=u
   \text{ and every }a\in A_b,\\
   r_*v\to a\ \Longrightarrow\ m_*v\to\alpha(a)\wedge w
   \end{array}\right]
   \ \Longrightarrow\ s_*u\to w .
   \]
   The universal quantifiers in the antecedent include all joint lifts, not one independently chosen lift for each marginal.

The last two tests use only the given map, the orders, topologies and sets just described. In particular they do not quantify over topological bundles, equivalence relations, or objects in a category of descent data. In the complete-lattice case the only possible inverse value in condition 2 is \(\bigvee_{a\in A_b}t(a)\): if \(t=R_bw\), the join \(h\) is at most \(w\); each \(t(a)\le\alpha(a)\wedge h\), so \(R_bh=R_bw\), whence \(h=w\).

For clarity, condition 1 itself has an entirely topological test by Reiterman and Tholen [2; see also 3, Thm. 3.1]. Require surjectivity. Given ultrafilters \(u_i\to b_i\) on \(B\) and an ultrafilter \(d\) on their index set with \((i\mapsto b_i)_*d\to b\), let \(H_i\) consist of those \(a\in A_{b_i}\) every neighbourhood of which meets \(f^{-1}(V)\) for every \(V\in u_i\). There must exist an ultrafilter on \(A\) converging to a point of \(A_b\) and containing \(\bigcup_{i\in J}H_i\) for every \(J\in d\). This classical criterion is stronger than biquotientness, which lifts just one convergence at a time. The limit test in Theorem 1 is *in addition* to the underlying two-stage test.

The distinction from two nearby results—and which technical ingredients are inherited from them—is important. Clementino and Prezado [7, Thm. 3.1] already separate ordinary order descent, pair lifting and matching in the category of preorders; applying that theorem to the natural orders loses nonprincipal convergence. In the topological setting, preservation of ordinary (effective) descent by the forgetful functor to \(\mathsf{Top}\) is already established in [1, Lemma 3.1] under the standing hypotheses there, and the proof of [1, Cor. 3.7 and Thm. 3.9] already employs both the weak-pullback lifting of ultrafilters and a one-point star extension over \(B\) to detect continuity after assuming effectiveness in families and a least-limit commutation rule. What is new here is not those classical ultrafilter or star-extension mechanisms themselves, but rather replacing arbitrary fibre matching by *continuous* fibre matching and moving the probe to the explicit parameter space \(W\) of all pairs of base points and candidate labels, eliminating the familial effectiveness, frame, and least-limit hypotheses altogether, together with the explicit nonpreservation counterexample in Section 4.

## 2. Reducing descent to gluing labels

A pullback over a labelled space has the ordinary topological pullback as underlying space and the meet of the two labels as its label. Indeed the meet is continuous, and a cone label lies below it exactly when it lies below each of its components. For a map with pullbacks, the comparison from its slice to its category of Čech descent data takes a bundle to its canonical pullback with change-of-fibre identifications. Effective descent means this comparison is an equivalence, equivalently that the pullback functor is monadic (Bénabou–Roubaud [4]). Descent alone means full faithfulness, not equivalence.

**Lemma 2.** Effective descent in \(\mathcal C_X\) implies condition 1. If condition 1 holds, any labelled descent datum can, after isomorphism of its underlying ordinary datum, be described by:
* an ordinary continuous map \(g:C\to B\);
* a continuous label \(\delta:A\times_B C\to X\), with \(\delta(a,c)\le\alpha(a)\), for which \(a\mapsto\delta(a,c)\) satisfies the matching identity on \(A_{g(c)}\).

This datum is effective if there is a continuous \(\gamma:C\to X\), \(\gamma\le\beta g\), with
\[
 \delta(a,c)=\alpha(a)\wedge\gamma(c).
 \tag{1}
\]
Conversely, when condition 1 holds and the datum is effective, such a \(\gamma\) necessarily exists on the specified \(C\).

*Proof.* For necessity of condition 1 (which reproves [1, Lemma 3.1] under our weaker hypotheses on \(X\)), any ordinary descent datum is turned into a labelled one by giving its total space the constant bottom label; the comparison on underlying spaces is the ordinary comparison. Essential surjectivity above therefore gives essential surjectivity below. For full faithfulness below, give the two bundles being compared constant bottom labels. All their pullback labels are bottom, so maps of their ordinary data are exactly maps of their labelled data. Full faithfulness above descends these maps uniquely. This proves the first assertion.

Under condition 1 the underlying datum is the canonical datum of some \(C\to B\), up to isomorphism. Transport its label to \(A\times_B C\). The usual identification over \((a,a',c)\) sends the copy over \(a\) to the copy over \(a'\). To be an isomorphism of labelled objects, its two pullback labels must be equal, namely \(\alpha(a')\wedge\delta(a,c)=\alpha(a)\wedge\delta(a',c)\). This is the only extra requirement: unit and cocycle already hold on functions. Equation (1) gives precisely a canonical labelled datum. If an effective object was obtained using a different underlying bundle \(C'\), full faithfulness of the ordinary comparison descends its isomorphism to a homeomorphism of bundles \(C\simeq C'\). Transporting the descended label gives (1) on \(C\). ∎

**Lemma 3.** Under condition 1, the comparison for \(f\) in \(\mathcal C_X\) is fully faithful if every \(R_b\) reflects order. Conversely full faithfulness of that comparison implies order reflection for every \(R_b\).

*Proof.* A morphism of the canonical data of \((C,\gamma)\) and \((D,\eta)\) descends uniquely to an ordinary continuous map \(h:C\to D\) over \(B\). The label inequality on pullbacks says, at each \(c\), that \(R_{g(c)}\gamma(c)\le R_{g(c)}\eta(hc)\). Order reflection says exactly that the descended map respects the labels. Conversely compare two one-point bundles over \(b\) with labels \(u,v\le\beta(b)\). An inequality \(R_bu\le R_bv\) makes the identity over the fibre a map of their data. Fullness descends it to the unique function of the one-point sets, forcing \(u\le v\). ∎

The same proof gives a useful distinction: the criterion for **descent**, without effectiveness, is ordinary descent together with order reflection for every \(R_b\). In this statement condition 1 in the full-faithfulness part of the preceding proof is replaced by ordinary full faithfulness, and necessity of ordinary full faithfulness again uses bottom labels. In a finitely complete category this is equivalent to a pullback-stable regular epimorphism [5]; a lone regular epimorphism need not suffice.

**Lemma 4.** Effective descent in \(\mathcal C_X\) implies condition 2. Subject to conditions 1 and 2, effectiveness is equivalent to the following continuity-detection property:

For every ordinary continuous map \(g:C\to B\) and every *set map* \(\gamma:C\to X\) below \(\beta g\), continuity of \((a,c)\mapsto\alpha(a)\wedge\gamma(c)\) on \(A\times_B C\) implies continuity of \(\gamma\).

*Proof.* Suppose \(f\) effective. Lemmas 2 and 3 give condition 1 and order reflection. For \(t\in M_b\), take \(C\) to be a single point over \(b\) in Lemma 2. Its ordinary pullback is \(A_b\); the label \(t\) makes it a descent datum. Effectiveness gives \(w\le\beta(b)\) with \(R_bw=t\). Thus \(R_b\) is surjective as well as order-reflecting, and it is monotone. Given the continuous meet label of the proposed continuity test, use Lemma 2 again: the canonical underlying datum has a continuous descended label \(\eta\). Since \(R_{g(c)}\eta(c)=R_{g(c)}\gamma(c)\), condition 2 gives \(\eta=\gamma\).

Conversely, Lemma 3 gives full faithfulness. For an arbitrary datum in the normal form of Lemma 2, restriction to each point \(c\) yields a continuous function on \(A_{g(c)}\). By condition 2 it is \(R_{g(c)}\gamma(c)\) for a unique \(\gamma(c)\le\beta(g(c))\). This gives a set map satisfying (1). The continuity-detection property makes it a continuous map. Lemma 2 gives essential surjectivity. ∎

## 3. One ultrafilter probe is enough

**Lemma 5.** The continuity-detection property of Lemma 4 is equivalent to condition 3, whether or not conditions 1 and 2 hold.

*Proof.* First suppose condition 3 holds, and let \(g,\gamma\) be as in that property. To show continuity take any ultrafilter \(d\to c\) on \(C\). Put \(h(z)=(g(z),\gamma(z))\), \(u=h_*d\), \(b=g(c)\), \(w=\gamma(c)\); then \(p_*u\to b\). For any \(v\) as in condition 3, the classical weak-pullback property of ultrafilters (as used in [1, Thm. 3.9]) supplies an ultrafilter \(e\) on the set fibre product \(L\times_W C\) projecting to \(v\) and \(d\): preimages of any \(V\in v\) and \(D\in d\) intersect because \(k(V)\) and \(h(D)\) belong to the common ultrafilter \(u\), so such rectangles form a proper filter base, which extends by the ultrafilter lemma to an ultrafilter \(e\). Identify \(L\times_W C\) as a set with \(A\times_B C\) via the explicit bijection \(((a,w'),z)\mapsto(a,z)\), whose inverse is \((a,z)\mapsto((a,\gamma(z)),z)\) (well-defined because \(fa=g(z)\) and \(\gamma(z)\le\beta(g(z))\)). Whenever \(r_*v\to a\in A_b\), the projections of \(e\) onto \(A\) and \(C\) are \(r_*v\) and \(d\), so \(e\) converges to \((a,c)\) in the pullback topology \(A\times_B C\). Under this identification the continuous meet label \((a',z)\mapsto\alpha(a')\wedge\gamma(z)\) pushes \(e\) forward to \(m_*v\), which therefore converges to \(\alpha(a)\wedge w\). Condition 3 gives \(\gamma_*d=s_*u\to w\). The ultrafilter criterion for continuity now applies.

Conversely assume continuity detection, and fix \(u,(b,w)\) as in condition 3, satisfying its antecedent. Make \(C\) the disjoint union of the set \(W\) of isolated tag points and one further point \(*\), with neighbourhood base \(\{*\}\cup D\), \(D\in u\), at \(*\). Set \(g|_W=p,\ \gamma|_W=s,\ g(*)=b,\ \gamma(*)=w\). Then \(g\) is continuous by \(p_*u\to b\), and \(\gamma\le\beta g\). Check continuity of the meet label on \(A\times_B C\). Above an isolated tag the label is a meet with a constant, hence continuous. For a convergent ultrafilter at \((a,*)\), either the fibre \(A_b\times\{*\}\) belongs to it, in which case the same constant-meet argument works there, or its complement belongs to it. That complement \((A\times_B C)\setminus(A_b\times\{*\})\) identifies bijectively as a set with \(L\) via \((a,(fa,x))\leftrightarrow(a,x)\). Restricting the ultrafilter to this complement therefore yields an ultrafilter \(v\) on \(L\). Because the \(C\)-projection of the ultrafilter converges to \(*\) and misses \(\{*\}\), every \(D\in u\) belongs to its **tag image** \(k_*v\) on \(W\) (before projecting to \(B\)); as \(k_*v\) is an ultrafilter on \(W\) containing \(u\), we have \(k_*v=u\). Its \(A\)-projection \(r_*v\) converges to \(a\), so the antecedent gives \(m_*v\to\alpha(a)\wedge w\), the required meet convergence. Continuity detection makes \(\gamma\) continuous. Applying \(\gamma\) to \(u\), regarded as an ultrafilter on the tag set \(W\subset C\) converging to \(*\), gives \(s_*u\to w\). This argument includes principal \(u\) at a tag \(t\in W\): its isolated tag \(t\) and \(*\) are distinct points of the non-\(T_1\) space \(C\), with minimal star neighbourhood \(\{*,t\}\). ∎

Lemmas 2–5 prove Theorem 1. No axiom for stability under additional changes of base has been inserted. Effective descent is already stable under pullback: slicing the equivalence of descent categories at a canonical datum for \(D\to B\) gives the comparison for the pullback over \(D\). Concretely a datum over that canonical datum is precisely a datum for the base-changed map; this identification uses only associativity of pullbacks. Consequently Theorem 1's conditions, taken together, are stable. Condition 1 prevents an empty fibre over a point of a nonempty codomain; for empty codomain the sole arrow is an identity.

## 4. Forgetting topology

Let \(\mathsf{Fam}(X)\) have set-indexed labels and arbitrary label-increasing functions. For an effective descent \(f\) of continuously labelled spaces its image in families is effective **if and only if every set-theoretic matching function on every fibre is continuous**. Indeed in sets the underlying surjection is effective (partition into transport orbits), there is no continuity test, and the proofs of Lemmas 2–4 identify the order isomorphisms needed with the same \(R_b\), now into the posets of *all* matching functions. The image of \(R_b\) consists exactly of the continuous ones by Theorem 1. This recovers the fibre criterion of [1, Lemmas 3.3, 3.5].

**Corollary 6.** Preservation holds if \(X\) has its lower topology (closed subbasis \(\uparrow z\)), or if every fibre \(A_b\) is Alexandrov.

*Proof.* For a matching \(t\), if \(z\le t(a_0)\), then \(z\le\alpha(a)\) implies \(z\le t(a_0)\wedge\alpha(a)=\alpha(a_0)\wedge t(a)\le t(a)\). Thus \(t^{-1}(\uparrow z)\) is either empty or \(\alpha^{-1}(\uparrow z)\) on the fibre, both closed. For the second assertion, \(a\le a'\) implies \(t(a)=t(a)\wedge\alpha(a')=\alpha(a)\wedge t(a')\le t(a')\), so \(t\) is monotone. A monotone map from an Alexandrov space to any space with its natural order is continuous, since open sets are lower. ∎

**Example 7 (failure of preservation).** Take a compact Hausdorff space \(Y\) having a nonclosed subset, for instance a convergent sequence with its limit. Let \(X\) be all closed subsets including the empty set, with the upper Vietoris topology generated by \(\square V=\{F:F\subseteq V\}\) for open \(V\subseteq Y\). The natural order is inclusion: if \(y\in F\setminus G\), then \(\square(Y\setminus\{y\})\) contains \(G\) and not \(F\). This is a complete lattice, with meet intersection and join closure of union.

In fact arbitrary intersections are continuous as maps from the associated products. If \(\bigcap_i F_i\subseteq V\), compactness of \(K=Y\setminus V\) gives finitely many \(F_j\) with the same property. On \(K\) the opens \(K\setminus F_j\) cover; choose closed subsets \(K_j\subseteq K\setminus F_j\) still covering \(K\) (finite closed shrinking, by compact Hausdorff regularity: take finitely many open neighbourhoods whose closures are contained in members of the cover and group their closures). Each \(K_j\) is closed in \(Y\). Requiring \(F'_j\in\square(Y\setminus K_j)\) forces \(\bigcap_i F'_i\subseteq V\), a product neighbourhood as required. The empty-index meet is constant. Thus this base meets even the standing hypotheses of [1].

Consider \((Y,y\mapsto\{y\})\to(1,Y)\); the singleton label is continuous since its inverse image of \(\square V\) is \(V\). The underlying map is split and effective: equivalently select a basepoint and use descent transport from that fibre to all fibres, with the two maps continuous by the action and its inverse. In the normal form of Lemma 2 the label on \(Y\times C\) takes only values \(\varnothing\) or \(\{y\}\) at \((y,c)\); matching is automatic. Let \(T\) be the set of occupied pairs. Continuity implies \(T\) is closed, since \(\square\varnothing=\{\varnothing\}\) is open. Conversely when \(T\) is closed, the inverse image of \(\square V\) is the complement of \(T\cap((Y\setminus V)\times C)\), hence open. The only possible descended label is \(c\mapsto T_c\), a closed subset of \(Y\). It is continuous: the complement of the inverse image of \(\square V\) is the projection of \(T\cap((Y\setminus V)\times C)\) onto \(C\), closed since \(Y\setminus V\) is compact. The compact projection assertion follows by taking finitely many product neighbourhoods covering the compact fibre at any point outside the projection. Order is reflected by the family of intersections with singletons. Lemmas 2–3 give effective descent. But in families a nonclosed subset \(H\subseteq Y\) gives the matching assignment \(\{y\}\) for \(y\in H\), empty otherwise. A global label would be the nonexistent closed set with underlying subset \(H\). This proves nonpreservation. For the convergent sequence take all isolated points as \(H\): the obstruction is precisely the omitted limit. No instance with finite domain can exhibit this failure, by Corollary 6.

## 5. Sharpness and scope

For finite spaces ordinary effective descent lifts every comparable triple, while ordinary descent lifts every comparable pair [6]. All ultrafilters on a finite set are principal, so condition 3 says: if \(i\le j,\ u\le\beta(i),\ v\le\beta(j)\) and \(\alpha(a)\wedge u\le\alpha(a')\wedge v\) for **each** \(a\le a'\) over \(i,j\), then \(u\le v\).

* **Dropping condition 1.** Take \(X=1\). Onto the chain \(0<1<2\) map a disjoint union of its three two-element subchains by inclusion. All pairs lift but the three-element chain does not. The fibre and label-limit conditions are automatic. For contrast just the adjacent two subchains give a quotient map (their two relations generate the chain topology) but no lift of the pair \(0<2\); regular epimorphism alone does not give descent.
* **Dropping condition 2.** Use the finite diamond \(M_3\), with three incomparable atoms, bottom and top, with its lower topology. Map a discrete space of three points labelled by the three atoms to the point labelled top. The underlying map is split. Comparing intersections with each atom reflects order, so the finite limit test holds: for each atom the constant edge at that point tests its component. Yet activating exactly two atoms is a matching family with no global element. This is descent without effectiveness in the labelled category even with an effective underlying map.
* **Dropping condition 3.** Use \(X=\{0<1\}\) with \(\{1\}\) closed. Take the base chain \(B=\{i<j\}\), with constant label 1. The domain is one copy of this chain labelled 0 together with two isolated points labelled 1 above \(i\) and \(j\). The underlying map splits by the chain copy. Each fibre contains label 1, so a matching family is determined by its value there and condition 2 holds. In the finite test take \(u=1,\ v=0\) over \(i,j\). The only lifting edge is in the label-0 copy; its inequality holds, whereas \(1\not\le0\). This is the missing descent on the closed stratum, not a failure of ordinary effectiveness.

In the Sierpiński case the formula agrees with [1, Example 3.14]: ordinary effectiveness and biquotientness of the restricted map on the closed 1-strata. For a strict slice \(\mathsf{Top}/X\), the associated slices over \(A\to X\) and \(B\to X\) identify respectively with \(\mathsf{Top}/A\) and \(\mathsf{Top}/B\), so ordinary effectiveness suffices. In particular the lax category of a \(T_1\) base is just this ordinary slice.

For non-\(T_0\) spaces replace \(X\) by its Kolmogorov quotient. Every open set is saturated; choosing representatives gives a continuous section, and composing labels with quotient and section supplies inverse equivalences up to isomorphism, since equivalent labels permit identity maps in both directions. Thus the criterion applies when that quotient satisfies its hypotheses. There are also nonsober examples within the theorem: adjoin a new bottom to the reversed nonnegative integers with the lower Alexandrov topology. Binary meet is monotone, hence continuous on the finite product of Alexandrov spaces. The upper set of original integers is irreducible closed (down-directed) and has no generic point.

One cannot extend the premise that every map has a pullback to arbitrary base spaces. Take a finite poset with levels \(\{0\},\{r,s\},\{u,v\},\{1\}\), all comparisons between different levels and no additional ones, with lower Alexandrov topology. The point arrows labelled \(u,v\) to the point labelled \(1\) have no pullback: a point cone labelled \(0\) would select a unique underlying point of any pullback because \(0\) is bottom; the cones labelled \(r,s\) then require its label to dominate both while lying below \(u,v\), which is impossible. Thus a classification of all arrows by monadic pullback in all lax categories without an existence qualification is not even well-posed. This observation does not classify individual arrows that do have all their change-of-base functors in such exceptional bases.

## References

[1] M. M. Clementino, D. Hofmann and R. Prezado, *Topological lax comma categories*, Order 43 (2026), art. 3. doi:10.1007/s11083-025-09714-z. Revised preprint arXiv:2504.12965v2, §3.

[2] J. Reiterman and W. Tholen, *Effective descent maps of topological spaces*, Topology Appl. 57 (1994), 53–69. doi:10.1016/0166-8641(94)90033-7.

[3] M. M. Clementino and G. Janelidze, *A note on effective descent morphisms of topological spaces and relational algebras*, Topology Appl. 158 (2011), 2431–2436. doi:10.1016/j.topol.2011.04.014.

[4] J. Bénabou and J. Roubaud, *Monades et descente*, C. R. Acad. Sci. Paris Sér. A 270 (1970), 96–98.

[5] G. Janelidze and W. Tholen, *Facets of descent, I*, Appl. Categ. Structures 2 (1994), 245–281.

[6] G. Janelidze and M. Sobral, *Finite preorders and topological descent I*, J. Pure Appl. Algebra 175 (2002), 187–205. doi:10.1016/S0022-4049(02)00134-2.

[7] M. M. Clementino and R. Prezado, *Effective descent morphisms of ordered families*, Quaest. Math. (2025), 1197–1212. doi:10.2989/16073606.2025.2474091.
