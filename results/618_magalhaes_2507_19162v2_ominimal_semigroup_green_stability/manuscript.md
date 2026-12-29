# Green stability of definably compact semigroups

**Abstract.** Every definably compact definable semigroup with a compatible Hausdorff definable space structure is stable in the sense of Green's relations. The proof applies the definable idempotent theorem to a closed subsemigroup of a product with the opposite monoid. The second coordinate of its idempotent supplies the missing principal-ideal factor. This answers Question 4.12 of Magalhães without a hypothesis on the existence of a real model.

## The question

Work in an o-minimal structure $\mathcal{M}$ as in [1]; parameters are allowed. While [1, Section 1] adopts a sufficiently saturated ambient structure as a standing convention (dropping the definable-choice assumption of its earlier preprint v1), the ingredients used below—[1, Lemma 2.6] and the proof of [1, Theorem 3.1]—rely only on Hausdorff definable compactness and work directly over $\mathcal{M}$ without assuming saturation, definable choice, a field/group operation, or a real model. A semigroup here is a definable set with an associative definable multiplication, equipped with a finite definable atlas whose topology is Hausdorff and makes multiplication jointly continuous. Definable compactness means that a definable curve has limits in the space at both ends of its parameter interval. One does not require the charts to have open image in an ambient affine space.

Write \(U=S^1\) for the monoid obtained by adjoining an identity only if one is needed. For \(s,t\in S\), Green's relations \(\mathcal R,\mathcal L,\mathcal J\) are equality of the respective principal ideals \(sU,Us,UsU\) and \(tU,Ut,UtU\). In particular, \(s\mathrel{\mathcal J}sx\) means precisely that \(s=a(sx)b\) for some \(a,b\in U\): the reverse ideal inclusion is automatic.

**Theorem.** If \(S\) is definably compact, then for all \(s,x\in S\),
\[
 s\mathrel{\mathcal J}sx\ \Longrightarrow\ s\mathrel{\mathcal R}sx,
 \qquad
 s\mathrel{\mathcal J}xs\ \Longrightarrow\ s\mathrel{\mathcal L}xs.
\]

**Proof.** The monoid \(U\) remains a definably compact Hausdorff definable space with continuous multiplication. Indeed, when a new point is needed, take the definable disjoint union with an isolated singleton. The multiplication is continuous on each of the four clopen pieces of the product. A definable curve lies eventually in one summand at either end, since its inverse image of a summand is a definable subset of the ordered line.

Fix \(s,x\), and assume \(s=a(sx)b\). The right ideal \(xU\) is a continuous definable image of \(U\), so it is definably compact and closed in \(U\) [1, Lemma 2.6]. In the monoid \(U\times U^{\mathrm{op}}\), consider
\[
 T=\{(u,v): u s v=s,\ v\in xU\}.
\]
It contains \((a,xb)\). It is closed and definable: the sandwich map \((u,v)\mapsto usv\) is continuous and \(\{s\}\) is closed. The product monoid is definably compact by the same lemma, so \(T\) is definably compact with its induced atlas.

The reverse multiplication in the second coordinate is essential. For \((u,v),(u',v')\in T\), their product is \((uu',v'v)\); its second coordinate belongs to \(xU\) because \(v'\in xU\), and
\[
 (uu')s(v'v)=u(u'sv')v=usv=s.
\]
Thus \(T\) is itself a nonempty definably compact definable semigroup. By the idempotent theorem [1, Theorem 3.1] it contains \((e,f)\) with \(e^2=e\) and \(f^2=f\). From \(esf=s\) we obtain
\[
 sf=(esf)f=esf^2=esf=s.
\]
As \(f\in xU\), write \(f=xk\). Then \(s=sxk\), whence \(sU\subseteq sxU\). The opposite inclusion follows from associativity. This proves right stability.

The opposite semigroup has unchanged topology and definable compactness; its multiplication is continuous by interchanging the two factors. Its two-sided ideals agree with those of \(S\), while its principal right ideals are the principal left ideals of \(S\). Right stability there therefore gives left stability here. ∎

The compact Hausdorff case belongs to the classical theory of Koch and Wallace [2] (note that East and Higgins [4] distinguish the older nonunital ideal formulation of [2] from the modern unitized criterion answered here, which coincide in monoids). In the compact setting, Rhodes and Steinberg [3, Proposition 3.1.10] obtain the same final idempotent absorption $sf = s$ via closures of positive powers and synchronized subnets. Our contribution here is to replace that non-definable power-closure/subnet step with the definable closed witness subsemigroup $T \subseteq U \times U^{\mathrm{op}}$, allowing [1, Theorem 3.1] to apply directly without identifying definable compactness with topological compactness, without a definable sequence of powers, and without a descending chain condition, definable choice, saturation, or a field operation.

## References

1. E. Magalhães, *On definably compact semigroups in o-minimal structures*, Annals of Pure and Applied Logic **178** (2027), no. 2, article 103838. [Published article](https://doi.org/10.1016/j.apal.2026.103838); [revised preprint](https://arxiv.org/abs/2507.19162v2), Lemma 2.6, Theorem 3.1 and Question 4.12.
2. R. J. Koch and A. D. Wallace, *Stability in semigroups*, Duke Mathematical Journal **24** (1957), no. 2. [Published article](https://doi.org/10.1215/S0012-7094-57-02425-0).
3. J. Rhodes and B. Steinberg, *The $q$-theory of Finite Semigroups*, Springer Monographs in Mathematics, Springer, 2009, Section 3.1, Proposition 3.1.10, p. 130. [DOI](https://doi.org/10.1007/b104443).
4. J. East and P. M. Higgins, *Green's relations and stability for subsemigroups*, Semigroup Forum **101** (2020), 77–86; [arXiv:1906.02313](https://arxiv.org/abs/1906.02313).
