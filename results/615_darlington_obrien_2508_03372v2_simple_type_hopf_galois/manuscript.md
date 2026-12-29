# A block-system criterion for the Hopf–Galois correspondence in simple type

## Abstract

For a finite separable extension with a Hopf–Galois structure of nonabelian simple type, we prove that the Hopf–Galois correspondence is surjective if and only if the structure is almost classically Galois. The argument uses the two commuting regular actions of the type group. Surjectivity forces an auxiliary permutation group to be primitive. The description of primitive groups with a regular nonabelian minimal normal subgroup then rules out the only possible diagonal obstruction. Independent exhaustive counts are given in degrees 60 and 168.

## 1. The two regular actions

Let \(T\) be a finite group. On its underlying set put
\[
 L=\lambda(T),\quad R=\rho(T),\qquad
 \lambda(t)x=tx,\quad \rho(t)x=xt^{-1}.
\]
These are mutual centralizers in \(\operatorname{Sym}(T)\): a permutation commuting with all left translations is determined by its value at the identity and is a right translation. The analogous statement for left translations follows by symmetry. The common normalizer of \(L\) and \(R\) is the holomorph. Write \(M\) for a transitive subgroup of this normalizer, and \(D=M_1\) for its stabilizer of the identity. Throughout, the regular group defining the Hopf–Galois structure is **the left copy** \(L\). Thus the almost classical condition for this structure, not merely for the underlying field extension, is \(R\le M\).

For \(m\in M\), let \(a_m,b_m\in\operatorname{Aut}(T)\) denote the automorphisms induced by conjugation on \(L,R\), respectively. If \(u=m(1)\), then
\[
 m(x)=a_m(x)u=u b_m(x),\qquad a_m=\operatorname{inn}(u)b_m.
\]
In particular the subgroups of the regular group normalized by \(M\) are exactly the \(\lambda(H)\) for which \(H\le T\) and \(a_m(H)=H\) for every \(m\in M\). This description does not require \(M\) to be primitive, regular or of any particular isomorphism type.

For an explicit lattice description, put \(X=\operatorname{Aut}(T)\), \(A=a(M)\), and let \(H_i\) run over representatives of the \(X\)-orbits on the subgroup lattice of \(T\). The stable subgroups above the orbit of \(H_i\) are indexed, without duplicates, by
\[
 \{gN_X(H_i)\in X/N_X(H_i):g^{-1}Ag\le N_X(H_i)\};
\]
the subgroup indexed by a coset is \(g(H_i)\). Indeed the stabilizer of that subgroup is \(gN_X(H_i)g^{-1}\). Inclusions are the ordinary inclusions of the resulting subgroups. In particular, \(A\ge\operatorname{Inn}(T)\) leaves only normal subgroups. One cannot assume this last condition for arbitrary transitive \(M\): for \(M=R\), every subgroup is stable.

A block system means an invariant partition, including the two trivial partitions. For a transitive permutation group there is a bijection between its block systems and the subgroups \(D\le U\le M\): the block through 1 is \(U(1)\), and conversely \(U\) is the setwise stabilizer of that block. For a stable \(H\) as above its block system is the orbit partition of \(\lambda(H)\), namely \(\{Hx:x\in T\}\). The corresponding subgroup is \(\{m\in M:m(1)\in H\}\). Both assertions follow by evaluating the action on the block containing the identity. These are the two subgroup lattices in the Greither–Pareigis and Byott descriptions of the correspondence [1,2,3]; the identification of the image with stable subgroups is also the left-ideal statement in [4, Theorem 5.9] (explicitly, under the opposite-law dictionary setting \((X,\star)=(T,\text{op})\) so that the right-regular action \(\rho_\star(t)(x)=t^{-1}x=\lambda(t^{-1})(x)\) of [4] matches our left-regular copy \(L\), their automorphism \(\gamma(m)(x)=m(1)^{-1}\star m(x)=m(x)m(1)^{-1}\) coincides with our \(a_m(x)\) and subgroups of \((T,\star)\) are identical subsets to subgroups of \(T\)). In particular surjectivity is equivalent to every \(M\)-block system being of this form. There is no restriction to normal subgroups or to Galois intermediate fields.

**Lemma 1.** An \(M\)-block system is in the correspondence image if and only if \(R\) preserves its partition.

**Proof.** Every partition into right cosets \(Hx\) is preserved by right translations. Conversely suppose a partition is preserved by \(R\). Its block \(H\) through 1 is a subgroup: writing the action as right multiplication, translation by any element of \(H\) stabilizes the block, and any element stabilizing the block belongs to \(H\). Hence the partition is into the sets \(Hx\). Since \(M\) also preserves it, for every \(m\in M\) one has \(a_m(H)m(1)=m(H)=Hm(1)\), giving \(a_m(H)=H\). ∎

This immediately proves the almost classical implication, in all finite types. It does not identify the two regular copies.

## 2. Simple type

We use the following precise consequence of the finite O’Nan–Scott theorem [5, §2, Case 2(b), last paragraph, pp. 395–396; 6, §1], which relies on the classification of finite simple groups via Schreier's theorem on the solvability of outer automorphism groups. If a finite primitive group has a unique minimal normal subgroup which is nonabelian and regular, that subgroup is a direct product of at least two nonabelian simple factors (twisted wreath type). In particular it cannot be a single nonabelian simple group. This is a statement about **primitive**, not merely transitive or quasiprimitive, actions.

**Lemma 2.** If a finite primitive permutation group \(P\) has a regular normal subgroup \(S\) that is nonabelian simple, then \(C_{\operatorname{Sym}}(S)\le P\), where the centralizer is in the symmetric group of the given set.

**Proof.** The subgroup \(S\) is minimal normal. By the preceding classification consequence it is not the unique minimal normal subgroup. A distinct one, say \(V\), commutes with \(S\) because their commutator lies in their trivial intersection. The orbits of \(V\) form a block system; primitivity and faithfulness force \(V\) to be transitive. The symmetric-group centralizer of a regular group is itself regular, so its transitive subgroup \(V\) is the whole centralizer. ∎

**Theorem.** For nonabelian finite simple \(T\), a Hopf–Galois structure of type \(T\) on a finite separable field extension has bijective correspondence if and only if it is almost classically Galois.

**Proof.** Only necessity remains. Suppose all block systems of \(M\) are realizable, and put \(K=\langle L,M\rangle=LM\). Every \(K\)-block system is an \(M\)-block system, so by Lemma 1 it is preserved by \(R\). It is also preserved by \(L\). A partition preserved by both regular actions comes from a normal subgroup of \(T\): by Lemma 1's coset argument it has the form \(\{Hx\}\), and left multiplication by \(t\) gives \(tH=Ht\). Simplicity now implies that \(K\) is primitive. Since \(L\) is normal and regular in \(K\), Lemma 2 gives \(R\le K\).

Let \(I=\operatorname{Inn}(T)\cong T\), and identify the holomorph with the fibre product
\[
 \{(a,b)\in\operatorname{Aut}(T)^2:aI=bI\}
\]
via the actions on \(L,R\). Indeed \(ab^{-1}=\operatorname{inn}(u)\) determines \(u\) uniquely because \(T\) is centerless, and \(x\mapsto ub(x)\) gives the inverse. In these coordinates \(L=I\times1\) and \(R=1\times I\). This does not assume that the extension of \(I\) by the outer automorphism group splits.

Now \(J=M\cap R\) is normal in \(K\): it is normal in \(M\), and \(L\) centralizes it. If \(J\ne1\), primitivity of \(K\) makes \(J\) transitive, whence \(J=R\), as desired. Assume to the contrary that \(J=1\). The first projection \(p_1\) is then injective on \(M\). Since \(R\le K=LM\), the second projection of \(M\) contains \(I\). Consequently
\[
 S=M\cap(I\times I)
\]
projects onto \(I\) in the second coordinate: the matching outer classes force the first coordinate to be inner whenever the second is inner. The first projection injects \(S\) into \(I\). Thus \(|S|=|I|\), both projections are isomorphisms onto \(I\), and \(S\) is the graph of an automorphism of \(I\). In particular \(S\trianglelefteq M\), and \(p_1(M)\) contains all inner automorphisms of \(T\). The only \(M\)-stable subgroups of \(L\) are therefore the endpoints. By surjectivity, \(M\) itself is primitive. Its nontrivial normal subgroup \(S\) must be transitive. Since \(|S|=|T|\), this action is regular.

Lemma 2 applied to \(M,S\) now gives a nontrivial centralizer of \(S\) in \(M\). On the other hand \(p_1\) embeds this centralizer in \(C_{\operatorname{Aut}(T)}(I)=1\): if an automorphism \(c\) commutes with every \(\operatorname{inn}(t)\), then \(\operatorname{inn}(c(t))=\operatorname{inn}(t)\) for all \(t\), and centerlessness forces \(c=1\). This contradiction excludes \(J=1\). ∎

Thus Conjecture 6.1 of [3] holds for arbitrary finite separable extensions, not just Galois extensions. The primitivity used in the first application of Lemma 2 belongs to \(LM\); primitivity of \(M\) is obtained only later, under the contrary assumption.

## 3. Two finite checks

The following counts are of literal subgroups of the holomorph, not conjugacy classes and not field structures counted with an automorphism weight.

| Type | Order of holomorph | Transitive subgroups | Both properties | Neither | Exactly one |
|---|---:|---:|---:|---:|---:|
| \(A_5\) | 7,200 | 850 | 156 | 694 | 0 |
| \(\mathrm{PSL}_2(7)\) | 56,448 | 2,280 | 413 | 1,867 | 0 |

Here is a reproducible enumeration principle. Write \(X=S_5\) or \(\mathrm{PGL}_2(7)\), respectively, with the usual index-two subgroup \(T\). Represent the holomorph by pairs \((a,b)\in X^2\) with matching classes modulo \(T\), acting by \(x\mapsto axb^{-1}\). Enumerate projection subgroups \(A,B\le X\), normal subgroups \(U\trianglelefteq A,V\trianglelefteq B\) contained in \(T\), and all isomorphisms \(f:A/U\simeq B/V\) compatible with the outer classes. The inverse image of the graph of \(f\) is the subgroup in question. Conversely, its projections and coordinate kernels recover all these data uniquely. Its order is \(|A||B|/[A:U]\), and its stabilizer of 1 consists of \((x,x)\) with \(x\in A\cap B\) and \(f(xU)=xV\); hence orbit–stabilizer tests transitivity exactly. Containment of \(R\) is the separate condition \(V=T\).

To check correspondence independently, for each \(x\in T\) generate the least \(M\)-invariant equivalence relation identifying \(1\) and \(x\). Check if its identity block is a subgroup normalized by \(A\). When it is, the orbit partition of that subgroup has the same identity block and so is the same partition, by transitivity. Every block system is the join of the principal relations for elements of its identity block: transitivity translates pairs with one entry equal to 1 into all pairs. Being preserved by \(R\) is closed under these joins. Thus the test checks every block system, without presuming the theorem.

## References

1. C. Greither and B. Pareigis, *Hopf Galois theory for separable field extensions*, J. Algebra **106** (1987), 239–258.
2. N. P. Byott, *Uniqueness of Hopf Galois structure for separable field extensions*, Comm. Algebra **24** (1996), 3217–3228, Proposition 1.
3. A. Darlington and E. A. O’Brien, *Constructing Hopf-Galois structures and skew bracoids of small degree*, [arXiv:2508.03372v2](https://arxiv.org/abs/2508.03372v2), §§2.2, 3.3 and 6.
4. I. Martin-Lyons and P. J. Truman, *Skew bracoids*, J. Algebra **638** (2024), 751–787, [arXiv:2305.15848](https://arxiv.org/abs/2305.15848), Theorem 5.9.
5. M. W. Liebeck, C. E. Praeger and J. Saxl, *On the O’Nan–Scott theorem for finite primitive permutation groups*, J. Austral. Math. Soc. Ser. A **44** (1988), 389–396, [doi:10.1017/S144678870003216X](https://doi.org/10.1017/S144678870003216X).
6. J. B. Fawcett, *Bases of twisted wreath products*, [arXiv:2102.02190](https://arxiv.org/abs/2102.02190), introduction.
