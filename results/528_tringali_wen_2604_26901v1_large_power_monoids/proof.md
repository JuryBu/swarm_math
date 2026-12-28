# Automorphisms of the large power monoids of the integers

## Abstract

For nonempty subsets of the integers, with addition of sets, the only monoid automorphisms are the identity and negation. The same statement holds if the subsets are required to contain zero. The proof identifies the two half-lines intrinsically and uses a missing sum to recover individual coordinates. The difficult case consists of sets periodic at both ends but not invariant under any nonzero one-sided translation. This proves Tringali and Wen's Conjecture 5.1 [1]. For comparison, we also analyze the setwise stabilizer of the identity-containing submonoid inside the full large power monoid of an arbitrary group: it coincides with the group of augmentations, and a classical automorphism for the cyclic group of order three (also recorded in [13, Example 2.7]) refutes the unrestricted formulation of Conjecture 5.2 in arXiv v1 [1]; it is not a counterexample to the published formulation [1], which additionally requires a trivial unit group and follows affirmatively from prior results [13] (and independently via [14]).

## 1. Two questions

Write \(P(S)\) for the nonempty subsets of a semigroup with setwise multiplication and \(P_1(S)\) for those containing the identity when it exists. We use \(P_0\) in additive notation; \(\mathbb N=\{0,1,\ldots\}\). An *augmentation* acts elementwise by an automorphism of the underlying semigroup; this is the meaning of *inner* in [1], not group-theoretic conjugation. Write \(-X=\{-x:x\in X\}\).

**Theorem A.** For each of \(D=P(\mathbb Z)\) and \(D=P_0(\mathbb Z)\), \(\operatorname{Aut}D=\{\mathrm{id},X\mapsto -X\}\).

**Theorem B.** For every group \(G\), commutative or not, the setwise stabilizer of \(P_1(G)\) in \(\operatorname{Aut} P(G)\) is exactly the group of augmentations. For a cancellative monoid \(H\) with unit group \(U(H)\), an automorphism \(f\in\operatorname{Aut}P(H)\) stabilizes \(P_1(H)\) setwise if and only if \(f(X)\cap U(H)=\gamma[X\cap U(H)]\) for every \(X\in P(H)\), where \(\gamma\) is the induced automorphism of \(U(H)\). In particular, \(P_0(C_3)\) is not characteristic in \(P(C_3)\) via the classical order-three outer automorphism [9, §3; 13, Example 2.7].

Theorem A settles Conjecture 5.1 of Tringali and Wen [1] in both the preprint (`arXiv:2604.26901v1`) and published (*Trans. London Math. Soc.* 13 (2026), e70030) formulations. By contrast, the two versions of Conjecture 5.2 in [1] are inequivalent: in `arXiv:2604.26901v1` (§5, p. 8), Conjecture 5.2 asks whether \(P_1(H)\) is characteristic in \(P(H)\) for every cancellative monoid \(H\), whereas the published version in *Trans. London Math. Soc.* 13 (2026), §5 additionally assumes that \(H\) has **trivial unit group** (\(U(H)=\{1\}\)). Every element of \(C_3\) is a unit, so the \(C_3\) automorphism in Theorem B refutes only the unrestricted arXiv v1 formulation of Conjecture 5.2 and is not a counterexample to the published formulation. Indeed, for a cancellative monoid \(H\) with \(U(H)=\{1\}\), the unit-trace criterion in Theorem B is a restatement of the desired preservation, not a proof of it; instead, as discussed in Section 5, the published formulation follows affirmatively directly from Damele and Loi [13, §2.1, Lemma 2.5] (and also via the conditional preservation criterion of Li and Tringali [14, Corollary 5.3]). We claim no new independent resolution of the published Conjecture 5.2 in either direction.

These questions concern *all* nonempty sets, not just finite ones. For the finitary monoid on the integers see [2] and the earlier split-extension description in [11, Theorem 9, p. 194], discussed in [7]. For the reduced finitary monoid on the nonnegative integers the nontrivial symmetry is reversion [3; 11, Theorem 1, p. 191]; for the reduced finitary monoid on the integers see [4, 8]; for full and reduced finitary power monoids over numerical semigroups see [6] and [7]. Neither finitary theorem lets one take arbitrary unions through an automorphism. For the *full* large power monoid \(P(\mathbb Z)\), Damele and Loi [13, Lemma 2.5, Lemma 3.3] also recognize the two rays and recover identity-containing subsets of an infinite monogenic submonoid under an isomorphism of full power monoids, which together with translations covers one-sided bounded subsets in \(P(\mathbb Z)\); however, [13] does not establish that arbitrary two-sided infinite subsets of \(\mathbb Z\) are fixed, nor does it treat automorphisms of the reduced large power monoid \(P_0(\mathbb Z)\). In our proof of Theorem A we use one previous rigidity result: by [1, Theorem 3.3], \(P_0(\mathbb N)\) has trivial automorphism group.

## 2. Rays and bounded tests

In either \(D\), the idempotents are exactly the additive submonoids of \(\mathbb Z\). Indeed, an idempotent \(I\) is closed under addition. If bounded below, its minimum equals twice its minimum, hence is zero. There is a symmetric argument when it is bounded above. If it has both signs, choose \(p,-q\in I\), with \(p,q>0\). The semigroup they generate contains \(0\) and both \(pq\) and \(-pq\), hence \(pq\mathbb Z\). The image of \(I\) in the finite group modulo \(pq\) is a subsemigroup containing zero and therefore a subgroup. Since \(I+pq\mathbb Z=I\), \(I\) itself is a subgroup. Conversely every submonoid is idempotent. Thus the possibilities are one-sided submonoids and subgroups \(d\mathbb Z\). The identity is \(\{0\}\); the unique absorbing element is \(\mathbb Z\).

For idempotents \(I,J\), \(I+J=J\) is equivalent to \(I\subseteq J\). Their intrinsic inclusion lattice therefore has bottom \(\{0\}\), top \(\mathbb Z\), and meet given by intersection. Its coatoms are \(\mathbb N,-\mathbb N\), and \(p\mathbb Z\) for primes \(p\): every proper one-sided submonoid lies in a ray, every mixed-sign proper one is a proper subgroup, and a submonoid strictly containing a ray is all of \(\mathbb Z\). Among distinct coatoms the sole pair meeting in \(\{0\}\) consists of the two rays. Thus, after composing an automorphism \(f\) with negation if necessary, we may assume it fixes both rays. We call this normalization throughout the proof.

The equation \(X+\mathbb N=\mathbb N\) defines precisely \(P_0(\mathbb N)\), even in the full monoid. Thus \(f\) fixes that submonoid pointwise by [1, Theorem 3.3]; it likewise fixes \(P_0(-\mathbb N)\) by conjugating the restriction on \(P_0(-\mathbb N)\) by sign. In the full monoid the units are the singletons. The fixed sets \(\{0,1\}\) and \(\{0,-1\}\) satisfy \(\{-1\}+\{0,1\}=\{0,-1\}\), forcing \(f(\{-1\})=\{-1\}\). Hence \(f\) commutes with every translation in the full monoid. No such assertion is used in the reduced monoid.

**Lemma 1.** Every member of \(D\) bounded on at least one side is fixed.

*Proof.* In the full monoid this follows by translating the minimum or maximum to zero (overlapping with [13, Lemma 2.5, Lemma 3.3] in the full case). In the reduced case put \(H_n=\{0\}\cup[n,\infty)\) for \(n\ge1\), with integer intervals understood. All \(H_n\) are fixed. The interval \([-j,\infty)=\mathbb N+j\{0,-1\}\) is fixed for every \(j\ge0\), where the multiple denotes repeated sum. If \(a=\min X\), the fixed sum \(X+\mathbb N=[a,\infty)\) forces \(\min f(X)=a\). For \(n\ge1\),
\[
 X+H_n=X\cup[a+n,\infty),\qquad
 X+H_n=X+H_{n+1}\ \Longleftrightarrow\ a+n\in X.
\]
The same equalities for \(f(X)\) give the result. Reflect the argument for a maximum. ∎

The half-line equalizer extends [1, Lemma 3.2] only when there is an endpoint to anchor it. If \(X\) is unbounded below then both sums with \(H_n,H_{n+1}\) are \(\mathbb Z\), whether or not \(n\in X\).

**Lemma 2 (periodic sets with finitely many deletions).** Suppose \(R\) is a nonempty union of residue classes modulo \(d\ge1\), \(F\subset R\) is finite, and \(T=R\setminus F\in D\). Then \(f(T)=T\). In particular every \(K_k=\mathbb Z\setminus\{k\}\) that belongs to \(D\) is fixed.

*Proof.* First suppose \(0\in T\), so \(d\mathbb Z\subset R\). Construct \(U\subset d\mathbb N\), \(V\subset-\mathbb N\) with \(0\in U,V\) and \(U+V=T\). Start with \(U_0=V_0=\{0\}\); enumerate \(T\). At a step with target \(x\), adjoin a large positive multiple \(a\) of \(d\) to \(U_i\) and \(b=x-a\le0\) to \(V_i\). Then \(a+b=x\); the old \(V_i\) have residues in \(R\), so \(a+V_i\subset R\) and \(U_i+b\subset R\). Each old finite cross set avoids \(F\) for all sufficiently large \(a\). Thus all partial sums lie in \(T\). The unions have sum \(T\), and the *two factors* are fixed by Lemma 1; no preservation of infinite unions is inferred. In the full monoid a translate reduces the general case to the anchored case. ∎

## 3. A missing-sum probe

Say that a tail of \(X\) is *eventually periodic* if, outside some bounded interval on that side, membership depends only on the residue modulo some positive integer. The two tails need not have the same residue mask.

Fix any \(X\in D\) and \(k\notin X\), and put
\[
 E=k-X,\qquad C=\mathbb Z\setminus E,\qquad W_t=(E+t)\setminus E .
\]
Here \(0\in C\). For \(B\subset C\), \(k\notin X+B\), and for \(t\ne0\)
\[
 k+t\in X+B\quad\Longleftrightarrow\quad B\cap W_t\ne\varnothing. \tag{1}
\]
In particular, if \(0\in B\subset C\) meets all \(W_t\), then \(X+B=K_k\). If \(B\) is fixed, \(f(X)+B=K_k\), so \(k\notin f(X)\).

**Lemma 3 (one irregular tail).** If either tail of \(X\) is not eventually periodic, then \(f(X)=X\).

*Proof.* Fix any \(k\notin X\) (one exists). Suppose the positive tail of \(E\) is not eventually periodic. Put \(B=C\cap\mathbb N\). If some nonzero \(t\) has \(W_t\cap B=\varnothing\), then at sufficiently large \(n\) one has
\[
 {\bf1}_E(n-t)\le {\bf1}_E(n).
\]
On each progression of step \(|t|\), these zero-one values are eventually monotone, hence eventually constant. This contradicts irregularity of the positive tail. If instead the negative tail is irregular use \(B=C\cap(-\mathbb N)\). In either case (1) gives \(X+B=K_k\) with fixed \(B\). Moreover, \(B\cup\{a\}\) is bounded on one side, contains zero, and is fixed for every \(a\in\mathbb Z\). The equality \(X+(B\cup\{a\})=\mathbb Z\) holds precisely if \(k-a\in X\). Applying \(f\), and using \(f(X)+B=K_k\), identifies this with \(k-a\in f(X)\). Vary \(a\). ∎

**Lemma 4 (one-sided periods).** If \(X+s\subseteq X\) for some nonzero integer \(s\), then \(f(X)=X\).

*Proof.* We may use Lemma 1 unless \(X\) is unbounded in both directions. Treat \(s=p>0\); the argument for \(s<0\) reverses signs. In each residue class modulo \(p\), \(X\) is empty, an upper ray of step \(p\), or the entire class. At least one entire class occurs, since there are finitely many classes and \(X\) is unbounded below. Choose \(Y\subset X\) as follows: in each proper nonempty ray take its least point; in every entire class \(r+p\mathbb Z\) take \(r-pn^2\) for \(n=1,2,\dots\). Also include \(0\) if \(0\in X\). Then \(Y+p\mathbb N=X\). Since there are finitely many residue classes and the selected elements in each class are bounded above, \(Y\) is already bounded above, so Lemma 1 fixes both factors \(Y\) and \(p\mathbb N\) directly (alternatively, the unbounded gaps \(p(2n+1)\) on an entire class also render the negative tail of \(Y\) irregular, so Lemma 3 applies as well). ∎

## 4. Periodicity at both ends

It remains to separate a missing coordinate of a set periodic at both ends without a nonzero one-sided period. In the notation of (1), every \(W_t\) for \(t\ne0\) is nonempty: the contrary would give \(X-t\subseteq X\). The set \(E\) is periodic at both ends. Let the two periodic tail extensions to all integers have common period \(p>0\), and call their residue masks \(P,Q\subseteq\mathbb Z/p\mathbb Z\) on the left and right. Fix \(M>0\) so that the masks are valid at \(b<-M\) and \(b>M\). Put
\[
 L=\{t\in\mathbb Z:P+t=P,\ Q+t=Q\}.
\]
For \(t\notin L\) at least one translated mask has a residue outside its original mask (the masks are finite of equal size before and after translation). Hence \(W_t\) contains an infinite arithmetic half-progression of step \(p\).

A *sparse deletion* below will mean infinitely many points of a single residue class at one end, with successive gaps tending to infinity, and lying beyond any prescribed finite set. Such a deletion from an eventually periodic set occupying that class makes that tail non-eventually-periodic: otherwise the deleted points, as a difference of eventually periodic sets, would themselves be eventually periodic and could not have unbounded gaps on their infinite occupied tail. It does not erase an infinite arithmetic half-progression.

**Lemma 5.** Under the hypotheses of the preceding paragraph on \(E\) and the nonemptiness of the \(W_t\), there exists a fixed \(B\in D\) such that \(0\in B\subset C\) and \(B\) meets every \(W_t\), \(t\ne0\).

*Proof.* If \(P\ne Q\), orient the integer line so that \(Q\setminus P\ne\varnothing\) (the construction can simply be reflected). Choose \(r\in Q\setminus P\). The sufficiently negative part of the \(r\)-class is contained in \(C\). Form \(B\) by a sparse deletion there, deleting only points \(b<-M\) and never deleting two consecutive points of that class (at distance \(p\)). For \(t>0\) in \(L\), no \(b<-M\) belongs to \(W_t\): both \(b,b-t\) are in the left tail where the masks agree under translation by \(t\). Thus the deletion cannot remove its witnesses. For sufficiently negative \(t\in L\), every \(b\equiv r\bmod p\) with
\[
 t+M<b<-M
\]
belongs to \(W_t\): \(b\notin E\) on the left, while \(b-t\in E\) on the right since \(Q-t=Q\). This interval contains two consecutive such points for all sufficiently negative \(t\) (once \(-t-2M>2p\)), so at least one survives. For the finitely many remaining negative \(t\in L\), reserve one witness in each nonempty \(W_t\) before making the deletion. Reserve \(0\) as well. The shifts outside \(L\) have infinite half-progressions of witnesses. Thus \(B\) works and is fixed by Lemma 3. Reflection does not require assuming that \(f\) commutes with negation: the reflected-back probe still has an irregular tail and contains zero.

Suppose now that \(P=Q\), and denote the corresponding periodic subset of integers by \(R\). If \(R\subseteq E\), then \(C=(\mathbb Z\setminus R)\setminus(E\setminus R)\) is a nonempty periodic set with finitely many deletions. Take \(B=C\), fixed by Lemma 2. If \(R=\mathbb Z\), then \(C\) is finite and one can likewise take \(B=C\) by Lemma 1. In the remaining case choose \(h\in R\setminus E\). For every sufficiently large \(|t|\) with \(t\in L\) (specifically \(|t|>M+|h|\)), \(h-t\in E\), since it is in the periodic mask beyond the exceptional interval. Hence the *same* \(h\) witnesses all these \(t\). Reserve \(0,h\) and one witness for each of the finitely many remaining nonzero \(t\in L\). Because \(R\ne\mathbb Z\), \(C\) contains a whole tail in some residue class. Make a sparse deletion there avoiding the reserved finite set. The surviving \(B\) meets the other \(W_t\) by their half-progressions, and is fixed by Lemma 3. This exhausts the cases. ∎

*Proof of Theorem A.* Normalize \(f\) as in Section 2. For arbitrary \(X\), the one-sided, irregular-tail, and one-sided-period cases are settled by Lemmas 1, 3 and 4. All other \(X\) have two eventually periodic tails and all the required witnesses. For each \(k\notin X\), Lemma 5 and (1) give \(k\notin f(X)\); only \(K_k\) belonging to \(D\) is used, since in the reduced monoid \(k\ne0\). Thus \(f(X)\subseteq X\) for **every** \(X\in D\), including \(\mathbb Z\). The inverse is also normalized, so \(f^{-1}(Y)\subseteq Y\) for every \(Y\); substituting \(Y=f(X)\) proves equality. Negation itself is nontrivial in both monoids. ∎

In particular the extra automorphisms of the full finitary power monoid [2] do not extend. A homomorphism from the full large power monoid to a group of translations is already trivial because \(\mathbb Z\) is absorbing. Extending the minimum by zero on sets unbounded below does not define an additive character: combine \(\{1\}\) with \(\mathbb Z\). This obstruction alone does not classify automorphisms, since shifts preserving a particular periodic result may be invisible.

## 5. The identity-containing submonoid and the two versions of Conjecture 5.2

*Proof of Theorem B.* For an arbitrary group \(G\), the units of \(P(G)\) are exactly the singletons: if \(AB=\{1\}\) with \(A,B\ne\varnothing\), fixing either factor element forces the other factor to be a singleton. Thus any \(f\in\operatorname{Aut}P(G)\) induces an automorphism \(\gamma\) of \(G\). If \(f\) stabilizes \(P_1(G)\) setwise, then, for every \(X\in P(G)\) and \(g\in G\),
\[
 g\in X \ \Longleftrightarrow\ 1\in\{g^{-1}\}X
 \ \Longleftrightarrow\ 1\in\{\gamma(g)^{-1}\}f(X)
 \ \Longleftrightarrow\ \gamma(g)\in f(X).
\]
Conversely every augmentation stabilizes \(P_1(G)\). This argument needs neither finiteness nor commutativity. For an arbitrary cancellative monoid \(H\), units in \(P(H)\) are likewise exactly singletons of units \(u\in U(H)\) (indeed \(AB=BA=\{1\}\) implies \(a=a(ba')=(ab)a'=a'\) for \(a,a'\in A, b\in B\)); restricting the same equivalence to \(g\in U(H)\) shows that \(f\) stabilizes \(P_1(H)\) if and only if \(f(X)\cap U(H)=\gamma[X\cap U(H)]\) for every nonempty \(X\subset H\) (the reverse implication uses \(g=1\) and surjectivity of \(f\)). This criterion does not test nonunit coordinates.

Now write \(G=C_3\) additively. Fix all singletons and \(G\), and map each doubleton \(A\) to \(A+1\). This permutation commutes with translation. Two doubletons always sum to \(G\), because a pair of two-element subsets of a three-element set must intersect, applied to \(A\) and \(t-B\). These facts verify preservation of multiplication on every pair of elements. Since \(\{0,1\}\) maps to \(\{1,2\}\), \(P_0(C_3)\) is not preserved. Historically, Byrd, Lloyd, Pedersen, and Stepp [9, §3, p. 31] identified the full automorphism group as \(C_3\rtimes\operatorname{Aut}(C_3)\cong S_3\) (with their tabulated order-three generator mapping \(\{0,1\}\mapsto\{0,2\}\), the inverse of the present shift); Damele and Loi [13, Example 2.7] explicitly record this same doubleton shift together with the full order \(6\) and pointwise-unit kernel of order \(3\); and Theorem B above identifies the setwise stabilizer of \(P_0(C_3)\) as the order-two augmentation subgroup. At orders one and two every finite cancellative monoid is a group and has trivial power-monoid automorphism group, so \(|C_3|=3\) is minimal for the unrestricted arXiv v1 formulation of Conjecture 5.2. ∎

**Distinction between arXiv v1 and published Conjecture 5.2.** As noted in Section 1, the published formulation of [1, Conjecture 5.2] restricts to cancellative monoids \(H\) with **trivial unit group** \(U(H)=\{1\}\), which excludes \(C_3\) and every nontrivial group. Under that hypothesis, \(xy=1\) in \(H\) forces \(yx=1\) by cancellation in \(x(yx)=x\), hence \(x=y=1\); therefore a nonempty subset \(X\subseteq H\) satisfies \(XH=H\) if and only if \(1\in X\). Damele and Loi [13, §2.1] explicitly recognize the reduced submonoid via this equation with the ambient submonoid, and [13, Lemma 2.5] recognizes the ambient submonoid \(H\) itself (so \(\Phi(H)=H\) for every automorphism \(\Phi\) of \(P(H)\)), directly yielding an affirmative answer under the published trivial-unit-group hypothesis. Independently, Li and Tringali [14, Corollary 5.3] provide a valid conditional preservation route under weaker one-directional hypotheses once the ambient monoid is fixed (whereas [14, Remark 5.5] is a conjectural remark rather than a proof of \(\Phi(H)=H\)).

**Corollary (sharp finite abelian boundary for the group stabilizer).** For a finite abelian group \(G\), every automorphism of \(P(G)\) stabilizes \(P_0(G)\) if and only if \(G\) is not isomorphic to \(C_3,C_4,C_5\), or \(C_2\times C_2\).

*Proof.* Since \(P(G)=P_{\rm fin}(G)\) for finite \(G\), Theorem B identifies setwise stabilization of \(P_0(G)\) with the property that every automorphism of \(P_{\rm fin}(G)\) is an augmentation. The three cyclic exceptions \(C_3,C_4,C_5\) (with full automorphism groups \(S_3, D_4, C_2\times C_4\)) are established in [9, §3, p. 31]; the Klein four-group exception \(C_2\times C_2\) (with full automorphism group \(S_4\)) is due to Byrd, Lloyd, Pedersen, and Stepp [12] and restated in [10, pp. 16–17]; and Byrd, Lloyd, and Stepp [10, Theorem 1, p. 20] prove that every finite abelian group of order at least six has only standard automorphisms (the corollary in [10] extends the *finitary* theorem to infinite periodic abelian groups, which does not make the same assertion for their large power monoids). Nor is this list the classification of the *reduced* automorphism groups: in [5] only the Klein four group is exceptional. ∎

## References

1. S. Tringali and K. Wen, *On the automorphisms of the power semigroups of a numerical semigroup*, Trans. London Math. Soc. 13 (2026), e70030, doi:10.1112/tlm3.70030; preprint [arXiv:2604.26901v1](https://arxiv.org/abs/2604.26901v1) (Conjecture 5.2 in §5 of the published article adds the trivial-unit-group hypothesis absent from arXiv v1).
2. S. Tringali and K. Wen, *The Automorphism Group of the Finitary Power Monoid of the Integers under Addition*, [arXiv:2504.12566](https://arxiv.org/abs/2504.12566).
3. S. Tringali and W. Yan, *On power monoids and their automorphisms*, J. Combin. Theory Ser. A 209 (2025), 105961, [arXiv:2312.04439](https://arxiv.org/abs/2312.04439).
4. D. Wong, S. Xu, C. Zhang and Z. Wang, *On automorphism group of the reduced finitary power monoid of the additive group of integers*, [arXiv:2602.19493](https://arxiv.org/abs/2602.19493).
5. B. Rago, *The automorphism group of reduced power monoids of finite abelian groups*, [arXiv:2510.17533](https://arxiv.org/abs/2510.17533).
6. D. Wong, S. Xu, C. Zhang and J. Zhao, *On automorphism groups of power semigroups over numerical semigroups*, [arXiv:2512.12606v2](https://arxiv.org/abs/2512.12606v2); published as *On automorphism groups of numerical power semigroups*, J. Algebra (2026), doi:10.1016/j.jalgebra.2026.07.010 (treats finitary power semigroups).
7. A. Bhowmik and S. Tringali, *On the automorphisms of numerical power monoids*, [arXiv:2607.23301](https://arxiv.org/abs/2607.23301).
8. Y. Peng and G. Deng, *Automorphism of reduced finitary power monoids*, [arXiv:2611.10645](https://arxiv.org/abs/2611.10645).
9. R. D. Byrd, J. T. Lloyd, F. D. Pedersen and J. W. Stepp, *Automorphisms of the semigroup of finite complexes of a periodic locally cyclic group*, Pacific J. Math. 72 (1977), 27–39. [Original article](https://msp.org/pjm/1977/72-1/pjm-v72-n1-p03-s.pdf).
10. R. D. Byrd, J. T. Lloyd and J. W. Stepp, *The automorphism group of the semigroup of finite complexes of a periodic abelian group*, J. Austral. Math. Soc. Ser. A 28 (1979), 15–22, doi:10.1017/S1446788700014889.
11. R. D. Byrd, J. T. Lloyd, F. D. Pedersen and J. W. Stepp, *The automorphism group of some semigroups*, Fund. Math. 124 (1984), 187–195 (Theorem 1, p. 191; Theorem 9, p. 194).
12. R. D. Byrd, J. T. Lloyd, F. D. Pedersen and J. W. Stepp, *Automorphisms of the semigroup of finite complexes of locally finite groups*, J. Reine Angew. Math. 299/300 (1978), 151–160, doi:10.1515/crll.1978.299-300.151.
13. M. Damele and A. Loi, *The Tamura–Shafer Problem for Monoids*, [arXiv:2611.27457v1](https://arxiv.org/abs/2611.27457v1).
14. L. Li and S. Tringali, *On global isomorphisms and a closure property of semigroups*, [arXiv:2510.00772v1](https://arxiv.org/abs/2510.00772v1), Corollary 5.3 and Remark 5.5.
