# When the homological length of injectives detects finiteness of a group

**Abstract.** Let \(R\ne0\) be a commutative Noetherian ring. The three finiteness principles for group algebras introduced by Biswas and Stergiopoulou hold for \(R\) precisely when \(R\) has finite self-injective dimension. In this case, for every group \(G\), equality of the projective lengths of injectives over \(R\) and \(RG\) detects finiteness, while equality of their flat lengths detects local finiteness. If the self-injective dimension is infinite, both equalities hold for every group. In particular, all three unrestricted assertions fail already over a local ring of order eight. The main step reduces a uniform bound on resolutions of injectives by the length of a regular sequence in a single localization of the coefficient ring.

## Statement

All modules are unital; unspecified modules are left modules. Write
\[
p(B)=\sup_{I\ \mathrm{injective}}\operatorname{pd}_B I,\qquad
f(B)=\sup_{I\ \mathrm{injective}}\operatorname{fd}_B I .
\]
These are respectively \(\mathrm{spli}(B)\) and \(\mathrm{sfli}(B)\). Definition 2.1(d) of [1] takes all injectives, not just those of finite dimension. Definition 3.20 imposes no finiteness on its equality. The suprema are taken in the extended nonnegative integers. Put \(d=\operatorname{id}_R R\).

**Theorem.** For a nonzero commutative Noetherian ring \(R\), \(p(R)=f(R)=d\). If \(d<\infty\), then, for every group \(G\),
\[
\begin{aligned}
p(RG)=d &\quad\Longleftrightarrow\quad G\text{ is finite},\\
f(RG)=d &\quad\Longleftrightarrow\quad G\text{ is locally finite}.
\end{aligned}
\]
If \(d=\infty\), then \(p(RG)=f(RG)=\infty\) for every \(G\).

Consequently the answer to Question 3.25(i) of [1, v1] is **no** for each of its three variants. The answer to (ii) is **yes on the entire class**: a ring satisfying the flat local-finiteness principle must have finite \(d\), and hence satisfies the projective finiteness principle. The answer to (iii) is **yes for all groups** once \(d<\infty\) is imposed; no hierarchy is needed. Without a condition on the coefficient rings, a class of groups works for the projective finiteness conclusion only if it consists of finite groups; for either local-finiteness conclusion only if it consists of locally finite groups. These necessary conditions are sufficient, trivially. If the zero ring is admitted, every group algebra over it is again the zero ring: it fails all three principles, and the implication in (ii) is vacuous for it.

Dembegioti and Talelli treated the integral projective-length test [2]; Kaperonis and Stergiopoulou proved the locally finite to flat-equality direction over arbitrary commutative rings [3, Corollary 6.3]. [1, Proposition 3.21, Corollary 3.23 and Remark 3.24(iv)] already gives the implication chain, \(p(R)=f(R)\) for Noetherian \(R\), both integral tests, and the characterizations with simultaneous equality over all coefficients. We determine which single Noetherian coefficient rings work. Our concern is the converse at a fixed, possibly positive, coefficient length. Equality between two different invariants of the *same* group ring, as in [4], is not equality between the coefficient length and the group-ring length. Ren [6, Proposition 3.4(4)] characterizes finite groups by simultaneous equalities for *every* left Gorenstein regular coefficient ring. The fixed-ring converse above does not follow by interchanging the universal quantifier and the implication. At coefficient length zero the flat criterion is classical: it is the group-ring theorem for rings with flat injectives of Colby [7], reproduced in [8, Proposition 3.4]. We include an elementary fixed-vector proof of the direction needed after descent.

## The coefficient length

For an abelian group \(M\) put \(M^+=\operatorname{Hom}_{\mathbb Z}(M,\mathbb Q/\mathbb Z)\). The module \(R^+\) is an injective cogenerator: by adjunction, maps to it are precisely characters of the underlying abelian group, and these extend across subgroups and separate points. Every injective \(R\)-module therefore splits off a product of copies of \(R^+\).

For every ideal \(J\), resolve \(R/J\) by modules of finite free rank in each degree. Termwise duality and exactness of the character dual give
\[
\operatorname{Tor}_i^R(R/J,R^+)
  \cong \operatorname{Ext}^i_R(R/J,R)^+ .
\]
Tor with this cyclic module commutes with arbitrary products, by the same finite ranks and exactness of products. The flatness test on finitely generated ideals and Baer's criterion, applied after dimension shifting, now give \(f(R)=\operatorname{id}_R R\): vanishing in degree \(n+1\) of the displayed groups for every \(J\) is equivalent to both bounds by \(n\).

We always have \(p(R)\ge f(R)\). Suppose \(d<\infty\). If \(F\) is flat, tensoring the same finite-rank Hom complex with \(F\) gives \(\operatorname{Ext}^i_R(R/J,F)=\operatorname{Ext}^i_R(R/J,R)\otimes_R F\); hence \(\operatorname{id}_R F\le d\). Take a free resolution of an injective \(I\) and write \(K_j\) for its syzygies, with \(K_0=I\). Since \(\operatorname{fd}_R I\le d\), \(K_{d+1}\) is flat. Thus
\[
\operatorname{Ext}^1_R(K_d,K_{d+1})
  \cong\operatorname{Ext}^{d+1}_R(I,K_{d+1})=0 .
\]
The sequence with these syzygies as quotient and submodule splits, so \(K_d\) is projective. This proves the asserted comparison. The finite-flat-dimension splitting argument is classical; compare Enochs and Jenda [5, Proposition 9.1.2].

## Finding the entire depth at one prime

Suppose \(d<\infty\). There exists a maximal ideal \(\mathfrak m\) such that \(R_{\mathfrak m}\) has a regular sequence of length \(d\) in its maximal ideal. We give details to distinguish a sharp localization from an arbitrary one.

For \(d>0\), Baer's criterion and dimension shifting provide \(J\) with \(\operatorname{Ext}^d_R(R/J,R)\ne0\). Localize at a maximal ideal in its support. Ext here commutes with localization by finite-rank free resolutions; the same argument for all ideals gives \(\operatorname{id}_{R_{\mathfrak m}}R_{\mathfrak m}\le d\), hence equality. For \(d=0\) any maximal ideal and the empty sequence suffice.

Here is the needed local argument. Write \(T\) for a nonzero Noetherian local ring with \(q=\operatorname{id}_T T<\infty\), maximal ideal \(\mathfrak n\), and residue field \(k\). If \(q>0\), then \(\operatorname{Ext}^q_T(k,T)\ne0\). Indeed, take a cyclic module detecting \(q\) and a finite prime filtration of it. The long exact sequence implies that some \(T/\mathfrak p\) has nonzero \(E=\operatorname{Ext}^q_T(T/\mathfrak p,T)\). If \(\mathfrak p\ne\mathfrak n\), pick \(a\in\mathfrak n\setminus\mathfrak p\). Applying Ext to multiplication by \(a\) on \(T/\mathfrak p\) shows \(aE=E\), since \(\operatorname{Ext}^{q+1}=0\). This contradicts Nakayama's lemma for the nonzero finite module \(E\).

If no element of \(\mathfrak n\) is regular, the zero-divisor description by associated primes and prime avoidance give \(\mathfrak n\in\operatorname{Ass}(T)\). An embedding \(k\to T\) would then force \(\operatorname{Ext}^q_T(k,T)=0\) by the long exact sequence, since \(q>0\) and \(\operatorname{Ext}^{q+1}=0\). Thus choose regular \(x\in\mathfrak n\). For \(U=T/xT\) and a \(U\)-module \(M\),
\[
\operatorname{Ext}^{j}_U(M,U)\cong \operatorname{Ext}^{j+1}_T(M,T)\qquad(j\ge0).
\]
To see this, apply \(\operatorname{Hom}_T(U,-)\) to an injective resolution of \(T\). Its terms are \(U\)-injective by adjunction, and its only cohomology is \(U\) in degree one by the two-term resolution of \(U\). The first differential is therefore a split injection between injectives. Discard its contractible pair, shift, and apply \(\operatorname{Hom}_U(M,-)\). This proves the formula, including degree zero. It gives \(\operatorname{id}_U U=q-1\), using \(M=k\) for the lower bound. Iterating yields the claimed regular sequence, with nonzero final quotient.

## Removing one unit of length

**Descent lemma.** Let \(x\) be central and a non-zero-divisor in a ring \(B\), and put \(C=B/xB\ne0\). Let \(u=p\) or \(u=f\). For \(n\ge1\), \(u(B)\le n\) implies \(u(C)\le n-1\).

For group algebras the projective bound also follows from Chen [9, Theorem 2.10] together with the supremum-of-\(\mathrm{Gpd}\) formula for group rings of Biswas and Stergiopoulou [10, Theorem 3.1(i)]; compare also Li, Yan, and Zhang [11] for Gorenstein weak global dimension under coherence and Jacobson-radical hypotheses. The following direct proof applies to arbitrary associative rings \(B\) and central non-zero-divisors without coherence, Jacobson-radical hypotheses, or Gorenstein resolutions.

Embed a \(C\)-injective module \(J\), regarded as a \(B\)-module, in a \(B\)-injective \(I\). Its image lies in \(I[x]=\ker(x:I\to I)\); this embedding splits over \(C\), by injectivity of \(J\). Multiplication by \(x\) on \(I\) is surjective, by applying \(\operatorname{Hom}_B(-,I)\) to \(B\xrightarrow{x}B\). Resolve \(I\) over \(B\) in degrees \(0,\ldots,n\) by projectives or flats, respectively. Tensor this resolution on the left by the right \(B\)-module \(C\). The resulting complex \(D_\bullet\) has terms projective or flat over \(C\), and the two-term right resolution of \(C\) gives
\[
H_0(D)=0,\qquad H_1(D)=I[x],\qquad H_j(D)=0\quad(j>1).
\]
In particular \(D_1\to D_0\) is onto. Its kernel is projective in the projective case, because the sequence splits; it is flat in the flat case by the Tor sequence for a surjection between flat modules. Replace \(D_1\) by this kernel and delete \(D_0\): the result, augmented to \(I[x]\), is a resolution of length \(n-1\). For \(n=1\) the kernel itself is \(I[x]\). Passing to the summand \(J\) proves the lemma. No coherence of \(B\), flatness of \(C\), or commutation of localization with products is asserted.

Central localization also gives \(u(S^{-1}B)\le u(B)\). In fact any injective over \(S^{-1}B\) is injective on restriction, by the exact left adjoint \(S^{-1}B\otimes_B-\). Resolve the restricted module and localize its resolution; localization recovers the original module and preserves projectives and flats.

Apply this to \(B=RG\) and \(S=R\setminus\mathfrak m\) with \(\mathfrak m\) found above. A regular sequence in \(T=R_{\mathfrak m}\) stays central and regular in \(TG\), even after each successive quotient, because a group ring is free over its coefficient ring. If \(u(RG)\le d\), repeated descent gives \(u(LG)=0\) for the nonzero coefficient ring \(L=T/(x_1,\ldots,x_d)\). It is not necessary that this quotient be a field.

## Detecting the group at length zero

For any nonzero commutative \(L\), embed its trivial \(LG\)-module \(L\) in an injective \(I\). If \(p(LG)=0\), then \(I\) embeds as a summand in a free \(LG\)-module. An invariant element of that free module has finite support in each regular coordinate and is constant along left \(G\)-orbits. If \(G\) is infinite every such coordinate is zero, contradicting the nonzero image of \(1\).

If \(f(LG)=0\), \(I\) is flat. Restrict to a finitely generated subgroup \(H=\langle h_1,\ldots,h_r\rangle\); flatness persists since \(LG\) is free over \(LH\). If \(H\) were infinite, the right \(LH\)-linear map
\[
LH\longrightarrow (LH)^r,\qquad a\longmapsto ((h_i-1)a)_{i=1}^r
\]
would be injective by the same finite-support argument. Tensoring with the flat left module \(I|_H\) preserves injectivity. Yet the image of \(1\in L\) is a nonzero member of the kernel. This contradiction proves local finiteness. Notice why one may tensor with a *finite* direct sum here; no assertion about flat modules preserving arbitrary products is needed.

## Comparisons in the other direction

For \(H\le G\) one has \(u(RH)\le u(RG)\) for \(u=p,f\). Indeed, coinducing an \(RH\)-injective \(J\) yields an \(RG\)-injective, by adjunction to restriction. On restriction this module contains \(J\) as an \(RH\)-summand: project \(RG\) onto its \(RH\) component by killing the group elements outside \(H\), then use evaluation at \(1\). The projection is an \(RH\)-bimodule map. Restriction along this free extension preserves flat and projective modules. This proves the bound also when values are infinite.

For finite \(G\), induction \(RG\otimes_R M\) and coinduction \(\operatorname{Hom}_R(RG,M)\) agree: the map sends \(a\otimes m\) to \(b\mapsto [1](ba)m\), where \([1]\) extracts the identity coefficient. The group basis and its inverse basis are dual. For an \(RG\)-injective \(I\), its restriction is \(R\)-injective by exact induction; the natural embedding \(I\to\operatorname{Hom}_R(RG,I)\), \(v\mapsto(b\mapsto bv)\), splits over \(RG\). Applying induction to an \(R\)-resolution therefore bounds the corresponding dimension of \(I\) by \(u(R)\). Together with the preceding inequality this proves equality for finite groups.

Finally suppose \(G\) is locally finite. For an \(RG\)-injective \(I\), its restrictions to finite subgroups \(H\) are injective and have flat dimension at most \(f(R)\), by the finite case. As \(H\) varies,
\[
I\cong\varinjlim_H RG\otimes_{RH} I|_H.
\]
The maps are the natural quotient maps between induced modules. Multiplication gives the isomorphism: a finite tensor sum reduces to \(1\otimes v\) at a stage containing the supports of its coefficients. Induction preserves the bound on flat dimension; filtered colimits preserve it because Tor commutes with them. Thus \(f(RG)=f(R)\). These comparisons and the length-zero test prove the theorem.

## An explicit failure in Krull dimension zero

Let \(R=\mathbb F_2[x,y]/(x,y)^2\) and \(G=\mathbb Z\). The module \(I=\operatorname{Hom}_{\mathbb F_2}(R,\mathbb F_2)\) is injective by the exact vector-space dual adjunction. Write \(1^*,x^*,y^*\) for the dual basis. The map \(R^2\to I\) with free generators mapping to \(x^*,y^*\) is onto: \(xx^*=yy^*=1^*\). Its kernel is the three-dimensional residue-field space with basis \((y,0),(0,x),(x,y)\). The first syzygy of the residue field is \((x,y)\cong k^2\). Iterating these free covers yields Betti numbers \(2,3,6,12,\ldots\); every differential after the augmentation has entries in the maximal ideal. Tensoring with \(k\) leaves zero differentials and nonzero Tor in every positive degree. Thus \(f(R)=p(R)=\infty\). Monotonicity gives both equalities with \(RG\), although \(G\) is not locally finite. In particular finite Krull dimension alone cannot replace finite self-injective dimension. Conversely, mere nonregularity need not cause failure: \(\mathbb F_2[x]/(x^2)\) is self-injective by the nondegenerate pairing extracting the coefficient of \(x\) in a product, and the theorem applies.

## References

1. R. Biswas and D.-D. Stergiopoulou, *Gorenstein analogues of a projectivity criterion over group algebras*, [arXiv:2502.00868v1](https://arxiv.org/abs/2502.00868v1), Definition 3.20 and Question 3.25. Published as *Gorenstein analogs of a projectivity criterion over group algebras*, Bull. Lond. Math. Soc. **58** (2026), e70260, [doi:10.1112/blms.70260](https://doi.org/10.1112/blms.70260).
2. F. Dembegioti and O. Talelli, *An integral homological characterization of finite groups*, J. Algebra **319** (2008), 267–271.
3. I. Kaperonis and D.-D. Stergiopoulou, *Finiteness criteria for Gorenstein homological dimension and some invariants of groups*, [arXiv:2311.02768](https://arxiv.org/abs/2311.02768), Lemma 2.10 and Corollary 6.3.
4. X. Zhang and G. Dai, *The silp–spli equality for group rings*, [arXiv:2610.34406v1](https://arxiv.org/abs/2610.34406v1), Theorem 7.3 and Corollary 8.3.
5. E. E. Enochs and O. M. G. Jenda, *Relative Homological Algebra*, de Gruyter, [§9.1](https://doi.org/10.1515/9783110803662.211).
6. W. Ren, *Gorenstein cohomological dimension and stable categories for groups*, [arXiv:2206.09589v5](https://arxiv.org/abs/2206.09589v5), Proposition 3.4.
7. R. R. Colby, *Rings which have flat injective modules*, J. Algebra **35** (1975), 239–252, [doi:10.1016/0021-8693(75)90049-6](https://doi.org/10.1016/0021-8693%2875%2990049-6).
8. G. Garkusha, *FP-injective and weakly quasi-Frobenius rings*, [arXiv:math/9911137v2](https://arxiv.org/abs/math/9911137v2), §3.
9. X.-W. Chen, *Module factorizations*, Forum Math. **38** (2026), no. 6, 1639–1660, [doi:10.1515/forum-2025-0382](https://doi.org/10.1515/forum-2025-0382), [arXiv:2402.11613](https://arxiv.org/abs/2402.11613), Theorem 2.10.
10. R. Biswas and D.-D. Stergiopoulou, *Gorenstein versions of type \(\Phi\) groups and some Gcd-cd, Ghd-hd coincidences*, [arXiv:2510.26746](https://arxiv.org/abs/2510.26746), Theorem 3.1(i).
11. W. Li, L. Yan, and D. Zhang, *Some results on Gorenstein (weak) global dimension of rings*, Comm. Algebra **51** (2023), no. 1, 264–275, [doi:10.1080/00927872.2022.2098307](https://doi.org/10.1080/00927872.2022.2098307).
