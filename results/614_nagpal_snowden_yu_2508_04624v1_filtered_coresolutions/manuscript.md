# Finite filtered coresolutions for generic symmetric modules

## Abstract

Let the infinite symmetric group permute the variables of a polynomial ring over a field, and impose the relations that the \((s+1)\)-st powers of the variables vanish. Every finite-length object in the generic equivariant module category admits a finite coresolution by objects filtered by the modules \(\overline{\mathcal Q}_s(V)\). This answers Question 8.5 of Nagpal, Snowden and Yu affirmatively in every characteristic. The argument constructs epimorphisms with filtered kernels inside the filtered class, then uses them to remove the obstruction to extending a coresolution across a short exact sequence.

## 1. The statement and the direction of the arrows

Write \(G=\bigcup_n\mathfrak S_n\), with \(G(n)\) the pointwise stabilizer of the first \(n\) letters. Representations are smooth: each vector is fixed by some \(G(n)\). Let \(k\) be any field, \(s\ge1\), and
\[
 A=k[x_1,x_2,\ldots]/\mathfrak h_s,\qquad \mathfrak h_s=(x_i^{s+1}:i\ge1).
\]
Write \(\mathcal A\) for the abelian category of smooth equivariant \(A\)-modules and \(T:\mathcal A\to\mathcal B\) for its quotient by torsion. Here a module is torsion if each equivariantly finitely generated submodule has nonzero annihilator in \(A\). The quotient \(\mathcal B\) is the generic category.

Let \(\mathbb V_n\) have basis the ordered injections of \([n]\) into the positive integers. Put \(\mathcal P_{s,n}=A\otimes_k\mathbb V_n\). The quotient \(\mathcal Q_{s,n}\) is obtained by imposing \(x_i e_f=0\) for \(i\in\operatorname{im} f\). For a finite-dimensional \(k[\mathfrak S_n]\)-module \(V\), set \(\mathcal Q_s(V)=(\mathcal Q_{s,n}\otimes V)^{\mathfrak S_n}\), with the symmetric group acting on the labels and on \(V\). An overline denotes application of \(T\). Let \(\mathcal F\) consist of objects in \(\mathcal B\) with a finite filtration whose factors are \(\overline{\mathcal Q}_s(V)\) of this form. Include zero. The class \(\mathcal F\) is closed under extensions by concatenating filtrations.

**Theorem.** For every finite-length \(M\in\mathcal B\) there is an exact sequence
\[
 0\longrightarrow M\longrightarrow F^0\longrightarrow F^1\longrightarrow
 \cdots\longrightarrow F^d\longrightarrow0,\qquad F^i\in\mathcal F .
\]
One may take each \(F^i\) for \(i>0\) to be a finite sum of \(\overline{\mathcal P}_{s,n}\).

This is a *coresolution*, the orientation of the sequence immediately preceding Question 8.5 in [1]. No bound on the injective dimension of \(M\) is asserted. In particular, \(F^0\) need not be injective.

## 2. Relative projectives with filtered kernels

Let \(\mathcal U\) be the class of finite sums of \(\overline{\mathcal P}_{s,n}\). These objects belong to \(\mathcal F\) by [1, Proposition 4.9] and exactness of \(T\).

**Lemma 1.** \(\operatorname{Ext}_{\mathcal B}^i(U,F)=0\) for \(U\in\mathcal U,\ F\in\mathcal F,\ i>0\).

*Proof.* By the long exact sequence it suffices to take \(U=\overline{\mathcal P}_{s,m}\) and \(F=TQ\) with \(Q=\mathcal Q_s(V)\). By [1, Theorem 6.8 and Proposition 7.1], \(Q\) is derived saturated: for the right adjoint \(S\) to \(T\), \(Q\simeq RS(TQ)\). Thus derived adjunction gives
\[
 \operatorname{Ext}^i_{\mathcal B}(T\mathcal P_{s,m},TQ)
 \cong\operatorname{Ext}^i_{\mathcal A}(A\otimes\mathbb V_m,Q)
 \cong\operatorname{Ext}^i_{\operatorname{Rep}(G)}(\mathbb V_m,Q|_G).
\]
For the second isomorphism, forgetting the \(A\)-action is exact and preserves injectives, since its left adjoint \(A\otimes_k-\) is exact.

As a \(G\)-representation, \(Q\) is a direct sum of finite-length induced representations. Indeed, by [1, §4.5] there is one copy of \(V\), transported to a distinguished \(n\)-element subset, for each such subset and each truncated monomial on its complement. Group these summands by the multiplicities of the positive exponents in the complementary monomial. If their counts are \(b_1,\ldots,b_s\), the entire orbit is supported on \(r=n+\sum b_i\) letters. Its representation is induced from \(\mathfrak S_r\times G(r)\), with \(G(r)\) acting trivially and finite fiber
\[
 \operatorname{Ind}_{\mathfrak S_n\times\prod_j\mathfrak S_{b_j}}^{\mathfrak S_r}
       (V\boxtimes\mathbf1).
\]
This description uses no semisimplicity. Each summand is acyclic for \(\operatorname{Hom}_G(\mathbb V_m,-)\) by [1, Proposition 3.7]. In the locally noetherian Grothendieck category \(\operatorname{Rep}(G)\), direct sums of injectives are injective; \(\mathbb V_m\) is of finite length, so its Hom functor commutes with direct sums. Taking the direct sum of injective resolutions proves the claimed vanishing. \(\square\)

**Lemma 2.** For each \(F\in\mathcal F\) there exists a short exact sequence \(0\to K\to U\to F\to0\) with \(K\in\mathcal F\) and \(U\in\mathcal U\).

*Proof.* First take \(F=\overline{\mathcal Q}_s(V)\) in label degree \(n\). Set \(D=k[x_1,\ldots,x_n]/(x_i^{s+1})\), \(\mathfrak m=(x_1,\ldots,x_n)\), \(H=\mathfrak S_n\). Regard \(V\) as a module over the skew group algebra \(D\rtimes H\) by augmentation on \(D\). Choose a finite free epimorphism \((D\rtimes H)^a\to V\). Its kernel \(L\) is finite dimensional. Each layer of its finite \(\mathfrak m\)-adic filtration is an \(H\)-module on which \(\mathfrak m\) acts trivially.

For a \(D\rtimes H\)-module \(W\) apply the exact functor
\[
 G_n(W)=\operatorname{Ind}_{H\times G(n)}^G
       \big(W\otimes_k k[x_i:i>n]/(x_i^{s+1}:i>n)\big)
\]
of [1, §4.5], and then \(T\). The unmarked factor carries the variable action on the complement. The regular crossed-product module is \(D\otimes k[H]\) with diagonal \(H\)-action. Hence \(G_n(D\rtimes H)=\mathcal P_{s,n}\), and \(G_n(W)=\mathcal Q_s(W)\) when \(\mathfrak m W=0\) (since the orderings of each marked \(n\)-set form a free transitive \(H\)-torsor, the unaveraged norm identifies coinvariants and invariants naturally in every characteristic). The filtration of \(L\) therefore gives the desired filtered kernel. Nothing requires the symmetric-group coefficients to be projective.

For an extension \(0\to F'\to F\to F''\to0\), take such epimorphisms to its ends. The map \(U''\to F''\) lifts to \(F\) by Lemma 1, with obstruction in \(\operatorname{Ext}^1(U'',F')\). The resulting epimorphism \(U'\oplus U''\to F\) has kernel an extension of the two filtered kernels, by the snake lemma. Induction on the filtration proves the result. \(\square\)

## 3. Extending one-sided coresolutions

The normalization below is the elementary, dual form of a relative approximation argument (compare [2, Proposition 4]). We give the construction to identify which Ext group must vanish. Throughout this section use ambient Ext in an abelian category with enough injectives. Let \(\mathcal F\) be an additive extension-closed class and \(\mathcal U\subset\mathcal F\) an additive class satisfying the conclusions of Lemmas 1 and 2.

**Lemma 3 (normalization).** If \(X\) has an \(\mathcal F\)-coresolution of length \(d\), it has one of the same length whose strictly positive terms belong to \(\mathcal U\).

*Proof.* Start at the right-hand end. To replace the current term \(F^j\), \(j>0\), choose an epimorphism \(U\to F^j\) with kernel \(K\in\mathcal F\). Replace \(F^{j-1}\) by \(F^{j-1}\times_{F^j}U\), and \(F^j\) by \(U\). The new preceding arrow has components the old arrow and zero; the new following arrow is the old one composed with \(U\to F^j\). Projection to the old complex is termwise surjective with kernel the contractible complex \(K\xrightarrow{1}K\) in degrees \(j-1,j\). The pullback lies in \(\mathcal F\), being an extension of \(F^{j-1}\) by \(K\). Descending to \(j=1\) proves the claim. \(\square\)

**Lemma 4 (extension bound).** If the ends \(X,Z\) of \(0\to X\to Y\to Z\to0\) have \(\mathcal F\)-coresolutions of lengths at most \(d\), so does \(Y\).

*Proof.* Induct on \(d\). For \(d=0\) this is extension closure. Otherwise normalize and pad the end coresolutions by zeros. Write their first inclusions as \(X\to F_X,\ Z\to F_Z\), with respective cokernels \(C_X,C_Z\). Both cokernels have coresolutions of length at most \(d-1\) consisting entirely of \(\mathcal U\)-objects. In particular
\[
 \operatorname{Ext}^i(C_Z,F_X)=0\qquad(i>0).
\]
Indeed, for each short exact piece \(0\to C\to U\to C'\to0\), Lemma 1 identifies \(\operatorname{Ext}^i(C,F_X)\) with \(\operatorname{Ext}^{i+1}(C',F_X)\) for \(i>0\); the last term of the coresolution is in \(\mathcal U\).

Push out the given extension along \(X\to F_X\), obtaining a class in \(\operatorname{Ext}^1(Z,F_X)\). This class lifts along \(Z\hookrightarrow F_Z\) to \(\operatorname{Ext}^1(F_Z,F_X)\), as the obstruction lies in \(\operatorname{Ext}^2(C_Z,F_X)=0\). Represent the lift by \(0\to F_X\to F_Y\to F_Z\to0\). Identifying its pullback with the pushout yields a map from the original short exact sequence to this one, with the specified inclusions on the ends. Hence \(Y\to F_Y\) is monic and its cokernel \(C_Y\) fits into \(0\to C_X\to C_Y\to C_Z\to0\). Now \(F_Y\in\mathcal F\); by induction \(C_Y\) has a coresolution of length at most \(d-1\). Splicing proves the bound. \(\square\)

*Proof of the theorem.* By [1, Theorems 7.2 and 8.2], every simple of \(\mathcal B\) belongs to the image of the exact functor \(\Psi_s:\operatorname{Rep}(G)\to\mathcal B\) and comes from a simple representation. By [1, Proposition 3.8], such a representation admits a finite coresolution by finite-length semi-induced representations. The functor \(\Psi_s\) carries these terms into \(\mathcal F\) ([1, Theorem 5.1(c), §7.2]). Thus every simple has a finite \(\mathcal F\)-coresolution. Take the maximum of the finitely many lengths for the factors of a composition series of \(M\). Repeated applications of Lemma 4 produce the desired coresolution of \(M\) with this bound. Lemma 3 gives the additional assertion. \(\square\)

When \(s=0\), the algebra is \(k\), the torsion category is zero, and [1, Proposition 3.8] already yields a finite semi-induced (filtered) coresolution; moreover, if one also wishes the strictly positive terms to be finite sums of \(\mathbb V_n\), Lemmas 1–3 still apply verbatim at \(s=0\) (with \(D=k\), where a finite free \(k[H]\)-cover of \(V\) has an admissible finite-dimensional \(k[H]\)-kernel). For \(s\ge1\), the nonzero self-extensions in [1, Remark 8.6] explain why one should not attempt to use finite injective dimension: the object with those extensions is itself an admissible degree-zero term. The vanishing in Lemma 1 instead puts the relatively projective object in the *first* variable.

More explicitly, splicing multiplication by \(x_i\) and \(x_i^s\) on the \(i\)-th summand of \(\mathcal P_{s,1}\)—with the terminal map immediately preceding the augmentation \(\mathcal P_{s,1}\to\mathcal Q_{s,1}\) given by multiplication by \(x_i\) (not \(x_i^s\), noting that for \(s>1\) the image of \(x_i^s\) is \((x_i^s)\ne(x_i)\), correcting the printed terminal phase in [1, §4.6])—gives the usual periodic resolution \(\cdots\to\mathcal P_{s,1}\xrightarrow{x_i^s}\mathcal P_{s,1}\xrightarrow{x_i}\mathcal P_{s,1}\to\mathcal Q_{s,1}\to0\); \(T\) preserves exactness. By Lemma 1 its terms are acyclic against the target \(\overline{\mathcal Q}_{s,1}\). Saturation and adjunction identify the Hom space from each term with the \(G(1)\)-invariants of \(\mathcal Q_{s,1}\). The latter space is \(k e_1\): any other basis monomial has an index outside \(\{1\}\), whose orbit under \(G(1)\) is infinite, whereas vectors have finite support in the basis. Both differentials on Hom vanish, since \(x_1e_1=0\). Thus the self-Ext in every nonnegative degree is indeed \(k\), compatibly with the length-zero filtered coresolution of the same object.

## References

[1] R. Nagpal, A. Snowden and T. Yu, *Symmetric modules over the infinite polynomial ring I: nilpotent quotients*, Forum of Mathematics, Sigma **14** (2026), e115, 1–39, [doi:10.1017/fms.2026.10262](https://doi.org/10.1017/fms.2026.10262); [arXiv:2508.04624v1](https://arxiv.org/abs/2508.04624v1).

[2] L. Tan and L. Liu, *Resolution dimension relative to resolving subcategories in extriangulated categories*, Mathematics **9** (2021), 980, [doi:10.3390/math9090980](https://doi.org/10.3390/math9090980).
