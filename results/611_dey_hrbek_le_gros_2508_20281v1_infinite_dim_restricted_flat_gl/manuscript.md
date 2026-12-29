# A residue-field test for direct limits in restricted flat dimension

## Abstract

Over a commutative noetherian ring of unrestricted Krull dimension, every module of large restricted flat dimension zero is a directed colimit of finite modules of that class. This answers Question 2.5 of Dey, Hrbek and Le Gros. The proof uses a different syzygy bound for each cyclic module, then obtains a uniform bound *inside each localization* by residue-field detection. In every dimension, their associated-prime criterion is consequently equivalent to the Govorov–Lazard property in all degrees. We verify the criterion for a class of quotients reversed by extensions with embedded support, including rings of arbitrarily large Cohen–Macaulay defect. We do not establish the criterion for all rings.

## 1. The local bound

Rings below are commutative and noetherian; finite means finitely generated. Write \(d(p)=\operatorname{depth} R_p\), \(k(p)=R_p/pR_p\). The class \(F_n\) consists of modules of large restricted flat dimension at most \(n\): all positive Tor groups in degrees \(>n\) against modules of finite flat dimension vanish. Write \(S_n=F_n\cap\mathrm{mod}\,R\), and \(L_n=\varinjlim S_n\) for its class of directed colimits. For finite modules the large restricted projective and flat dimensions agree [1, Prop. 2.1(2)]. A superscript \(\top\) takes Tor-orthogonals in **all** positive degrees. For an arbitrary module \(M\) over a local ring \((A,\mathfrak m,k)\) we use Ext-depth, \(\operatorname{depth}_A M=\inf\{i\ge0:\operatorname{Ext}^i_A(k,M)\ne0\}\) (with \(\inf\varnothing=+\infty\), as in [4, Def. 2.11]), so in particular \(\operatorname{depth}0=+\infty\).

**Lemma 1.** Let \((A,\mathfrak m,k)\) be local and \(Y\) an arbitrary module. If \(\operatorname{Tor}^A_i(k,Y)=0\) eventually, it vanishes for every \(i>\operatorname{depth} A\).

*Proof.* If all groups vanish, there is nothing to prove. Otherwise let \(a\) be their last nonzero index. Form the Koszul complex \(K\) on a minimal generating list of \(\mathfrak m\), of length \(e\), and let \(b=e-\operatorname{depth} A\). By the Koszul characterization of depth, \(b\) is the last degree of nonzero homology of \(K\). Each \(H_j(K)\) is a finite-dimensional \(k\)-vector space since the generators of \(\mathfrak m\) act null-homotopically. In the homological spectral sequence
\[
 E^2_{u,v}=\operatorname{Tor}^A_u(H_v(K),Y)
 \ \Longrightarrow\ H_{u+v}(K\otimes_A Y)
\]
the term at \((a,b)\) is nonzero. Every incoming differential from page two on has source with first index \(>a\), and every outgoing differential has target with second index \(>b\). Both vanish. This first-quadrant sequence converges, and its abutment vanishes above \(e\), so \(a+b\le e\). No finiteness hypothesis on \(Y\) was used. This bound is also a consequence of [2, Thm. 4.1]. ∎

**Proposition 2.** For every \(n\ge0\), every \(Y\in S_n^\top\), and every prime \(p\), the flat dimension of \(Y_p\) over \(R_p\) is at most \(\dim R_p\).

*Proof.* Fix \(q\in\operatorname{Spec}R\). The finite module \(R/q\) has finite large restricted flat dimension \(t(q)\), even if \(R\) has infinite dimension [1, Prop. 2.1(2),(4); 3, Thm. 1.1]. Choose a degree \(t(q)\) syzygy \(T_q\) in a resolution by finite free modules, using \(R/q\) itself at degree zero. Dimension shifting against every module of finite flat dimension gives \(T_q\in S_0\subseteq S_n\). Dimension shifting against \(Y\) now gives \(\operatorname{Tor}^R_i(R/q,Y)=0\) for \(i>t(q)\). Localizing at \(q\) and applying Lemma 1 gives
\[
 \operatorname{Tor}^{R_q}_i(k(q),Y_q)=0 \qquad (i>d(q)).
\]
Fix \(p\). Its subprimes \(q\subseteq p\) satisfy \(d(q)\le\dim R_p<\infty\). These are exactly the residue fields used by the flat-dimension detection formula over \(R_p\) [2, Eq. (4.1), attributing the formula to Avramov–Foxby, Prop. 5.3.F]. It applies to arbitrary modules without assuming finite flat dimension in advance. Hence \(\operatorname{fd}_{R_p}Y_p\le\dim R_p\). There is no bound on the integers \(t(q)\) as \(q\) varies required in this argument. ∎

**Theorem 3.** \(L_0=F_0\) for every commutative noetherian ring.

*Proof.* By [1, Lemma 2.2, first assertion], \((F_0,F_0^\top)\) is a hereditary Tor-pair whose right side \(F_0^\top\) is the class \(\mathrm{LF}_{<\infty}\) of modules of locally finite flat dimension, with no global dimension hypothesis. Since \(F_0^\top=\mathrm{LF}_{<\infty}\), the initial eligibility hypothesis of [1, Lemma 5.2, first assertion] holds directly, giving a hereditary Tor-pair \((L_0,S_0^\top)\) (its right side is \(S_0^\top\) because Tor commutes with directed colimits). Since \(S_0\subseteq F_0\), that class is contained in \(S_0^\top\). Proposition 2 gives the reverse inclusion. Taking left orthogonals proves equality. ∎

## 2. The precise remaining obstruction

**Theorem 4.** For a commutative noetherian ring of arbitrary Krull dimension, the following are equivalent:

1. \(F_n=L_n\) for every integer \(n\ge0\).
2. For each prime \(p\), some finite \(W\in S_{d(p)}\) has \(p\in\operatorname{Ass}_R W\).

They are also equivalent to the simultaneous finite-lifting conditions of [1, Thm. 5.3(ii)].

*Proof.* The implication from 1 to 2 and the equivalence of 1 with finite lifting are [1, Thm. 5.3], in the directions valid without a dimension bound. Conversely, fix \(n\). Since \((F_n,F_n^\top)\) is a hereditary Tor-pair ([1, Prop. 2.1(3)]) with \(F_n^\top\subseteq F_0^\top=\mathrm{LF}_{<\infty}\), the initial eligibility hypothesis of [1, Lemma 5.2, first assertion] holds noncircularly and yields the hereditary Tor-pair \((L_n,S_n^\top)\); Proposition 2 then shows that its *new* right side \(S_n^\top\) is itself contained in \(\mathrm{LF}_{<\infty}\). The classification [1, Thm. 5.1; 4, Thm. 4.17] now writes \(L_n=C_g\), where \(C_g\) means the modules \(X\) with \(\operatorname{depth}X_p\ge g(p)\) at every prime. In the same classification \(F_n=C_{f_n}\), with \(f_n(p)=\max(0,d(p)-n)\).

For each \(p\) we construct \(V\in S_n\) attaining exactly that depth at \(p\). If \(d(p)\le n\), take the witness \(W\) in 2; its local depth is zero. If \(n=0\), \(R\) itself attains \(d(p)\). In the remaining case put \(h=d(p)-n\), so \(0<h<d(p)\), and set \(V=\Omega^h W\) in a finite-free resolution. Dimension shifting gives \(V\in S_n\). Starting with \(\operatorname{depth} W_p=0\), the depth lemma in each short exact syzygy sequence gives successive depths \(1,\ldots,h\): at each step the depth of the cokernel is strictly less than that of the free middle module. Thus \(g(p)\le f_n(p)\), since \(V\in L_n\). This proves \(F_n=C_{f_n}\subseteq C_g=L_n\); the reverse inclusion follows directly from closure of \(F_n\) under directed colimits of its finite members. ∎

In particular, Theorem 4 removes the dimension restriction on the reverse implication, not the existential condition on \(W\). The finite module \(R/p\) need not be such a witness just because its localization at \(p\) has depth zero.

## 3. Removing an embedded ideal

**Proposition 5.** Let \(I\) be an ideal of \(R\) with \(\operatorname{Supp}_R I\subseteq\operatorname{Ass}_R R\). If \(D=R/I\) satisfies condition 2 of Theorem 4, so does \(R\).

*Proof.* For \(p\in\operatorname{Supp} I\), the module \(R\) itself is a witness: \(p\) is associated and \(d(p)=0\). For \(p\notin\operatorname{Supp} I\), \(I_p=0\); in particular \(I\subseteq p\) and \(R_p=D_{p/I}\). Choose a finite witness \(W\) over \(D\) at \(p/I\), and restrict scalars along \(R\to D\). An element of annihilator \(p/I\) has annihilator \(p\) after restriction. At \(q\notin\operatorname{Supp} I\) the two local rings and local modules agree; the depth difference is at most \(d(p)\). At \(q\in\operatorname{Supp} I\), the ring has depth zero and a nonzero finite module has nonnegative depth (the zero module places no constraint). This accounts for every prime. The large restricted flat depth formula [5, Thm. 2.4(b)] now gives \(W\in S_{d(p)}(R)\). ∎

**Corollary 6.** The implication holds for every finite-length ideal \(I\). In particular if \(D\) is almost Cohen–Macaulay, all \(F_n(R)\) have the Govorov–Lazard property, without a dimension hypothesis on \(D\) or \(R\).

*Proof.* At each prime in the support of a finite-length ideal its localization is a nonzero finite-length submodule of the local ring. Its nonzero socle proves that prime is associated to the ring. For an almost Cohen–Macaulay ring \(D\), the grade of every prime equals its local depth [5, Lemma 3.1]. A \(D\)-regular sequence in the prime of that length gives a quotient of projective dimension at most that length and depth zero at the specified localization. This witness argument of [1, Cor. 5.4] uses no global dimension bound. Apply Proposition 5 and Theorem 4. ∎

For example, take \(D=k[x_1,\ldots,x_d]_{(x_1,\ldots,x_d)}\) and the idealization \(R=D\ltimes k\), where \(k\) is the residue module and its product with itself is zero. The square-zero ideal is supported only at the maximal ideal, where \(R\) has depth zero; the spectrum has dimension \(d\). Thus \(d\ge2\) gives rings outside the almost Cohen–Macaulay class, with unbounded possible defect. For a nonmaximal coordinate prime of height \(h\), the finite module obtained by killing the first \(h\) coordinate variables in \(D\) is an explicit witness when those variables generate that prime. The same variables are zero-divisors in \(R\) when \(h>0\); one must not claim a regular sequence in the original ring.

## 4. An independent artinian question

Question 3.7 of [1] is already answered negatively by Kimura, Mifune, Otake and Takahashi [6, Thm. 5.7]. Take \(A=k[u,v]/(u,v)^2\), \(B=k[s,t]/(s,t)^2\), \(R=A\otimes_k B\). It is a commutative local artinian algebra, with radical layers of dimensions \(1,4,4\); its four-dimensional socle is the space of mixed products, so it is not Gorenstein. The cited theorem says that every finite Gorenstein-projective module is projective but some unrestricted Gorenstein-projective module is not. Its conclusion uses an infinite-rank totally acyclic complex; finite multiplication tables alone do not certify the assertion. This result does not disprove the conditional implication of Question 1.6: over an artinian ring the dimension-range implication already applies at every \(n\ge0\), and at \(n=0\) the example fails its finite-deconstructibility premise.

Neither the finite-deconstructibility half of Question 4.5 nor the unrestricted positive-degree assertions of Questions 4.5 and 5.8 follow here. No claim of bibliographic priority is required for the arguments.

## References

1. S. Dey, M. Hrbek and G. Le Gros, *Govorov–Lazard and finite deconstructibility for Gorenstein and restricted homological dimensions*, [arXiv:2508.20281v1](https://arxiv.org/abs/2508.20281v1).
2. L. W. Christensen, S. B. Iyengar and T. Marley, *Rigidity of Ext and Tor with coefficients in residue fields of a commutative noetherian ring*, [arXiv:1611.03280v2](https://arxiv.org/abs/1611.03280v2).
3. L. L. Avramov, S. B. Iyengar and J. Lipman, *Reflexivity and rigidity for complexes I: Commutative rings*, Algebra & Number Theory 4 (2010), 47–86.
4. D. Herbera, M. Hrbek and G. Le Gros, *Cotorsion pairs and Tor-pairs over commutative noetherian rings*, [arXiv:2411.04514v2](https://arxiv.org/abs/2411.04514v2).
5. L. W. Christensen, H.-B. Foxby and A. Frankild, *Restricted homological dimensions and Cohen–Macaulayness*, Journal of Algebra 251 (2002), 479–502.
6. K. Kimura, Y. Mifune, Y. Otake and R. Takahashi, *On strongly G-regular rings*, [arXiv:2608.08228v1](https://arxiv.org/abs/2608.08228v1).
