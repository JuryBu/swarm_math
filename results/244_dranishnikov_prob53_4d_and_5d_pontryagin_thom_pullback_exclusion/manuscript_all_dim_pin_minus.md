# Principal versus reflection circle bundles over non-spin bases and strong inessentiality

**Abstract.** A closed spin manifold which is the total space of an oriented (principal $S^1$-) circle bundle over a non-spin manifold cannot be a Bolotov manifold: for every dimension and every fundamental group, when projection induces an isomorphism on $\pi_1$, the associated disk bundle gives a spin nullbordism over the base for *every* spin structure on the total space (combining classical disk-bundle filling of Kreck–Stolz and the spin-structure extension bijection and arbitrary-target vanishing of Nitsche), killing the fundamental class over the $(n-1)$-skeleton where Dranishnikov's $KO$-compression criterion applies. Low dimensions $n\le 4$ are excluded vacuously because $v_2=0$ on closed bases of dimension $\le 3$. If fiber-reversing $O(2)$-monodromy is permitted, the obstruction on the base changes to $v_2=w_2+w_1^2$, and the existence answer flips to **yes**: we construct a closed orientable spin five-dimensional Bolotov manifold over the nonorientable $\mathrm{Pin}^-$ four-manifold $(S^2\times S^2)\#(K\times T^2)$ by adapting Bolotov's sphere-valued Thom-space $Sq^2$ obstruction to orientation-reversing monodromy. This establishes exact sharpness among classes of bases; we also rule out a hypothetical basewise converse (not claimed by Dranishnikov).

## 1. The question and the structure group

All manifolds are smooth, connected, and closed unless a boundary is specified. Write \(d=\dim N\), \(n=d+1=\dim M\); coefficients in ordinary cohomology are \(\mathbb F_2\) unless specified. For a CW model \(B\Gamma=K(\Gamma,1)\), write \(B^{(j)}\) for its \(j\)-skeleton. A manifold \(M^n\) is *inessential*, respectively *strongly inessential*, if a classifying map for its universal cover can be homotoped into \(B^{(n-1)}\), respectively \(B^{(n-2)}\). For a circle bundle inducing an isomorphism on fundamental groups, inessentiality is automatic: the classifying map of its base has a cellular model landing in \(B^{(d)}\).

Dranishnikov [D, §4, p. 16] calls such a total space *Bolotov* if it is inessential but not strongly inessential. Question 5.3 [D, p. 21] asks for a spin example over a non-spin base. Section 4 says “circle bundle”; the discussion immediately after the question uses an untwisted integral Euler class and an oriented \(\mathrm{Spin}^c\) base. These conventions matter. An oriented smooth circle bundle reduces to rotations (choose fiber metrics and parametrize by normalized arc length) and is the unit circle bundle of a complex line. A general metric circle bundle is \(S(\xi)\) for a real two-plane bundle, with structure group \(O(2)\) and reflection allowed. We keep the principal/reflection distinction explicit throughout and answer both readings.

**Theorem 1 (Principal / oriented setting).** Suppose \(p:M^n\to N^{n-1}\) is an oriented (principal \(S^1\)-) circle bundle, \(M\) is spin, \(N\) is not spin, and \(p_\#:\pi_1M\to\pi_1N\) is an isomorphism. Then \(n\ge5\) (dimensions \(n\le 4\) being vacuous) and \(M\) is strongly inessential. Thus the answer to Question 5.3 in its oriented/principal setting is no in every dimension and for every fundamental group.

**Theorem 2 (General \(O(2)\)-circle bundles with reflection).** Suppose \(p:S(\xi)=M^n\to N^{n-1}\) is an \(O(2)\)-circle bundle with \(M\) spin and \(p_\#\) an isomorphism. If \(v_2(N):=w_2(TN)+w_1(TN)^2\ne0\), then \(n\ge5\) (again vacuously for \(n\le 4\)) and \(M\) is strongly inessential. Consequently a non-spin base of a spin Bolotov example in the \(O(2)\) category must be nonorientable and \(\mathrm{Pin}^-\). Such examples exist: one has orientable spin total space over the nonorientable \(\mathrm{Pin}^-\) base
\[
 N=(S^2\times S^2)\#(K\times T^2),\qquad
 \pi_1M=\pi_1K\times\mathbb Z^2,
\]
where \(K\) is the Klein bottle. Moreover, a hypothetical basewise converse (not claimed in [D]) is false: not every nonorientable \(\mathrm{Pin}^-\) base admits an example, even among bases supporting a spin \(O(2)\)-circle bundle with \(p_\#\) an isomorphism.

**Prior-art attribution and scope.** The characteristic disk-bundle filling calculation \(w_2(TD(\xi))=r^*(w_2(TN)+e_2)\) is classical, going back to Kreck–Stolz [KS, §§3–4] (see also Botvinnik–Rosenberg [BR, Lemma 3.16] for the \(\mathrm{Spin}^c\) transfer setting). In the principal \(\pi_1\)-isomorphism setting, Nitsche [N, Lemma 4.2.2, Cor. 4.3.2, §4.4] already used this disk filling over classifying spaces, proved the \(H^1\)-torsor restriction bijection covering *all* boundary spin structures, and observed nullbordism over arbitrary targets of base maps (including the base itself). We make no claim of originality for these filling or extension mechanisms; our principal result applies this bordism directly to the low-skeleton target \(B\Gamma^{(n-1)}\) and Dranishnikov's compression criterion [D, Lemma 5.4]. For the positive example we adapt the sphere-valued mapping-cone / Thom-space \(Sq^2\) obstruction of Bolotov [B, Thm. 2.1] and [D, Lemma 4.2] to orientation-reversing \(O(2)\)-monodromy, where the reflection term \(w_1(\xi)\,Sq^1 x\) is genuinely nontrivial in the Cartan formula and must be verified to cancel in top degree. The nonorientable example is not an example in the oriented \(\mathrm{Spin}^c\) setting, and no scalar curvature or numerical macroscopic-dimension conclusion is asserted.

## 2. The filling and the skeleton

Put \(E=D(\xi)\), let \(r:E\to N\) denote projection, \(i:M\hookrightarrow E\) the boundary, and \(e_2=w_2(\xi)\). The vertical tangent sequence of the vector bundle splits after a choice of horizontal distribution. Restriction to the disk bundle and use of the outward radial normal give (cf. [KS, §§3–4])
\[
 TE\simeq r^*(TN\oplus\xi),\qquad TM\oplus\mathbf1\simeq p^*(TN\oplus\xi).
\tag{1}
\]
The disk fibers contract, so \(r\) is a homotopy equivalence. The mod-two Thom class \(U\in H^2(E,M)\) exists without choosing orientations of the fibers. The map from relative to absolute cohomology followed by pullback to the zero section sends \(xU\) to \(xe_2\). Here \(xU\) abbreviates \(r^*x\smile U\). The long exact sequence of \((E,M)\), in degree two, therefore gives
\[
 \ker(p^*:H^2(N)\to H^2(M))=\mathrm{im}\big(H^0(N)\xrightarrow{\cdot e_2}H^2(N)\big)
 =\{0,e_2\}.
\tag{2}
\]
The same proof works with orientation-reversing monodromy because mod-two orientation coefficients are constant. In fact \(e_2\ne0\) under the fundamental-group hypothesis: exactness of the homotopy sequence gives a based sphere mapping to a generator under \(\partial:\pi_2N\to\pi_1(S^1)\). Pullback to this sphere trivializes the orientation local system and has Euler number \(\pm1\), so evaluates nontrivially modulo two. The twisted integral Euler class of a general \(\xi\) need never be treated as untwisted on \(N\).

Write \(a=w_1(TN)\). The isomorphism on fundamental groups induces an isomorphism on \(H^1(-;\mathbb F_2)=\mathrm{Hom}(\pi_1(-),\mathbb F_2)\). Orientability of \(M\) and (1) give \(w_1(\xi)=a\). In particular \(TE\) is oriented. By the Whitney formula,
\[
 b:=w_2(TN\oplus\xi)=w_2(TN)+a^2+e_2=v_2(N)+e_2 .
\tag{3}
\]
Since \(M\) is spin, (1) and (2) imply \(b\in\{0,e_2\}\). If \(v_2(N)\ne0\) then \(b\ne e_2\), hence \(b=0\). Equivalently \(v_2(N)=e_2\) and \(E\) is spin. In the other case \(v_2(N)=0\), so \(b=e_2\ne0\) and this particular disk bundle is not spin. Failure of this disk to be spin does *not* by itself prove noncompression.

For any closed \(d\)-manifold the Wu class \(v_2=w_2+w_1^2\) is characterized by pairing with \(Sq^2:H^{d-2}\to H^d\). For \(d\le3\) this operation vanishes by instability (or its domain is zero), so mod-two duality forces \(v_2=0\) (including for nonorientable bases). Thus \(v_2(N)\ne0\) forces \(n=d+1\ge5\); the low-dimensional exclusions in Theorems 1–2 hold vacuously by empty hypotheses, not by extending any stable-range compression lemma to dimension four. In the principal case \(w_1(\xi)=0\), so \(N\) is orientable and non-spin means \(w_2(TN)\ne0\). Here (3) gives \(w_2(TN)=e_2=\rho_2c_1(\xi)\), recovering the classical calculation of [KS, §§3–4] and confirming that the integral lift used in [D] exists.

Fix any spin structure \(s\) on \(M\) and orient \(E\) compatibly with the induced boundary orientation. When \(b=0\), choose an initial spin structure on \(E\). As established in the principal setting by Nitsche [N, Cor. 4.3.2] (using the same \(H^1\)-torsor argument, which carries over unchanged to \(O(2)\)-bundles since \(TE\) is oriented), boundary restriction on spin-structure isomorphism classes inducing the fixed orientation is affine with linear part
\[
 i^*:H^1(E)\longrightarrow H^1(M).
\]
This map is an isomorphism because \(p=ri\), \(r\) is a homotopy equivalence, and \(p_\#\) is an isomorphism. Hence *every* spin structure \(s\) on \(M\) is the boundary restriction of a unique isomorphism class of spin structures on \(E\), so \((E,r)\) bounds \((M,s,p)\) *over \(N\)* (matching the arbitrary-target observation of [N, §4.4]). By naturality of the Atiyah–Bott–Shapiro orientation and its periodization,
\[
 [M,s,p]=0\text{ in }\Omega_n^{\mathrm{Spin}}(N),\qquad
 p_*[M,s]_{ko}=0\text{ in }ko_n(N),\qquad p_*[M,s]_{KO}=0\text{ in }KO_n(N).
\tag{4}
\]

Identify \(\Gamma=\pi_1N=\pi_1M\) via \(p_\#\). Choose a cellular classifying map \(g:N\to B^{(n-1)}\) (possible since \(\dim N=n-1\)), and set \(u=gp:M\to B^{(n-1)}\). Because \(gr\) extends \(gp\) across \(E\), (4) implies \(u_*[M,s]_{KO}=0\) directly **in \(KO_n(B^{(n-1)})\)** (the \((n-1)\)-skeleton, not merely after inclusion into \(B\Gamma\)). Now [D, Lemma 5.4, p. 22] applies directly as stated: for a closed spin inessential \(n\)-manifold with \(n>4\), vanishing of the periodic class in \(KO_n(B^{(n-1)})\) implies strong inessentiality. This already completes the proof of Theorem 1 and the exclusion part of Theorem 2.

*Remark on the connective route [DH, Lemma 3.1].* One may also verify the hypotheses of [DH, Lemma 3.1, p. 7], which uses vanishing of the **connective** class in \(ko_n(B^{(n)})\) (or \(ko_n(B^{(n)}/B^{(n-2)})\)) for a cellular classifying map normalized as a pair map \((M,M^{(n-1)})\to(B^{(n-1)},B^{(n-2)})\) ([DH, Prop. 2.12]; cf. [D21, Lemma 4.3]). Ordinary cellular approximation inside \(B^{(n)}\) preserves the zero class in \(ko_n(B^{(n)})\) obtained by pushing (4) along \(N\to B^{(n-1)}\hookrightarrow B^{(n)}\), whereas achieving the stricter normalized pair map without leaving the fixed target \(B^{(n-1)}\) follows from the vanishing of \(p^*:H^{d}(N;\mathcal L)\to H^{d}(M;p^*\mathcal L)\) for every local coefficient system \(\mathcal L\) (the twisted Gysin sequence precedes \(p^*\) by cap product with the twisted Euler class, which is surjective onto \(H_0(N;\mathcal L\otimes o_N)\) via the Euler-number-\(\pm1\) spherical cycle), allowing \(p|_{M^{(d)}}\) to deform inside \(N\) into \(N^{(d-1)}\) and extending via homotopy extension. Neither [D, Lemma 5.4] nor [DH, Lemma 3.1] requires a finite \(B\Gamma\), a right-angled Artin group, PSC, or a Novikov assumption; their distinction from full-\(B\Gamma\) vanishing is noted in [DH, Remark 3.2 and Question 3.3]. For comparison, [D, §5.1, Props. 5.7, 5.10 and Cor. 5.11, pp. 22–25] treats the Hopf pullback over \(\mathbb{CP}^m\#W\) for even \(m\) by a relative extension, without the general filling argument.

## 3. A nonprincipal \(O(2)\) example with fiber reflection

Let \(X=S^2\times S^2\), \(W=K\times T^2\), and remove a small open ball from each in forming \(N=X\#W\); call the resulting pieces \(X_0,W_0\). Let \(A,B\in H^2(X)\) be the two sphere generators, with \(A\) from the first factor. We use the same names for their classes on \(N\). In degrees 1 and 2 the restrictions to the punctured summands identify cohomology with the direct sum; in degree four the two mod-two top classes are identified via the connected-sum pinch pullbacks. Products of positive-degree classes supported in different summands vanish. These statements follow by excision and Mayer–Vietoris along \(S^3\).

In a crosscap basis \(a_1,a_2\) of \(H^1(K)\), \(a_1^2=a_2^2=[K]^*\) and \(a_1a_2=0\), by the mod-two intersection form. The orientation character is \(a=a_1+a_2\); \(a^2=0\). The Euler characteristic of \(K\) is zero, so \(w_2(TK)=0\). Since \(T^2\) is parallelizable and \(X\) is spin, restriction to the pieces shows \(w_1(TN)=a\ne0\), \(w_2(TN)=0\) and \(v_2(N)=0\). Thus \(N\) is nonorientable and \(\mathrm{Pin}^-\), and not spin.

On \(X_0\) take the complex line obtained by pulling back a Hopf line of Chern number one from the first sphere. On \(W_0\) take \(\mathbf1\oplus\det TW\). Both plane bundles are trivial on collars of the gluing sphere, since they extend over the excised balls. Glue in fixed orthonormal trivializations to obtain a real two-plane bundle \(\xi\); the restricted classes determine \(w_1(\xi)=a\) and \(w_2(\xi)=A\) (in particular, \(w_2(\xi)=A\ne0=w_2(TN)\)). Loops on \(W_0\) on which \(a\) evaluates nontrivially reverse fiber orientation. Equations (1)–(3) give \(w_1(TM)=w_2(TM)=0\), because \(p^*A=0\). Thus \(M=S(\xi)\) is a closed connected **orientable spin** five-manifold. Take a first-factor sphere \(S^2\times\{y\}\) missing the excised ball. Its unit-circle bundle is the Hopf fibration, so the connecting homomorphism on this sphere takes a generator to \(\pm1\). By naturality \(\partial:\pi_2N\to\pi_1(S^1)\) is onto irrespective of the action of \(\pi_1N\) on the fiber. The exact sequence gives \(p_\#\) an isomorphism. By van Kampen the pinch \(q:N\to W\) induces an isomorphism on \(\pi_1\); \(W\) is aspherical, so \(u=qp\) classifies the universal cover. It lands in a four-dimensional model, proving inessentiality.

### The sphere-valued Thom obstruction

Take the product CW structure of \(K\) and \(T^2\) with a single two-cell in each factor. The quotient \(W/W^{(3)}\) is \(S^4\), since there is one four-cell, regardless of orientability. For its collapse \(c:W\to S^4\) and the generator \(\eta\in H^4(S^4;\mathbb F_2)\), \(c^*\eta\) pairs to one with the mod-two fundamental class, because the cellular top cycle has the unique top cell with coefficient one. The pinch \(q\) has mod-two degree one, as seen by taking a regular value in the interior of \(W_0\). Thus \(f=cq\) has \(f^*\eta=[N]^*\ne0\); this is a mod-two class statement, not an integer-degree assertion.

Following Bolotov's sphere-valued mapping-cone argument [B, Thm. 2.1] (adapted here from the oriented principal case to fiber-reversing monodromy), suppose \(fp\) were nullhomotopic. The compact radial mapping cylinder of \(p:S(\xi)\to N\) identifies with \(D(\xi)\) with free end \(M\), so the mapping cone \(C_p\) identifies with \(E/M=\mathrm{Th}(\xi)\), with \(N\) as zero section in the quotient. A chosen nullhomotopy produces a genuine sphere-valued extension \(F:C_p\to S^4\) of \(f\). Its mod-two pullback \(\alpha=F^*\eta\in H^4(E,M;\mathbb F_2)\) must satisfy
\[
 j^*\alpha=[N]^*,\qquad Sq^2\alpha=F^*(Sq^2\eta)=0,\qquad j:N\to C_p,
\tag{5}
\]
by naturality and \(H^6(S^4;\mathbb F_2)=0\) (as in [B, Thm. 2.1]). No Postnikov lifting criterion or integral Thom isomorphism for an unoriented bundle is needed; we rule out **all** mod-two candidates \(\alpha\), whether integrally liftable or not.

By the mod-two Thom isomorphism \(\alpha=xU\) for a unique \(x\in H^2(N)\), and restriction \(j^*\) gives \(xA=[N]^*\). The full three-term Cartan and Thom formulas give
\[
 Sq^2(xU)=\big(Sq^2x+w_1(\xi)\,Sq^1x+xA\big)U=\big(Sq^2x+a\,Sq^1x+xA\big)U. \tag{6}
\]
There are two separate Wu arguments in top degree \(H^4(N)=\mathbb F_2\). First \(Sq^2x=v_2(N)x=0\). Second, \(y=Sq^1x\) has degree three and \(w_1(\xi)=a=v_1(N)\), so \(a\,y=Sq^1y=Sq^1Sq^1x=0\) by the top-degree Wu formula and the Adem relation. Crucially, we have *not* set \(Sq^1U=aU\) or \(Sq^1x\) individually to zero (indeed \(Sq^1(a_1t)=kt\ne0\) and \(Sq^1U\ne0\)); it is the product \(a\,Sq^1x\) in top base degree that vanishes identically. Hence (6) yields \(Sq^2(xU)=[N]^*U\ne0\) by the Thom isomorphism, contradicting (5).

One can count the candidates explicitly. Let \(k=[K]^*\) and let \(t,s\) generate \(H^1(T^2)\). In the ordered basis
\[
 A,B;\quad k,ts;\quad a_1t,a_1s;\quad a_2t,a_2s
\]
the middle-dimensional pairing is the direct sum of four hyperbolic planes: each displayed pair multiplies to the common top class and all other pairings of basis vectors vanish. Thus \(xA=[N]^*\) fixes exactly the coefficient of \(B\); there are \(2^7=128\) candidate mod-two lifts out of 256. Formula (6) rejects all 128 without recourse to a computer.

For invariance under change of classifying map and CW model: any other classifying map \(v:M\to W\) is homotopic to \(hqp\) for a self-homotopy equivalence \(h:W\to W\) (realizing the corresponding automorphism of \(\Gamma\) up to inner automorphism). Since \(h^*\) preserves the unique nonzero class in \(H^4(W;\mathbb F_2)=\mathbb F_2\), the same contradiction applies to \(chq\), so \(v\) cannot compress into \(W^{(3)}\). If a classifying map into another CW model of \(K(\Gamma,1)\) compressed into its 3-skeleton, composing with a cellular homotopy equivalence to \(W\) would compress into \(W^{(3)}\), contradiction. The nonzero mod-two top class lives on **the base** \(N\); its pullback to \(M\) vanishes because \(p^*A=0\).

### Ruling out a basewise converse

The sharpness in Theorem 2 is among classes of bases; a hypothetical basewise converse (which [D] does not claim) fails twice. First, for \(W=K\times T^2\) itself, \(\pi_2 W=0\), so no circle-bundle projection onto \(W\) can induce a \(\pi_1\)-isomorphism. Second, even restricted to nonorientable \(\mathrm{Pin}^-\) bases admitting a \(\pi_1\)-isomorphic spin \(O(2)\)-circle bundle, take \(N'=(S^2\times S^2)\#(K\times S^2)\). The second summand still has \(w_2=0\), \(w_1=a\), and \(a^2=0\). The identical gluing with \(\mathbf1\oplus\det T(K\times S^2)\) gives a spin \(O(2)\)-circle bundle over \(N'\) inducing a \(\pi_1\)-isomorphism via the Hopf sphere. Yet \(\pi_1N'=\pi_1K\) has the two-dimensional classifying space \(K\), so *every* five-manifold with this fundamental group classifies into the 2-skeleton and is strongly inessential. \(\square\)

## References

- [B] Dmitry Bolotov, [*Gromov's macroscopic dimension conjecture*](https://doi.org/10.2140/agt.2006.6.1669), Algebraic & Geometric Topology **6** (2006), no. 4, 1669–1676, DOI: `10.2140/agt.2006.6.1669` (esp. Thm. 2.1).
- [BR] Boris Botvinnik and Jonathan Rosenberg, [*Positive scalar curvature on manifolds with fibered singularities*](https://doi.org/10.1515/crelle-2023-0055), Journal für die reine und angewandte Mathematik **803** (2023), 103–136, DOI: `10.1515/crelle-2023-0055` (`arXiv:1808.06007v6`, 2026, Lemma 3.16, p. 25; unaffected by the `v6` erratum to Theorems 4.3 and 5.1).
- [D] Alexander N. Dranishnikov, [*On manifolds with macroscopically large and small universal covers*](https://arxiv.org/pdf/2612.41366v1), `arXiv:2612.41366v1` (2026), §§4–5.1, pp. 16–25 (Question 5.3, p. 21; Lemma 5.4, p. 22; Propositions 5.7 & 5.10 and Corollary 5.11, pp. 22–25).
- [D21] Alexander N. Dranishnikov, [*Positive scalar curvature and strongly inessential manifolds*](https://arxiv.org/pdf/2105.07528v1), `arXiv:2105.07528v1` (2021), Lemma 4.3, p. 6.
- [DH] Alexander N. Dranishnikov and Satyanath Howladar, [*On Gromov's conjecture for right-angled Artin groups*](https://doi.org/10.1090/conm/812/16266), Contemporary Mathematics **812** (2025), 173–189, DOI: `10.1090/conm/812/16266` (`arXiv:2311.00573v1`, Prop. 2.12 and Lemma 3.1, pp. 6–9).
- [KS] Matthias Kreck and Stephan Stolz, [*Nonconnected moduli spaces of positive sectional curvature metrics*](https://doi.org/10.1090/S0894-0347-1993-1205446-4), Journal of the American Mathematical Society **6** (1993), no. 4, 825–850, DOI: `10.1090/S0894-0347-1993-1205446-4` (esp. §§3–4; [MPIM preprint](https://archive.mpim-bonn.mpg.de/id/eprint/3715/1/preprint_1992_15.pdf)).
- [KT] Robion C. Kirby and Laurence R. Taylor, [*$\mathrm{Pin}$ structures on low-dimensional manifolds*](https://doi.org/10.1017/CBO9780511629341.015), in *Geometry of Low-Dimensional Manifolds, 2* (S. K. Donaldson and C. B. Thomas, eds.), London Math. Soc. Lecture Note Ser. **151**, Cambridge University Press, 1990, pp. 177–242, DOI: `10.1017/CBO9780511629341.015`.
- [MS] John W. Milnor and James D. Stasheff, *Characteristic Classes*, Annals of Mathematics Studies **76**, Princeton University Press, 1974, §§8, 11.
- [N] Martin Nitsche, [*New topological and index theoretical methods to study the geometry of manifolds*](https://d-nb.info/1163806110/34#page=30), Ph.D. dissertation, Georg-August-Universität Göttingen (2018; oral examination 2018-02-06), §§4.1–4.4, esp. Lemma 4.2.2 (pp. 24–25, PDF pp. 27–28), Cor. 4.3.2 (pp. 27–28, PDF pp. 30–31), and §4.4 (p. 32, PDF p. 35).
