# Addition of generalized values in the absence of a common pole vector

## Abstract

For two operator-valued generalized Nevanlinna functions, taking the generalized value at a real point need not commute with addition. We prove that it does commute if the two multivalued parts have zero intersection at that point. Neither the values nor their sum are closed by convention. This supplies the missing necessity in Conjecture 4.16 of Luger and Reiffenstein for arbitrary defect. The argument works at embedded eigenvalues: it uses density of an adjoint range in an unobservable subspace, not invertibility on that subspace.

## 1. Statement and conventions

All spaces are complex. A linear relation in \(G\) is a linear subspace of \(G\oplus G\); set \(\operatorname{mul}E=\{y:(0,y)\in E\}\). We use the algebraic, same-input sum
\[
 E+F=\{(x,y_1+y_2):(x,y_1)\in E,\ (x,y_2)\in F\}.
\]
Let \(N(G)\) be the class of bounded-operator-valued functions meromorphic off the real axis, with \(Q(\bar z)=Q(z)^*\), whose Nevanlinna kernel \((Q(z)-Q(w)^*)/(z-\bar w)\) has finitely many negative squares. This means that all finite kernel Gram matrices on the upper half-plane have uniformly bounded negative index. The sum of two such functions again belongs to the class.

**Theorem 1.** Let \(Q_1,Q_2\in N(G)\), where \(G\) is a Hilbert space, and let \(a\in\mathbb R\). Use the generalized values defined below. If
\[
 \operatorname{mul}Q_1(a)\cap\operatorname{mul}Q_2(a)=\{0\},
\]
then, as linear relations,
\[
                  (Q_1+Q_2)(a)=Q_1(a)+Q_2(a).
\]
No invertibility of the functions, closed range, finite defect, isolated spectral point or Laurent expansion at \(a\) is assumed.

Here and below the evaluation on the left is in a *minimal* realization of the sum. The direct sum of minimal realizations of the summands need not be minimal. The distinction is essential.

It is useful to mark the precise boundary with earlier work. For two ordinary Nevanlinna functions [1, Lemma 4.10] and more generally two functions locally of ordinary Nevanlinna type near \(a\) [1, Proposition 5.13], the relation identity \((Q_1+Q_2)(a)=Q_1(a)+Q_2(a)\) is already known without any zero-intersection hypothesis; the constant self-adjoint summand case is [1, Lemma 3.24(i)]. In the extension problem [1, Conjecture 4.16], both sufficiencies of the eigenvalue disjunction are already proved in the paragraph immediately following the conjecture in [1], while the scalar defect-one case is treated in Behrndt and Luger [3, Theorem 4.1(ii)] (see also the Hilbert-space precursor of Hassi noted in [1, §1]). Moreover, the minimal cyclic-quotient realization of a sum of generalized Nevanlinna functions is established in Borogovac [2, §3.3, Theorem 3.2]. What is new here is the pointwise local lifting argument under \(\operatorname{mul}Q_1(a)\cap\operatorname{mul}Q_2(a)=\{0\}\) for arbitrary indefinite summands and arbitrary defect dimension. To see that the locally definite additivity results do not already cover Theorem 1, take \(G=\mathbb C^2\) and \(Q_1(z)=\operatorname{diag}(1/z,0)\), \(Q_2(z)=\operatorname{diag}(0,1/z)\) at \(a=0\): their multivalued parts \(\mathbb C e_1\) and \(\mathbb C e_2\) have zero intersection, yet neither summand is locally of ordinary Nevanlinna type at \(0\) because each residue has the opposite sign.

## 2. Generalized values as equations

We recall the classical Pontryagin realization theorem in the normalization of [1, Proposition 2.7; see also its Section 2.1]. For \(Q\in N(G)\) there are a Pontryagin space \(K\), a self-adjoint linear relation \(A\), a reference point \(s\in\rho(A)\cap\mathbb C^+\), and \(\Gamma:G\to K\) bounded, such that, writing \(R_z=(A-z)^{-1}\) and \(G_z=(I+(z-s)R_z)\Gamma\),
\[
 Q(z)=Q(s)^*+(z-\bar s)\Gamma^+G_z .
\]
A superscript \(+\) denotes the adjoint relative to the indefinite form. In a minimal realization the closed span of the ranges of the \(G_z\) is \(K\). The reference point may be changed to another common regular point by using the corresponding \(G_z\) there. Resolvent sets contain both half-planes except possibly isolated nonreal points, so common nonreal reference points are available. Defect data on their common nonreal domain suffice by continuity and analytic continuation on each half-plane.

For such a minimal realization, generalized evaluation at \(a\) means replacing \(z\) by \(a\) in the formula, using the relation \((A-a)^{-1}\), with no closure. Equivalently define
\[
 B=I+(s-a)R_s,\qquad c=a-\bar s.
\]
Then
\[
 (x,y)\in Q(a)\quad\Longleftrightarrow\quad
   \exists v\in K:\ Bv=\Gamma x,\qquad y=Q(s)^*x+c\Gamma^+v.             \tag{1}
\]
Indeed \(v\in (I+(a-s)(A-a)^{-1})\Gamma x\) means that \(v=\Gamma x+(a-s)u\) and \((u,\Gamma x+au)\in A\). This is equivalent to \(u=R_s v\) and \(Bv=\Gamma x\). The equivalence of this realization definition with the analytic directional-pair definition (including its kernel bound, not just the two boundary limits) is [1, Theorem 3.18]. In particular formula (1) uses actual witnesses, not approximate solutions.

We will use the following consequences for a minimal realization:
\[
 \ker B=\ker(A-a),\qquad
 \operatorname{mul}Q(a)=c\Gamma^+\ker B,\qquad
 \ker B\cap\ker\Gamma^+=\{0\}.                                          \tag{2}
\]
For the first equality use \(R_s e=(a-s)^{-1}e\) on either kernel. The second follows by setting \(x=0\) in (1). For the third, if \(e\in\ker B\), then \(R_{\bar z}e=(a-\bar z)^{-1}e\), hence
\[
 G_z^+e=\frac{a-\bar s}{a-\bar z}\Gamma^+e.
\]
If \(\Gamma^+e=0\), minimality implies that \(e\) is orthogonal to the entire space.

## 3. The sum model and its radical

Choose minimal models at the same \(s\) and take the orthogonal sum of their state spaces and relations. On this possibly nonminimal model write \(K=K_1[+]K_2\), \(A=A_1\oplus A_2\), and \(\Gamma x=(\Gamma_1 x,\Gamma_2 x)\); the operators \(R_z,B,G_z\) will refer to this model. The resulting transfer function is \(Q=Q_1+Q_2\). Put
\[
 L=\overline{\operatorname{span}}\{\operatorname{ran}G_z:z\in\rho(A),\ \operatorname{Im}z\ne0\},
 \qquad M=L^{[\perp]},\qquad D=L\cap M.
\]
The use of both half-planes in this definition is intentional. We need not identify \(K\) with \(L\), nor assume that \(L\) is nondegenerate.

For every \(z\) under consideration \(R_z\) preserves \(L\): for \(w\ne z\) the resolvent identity gives \(R_zG_w=(G_z-G_w)/(z-w)\), and a limit handles \(w=z\). Since \(R_z^+=R_{\bar z}\), both \(M\) and \(D\) are likewise invariant. The form descends to a Pontryagin form on each of \(L/D\) and \(M/D\) in its ordinary Hilbert quotient topology. Here is a useful elementary justification. In a fundamental Hilbert norm write the ambient metric operator as \(J=I-2P_-\), with \(P_-\) of finite rank. On a closed subspace \(V\) its Gram operator is \(I_V-2P_VP_-|_V\). This self-adjoint finite-rank perturbation of the identity has kernel \(V\cap V^{[\perp]}\), and is boundedly invertible on the Hilbert orthogonal complement of that kernel. Apply this to \(V=L,M\); the two kernels are both \(D\) since \(M^{[\perp]}=L\). In particular \(D\) is finite dimensional.

The induced resolvents on \(L/D\), written \(\bar R_z\) (a bar over an operator now denotes passage to the quotient), give the minimal realization of \(Q\), with input \(\bar\Gamma x=\Gamma x+D\). For completeness, the resolvent identity and adjoint symmetry pass to the quotient. The relation
\[
 A_{\min}=\{(\bar R_s h,h+s\bar R_s h):h\in L/D\}
\]
is closed (its graph parameter has bounded inverse given by the second coordinate minus \(s\) times the first). The resolvent identity shows that using \(z\) instead of \(s\) gives the same graph: for \(u=\bar R_z h\) one has \(u=\bar R_s(h+(z-s)u)\), and conversely. Thus its resolvents are \(\bar R_z\); symmetry \(\bar R_s^+=\bar R_{\bar s}\) gives \(A_{\min}^+=A_{\min}\) by taking adjoints of the inverse relation. For \(v\in L\) we have \(\bar\Gamma^+(v+D)=\Gamma^+ v\), since \(\Gamma G\subset L\). Therefore the quotient retains the transfer formula. The images of the generators \(G_zx\) have dense span there, proving minimality. This construction is the cyclic quotient familiar in the theory of sums [2, §3.3, Theorem 3.2]. It applies even when \(D\ne0\).

## 4. Localization of invisibility

**Lemma 2.** In the direct sum model, absence of a common nonzero pole vector is equivalent to \(\ker B\cap M=\{0\}\).

**Proof.** For \(e=(e_1,e_2)\in\ker B\), the displayed defect-field eigenvector identity following (2), which did not use minimality, shows that \(e\in M\) precisely when \(\Gamma_1^+e_1+\Gamma_2^+e_2=0\). Then \(c\Gamma_1^+e_1=-c\Gamma_2^+e_2\) lies in both multivalued parts, and it is zero only when both components vanish by (2) applied separately. Conversely, any common pole vector gives such a pair of eigenvectors, with the sign of the second chosen oppositely. ∎

**Lemma 3.** If \(\ker B\cap M=0\), then \(B^{-1}(L)=L\), where this denotes a preimage, not the application of a bounded inverse. Moreover \(B|_D\) is bijective.

**Proof.** Both \(B\) and \(B^+=I+(\bar s-a)R_{\bar s}\) preserve \(M,L,D\). Their kernels agree: either kernel is \(\ker(A-a)\), since \(a\) is real. Thus both restrictions to the finite-dimensional space \(D\subset M\) are bijective. On \(M/D\) the induced \(B\) is injective: if \(Bm\in D\), choose \(d\in D\) with \(Bd=Bm\). Then \(m-d\in M\cap\ker B=0\). By nondegenerate Pontryagin duality the induced \(B^+\) has dense range on \(M/D\). Indeed the orthogonal annihilator of that range is the kernel of its adjoint, the induced \(B\). Since \(B^+M\) already contains \(D\), this implies \(\overline{B^+M}=M\) in the original topology. Now \(Bv\in L\) gives \([v,B^+m]=[Bv,m]=0\) for all \(m\in M\); by density \(v\in M^{[\perp]}=L\). The reverse inclusion follows from invariance. ∎

**Proof of Theorem 1.** By (1) in each summand, membership in \(Q_1(a)+Q_2(a)\) means precisely that \(Bv=\Gamma x\), \(y=Q(s)^*x+c\Gamma^+v\) hold for some \(v\in K\): its two components are the separate witnesses. Now \(\Gamma x\in L\); Lemmas 2 and 3 force \(v\in L\). The class of \(v\) in \(L/D\) satisfies (1) for the minimal sum. In particular it gives the *same* \(x\) and \(y\).

Conversely, a witness in \(L/D\) has a representative \(w\in L\) with \(Bw-\Gamma x\in D\). Choose \(d\in D\) with \(Bd=Bw-\Gamma x\). Then \(v=w-d\) solves the exact direct sum equation. Since \(\Gamma^+D=0\), its output is unchanged; its two components give the required separate witnesses. ∎

## 5. The extension conjecture

Let \(m\) be the \(Q\)-function of a simple closed symmetric operator and its fixed self-adjoint extension in a Pontryagin space \(\Pi\). Let \(\tau\in N(G)\) with \(m+\tau\) regular (boundedly invertible at some regular point), and let \(\widetilde A\) be the \(\Pi\)-minimal self-adjoint extension with the Krein resolvent formula and parameter \(\tau\) of [1, Theorem 4.1]. That theorem identifies its eigenvalues \(a\in\mathbb R\) by the existence of \((x,y)\ne(0,0)\) with \((x,y)\in m(a)\) and \((x,-y)\in\tau(a)\).

If the multivalued parts intersect nontrivially, the first alternative holds and the criterion is satisfied with \(x=0\). Otherwise a nonzero pair must have \(x\ne0\), and the criterion is equivalent to \((x,0)\in m(a)+\tau(a)\) for some such \(x\). Theorem 1 identifies this last relation with \((m+\tau)(a)\). Together with the sufficiency already noted in [1], this establishes Conjecture 4.16 in full generality. No statement about a common directional function of the two summands is required.

The hypothesis of Theorem 1 cannot simply be deleted: \(Q_1(z)=1-z^{-1}\) and \(Q_2(z)=z^{-1}\) have vertical generalized values at zero, whereas their sum is the identity [1, Example 4.7]. The different statements when the summands share a pole vector are not contradictions to the extension criterion. Nor is absence of a common pole vector at one point a global minimality criterion.

Finally, the density in Lemma 3 cannot in general be replaced by surjectivity. Take two identical scalar functions \(Q_j(z)=\int_{-1}^1(t-z)^{-1}\,dt\), with the multiplication operator in \(L^2[-1,1]\) as state operator and \(\Gamma1=(t-s)^{-1}\). Minimality follows from uniqueness of the Cauchy transform (or by its moments and density of polynomials). The diagonal is cyclic in the sum, and the anti-diagonal is invisible. At \(a=0\) the multiplication operator has no eigenvector, but \(B\) acts on the anti-diagonal by \(t/(t-s)\), whose range is dense and not closed. Tensoring this example with the identity on \(\ell^2\) gives infinite boundary dimension. Direct sums with finite-dimensional indefinite examples preserve finiteness of the negative index. This illustrates why ordinary Laurent jets cannot provide the general proof.

## 6. An independent finite-dimensional check

For finite matrices \(Q_1,Q_2\in N(\mathbb C^d)\) that admit genuine two-sided meromorphic continuations across a full complex neighborhood of \(a\in\mathbb R\) while retaining the standing Schwarz symmetry \(Q_i(\bar z)=Q_i(z)^*\) (so that \(Q_i(t)\) is Hermitian on punctured real neighborhoods of \(a\)), one can see the mechanism without indefinite state spaces. Let \(\Lambda_i(z)\) be the \(d\)-dimensional graph of \(Q_i(z)\) away from the singularity. It extends holomorphically to \(a\) in the Grassmannian: take the \(d\)-minors of the graph frame, clear poles, and divide out their common vanishing order. At least one resulting minor is nonzero at \(a\), giving a holomorphic frame in that chart. Because the two-sided meromorphic continuation respects \(Q_i(\bar z)=Q_i(z)^*\), the limiting plane is isotropic for the boundary form \((y,u)-(x,v)\) on pairs \((x,y),(u,v)\), by restriction to the punctured real axis. Its dimension is \(d\), so it is a self-adjoint relation.

In fact \(\Lambda_i(a)=Q_i(a)\). A directional pair must be in the limiting plane. Conversely, each point of this plane extends to a holomorphic graph section \((f(z),g(z))\). The imaginary part of \((g(z),f(z))\) is \(O(|z-a|)\) by isotropy at the center. Division by \(\operatorname{Im}z\) is bounded on each nontangential cone, giving precisely the kernel condition for a directional function. The same holds for the sum.

On \(\Lambda_1(z)\oplus\Lambda_2(z)\) consider \(T((x,y),(u,v))=x-u\). At the center this maps onto \(G\): the orthogonal complement of its range is the intersection of the multivalued parts, since the limiting relations are self-adjoint. Thus \(T\) has constant full rank locally and its kernel forms a holomorphic rank-\(d\) bundle (solve in an invertible minor). On that bundle the map \(H((x,y),(x,v))=(x,y+v)\) is injective at \(a\) by the same zero-intersection condition. Its image is therefore a holomorphic \(d\)-plane bundle. Away from \(a\) it is the graph of the sum, and at \(a\) it is the relation sum. This proves the finite meromorphic specialization independently. Local Smith–McMillan theory and block Toeplitz algorithms give related ways to compute the individual graph limits; this argument uses transversality of the *two* limits. It cannot by itself treat arbitrary real points of operator-valued functions.

## References

1. A. Luger and J. Reiffenstein, *On eigenvalues of self-adjoint extensions for defect larger than one*, [arXiv:2606.04611v2](https://arxiv.org/abs/2606.04611v2).
2. M. Borogovac, *Reducibility of self-adjoint linear relations and application to generalized Nevanlinna functions*, [arXiv:2010.00725](https://arxiv.org/abs/2010.00725); [Ukrainian Mathematical Journal, 2022](https://umj.imath.kiev.ua/index.php/umj/article/view/6084).
3. J. Behrndt and A. Luger, *An analytic characterization of the eigenvalues of self-adjoint extensions*, J. Funct. Anal. **242** (2007), 607–640. [Publisher](https://www.sciencedirect.com/science/article/pii/S0022123606003983).
