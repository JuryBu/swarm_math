# Which module S-matrix detects weak factorizability?

## Abstract

For an indecomposable semisimple braided module category, the normalized partial traces over **all** simple objects of the acting category give the matrix of the Walton–Yadav map, up to dualizing its column labels. No pivotal structure on either category is needed. The module matrix indexed by transparent objects in Johnson-Freyd and Reutter is only the transparent-column restriction. It has rank one, not the rank of the Walton–Yadav map in general. Their invertible two-categorical matrix instead runs over components of the category of braided modules. We give kernel and cokernel formulas and distinguish the three matrices. In characteristic zero, a consequence is that an indecomposable braided module is weakly factorizable exactly when the acting braided fusion category is nondegenerate.

## 1. The three matrices

Let \(k\) be algebraically closed of characteristic zero, \(C\) a braided fusion category, and \(M\ne0\) an indecomposable finite semisimple braided left \(C\)-module category. Write \(I=\operatorname{Irr}(C)\), \(A=\operatorname{Irr}(M)\), and \(T=\operatorname{Irr}(Z_2(C))\subset I\), with sizes \(n,m,t\). The Müger center \(Z_2(C)\) consists of objects with identity monodromy against every object of \(C\). All simple endomorphism rings are \(k\). Parentheses and coherent structure isomorphisms are suppressed. A module braiding is a natural automorphism \(e_{X,a}:X\triangleright a\to X\triangleright a\) satisfying, with juxtaposition denoting composition from right to left,
\[
 e_{XY,a}=(1_X\triangleright e_{Y,a})(c_{Y,X}\triangleright1)(1_Y\triangleright e_{X,a})(c_{Y,X}^{-1}\triangleright1),
 \qquad
 e_{X,Y\triangleright a}=(c_{Y,X}\triangleright1)(1_Y\triangleright e_{X,a})(c_{X,Y}\triangleright1).
\]
In particular \(e_{1,a}=1\). Use left duals \(X^*\) with cup \(u_X:1\to X\otimes X^*\). Through the rank and defect formulas preceding Theorem 2 no characteristic-zero argument is needed: split finite semisimplicity, rigidity and absolute simplicity of the unit suffice.

Three matrices must not be identified:

1. \(F\), with rows \(A\) and columns \(I\), extends the normalized partial trace of Johnson-Freyd–Reutter [JR, Example 2.55, (13)] to every simple of \(C\). The possibility of this extension is stated in the proof of their Theorem 2.57.
2. \(L=F|_T\) is the fixed-module matrix actually defined there. Only for the transparent labels is module naturality guaranteed.
3. \(G\) has rows the **components** of the braided fusion 2-category of braided modules, not the simple objects of a chosen module category; its columns are \(T\). [JR, Theorem 2.57] proves that \(G\) is always invertible. A single indecomposable module contributes just one repeated row to \(L\). Hofstetter–Schweigert [HS, Construction 2.5, Observation 2.10, Theorem 3.1] relate the global matrix to a finite-group character table; following [JR, Remark 2.59], the framed global matrix \(G^{\mathrm{framed}}\) retains the column factor \(d_+(b)^{-1}\), so for Tannakian \(\operatorname{Rep}(G)\) with its canonical pivotal structure one has \(G^{\mathrm{framed}}_{[g],V}=\chi_V(g)/\dim V\) and the ordinary character table is \(G^{\mathrm{framed}}\operatorname{diag}(\dim V)\) (for example, in \(\operatorname{Rep}(S_3)\) the framed rows \((1,1,1),(1,-1,0),(1,1,-1/2)\) require scaling the third column by \(2\) to recover the ordinary character table; both matrices remain simultaneously invertible). That global result does not compare the full-column matrix \(F\) with the Walton–Yadav map.

Here and below the word *invertible* means a two-sided inverse. A rectangular matrix can be injective or surjective without being invertible.

## 2. Coordinates for the universal copairing

For \(a,b\in M\) let \([a,b]\) represent \(Y\mapsto\operatorname{Hom}_M(Y\triangleright a,b)\); the evaluation map is \([a,b]\triangleright a\to b\). Denote the adjoint of \(1_a\) by \(j_a:1\to[a,a]\). Walton–Yadav [WY, §§2.5, 4.1] take both ends in \(C\):
\[
 E_C=\int_X X\otimes X^*,\qquad E_M=\int_a[a,a].
\]
They identify, with their end projections, as
\[
 E_C=\bigoplus_{X\in I}X\otimes X^*,\qquad
 E_M=\bigoplus_{a\in A}[a,a].
\]
Indeed, for a \(k\)-bilinear functor \(H:D^{op}\times D\to C\) on a split semisimple \(k\)-linear category, a family at the simples (compatible with scalar endomorphisms) extends uniquely to a dinatural family: on a decomposition \(d=\bigoplus_s V_s\otimes s\), insert the identity of each multiplicity space \(V_s\), and set mixed-simple entries to zero. This is basis independent. Commutation with arbitrary block matrices is exactly dinaturality. Conversely the inclusions, projections and matrix units force these same entries. Finite products are biproducts, proving the assertions. If desired, \([a,a]\) decomposes into simples \(Y\) with multiplicities \(\dim\operatorname{Hom}_M(Y\triangleright a,a)\), by representability.

For simple \(X\), \(\operatorname{Hom}(1,XX^*)\simeq\operatorname{End}(X)=k\) by rigidity. The nonzero cup spans it, so the unit summand has multiplicity one and the cup has a unique retraction \(v_X:XX^*\to1\) with \(v_Xu_X=1\). In particular no pivotal trace and no division by an arbitrarily stipulated dimension is involved. The functionals \(f_X=v_X\pi_C(X)\) form a basis of \(\operatorname{Hom}(E_C,1)\). Identify \(\operatorname{Hom}(1,E_M)\simeq k^A\) using the coefficients on \(j_a\); these identify with scalars of endomorphisms of simple \(a\).

For \(Y=X^*\) the normalized full-column coefficient \(F_{a,Y}\) is the scalar of the following endomorphism of \(a\):
\[
 (v_X\triangleright1_a)
 (1_X\triangleright e_{X^*,a})
 (u_X\triangleright1_a).
 \tag{1}
\]
These formulas exhaust all columns because left duality permutes simples. Isomorphic choices give the same scalars by naturality; rescaling a cup cancels against rescaling its retraction. To check the left/right convention in [JR], mirror the tensor order: take \(B=(C,\otimes^{op})\), \(b\otimes^{op} d=d\otimes b\), \(c^B_{b,d}=c_{d,b}\), and \(a*b=b\triangleright a\), \(\sigma_{a,b}=e_{b,a}\). The first right-module braid diagram in [JR, §2.2] reads \(e_{d,b\triangleright a}=c_{b,d}(1_b\triangleright e_{d,a})c_{d,b}\); the second, after this substitution, reads \(e_{db,a}=(1_d\triangleright e_{b,a})c_{b,d}(1_b\triangleright e_{d,a})c_{b,d}^{-1}\). These are precisely the two displayed axioms. At \(b=X^*\), the opening cup in the mirrored (13) can be chosen to be \(u_X\); the closing cap, which includes the isomorphism between the two duals of \(b\), is normalized in (13) by the value of the closed plain loop. It is thus exactly \(v_X\): this Hom-space is one-dimensional and the composite with \(u_X\) is the identity. The braiding acts on the inner \(X^*\) line, proving (1). In particular (1) is not a second application of the module braiding.

**Theorem 1.** In the bases above, the map \(\Omega_M:\operatorname{Hom}_C(E_C,1)\to\operatorname{Hom}_C(1,E_M)\) has entries \((\Omega_M)_{a,X}=F_{a,X^*}\). Consequently weak factorizability is equivalent to square invertibility of \(F\).

**Proof.** The copairing \(\omega:1\to E_C\otimes E_M\) is specified by [WY, Definition 5.8]. Its \((X,a)\) component starts at \(u_X\otimes j_a\), uses the identity on the outer \(X\) tensored with the canonical isomorphism
\[
 X^*\otimes[a,a]\simeq[a,X^*\triangleright a],
\]
acts on the latter internal Hom by postcomposition with \(e_{X^*,a}\), then undoes the isomorphism. To see the adjunction explicitly, for every test object \(V\) the isomorphism uses
\[
 \operatorname{Hom}_C(V,X^*\otimes[a,a])
 \simeq\operatorname{Hom}_C(X^{**}\otimes V,[a,a])
 \simeq\operatorname{Hom}_M((X^{**}\otimes V)\triangleright a,a)
 \simeq\operatorname{Hom}_M(V\triangleright a,X^*\triangleright a).
\]
These two mates use the rigidity adjunction for the left dual of \(X^*\); undoing them after composition recovers the inserted morphism by the triangle identities. Equivalently, the evaluation of \(X^*\otimes[a,a]\) into \(X^*\triangleright a\) is \(1_{X^*}\triangleright\operatorname{ev}_{a,a}\), and postcomposition inserts \(e_{X^*,a}\) *after* this evaluation. Now \(\Omega_M(f)=(f\otimes1)\omega\) by [WY, Definition 5.14]. Apply \(v_X\) on the exterior \(XX^*\) and evaluate the remaining internal Hom on \(a\). The evaluation of \(j_a\) is \(1_a\); by the preceding evaluation formula and functoriality of the action this gives exactly the cap, insertion and cup in (1). Thus the coefficient is \(F_{a,X^*}\). Dualizing labels is an invertible permutation. ∎

If a pivotal structure and a compatible nondegenerate module trace \(\Theta\) are chosen, the corresponding unnormalized total trace is \(\Theta_{Y\triangleright a}(e_{Y,a})=d_Y\,\Theta_a(1_a)F_{a,Y}\), where \(d_Y\) is the plain pivotal loop with the same cap and cup convention. Indeed the unnormalized partial trace is (1) with the cap multiplied by \(d_Y\); trace compatibility then applies \(\Theta_a\). Both factors are nonzero for simples: the nonzero pivotal cap and cup pair nontrivially in the multiplicity-one unit block, and nondegeneracy of the trace on \(\operatorname{End}(a)=k\) gives the other assertion. No module trace is assumed to exist in Theorem 1. A non-pivotal case is therefore not a counterexample; an unspecified total trace would simply not define the claimed entries.

## 3. Rank, kernels and the criterion in characteristic zero

For \(Y\in T\), (13) of [JR] gives a module natural endomorphism of the identity, so its scalar is independent of \(a\). Indeed if \(a'\) occurs in \(Z\triangleright a\), module naturality forces equality of the two scalars by composing with the inclusion of \(a'\). The action graph of simples is connected by indecomposability: each connected component would give a direct summand stable under the action. Write \(\ell_Y\) for the common scalar; \(\ell_1=1\). Thus
\[
 L=\mathbf1_A\ell^{\mathsf T},\quad
 \ker L=\{x:\ell^{\mathsf T}x=0\},\quad
 \operatorname{coker} L=k^A/k\mathbf1_A.
\]
In particular its rank is one, its defects are \(t-1,m-1\), and its left and right inverses exist precisely for \(t=1\) and \(m=1\), respectively.

There is a useful smaller matrix for the *entire* rank problem, including the noninvertible cases. Fix \(a_0\in A\), put \(N=I\setminus T\), and
\[
 D_{a,Y}=F_{a,Y}-F_{a_0,Y}\quad(a\ne a_0,\ Y\in N).
\]
Then \(\operatorname{rank}\Omega_M=1+\operatorname{rank}D\). In full-column order write a vector as \((x_1,x_{T\setminus1},z_N)\). Its image is zero exactly when
\[
 Dz=0,\qquad x_1=-\sum_{Y\in T\setminus1}\ell_Y x_Y-\sum_{Y\in N} F_{a_0,Y}z_Y .
\]
The cokernel is canonically identified, after choosing \(a_0\), with \(k^{A\setminus\{a_0\}}/D k^N\) by taking successive coordinate differences against \(a_0\). Indeed isolate the unit column and subtract the base row from the others: all transparent columns then vanish below the first row; subtract multiples of the unit column to clear the other first-row entries. This proves all assertions, including when one of the residual index sets is empty. In particular the kernel is \(k^{t-1}\oplus\ker D\) in these coordinates (undo the dual permutation for the original domain).

**Theorem 2.** Under the characteristic-zero hypotheses of §1 the following are equivalent: (i) \(M\) is weakly factorizable; (ii) \(F\) is invertible; (iii) \(Z_2(C)\simeq\mathrm{Vec}\). In this case \(M\) is braided-module equivalent to the regular braided module. The literal fixed-module matrix \(L\) is square invertible if and only if \(C\simeq\mathrm{Vec}\) (hence also \(M\simeq\mathrm{Vec}\)).

**Proof.** Theorem 1 gives (i) ⇔ (ii). If \(F\) is injective its transparent columns are independent; all lie on the unit column line, hence \(t=1\). A split semisimple tensor category with only the simple unit is tensor equivalent to \(\mathrm{Vec}\), via vector spaces tensored with the unit. This gives (iii). Conversely put \(\mathcal D=Z(\Sigma B)\) for the mirrored category above. By [JR, Theorem 2.15, Lemma 2.16, Remark 2.17, Lemma 2.18], this is the braided fusion 2-category of braided right \(B\)-modules, with \(\Omega\mathcal D=Z_2(B)\), and its simple objects correspond to indecomposable modules. Mirroring preserves transparency, so this endomorphism category is \(\mathrm{Vec}\). The component count of [JR, Theorem 2.52] gives precisely one component of \(\mathcal D\). It is essential not to equate connectedness alone with having just one simple object. Apply [JR, Proposition 2.11]: the connected fusion 2-category is equivalent to \(\Sigma\Omega\mathcal D=\mathrm{Mod}(\mathrm{Vec})\). In the latter every finite semisimple module category is a sum of copies of \(\mathrm{Vec}\), so the unit is the unique simple up to equivalence. The unit of \(\mathcal D\) is the regular braided module [JR, after Theorem 2.15] (this uniqueness classification of indecomposable braided modules over a nondegenerate braided fusion category is already established directly by Davydov–Nikshych [DN, Proposition 4.17], showing the braided monoidal 2-category of braided modules is equivalent to \(\mathrm{2Vect}\); see also [Sug, Introduction, p. 3]). Transported back to left modules its braiding is the full braid. The regular module satisfies (i) for trivial Müger center by [WY, Example 5.15 and Theorem 2.13], the latter being Shimizu's nondegeneracy theorem. Equivalence preserves (1) by conjugating the action isomorphisms and permuting simple labels, hence preserves (i). Finally \(L\) is invertible iff \(t=m=1\) by its rank-one expression. When \(t=1\) the preceding argument gives \(m=n\); thus \(m=1\) forces \(C=\mathrm{Vec}\) up to braided equivalence. The converse follows directly. ∎

For example a regular nontrivial modular category is weakly factorizable but has fixed-module matrix a single column of ones with more than one entry. Conversely the global \(G\) is invertible even for \(C=\mathrm{sVec}\), whose regular module is not weakly factorizable. The failure is one of indexing, not a missing choice of pivotal structure. No extension of the fusion-2-category classification to positive characteristic is invoked here. Theorem 1 is an identity of split semisimple coordinates over any algebraically closed field; using the characteristic-zero classification in Theorem 2 merely because a global dimension is nonzero would require an additional argument.

## 4. Pointed and non-pointed examples

For a finite abelian group \(P\), write \(b(x,y)=q(x+y)/(q(x)q(y))\) and \(R=\operatorname{rad}b\). On the regular module the full matrix is \(F_{a,x}=b(x,a)\); twisting the module braiding by a character \(\chi\) multiplies its \(x\)th column by \(\chi(x)\). This follows directly from (1), since the insertion is scalar and the cup and cap cancel. In the general pointed setting with associators, Hofstetter–Schweigert [HS, Proposition 2.2, Example 2.3, Lemma 3.2, Propositions 3.3–3.4] classify module braidings on the regular module and prove that for a subgroup trivializing the associator, module braidings exist precisely when the subgroup lies in the monodromy radical \(R\) and arise via character twists. As a concrete rank illustration in the strict bicharacter special case, take the transitive action on the simples of \(\mathrm{Vec}_{P/H}\) with trivial action associators; then \(e_{x,\bar a}=\chi(x)b(x,a)\) is well-defined precisely for \(H\subset R\). Multiplicativity in \(x\) and translation by \(y\), respectively, are precisely the two braid axioms. This constructs genuine examples; it does not assert that arbitrary subgroups and cocycles are admissible. In characteristic zero the full rank is \(|P/R|\): modulo repetitions and the nonzero column multipliers, one has the distinct characters of \(P/R\), which are linearly independent by finite Fourier orthogonality. The fixed-module matrix has \(|P/H|\) equal rows on the \(|R|\) transparent columns. In particular, \(P=\mathbb Z/4\), \(c(x,y)=i^{xy}\), \(H=\{0,2\}\), \(\chi(x)=i^x\) gives a \(2\times4\) full matrix of rank two but a \(2\times2\) restricted matrix of rank one. The nontrivial semion example uses its usual associator: no trivial-associator presentation is assumed for its quadratic form.

With the regular action and compatible spherical trace, dividing an ordinary unnormalized modular matrix by its simple dimension row and column factors gives (1) with the full labels. In Ising, the unnormalized rows are \((1,1,\sqrt2),(1,1,-\sqrt2),(\sqrt2,-\sqrt2,0)\); their square is \(4I\). In Fibonacci the rows are \((1,\varphi),(\varphi,-1)\), \(\varphi^2=1+\varphi\), of determinant \(-2-\varphi\). Both give a noninvertible transparent restriction and an invertible full matrix. In symmetric \(\operatorname{Rep}(S_3)\) with regular double braiding the normalized full matrix consists of ones. The fiber action on \(\mathrm{Vec}\) also has braided structures: fix \(g\in S_3\) and act by \(\rho_X(g)\otimes1\) on \(X\triangleright V\). The braid axioms reduce to multiplicativity of group actions and naturality of the flip. At a transposition the normalized row on trivial, sign and standard representations is \((1,-1,0)\); it is surjective but not invertible. Thus even a transparent-column scalar can be zero.

## References

[JR] T. Johnson-Freyd and D. Reutter, *Minimal nondegenerate extensions*, J. Amer. Math. Soc. **37** (2024), 81–150. [DOI](https://doi.org/10.1090/jams/1023); [preprint](https://arxiv.org/abs/2105.15167).

[WY] C. Walton and H. Yadav, *Nondegenerate module categories*, Math. Z. **310** (2025), article 37. [DOI](https://doi.org/10.1007/s00209-025-03723-9); [preprint](https://arxiv.org/abs/2411.18453v2).

[HS] A. Hofstetter and C. Schweigert, *The 2-categorical S-matrix of a braided fusion 1-category is a character table*, [arXiv:2601.14168](https://arxiv.org/abs/2601.14168), 2026.

[Shi] K. Shimizu, *Non-degeneracy conditions for braided finite tensor categories*, Adv. Math. **355** (2019), article 106778. [Preprint](https://arxiv.org/abs/1602.06534).

[DN] A. Davydov and D. Nikshych, *Braided Picard groups and graded extensions of braided tensor categories*, Selecta Math. (N.S.) **27** (2021), no. 4, article 65. [DOI](https://doi.org/10.1007/s00029-021-00670-1); [preprint](https://arxiv.org/abs/2006.08022).

[Sug] R. Sugitani, *Braided module categories and nondegenerate extensions* (preprint, 2026), Introduction, p. 3. [Preprint](https://arxiv.org/abs/2611.04326).
