# A complex symplectic nilmanifold with a non-nilpotent complex structure

**Abstract.** A compact nilmanifold of complex dimension six admits a left-invariant complex symplectic form for a weakly non-nilpotent complex structure. Its real Lie algebra has integral structure constants and nilpotency class three. The ascending series adapted to the complex structure stabilizes in a six-dimensional Abelian ideal. This answers the question following Proposition 5.5 of Latorre and Ugarte in the negative, in the smallest possible dimension. The construction does not settle the corresponding question for strongly non-nilpotent structures.

## A rational Lie algebra

Let \(e^1,\ldots,e^{12}\) be a real coframe, with dual vectors \(E_1,\ldots,E_{12}\). Write \(e^{j,k}=e^j\wedge e^k\). Define a real graded derivation of the exterior algebra by the following nonzero values on the coframe; it vanishes on the other generators:
\[
\begin{aligned}
 d e^3&=2e^{1,5}, & d e^4&=2e^{2,5}, & d e^6&=2(e^{1,3}+e^{2,4}),\\
 d e^7&=2e^{5,9}+e^{4,11}-e^{3,12},&
 d e^8&=2e^{5,10}+e^{3,11}+e^{4,12},\\
 d e^9&=e^{1,12}-e^{2,11},&
 d e^{10}&=-e^{1,11}-e^{2,12}.
\end{aligned}
\]
Pair consecutive vectors by \(J E_{2j-1}=E_{2j}\), \(J E_{2j}=-E_{2j-1}\). Denote the six corresponding \((1,0)\)-forms \(e^{2j-1}+i e^{2j}\), in order, by \(a,b,c,p,q,r\). Set \(u=c+\bar c\). The same equations then read (juxtaposition denotes exterior product)
\[
 da=dr=0,\qquad db=a u,\qquad dc=i(a\bar b-b\bar a),\qquad
 dp=u q+i\bar b r,\qquad dq=-i\bar a r .
\]
The form \(a\bar b-b\bar a\) is real, so \(du=0\). In particular \(d^2b=d^2q=0\). The two terms in \(d^2c=-i a\bar a u-i a u\bar a\) cancel, as do those in \(d^2p=i u\bar a r+i\bar a u r\). This verifies \(d^2=0\) on all real generators. Hence \(e^k([X,Y])=-de^k(X,Y)\) defines a real Lie algebra \(\mathfrak g\). No differential of a \((1,0)\)-generator contains a \((0,2)\)-term, so the common annihilator \(\mathfrak g^{0,1}\) of these generators is a Lie subalgebra of the complexification. This proves integrability of \(J\).

For its lower central series let \(C^1=\mathfrak g\) and \(C^{j+1}=[\mathfrak g,C^j]\). The displayed real equations give
\[
 C^2=\langle E_3,E_4,E_6,E_7,E_8,E_9,E_{10}\rangle,\qquad
 C^3=\langle E_6,E_7,E_8\rangle,\qquad C^4=0.
\]
Indeed each of the seven directions in \(C^2\) is obtained alone from a bracket: use input pairs \((1,5),(2,5),(1,3),(5,9),(5,10),(1,12),(1,11)\), respectively. The pairs \((1,3),(5,9),(5,10)\) already have an input in \(C^2\). None of \(6,7,8\) is an input of any nonzero bracket. Thus the class is exactly three.

## Closedness and nondegeneracy

Consider the invariant two-form
\[
 \Omega=a p+b q+c r .
\]
It has type \((2,0)\). The differentials of the three summands are \(-a u q-i a\bar b r\), \(a u q+i b\bar a r\), and \(i a\bar b r-i b\bar a r\), respectively. Their sum is zero. Furthermore
\[
 \Omega^3=-6\,a b c p q r\ne0.
\]
In particular this is a complex symplectic form, not merely a real symplectic form on a Lie algebra with unrelated complex structure.

## Why the complex structure is not nilpotent

For a real Lie algebra with complex structure \(J\), put \(A_0=0\) and define
\[
 A_{k+1}=\{X:[X,\mathfrak g]\subseteq A_k,\ [JX,\mathfrak g]\subseteq A_k\}.
\]
Nilpotency of \(J\) means that some \(A_k\) is all of \(\mathfrak g\). This is stronger than ordinary nilpotency of \(\mathfrak g\).

Write \(P=\langle E_7,E_8\rangle\), \(Q=\langle E_9,E_{10}\rangle\), \(R=\langle E_{11},E_{12}\rangle\) and \(V=P\oplus Q\oplus R\). The real equations show that \(V\) is a \(J\)-invariant Abelian ideal. In the quotient \(\mathfrak h=\mathfrak g/V\) only \(de^3,de^4,de^6\) remain. Its center is the real line spanned by the image of \(E_6\): contraction against \(de^3\) and \(de^4\) kills the first, second and fifth coefficients of a central vector, and contraction against \(de^6\) kills the third and fourth. As \(J E_6=-E_5\), this center has no complex line. Thus \(A_1(\mathfrak h)=0\), and by recursion \(A_k(\mathfrak h)=0\) for every \(k\).

A surjective \(J\)-linear Lie homomorphism maps each \(A_k\) into the corresponding \(A_k\) of the target, by induction in the defining bracket condition. Consequently \(A_k(\mathfrak g)\subseteq V\) for every \(k\). Inside \(V\), \(P\) is central. Bracketing with \(E_1\) maps \(R\) isomorphically onto \(Q\) and kills \(P+Q\); bracketing with \(E_5\) maps \(Q\) isomorphically onto \(P\) and kills \(P+R\). All brackets of \(Q\) lie in \(P\), and all brackets of \(R\) lie in \(P+Q\). The three planes are \(J\)-stable, so these observations give
\[
 A_1=P,\qquad A_2=P+Q,\qquad A_3=V=A_4=A_5=\cdots .
\]
The complex structure is weakly non-nilpotent. The strongly non-nilpotent structure occurs on the quotient, not on the symplectic total space.

## Compactness, dimension and provenance

Let \(G\) be the simply connected group of \(\mathfrak g\). By Mal'cev's lattice criterion the integral bracket table gives a uniform lattice \(\Gamma\) in \(G\). Both \(J\) and \(\Omega\) descend under left translation to \(\Gamma\backslash G\), with the integrability and symplectic properties just proved. This is a counterexample even when the two-form is required to be invariant.

A complex symplectic vector space has even complex dimension. In complex dimension two all invariant complex structures on nilmanifolds are nilpotent; in complex dimension four Latorre and Ugarte exclude complex symplectic forms for every non-nilpotent invariant complex structure, whether the form is initially invariant or not. Thus six is minimal in that setting. Products with flat complex symplectic tori extend the counterexample to each even complex dimension above six: sum the two symplectic forms and use the projection onto the original factor to preserve failure of nilpotency.

The six-dimensional quotient is not itself a new example of a Lie algebra with complex structure: its coframe is the six-dimensional normal form of Ugarte and Villacampa (Proposition 2.3, Equation (2.2)) also used by Latorre and Ugarte in their construction, with parameters \(\varepsilon=0,\delta=1\).

The construction has a useful interpretation but does not require an extension theorem for its verification. For the column \(\xi=(a,b,c)^{\mathsf T}\), take the strictly lower triangular connection matrix \(\theta\) with nonzero entries \(\theta_{21}=u,\ \theta_{31}=i\bar b,\ \theta_{32}=-i\bar a\). Then \(d\xi=-\theta\wedge\xi\) and \(d\theta+\theta\wedge\theta=0\). The column \((p,q,r)^{\mathsf T}\) satisfies the dual equations with matrix \(\theta^{\mathsf T}\) and positive sign. This is a split instance of the complex symplectic cotangent-extension framework of Bazzoni, Freibert, Latorre and Tardini (published version and arXiv v2, Theorem 5.1; numbered Theorem 5.4 in arXiv v1). Their explicit compact twelve-dimensional example in Example 5.14 (Example 5.16 in arXiv v1) has nilpotency class two, a different base, and adapted ascending dimensions \((0,4,10,12)\) (hence a nilpotent complex structure), whereas the present class-three example has adapted dimensions \((0,2,4,6,6)\). The point here is the triangular lift of a base with no central complex line, and the computation of the stable proper ideal upstairs. In fact, in the displayed family of their Example 5.3 (Example 5.6 in arXiv v1) the fiber action is strictly block upper triangular with three blocks of size two, each preserved by the displayed complex structure. The fiber therefore enters the adapted series in at most three steps. Their base also has a central complex-plane filtration: in their basis take the last coordinate pair, then the last two pairs, then the whole base. Lifting this filtration above the fiber shows why those parameters cannot produce the obstruction found here. No priority claim about the general extension operation is intended.

## References

- A. Latorre and L. Ugarte, [Nilmanifolds with non-nilpotent complex structures and their pseudo-Kähler geometry](https://doi.org/10.1007/s13398-025-01712-5), *Rev. Real Acad. Cienc. Exactas Fís. Nat. Ser. A Mat. RACSAM* **119** (2025), article 47, especially Proposition 5.5 and the following question.
- L. Ugarte and R. Villacampa, [Non-nilpotent complex geometry of nilmanifolds and heterotic supersymmetry](https://arxiv.org/abs/0912.5110), *Asian J. Math.* **18** (2014), no. 2, 229–246, especially Proposition 2.3 and Equation (2.2) for the six-dimensional non-nilpotent normal form.
- G. Bazzoni, M. Freibert, A. Latorre and N. Tardini, [Complex symplectic Lie algebras with large Abelian subalgebras](https://arxiv.org/abs/2211.08258v2), *Linear Algebra Appl.* **677** (2023), 254–305, especially Theorem 5.1 and Examples 5.3 and 5.14 in the published version and arXiv v2 (numbered Theorem 5.4 and Examples 5.6 and 5.16 in arXiv v1).
- G. Bazzoni, M. Freibert, A. Latorre and B. Meinke, [Complex symplectic structures on Lie algebras](https://arxiv.org/abs/1811.05969), *J. Pure Appl. Algebra* **225** (2021), article 106585, for the eight-dimensional strongly non-nilpotent obstruction and invariant-form reduction.
- A. I. Mal'cev, *On a class of homogeneous spaces*, Izvestiya Akad. Nauk SSSR Ser. Mat. **13** (1949), 9–32 (lattice criterion for simply connected nilpotent Lie groups).
