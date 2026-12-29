# Two characters of orthosymplectic quadratic left quotients

## Abstract

A quadratic cyclic module over a two-step Lie superalgebra occurs in Conjecture 7.2.2 of Sam and VandeBogert, arXiv:2503.18918v1. With the parities in that preprint version the module is infinite-dimensional, already for a single column. We compute its full torus character and that of a parity-reversed construction. The latter is realized as a finite-dimensional typical parabolic module for a larger orthosymplectic Lie superalgebra, extending the scalar-parabolic method of Sam–VandeBogert (§6) to the super setting; its grading recovers the proposed tensor power after a degreewise parity change. Evaluating the resulting polynomial functor on an odd column space (following the Schur-transpose formalism of Sam–Snowden and Sam–VandeBogert, Proposition 4.1.2) exchanges the two characters. All isomorphisms asserted below are isomorphisms of superrepresentations, not of algebras.

## 1. The two constructions

Work over the complex numbers, with even morphisms of superrepresentations. Write $U=\mathbb C^{2m|1}$, with a nondegenerate even superalternating form $\omega$, and $G=\operatorname{SpO}(U)$. Let $E$ be purely even of dimension $n\ge1$; the arguments allow $m=0$. Symmetric and exterior powers of superspaces use the Koszul symmetry. Enveloping algebras carry the internal grading in which the generating space has degree one and its central bracket has degree two. The internal grading is independent of superparity. Write $P_dM=\Pi^d M$ when parity is changed by the integer $d$.

For the **unshifted** construction set
\[
 A(E)=\mathrm U((U\otimes E)\oplus S^2E)\big/\mathrm U((U\otimes E)\oplus S^2E)\,R_-,
 \qquad R_-\cong\Lambda^2E.
\]
The bracket is $[u_i,v_j]=\omega(u,v)e_i e_j$. Here and below a copy with index $i$ is in column $e_i$. The relation is the inverse-form tensor polarized alternatingly in the columns, mapped into the enveloping algebra by PBW symmetrization. This is $Z'_{U,E}$ of [4, §7.2]. Set $C=\Lambda^\bullet U/(\omega^\sharp)$, writing the superscript to distinguish the invariant quadratic element from the pairing. In the source's coordinates this quadratic element is a sum of symplectic pairs in $U_0$, plus the square of an odd letter.

For the **shifted** construction put $W=\Pi U$, with its transported supersymmetric nondegenerate form $B$, and set
\[
 T(E)=\mathrm U((W\otimes E)\oplus\Lambda^2 E)\big/\mathrm U((W\otimes E)\oplus\Lambda^2 E)\,R_+,
 \qquad R_+\cong S^2E.
\]
The bracket is $[w_i,w'_j]=B(w,w')e_i\wedge e_j$. In a homogeneous basis of $W$ with row parities $p_a=|w_a|\in\mathbb Z/2$, if $B^{-1}=(c_{ab})$ then $R_+$ is spanned by the symmetric polarizations of $q_i=\sum_{a,b}c_{ab}w_{a,i}w_{b,i}$. These definitions use left ideals throughout. The characters below are ordinary weight traces, not supertraces.

**Theorem.** Let $x_i$ record column degrees and $y_j^{\pm1}$ the symplectic weights. Put $D=\{1,y_1,y_1^{-1},\ldots,y_m,y_m^{-1}\}$, as a weight alphabet. Then
\[
 \operatorname{ch}T(E)=\prod_{i=1}^n\prod_{a\in D}(1+x_i a),\qquad
 \operatorname{ch}A(E)=\prod_{i=1}^n\prod_{a\in D}(1-x_i a)^{-1}.
\]
In column multidegree $\alpha$ there are even $G$-equivariant isomorphisms
\[
 T(E)_\alpha\simeq \Pi^{|\alpha|}\bigotimes_i C_{\alpha_i},
 \qquad A(E)_\alpha\simeq\bigotimes_i A(\mathbb C)_{\alpha_i}.
\]
In particular, putting $N=(2m+1)n$, the two Hilbert series are $(1+t)^N$ and $(1-t)^{-N}$, respectively. Omitting the parity factor in the first isomorphism is impossible in the category of superrepresentations.

**The obstruction visible in one column.** In a symplectic basis of $U_0$ with odd letter $h$, the algebra $\Lambda^\bullet U$ has normal forms in the exterior basis of $U_0$ followed by $h^k$. Moving $h$ past a single basis letter gives a minus sign. The relation $h^2+\Omega$, with $\Omega\in\Lambda^2 U_0$, is central and monic in $h$. Division gives a unique remainder with $k=0,1$: any nonzero multiple has top $h$-degree at least two by monicity. Thus $\operatorname{HS}(C)=(1+t)^{2m+1}$, and its character is $\prod_{a\in D}(1+ta)$. For $n=1$ the unshifted left ideal is zero. Super PBW gives
\[
 \operatorname{HS}(A(\mathbb C))=\frac{1+t}{(1-t)^{2m}(1-t^2)}
 = (1-t)^{-(2m+1)}.
\]
Inclusion of a line in $E$, followed by a linear retraction, splits on the cyclic quotients by functoriality. Consequently the unshifted module is infinite-dimensional for every $n$, independently of the character computation below. Its degree two even as a plain vector space has dimension $\binom{N+1}{2}$, not $\binom N2$: super PBW contributes $S_s^2(U\otimes E)\oplus S^2 E$, and one subtracts $\dim\Lambda^2 E$. Here the indicated PBW summand contains an injective copy of the relation space, since the inverse form is nonzero.

## 2. A scalar parabolic module

Form the orthogonal superspace $H=E\oplus W\oplus E^*$ with the hyperbolic pairing between $E$ and $E^*$; it has dimension $2n+1|2m$. Put $\mathfrak l=\mathfrak{osp}(H)$. For homogeneous vectors use
\[
 D(a,b)c=aB(b,c)-(-1)^{|a||b|}bB(a,c)
\]
with $B$ extended to $H$. The five-step grading has degree zero $\mathfrak{gl}(E)\oplus\mathfrak{osp}(W)$, positive components $E\otimes W,\Lambda^2E$, and opposite components their duals. Indeed, setting $X_{i,w}=D(e_i,w)$ gives $[X_{i,v},X_{j,w}]=B(v,w)D(e_j,e_i)$; the latter span the central part of the positive radical. Let $f_j$ denote the dual basis and $H_{ij}=D(e_i,f_j)$ the indicated matrix unit acting on $E$.

Induce from the nonpositive parabolic a one-dimensional module on which the negative radical and $\mathfrak{osp}(W)$ vanish and $H_{ij}$ acts as $\ell\delta_{ij}$, where
\[
 s=\operatorname{sdim}W=1-2m,\qquad \ell=(s-2)/2.
\]
Write $v_0$ for the even inducing vector. PBW identifies the induced module with the positive enveloping algebra as a cyclic module. This construction temporarily twists the column Cartan action by its vacuum character. The column action on the original polynomial functor fixes the vacuum.

**Singularity.** Every vector of $R_+v_0$ is annihilated by the negative radical. To see this for $q_i v_0$, put $Y_{j,u}=D(f_j,u)$. Then
\[
 [Y_{j,u},X_{i,a}]=-\delta_{ij}D(u,a)+B(u,a)H_{ij}.
\]
If $j\ne i$, $H_{ij}$ kills $v_0$ and commutes with $X_{i,b}$. If $j=i$, commuting $Y=Y_{i,u}$ past both factors of $q_i$ gives
\[
 Y q_i v_0=\sum_{ab} c_{ab}
  \big[-B(a,b)X_{i,u}+(1+\ell)
   \{(-1)^{|u||a|}B(u,b)X_{i,a}+B(u,a)X_{i,b}\}\big]v_0.
\]
Here letters $a,b$ inside $B$ denote the basis vectors indexed by them. The first contraction has trace $s$; the two remaining contractions each give $X_{i,u}$. For example in a homogeneous symplectic basis the ordinary inverse matrix of the odd block is skew, and the factor $(-1)^{|u||a|}$ cancels its transposition sign. The result is $(2+2\ell-s)X_{i,u}v_0=0$. Polarization (or the column Levi action) proves the claim on $R_+$; the negative degree-two component is generated by brackets. Since $R_+v_0$ is Levi-stable, triangular PBW now identifies the full submodule it generates with its positive-radical left span. Thus the quotient as a vector space with positive-radical action is exactly $T(E)$, not a further quotient.

**Integrability.** Within a single column the positive generators supercommute. Choose an even unit vector $h$ of $W$. The relation $q_iv_0=0$ expresses $X_{i,h}^2v_0$ as a quadratic expression in $2m$ anticommuting odd variables in that column. Their exterior algebra has no degree $2m+2$. Multiplying within that column therefore gives $X_{i,h}^{2m+2}v_0=0$. The even algebra of $\mathfrak l$ is $\mathfrak{so}(2n+1)\oplus\mathfrak{sp}(2m)$. Choose its simple roots in the standard order of the columns followed by the short end root of type $B_n$, and the standard symplectic system. For each even simple root both root vectors annihilate $v_0$, except possibly the short-end positive-radical vector $X_{n,h}$; for this one the displayed power suffices. Each of these root vectors has locally nilpotent adjoint action on $\mathrm U(\mathfrak l)$ (first on the finite-dimensional adjoint representation, then by the derivation rule). Hence it acts locally nilpotently on the whole cyclic quotient. Cartan acts diagonally. For clarity, the simple $\mathfrak{sl}_2$'s now act locally finitely; their Weyl representatives conjugate their root vectors to those of all even roots. Ordered PBW monomials of the even root vectors applied to a weight vector span a finite-dimensional space: take the finite string of exponents for the rightmost root, and proceed from right to left. Finally $\mathrm U(\mathfrak l)$ is finite over its even enveloping algebra by super PBW. This proves finite dimensionality of $T(E)$. Its vacuum is nonzero, since the left ideal is positively graded.

## 3. The character and the group action

Write $-\epsilon_i$ for the weight of the positive-radical column $e_i$, and $\delta_j$ for the positive symplectic coordinates. Take the positive system ordered $\epsilon_1,\ldots,\epsilon_n,\delta_1,\ldots,\delta_m$; its Borel has highest vector $v_0$. The even positive roots are the standard $B_n,C_m$ roots, and the odd positive roots are $\epsilon_i\pm\delta_j,\delta_j$. Thus the highest weight and its shifted coordinates are
\[
 \lambda=(m+\tfrac12,\ldots,m+\tfrac12;0,\ldots,0),\quad
 \lambda+\rho=(n,n-1,\ldots,1;m-\tfrac12,m-\tfrac32,\ldots,\tfrac12).
\]
For an isotropic odd root the relevant pairing is a sum or difference of an integer and a half integer, hence nonzero. It is nonzero for the nonisotropic odd roots as well. The irreducible highest-weight quotient is therefore typical. One may use the typicality criterion with this Borel: under an odd reflection in an isotropic simple root the typical highest weight changes by minus that root and $\rho$ by plus that root. Equivalently one can pass to the distinguished order, where the highest weight has symplectic coordinates $n$ and orthogonal coordinates $1/2$.

By Kac's typical splitting theorem [2] the finite-dimensional irreducible quotient splits off in the finite-dimensional module just constructed. The vacuum weight occurs only once: every positive internal degree changes the sum of column weights. A splitting therefore has the vacuum in its image; the vacuum generates, so the quotient was already irreducible. For $m=0$, ordinary complete reducibility gives the same conclusion.

Apply Kac's ordinary character formula for a typical module [1, 3]. In centered notation it multiplies the alternating Weyl sum of $\lambda+\rho$ by the odd factors $e^{\beta/2}+e^{-\beta/2}$ and divides by the even Weyl denominator. The Weyl sum factors into signed-permutation sums in the two sets of coordinates. On the orthogonal coordinates the numerator has exponents $(n,\ldots,1)=\rho_{B_n}+(1/2)^n$. Division by the $B_n$ denominator gives the spin character $\prod_i(e^{\epsilon_i/2}+e^{-\epsilon_i/2})$. On the symplectic coordinates the numerator is the $B_m$ denominator. The ratio of the $C_m$ to the $B_m$ denominator is precisely $\prod_j(e^{\delta_j/2}+e^{-\delta_j/2})$, canceled by the short odd factors. The remaining factors are those for $\epsilon_i\pm\delta_j$. Removing the vacuum monomial $e^\lambda$ and setting $x_i=e^{-\epsilon_i},y_j=e^{\delta_j}$ gives exactly the product asserted for $T(E)$. This computation uses the classical spinorial character, not a new formula for typical characters.

To lift the character comparison to an even $G$-isomorphism, finite-dimensional modules of $\mathfrak{osp}(1|2m)$ are semisimple, and their ordinary Cartan characters distinguish irreducibles up to parity, by highest weights. On $T(E)$ the parity operator itself acts as the symplectic central element $k=-I_{2m}$: the letters of nonzero symplectic weight are odd and the zero-weight degree-one letter is even. On $C^{\otimes n}$ the corresponding identity is $P=(-1)^d k$ in total degree $d$, by the order of parities on $U$. Thus after applying $\Pi^d$ the parity of each highest vector agrees, not just its ordinary character. The even group is $\operatorname{Sp}(2m)\times\operatorname O(1)$. On either side its additional involution $h_1=(I_{2m},-1)$ acts as $(-1)^d k$, since $-I_U=k h_1$ acts as the degree sign. Every degreewise intertwiner of the connected Lie superalgebra constructed this way therefore intertwines the full group (equivalently its Harish-Chandra pair). Comparing coefficients of the column variables gives the asserted multidegree statement. Without $\Pi^d$ the degree-one spaces are $W^{\oplus n}$ and $U^{\oplus n}$, of unequal ordered superdimensions. Even if grading is forgotten, $h_1=P$ everywhere on the target but $h_1=-P$ on the nonzero odd-degree part of the shifted source. These observations also apply for $m=0$, directly using the even group.

## 4. Returning to even columns without shifting the rows

It remains to calculate the character of the unshifted quotient, not just to disprove its proposed identification. Allow the column variable of $T$ to be a superspace, using the symmetry of supervector spaces on all tensors. Evaluating at the purely odd space $\Pi E$ gives $A(E)$: $W\otimes\Pi E\cong U\otimes E$, and $\Lambda^2(\Pi E)$ and $S^2(\Pi E)$ become $S^2 E$ and $\Lambda^2 E$, respectively. Explicitly, for homogeneous row basis vectors $w_a,w_b\in W$ with parities $p_a,p_b$, moving the first odd column letter past $w_b$ in $(w_a\otimes \pi e_i)\otimes(w_b\otimes \pi e_j)$ introduces the relative sign factor $(-1)^{p_b}$: the transported nondegenerate superalternating pairing on $U=\Pi W$ has matrix entries $F_{ab}=(-1)^{p_b}B_{ab}$ on nonzero blocks (symmetric on the odd line, skew on the even symplectic block), and its inverse has entries $(F^{-1})_{ab}=(-1)^{p_b}c_{ab}$. Under the same odd-column interchange, swapping the two odd columns contributes an additional minus sign, so the symmetric column polarization of $\sum_{a,b}c_{ab}w_{a,i}w_{b,i}$ transports precisely to the alternating column polarization $\sum_{a,b}(F^{-1})_{ab}(u_{a,i}u_{b,j}-u_{a,j}u_{b,i})$, matching the super-PBW symmetrization of $R_-$ up to an overall nonzero normalization. Scaling the pairing or central identification absorbs any overall scalar, and naturality of left multiplication carries the generated *left* ideals to one another.

For a justification of the effect on ordinary torus characters (following the polynomial-functor transpose formalism of Sam–Snowden [5, (6.1.5), (7.4.3), §7.4] and Sam–VandeBogert [4, Proposition 4.1.2]), fix internal degree $d$. All degree-$d$ generators, products and relations above are formed by multilinear operations and signed permutations on $d$ column slots, with cokernels taken last. Over characteristic zero the multilinear coefficient is an $\mathfrak S_d$-module, recovery by tensoring over $\mathbb C[\mathfrak S_d]$ with $E^{\otimes d}$ is exact, and Schur-Weyl decomposition applies (one may first take at least $d$ columns). In odd columns the permutation action on the column tensors has the extra sign representation, with underlying column tensor parity shifted by $d$. Thus in an **ordinary trace** every coefficient of $s_\mu(x)$ now accompanies $s_{\mu^\mathsf{t}}(x)$; the row torus weights do not change. This also proves that passing to odd columns commutes with quotienting: no exactness of an infinite product or specialization at a fixed small dimension is being assumed. By the dual and ordinary Cauchy identities the involution in the $x$-alphabet sends
\[
 \prod_{i,a}(1+x_i a)=\sum_\mu s_\mu(x)s_{\mu^\mathsf{t}}(D)
 \quad\longmapsto\quad
 \sum_\mu s_\mu(x)s_\mu(D)=\prod_{i,a}(1-x_i a)^{-1}.
\]
The equality holds degreewise before specializing the number of columns. For $A(E)$, $h_1=P$ and $P=(-1)^d k$, as seen directly on the unshifted generators and degree-two center. The same holds on the tensor product of one-column modules. The finite pieces are semisimple as above; their matched torus characters give even full-group isomorphisms with the indicated tensor products. This proves the theorem.

## References

1. V. G. Kac, *Characters of typical representations of classical Lie superalgebras*, Communications in Algebra **5** (1977), 889–897, [doi:10.1080/00927877708822201](https://doi.org/10.1080/00927877708822201).
2. V. G. Kac, *Representations of classical Lie superalgebras*, Lecture Notes in Mathematics **676** (1978), 597–626, especially Theorem 1, [doi:10.1007/BFb0063691](https://doi.org/10.1007/BFb0063691).
3. S.-J. Cheng and W. Wang, *Dualities and Representations of Lie Superalgebras*, Graduate Studies in Mathematics **144**, AMS, 2012, especially Corollary 2.33 and Theorem 2.35.
4. S. V. Sam and K. VandeBogert, *An infinite-dimensional character coincidence between Lie algebras of type B and BC*, [arXiv:2503.18918v1](https://arxiv.org/abs/2503.18918v1), §§3.1, 4.1, 5–7; *Journal of Combinatorial Algebra* (2026), [doi:10.4171/JCA/133](https://doi.org/10.4171/JCA/133). The definitions analyzed here are those of the cited preprint version.
5. S. V. Sam and A. Snowden, *Introduction to twisted commutative algebras*, [arXiv:1209.5122](https://arxiv.org/abs/1209.5122) (2012), especially (6.1.5), (7.4.3), and §7.4.
