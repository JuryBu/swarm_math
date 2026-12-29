# Minimal periods of equivariant characteristic quasi-polynomials

## Abstract

For a finite group acting on an integral central arrangement, the minimum period of the permutation character is the least common multiple of the orders of the connected intersection layers on the surviving components of the fixed tori. "Surviving" excludes precisely the ambient components contained in an arrangement hypertorus. This gives exact prime-power tests, including mixed elementary divisors invisible to the unrestricted lattice and ordinary arrangement separately. We give an alternative formula using only integer matrices and divisor arithmetic, applicable also to the orbit-count quasi-polynomial. Unlike character evaluation at one element, Burnside averaging admits cancellation even after bad components have been removed. The proofs assemble existing toric-layer and saturation tools on the fixed cokernels: the fixed-point Smith formula of Uchiumi, the partial toric layer and bad-component deletion of Tran and Yoshinaga, and the degree-by-degree same-sign saturation argument of Higashitani, Tran, and Yoshinaga; none of those starting mechanisms is claimed as a new general principle.

## 1. What is being counted?

Let \(L\simeq\mathbb Z^\ell\), and let \(\alpha_1,\ldots,\alpha_n\in L^\vee\) be nonzero integral defining forms. Keep the forms, not merely their real kernels: rescaling a form need not preserve its mod-\(q\) zero set. Let a finite group \(\Gamma\) act on \(L\) preserving the signed set of forms. For \(q\ge1\) put
\[
 M_q=\{x\in L/qL:\alpha_i(x)\ne0\bmod q\ \text{for every }i\},
 \qquad f_g(q)=|M_q^g|.
\]
The character in question is \(g\mapsto f_g(q)\), not the orbit count \(b(q)=|\Gamma|^{-1}\sum_g f_g(q)\). A period means a period of the polynomial constituents (the values need not repeat); the zero function has minimum period one. Constituents are unique on any common refinement, since polynomials agreeing on an infinite arithmetic progression coincide. A character period is consequently a common constituent period of the evaluations: evaluation is injective on class functions, and conversely one may interpolate in the character vector space or use its fixed irreducible basis. Thus its minimum period is the lcm of the individual minimum periods.

In v3 of Uchiumi's paper the two questions are 2.10 and 2.12. The first literally asks for a divisor of *a* period: every pair qualifies, since an arbitrary known period may be multiplied by the proposed divisor. Immediately preceding it, divisibility is discussed for a period chosen without restriction, and an example exhibits failure at the minimum period. We give below the stronger divisibility-by-the-minimum criterion, equivalent to divisibility of **every** period. Asking instead whether the proposed integer **is** a period reverses this divisibility test.

## 2. Positive layer formula

Write \(T=L_\mathbb R/L\), additively; \(T[q]\simeq L/qL\) via \(x\mapsto x/q\). Let \(F_g=\ker(g-I:T\to T)\) and \(H_i=\ker(\alpha_i:T\to\mathbb R/\mathbb Z)\). These kernels are compact abelian Lie groups, potentially disconnected. All components \(A\) of \(F_g\) have dimension \(r_g=\dim\ker(g-I:L_\mathbb R\to L_\mathbb R)\). Discard \(A\) if \(A\subset H_i\) for some \(i\); equivalently it is covered by the union of the \(H_i\), since a finite union of proper closed affine subtori of smaller dimension has empty relative interior. On a remaining \(A\), form the finite poset of connected components \(Y\) of all nonempty intersections \(A\cap\bigcap_{i\in J}H_i\), including \(A\) for \(J=\varnothing\), ordered by reverse inclusion, identifying coincident layers. Write \(Y=y+U_Y\), where \(U_Y\) is the direction subtorus. Put
\[
 d(Y)=\operatorname{ord}(y+U_Y\text{ in }T/U_Y).
\]
The coset is torsion because the kernel of any integer matrix has finite component group; its connected identity component is exactly \(U_Y\). Since multiplication by \(q\) is surjective on \(U_Y\), the \(q\)-torsion points in \(Y\) number \(q^{\dim Y}\) if \(d(Y)\mid q\), and zero otherwise.

**Theorem 1.** With empty lcm equal to one, the minimum periods at \(g\) and of the character are
\[
 P_g=\operatorname{lcm}_{A\ {\rm surviving},\,Y\subseteq A}d(Y),
 \qquad P=\operatorname{lcm}_{g\in\Gamma}P_g.
\]
In particular \(v_p(P)\) is the largest \(v_p(d(Y))\) among surviving layers of all fixed sets, or zero if none exists.

**Proof.** On a surviving component incidence inversion gives
\[
 f_g(q)=\sum_{A}\sum_{Y\subseteq A}\mu(A,Y)\,[d(Y)\mid q]q^{\dim Y}. \tag{1}
\]
Indeed at each point \(x\) of \(A\), layers containing \(x\) are an interval down to the unique smallest connected intersection containing \(x\); the sum of the Möbius function on that interval is one for an uncovered point and zero otherwise. The interval from \(A\) to \(Y\) is a central real hyperplane intersection lattice: at a point of \(Y\) take the tangent hyperplanes of the restricted hypertori containing \(Y\), modulo its direction. Through a fixed point a connected affine subtorus is determined by its tangent space, and the component of an intersection through the point realizes the intersection of the tangent spaces. No full-dimensional restricted hyperplane occurs on a surviving component. Thus the geometric-lattice sign rule (or the no-broken-circuit formula) gives
\[
 (-1)^{r_g-\dim Y}\mu(A,Y)>0.
\]
For the rank-zero interval this is \(1\). Both bad-component deletion (Tran–Yoshinaga, Definition 3.3) and the partial layer formula (Tran–Yoshinaga, Theorem 4.8 in the preprint / Theorem 4.7 in the journal) already hold for lists in arbitrary finitely generated abelian groups; applied here to the images of the forms in the fixed cokernel \(L^\vee/(g-I)^*L^\vee\), they yield (1) with the explicit removal rule spelled out above.

All summands of any given degree \(k\) in (1) have the same sign. Let \(N\) be the lcm of the displayed orders. At \(q=N\) the absolute value of the degree-\(k\) coefficient is the sum of all its positive weights. For any constituent period \(h\), the coefficient at \(N+h\) equals that at \(N\), by uniqueness on the common refinement. Attaining that sum forces \(d(Y)\mid N+h\) for every layer of that degree, so \(d(Y)\mid h\). Conversely \(N\) plainly works. This degree-by-degree maximal-coefficient saturation argument is due to Higashitani–Tran–Yoshinaga (Section 6, Claim 6.3 and equation (6.4)) in the ordinary central case; combining it with the Tran–Yoshinaga bad-component deletion on the fixed cokernel yields \(P_g\) immediately for each \(g\), and the character assertion follows from Section 1. \(\square\)

**Interpretation without coordinates on the torus.** Put \(D=L^\vee\),
\(D_{g,J}=D/((g-I)^*D+\sum_{j\in J}\mathbb Z\alpha_j)\), and \(K_J=\operatorname{Tor}D_{g,J}\) for this \(g\). Since \(T=\operatorname{Hom}(D,\mathbb R/\mathbb Z)\), components of the stacked kernel are indexed by \(\tau\in\operatorname{Hom}(K_J,\mathbb Q/\mathbb Z)\): restriction is surjective, and its fiber is a connected torus. The order of the component is exactly the order of \(\tau\). Let \(I_0\) consist of indices whose images in \(D_{g,\varnothing}\) are torsion, including zero, and let \(\bar\alpha_{i,J}\) be their images in \(K_J\). The ambient component of \(\tau\) survives precisely when
\[
                 \tau(\bar\alpha_{i,J})\ne0\quad(i\in I_0). \tag{2}
\]
Indeed these and only these forms are constant on a component of \(F_g\). Their values are obtained by restriction along \(K_\varnothing\to K_J\); no injectivity of that map is needed. Consequently one may take the lcm of the orders of all characters passing (2), over all \(g,J\). Duplicates are immaterial. This is a test on finite abelian groups and distinguished elements, independent of \(q\), not a search for a shift of the values of the quasi-polynomial.

Let \(n_A\) be the ordinary lcm of the exponents of \(K_J\) for \(g=1\); let \(n_\Gamma\) be the lcm of \(\exp K_\varnothing\) over \(g\), and put \(L_0=\operatorname{lcm}(n_A,n_\Gamma)\). Exponents of trivial groups are one. For \(g=1\) every layer is available: \(D\) is torsion-free and the forms are nonzero. The dual of each finite abelian group contains a character of its exponent. Hence \(P_1=n_A\), the no-collapse theorem for central integral arrangements. For empty arrangement similarly \(P=n_\Gamma\). In general:
* \(n_\Gamma\mid P\) iff for every \(p^a\parallel n_\Gamma\) some surviving pair \((g,Y)\) has \(p^a\mid d(Y)\). Witnesses need not be top-dimensional or come from a particular \(g\). For "\(n_\Gamma\) is a period", require instead that **all** surviving orders divide \(n_\Gamma\).
* \(P=L_0\) iff all surviving orders divide \(L_0\) and each prime power required by \(n_\Gamma\) but not already supplied to full exponent by \(n_A\) has such a witness. A strict divisor occurs iff all orders divide \(L_0\) and some required valuation is missing. A strict multiple occurs iff all required valuations are met and some surviving order has an excess valuation (possibly at a new prime). Missing and excess valuations can coexist.
* The coefficient of degree \(r_g\) in \(f_g\) counts surviving ambient components whose orders divide \(q\) (vanishing identically when no ambient component survives, and possibly vanishing on individual residue classes). An order occurring only in a bad ambient component can disappear in any degree. On good components no two layers in the same degree cancel. A stacked exponent larger than \(L_0\) is only a *candidate* for a jump: test its finite characters by (2).

## 3. An arithmetic formula, averaging, and roots of unity

In column-vector coordinates stack the rows of \(g-I\) and the rows \(\alpha_j\), \(j\in J\), to form \(B_{g,J}\). Transposition yields Uchiumi's side-by-side column convention with the corresponding row action. Let \(s_1|\cdots|s_u\) be its positive Smith entries and \(k=\ell-u\). Its kernel on \((\mathbb Z/q)^\ell\) has size \(q^k\prod_i\gcd(q,s_i)\). This is the summand underlying Uchiumi's equation (2.2). More generally, the equations cutting out each fixed set make this a homogeneous truncated arrangement in the sense of Chen and Wang (who studied the raw lcm period versus exact minimal period in Section 4, Problem 1 and Proposition 4.1, and gave a raw-period drop in Example 4.2); Cao and Fu also give counting formulas and an upper-bound raw period (not in general minimal) for nonhomogeneous truncations. We use only the homogeneous case and determine the exact minimal period. The entries can be computed as successive ratios of gcds of square minors even in the rank-deficient case. Define \(e_{g,J}=s_u\) or \(1\) if \(u=0\), and \(N=\operatorname{lcm}_{g,J}e_{g,J}\). For \(d\mid e_{g,J}\) set
\[
 t_{g,J}(d)=\sum_{c\mid d}\mu_{\mathbb N}(d/c)\prod_i\gcd(c,s_i);
\]
set it to zero for other \(d\). This counts torsion characters of *exact* order \(d\), by inversion of the number killed by \(c\). Use the degree-specific signed sums
\[
 C_{g,k,d}=\sum_{J:\,\ell-\operatorname{rank}B_{g,J}=k}(-1)^{|J|}t_{g,J}(d),
 \qquad \overline C_{k,d}=|\Gamma|^{-1}\sum_g C_{g,k,d}.
\]
Then \(f_g(q)=\sum_{k,d} C_{g,k,d}[d\mid q]q^k\) by inclusion-exclusion; replacing \(C_g\) by \(\bar C\) gives \(b\). Comparing with (1) gives
\[
 C_{g,k,d}=\sum_{Y:\dim Y=k,\ d(Y)=d}\mu(A_Y,Y)
\]
on surviving ambient components: the representation in indicators is unique by divisor Möbius inversion, after isolating each polynomial degree by constituent uniqueness. This identifies precisely what the raw inclusion-exclusion can cancel.

**Theorem 2.** For either a single evaluation (\(C=C_g\)) or the orbit count (\(C=\bar C\)), the minimum period is
\[
 {\rm lcm}\{d:\exists k,\ C_{k,d}\ne0\}
 ={\rm lcm}\{e:\exists k,\ H_{k,e}\ne0\},\qquad
 H_{k,e}=\sum_{\substack{d\mid N\\e\mid d}}C_{k,d}/d. \tag{3}
\]
The series \(\sum_{q\ge1}f(q)z^q\) has a pole at a primitive \(e\)-th root exactly when some \(H_{k,e}\ne0\); its order there is \(1+\max\{k:H_{k,e}\ne0\}\). Formula (3), or the largest \(p\)-valuation over either support, works also when signs from distinct group elements disagree.

**Proof.** The identity \([d\mid q]=d^{-1}\sum_{\lambda^d=1}\lambda^q\) assigns precisely the coefficient \(H_{k,e}\) to each primitive \(e\)-th Fourier mode at degree \(k\). Distinct roots give independent characters on \(\mathbb Z/N\), and constituent uniqueness distinguishes different degrees. The period is the lcm of their orders: for any candidate period \(h\), a nonzero mode forces \(\lambda^h=1\). The two supports have identical maximal elements in the divisibility order (for a maximal supported \(d\), \(H_{k,d}=C_{k,d}/d\) in the appropriate degree; every supported frequency divides some supported order). Finally \(\sum_{q\ge1}q^k(\lambda z)^q\) is obtained by \(k\) applications of \(z\,d/dz\) to \(\lambda z/(1-\lambda z)\); the leading pole of order \(k+1\) cannot be canceled by lower degrees, and inversion of a primitive root preserves its order (matching the standard correspondence between minimal periods of quasi-polynomials and root-of-unity poles of their generating functions; see Beck–Sam–Woods, Theorem 4 and Lemma 9). \(\square\)

## 4. Separating the phenomena

1. **Ambient collapse.** On \(\mathbb Z^2\) take \(-I\), and the three forms \(x,y,x-y\). Every two-torsion point is covered, so the nonidentity evaluation vanishes. The identity gives \((q-1)(q-2)\), hence \(P=1<L_0=2\). Adjoining \(s\) fixed free coordinates multiplies all evaluations by \(q^s\), giving a family. With just the form \(x\), the nonidentity evaluation is \(2[2\mid q]\), the identity is \(q^2-q\), and \(P=L_0=2\). The same extensions give equality in arbitrary higher ranks.
2. **Lower-degree removal without killing the evaluation.** In \((x,y,z)\), take \(g=(-x,-y,z)\) and the forms \(y,x+y,x+2z,-x+2z\). Torsion-only restrictions force \(y=1/2,x=0\) on the only good component. There the last pair removes \(z=0,1/2\), so \(f_g(q)=[2\mid q](q-2)\). A bad component with \(x=1/2\) has a cut at a quarter point, so the raw stacked order 4 genuinely occurs at dimension zero but no order 4 survives for \(g\). At the identity \(P_1=4\); the character still sees 4. Distinguishing these two claims is essential.
3. **Unbounded mixed jump, including prime powers.** On \(m\ge2\) cyclically permuted coordinates take the single primitive form \(\sum x_i\). For every power of the cycle with \(a\) cycles of length \(h=m/a\), the fixed lattice mod \(q\) consists of \(a\) independent coordinates and the form restricts to \(h\) times their sum. Thus \(f_g(q)=q^a-q^{a-1}\gcd(h,q)\). Both baseline periods equal one (permutation fixed equations have saturated row span). The generator yields minimum period \(m\), and the minimum for each power divides \(m\). Hence \(P=m\). The orbit period is also \(m\): the degree-zero terms from generators have a nonzero order-\(m\) contribution, all of one sign, and no positive terms at that nonconstant frequency. With \(m=4\), order 4 is not detectable by a test recording only which primes divide an exponent.
4. **Averaging can erase a whole period.** Let a transposition swap coordinates. For \(t\ge1\) take the two primitive rows \((t+1,t),(t,t+1)\). Their determinant is \(h=2t+1\). The identity evaluation is \(q^2-2q+\gcd(h,q)\); the swap evaluation is \(q-\gcd(h,q)\). Their common minimum period is \(h\) (also the minimum of each), while the orbit count is \(q(q-1)/2\), period one. Even a topological sign argument for each element cannot be applied unchanged to its average.
5. **Two baseline primes jointly witnessed.** Under quarter-turn rotation of \(\mathbb Z^2\), the forms \(2x-y,x+2y\) give \(P_1=5\). Each of the three nonidentity evaluations equals \([2\mid q]\). Thus \(P=L_0=10\), although no individual evaluation has minimum period 10. This is Uchiumi's Example 2.13.
6. **Incomparability under divisibility.** Take the product of the first collapse example and the three-cycle sum example, with the union of the two pulled-back arrangements and the product group. The ordinary arrangement has period one, the lattice character has period two, and \(P=3\): all evaluations factor, hence have period dividing three; evaluating at the identity of the first group and a generator of the second gives \((q-1)(q-2)(q-\gcd(3,q))\) of minimum period three. Thus an integer comparison alone can obscure simultaneous missing and excess valuations.

The examples are illustrations; none is used to infer an all-rank theorem. The input is central with an integral linear action. The sign and survival statements are not assertions about arbitrary affine deformations or nonpermutation characters.

## References

* R. Uchiumi, *The characteristic quasi-polynomials of hyperplane arrangements with actions of finite groups*, [arXiv:2508.10236v3](https://arxiv.org/abs/2508.10236v3), §§2.2–2.4, equation (2.2), Questions 2.10 and 2.12; J. Algebra 715 (2027), 747–779, [doi:10.1016/j.jalgebra.2026.11.016](https://doi.org/10.1016/j.jalgebra.2026.11.016).
* T. N. Tran and M. Yoshinaga, *Combinatorics of certain abelian Lie group arrangements and chromatic quasi-polynomials*, J. Combin. Theory Ser. A 165 (2019), 258–272; [arXiv:1805.03365](https://arxiv.org/abs/1805.03365), Definition 3.3, Theorem 4.8 (journal Theorem 4.7).
* A. Higashitani, T. N. Tran, M. Yoshinaga, *Period collapse in characteristic quasi-polynomials of hyperplane arrangements*, IMRN 2023, 8934–8963, [doi:10.1093/imrn/rnac104](https://doi.org/10.1093/imrn/rnac104), Theorem 1.2 and Section 6, Claim 6.3, equation (6.4).
* B. Chen and S. Wang, *Comparison on the coefficients of characteristic quasi-polynomials of integral arrangements*, J. Combin. Theory Ser. A 119 (2012), 271–281, [doi:10.1016/j.jcta.2011.09.001](https://doi.org/10.1016/j.jcta.2011.09.001), Section 4, Problem 1, Proposition 4.1, Example 4.2.
* M. Beck, S. V. Sam, and K. M. Woods, *Maximal periods of (Ehrhart) quasi-polynomials*, J. Combin. Theory Ser. A 115 (2008), 517–525; [arXiv:math/0702242](https://arxiv.org/abs/math/0702242), Theorem 4 and Lemma 9.
* H. Kamiya, A. Takemura, H. Terao, *Periodicity of hyperplane arrangements with integral coefficients modulo positive integers*, J. Algebraic Combin. 27 (2008), 317–330.
* R. Uchiumi and M. Yoshinaga, *The quasi-polynomiality of mod \(q\) permutation representations for a linear finite group action on a lattice*, [arXiv:2409.01084](https://arxiv.org/abs/2409.01084), Theorem 2.5.
* Y. Cao and H. Fu, *Characteristic quasi-polynomials of truncated arrangements*, [arXiv:2601.02912](https://arxiv.org/abs/2601.02912), Theorem 2.4 and introduction on the central truncations of Chen and Wang.
