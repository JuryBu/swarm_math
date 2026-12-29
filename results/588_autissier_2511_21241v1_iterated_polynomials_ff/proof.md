# Counting compositional powers over a fixed finite field

## Abstract

Let \(I(N,r)\) be the set of polynomials of degree at most \(N\) over \(\mathbb F_q\) that are \(r\)-fold self-compositions. For \(n=\lfloor N^{1/r}\rfloor\) we prove
\[
 0\le q^{n+1}-|I(N,r)|\ll_q q^{n+1}\frac{\log^2(2+n)}{n}.
\]
In particular the normalized limit asked for by Autissier, Furter and Yasinsky equals one. The exceptional set of roots in our bound is independent of \(r\ge2\). The proof uses the off-diagonal equal-fiber curve and a finite-field sieve for isolated simple branch values; it includes degrees and iteration orders divisible by the characteristic. In prime-to-characteristic degree we also give an exact fiber formula and count. The error bound in arbitrary characteristic is not asserted to be optimal.

## 1. The problem and the result

Write \(k=\mathbb F_q\), \(p=\operatorname{char}k\), \(P^{[j]}\) for the coefficient of \(t^j\) in \(P(x+t)\), and \(P^{\circ r}\) for iteration, with zeroth iterate \(x\). All equalities are polynomial identities, not equalities as functions on \(k\). Include the zero polynomial among constants. The finite-field question of Autissier, Furter and Yasinsky [1, §1.5] concerns the set \(I(N,r)=\{P^{\circ r}:P\in k[x],\deg P^{\circ r}\le N\}\), without monicity restrictions.

**Theorem 1.** Of the \((q-1)q^n\) polynomials of exact degree \(n\), all but a proportion \(O_q(\log^2(2+n)/n)\) are the unique \(k\)-polynomial root of each of their compositional powers, simultaneously for every \(r\ge2\). Consequently the estimate in the abstract holds. In particular \(q^{-n-1}|I(n^r,r)|\to1\).

The geometry behind the estimate is simple: a curve of genus greater than one cannot admit a separable endomorphism of degree greater than one. We first extract such an endomorphism from a putative collision.

## 2. Rigidity from the equal-fiber curve

Work temporarily over an algebraic closure \(K\) of \(k\). For a separable polynomial (here meaning \(P'\ne0\)) of degree \(n\ge2\), set
\[
 D_P(X,Y)=\frac{P(X)-P(Y)}{X-Y}.
\]
Suppose \(D_P\) is irreducible over \(K\) and its smooth projective model \(C\) has genus \(g>1\). Both coordinate functions \(x,y\) on \(C\) are nonconstant. The extension \(K(C)/K(x)\) is separable of degree \(n-1\): at the generic point \(P(Y)-P(x)\) has no multiple root (a critical value is constant).

**Lemma 2.** If \(Q^{\circ r}=P^{\circ r}\) for \(r\ge2\), then \(Q=L\circ P\) for an affine linear \(L\), and \(P\circ L=M\circ P\) for an affine linear \(M\). If \(P,Q\) are defined over \(k\), so are \(L,M\).

*Proof.* Equality of degrees gives \(\deg Q=n\); the chain rule gives \(Q'\ne0\). For the generic pair \((x,y)\) on \(C\), \(x\ne y\) and \(P(x)=P(y)\). Choose the smallest \(j\ge0\) such that \(Q^{\circ j}(x),Q^{\circ j}(y)\) are distinct but become equal on the next application of \(Q\). Such \(j\le r-1\) exists, by equality of the \(r\)-th iterates. For this new pair, the \(r\)-th iterates under \(P\) again agree, since its first \(Q\)-images agree. Thus after another \(i\ge0\) applications of \(P\) we have distinct coordinates which become equal under \(P\). With \(H=P^{\circ i}\circ Q^{\circ j}\), this gives a dominant self-map of \(C\) with coordinates \(H(x),H(y)\). The image is dense in the same curve by irreducibility and nonconstancy. A dominant rational map of smooth projective curves extends everywhere. Its degree is \(\deg H\), by the tower rule applied to \(x\) and \(H(x)\) and cancellation of \([K(C):K(x)]\). It is separable: the tower \(K(C)/K(x)/K(H(x))\) is separable. Riemann–Hurwitz implies \(\deg H=1\), so \(i=j=0\). Therefore \(D_P\mid D_Q\), and equal degrees imply proportionality. Comparing polynomial differences gives \(Q=L\circ P\).

Cancel the rightmost \(P\) in the iterate identity to get \(P^{\circ(r-1)}=Q^{\circ(r-1)}\circ L\). The pair \(L(x),L(y)\) is still distinct and coalesces under \(Q^{\circ(r-1)}\). Its last distinct pair, after \(j'\) applications of \(Q\), lies on \(D_Q=0\), the same curve \(C\). The separable self-map with coordinate polynomial \(Q^{\circ j'}\circ L\) again has degree one. Hence \(j'=0\) and \(P(L(x))=P(L(y))\). Proportionality of divided differences yields \(P\circ L=M\circ P\). Descent follows directly by comparing leading and constant coefficients. \(\square\)

The affine intertwiners in the next paragraph are classical; see Masuda and Zieve [5, Theorem 1.1]. We record the counting argument. For nonidentity \(L=ux+v\) over \(k\), the equation \(P\circ L=M\circ P\) has few solutions. The slope of \(M\) must be \(u^n\). If \(u\ne1\), let \(b=v/(1-u)\), and let \(s>1\) be the order of \(u\). In \(P(b+z)\) the nonconstant terms have exponents \(i\equiv n\bmod s\). There are \(O_q(q^{n/2+2})\) possibilities. If \(u=1\), \(v\ne0\), the equation reads \(P(x+v)=P(x)+w\). Then
\[
 P(x)=(w/v)x+B(x^p-v^{p-1}x).
\]
Indeed \(T=x^p-v^{p-1}x\) is invariant, and \(k[x]=\bigoplus_{j=0}^{p-1}k[T]x^j\) by division. In a nonconstant-in-\(x\) expression in this basis the largest \(j\ge1\) gives nonzero leading difference coefficient \(jv\) at \(x^{j-1}\). This proves the claimed invariant ring. There are \(O_q(q^{n/p+2})\) solutions. Summing over the fixed affine group gives \(O_q(q^{n/2+2})\) exceptions. It remains to ensure the hypotheses on \(C\) for almost all \(P\).

## 3. A branch-value criterion

Call \(t\in K\) *clean* if \(P'(t)=0\), \(P^{[2]}(t)\ne0\), and no other critical point has the same image. Thus the fiber of \(P(t)\) has precisely one point of ramification index two, including in characteristic two. We exclude \(P'\equiv0\).

**Lemma 3.** If a degree \(n\ge5\) polynomial is indecomposable over \(k\) and has three distinct clean critical values, then \(D_P\) is absolutely irreducible and \(C\) has genus greater than one.

*Proof.* The polynomial \(P(X)-z\), over \(k(z)\) with \(z\) transcendental, is separable and transitive of degree \(n\); write \(G\) for its arithmetic monodromy group. An intermediate field between \(k(P(x))\) and \(k(x)\) is rational by Lüroth's theorem. The place below \(x=\infty\) is rational and is the unique place above the pole of \(P\) in the intermediate field. Choose a rational parameter with this place as its sole simple pole. This parameter is a polynomial in \(x\), because its only pole upstairs is at infinity. The expression for \(P\) in the parameter is likewise polynomial. Thus a proper intermediate field gives a decomposition over \(k\) with both degrees greater than one. By the point-stabilizer/block correspondence, \(G\) is primitive.

Over the completion \(K((w))\) at a clean critical value \(w=z-P(t)\), the local algebra \(K((w))[X]/(P(X)-z)\) splits into one separable quadratic field extension (since \(P(t+s)-P(t)=c_2 s^2+\cdots\) with \(c_2\ne0\) and \(P'\not\equiv0\)) and \(n-2\) copies of \(K((w))\). Even when \(p=2\), where this quadratic ramification is wild rather than tame, the unique quadratic factor is Galois of degree two, so the local decomposition (and inertia) group in the geometric normal closure acts on the \(n\) sheets by a single transposition of orbit type \((2,1,\ldots,1)\). In a primitive group the conjugate transpositions form edges of a connected graph: its connected components are blocks, and some component has at least two vertices. Edge transpositions generate the symmetric group. The geometric group is normal in \(G\) and contains the transposition, hence contains these conjugates and is \(S_n\). In particular the stabilizer of one sheet is transitive on the others; this says exactly that \(D_P(x,Y)\) is irreducible over \(K(x)\). Its leading \(Y\)-coefficient is constant, so it is irreducible over \(K[X,Y]\).

Each clean value has one critical preimage \(t\) and \(n-2\) simple preimages \(a\). At each \((a,t)\) the curve is smooth, since \(P'(a)\ne0\) and \(a\ne t\). The projection to \(x\) has ramification index two there: \(y-t\) is a parameter and \(P(x)-P(a)=P(y)-P(t)\) has order two. Every such point contributes at least one to the effective different divisor (and at least two when \(p=2\), so no tame \(e-1\) equality is assumed). The three disjoint fibers give
\[
 2g-2\ge-2(n-1)+3(n-2)=n-4>0.
\]
\(\square\)

Decomposables of exact degree \(n\) over \(k\) number \(O_q(nq^{n/2+2})\). Indeed in a decomposition of degrees \(u,v\ge2\) we may normalize the right component to be monic with constant zero, absorbing both removed scalars into the left component. There are at most \(q^{u+v}\) choices, \(uv=n\), and \((u-2)(v-2)\ge0\) gives \(u+v\le n/2+2\).

## 4. A sieve at closed points

The removal of high-degree interfering points below uses the characteristic-\(p\) decoupling idea of closed-point sieves, as in Poonen [7].

**Lemma 4.** For a uniformly chosen polynomial in \(k[x]_{\le n}\), the probability of failing to have three distinct clean critical values, or of having zero derivative, is \(O_q(\log^2(2+n)/n)\).

*Proof.* It suffices to work with large \(n\). Write
\[
 K_0=\lceil4\log_q(n+2)\rceil,\quad T=2\lceil12\log(n+2)\rceil,\quad
 L=\lfloor n/(6pT)\rfloor,
\]
and use the monic irreducibles \(h\) of degree \(K_0\le k_0\le L\). Choose one root \(t\) of each. The event \(A_h\) is
\[
 P'(t)=0,\qquad P^{[2]}(t)\ne0,\qquad [k(P(t)):k]=k_0.
\]
Here the field denoted \(k\) is the base field. Put \(b_j=\#\{a\in\mathbb F_{q^j}:[k(a):k]=j\}\). The map \(P\mapsto (P(t),P'(t),P^{[2]}(t))\) on \(k[x]/h^3\) is a \(k\)-linear isomorphism onto the three residue-field coordinates: its kernel before quotienting is \(h^3\), by separability and conjugacy, and dimensions agree. The Chinese remainder theorem gives joint independence on any at most \(T\) such places, since the total modulus degree is at most \(3TL\le n+1\). We have
\[
 a_h=\Pr(A_h)=q^{-k_0}(1-q^{-k_0})\,b_{k_0}/q^{k_0}.
\]
There are \(b_j/j\) places of degree \(j\), and \(0\le q^j-b_j\le\sum_{i\le j/2}q^i\). Consequently
\(\mu=\sum_h a_h=\log(L/K_0)+O_q(1)\), and \(\mu\le1+\log n\).

For clarity, let \(B_h\) be independent Bernoulli events with these marginal probabilities. By equality of joint moments through order \(T\), the even-order Bonferroni upper bound for absence of all \(A_h\) equals that for all \(B_h\). Subtract the lower bound of order \(T-1\) for the independent events. The difference is the elementary symmetric sum of degree \(T\), at most \(\mu^T/T!\). Thus
\[
 \Pr(\text{no }A_h)\le e^{-\mu}+(e\mu/T)^T
 \ll_q K_0/L+n^{-4}\ll_q \log^2(n)/n.
\]

We must remove candidates whose values collide with a second critical point. Within one closed point this cannot happen, because the image has full degree \(k_0\). For a distinct closed point \(h'\) of degree \(m\), such a collision requires \(k_0\mid m\), in particular \(m\ge k_0\). Choose one representative \(z\) for \(h'\) and allow any of the \(k_0\) conjugate target values. When \(3k_0+2m\le n+1\), CRT at \(h^3(h')^2\) bounds the probability for this ordered pair of places by \(q^{-k_0}k_0q^{-2m}\): at \(z\) both derivative zero and the specified value are required. The sum over places is at most
\[
 \sum_{k_0\ge K_0}\sum_{m\ge k_0}q^{-m}/m=O_q(q^{-K_0}).
\]

For the remaining degrees, decompose \(P=V+W^p\) by separating the exponents divisible by \(p\). The coefficients of \(W\), of degree at most \(D=\lfloor n/p\rfloor\), are uniform and independent of \(V\), since \(k\) is perfect. The event \(V'=0\) means \(V=0\), of probability \(q^{D-n}\). Otherwise condition on \(V\). There are at most \(n^2\) ordered pairs of geometric roots \(t,z\) of \(V'\). For a pair in distinct closed points with degrees as above, condition further on \(W(t)\). The remaining choices of \(W\) form a coset of \(h\,k[x]_{\le D-k_0}\); evaluation at \(z\) has rank \(\min(m,D-k_0+1)\), since \(h(z)\ne0\). The probability that \(P(z)=P(t)\) is at most \(q^{-\min(m,D-k_0+1)}\), Frobenius being bijective on the residue field at \(z\). For large \(n\), \(m>(n+1-3L)/2\) and \(k_0\le L\) give rank at least \(n/(4p)\). The geometric pair count already includes all conjugates. These collisions cost \(O(n^2q^{-n/(4p)})\). Outside the exceptional events, one \(A_h\) gives \(k_0\ge3\) distinct clean critical values. \(\square\)

Conditioning on exact degree costs the fixed factor \(q/(q-1)\). Lemmas 2–4, the decomposition count and the affine count give the first assertion of Theorem 1. For the second, degrees of nonconstant polynomials multiply under composition, while constants iterate to themselves. Distinct root degrees cannot collide. The deficit in image size is at most the number of nonsingleton inputs. For root degrees below \(n/2\) use the trivial count \(O_q(q^{n/2+1})\); from \(n/2\) through \(n\) sum the degree-wise estimate geometrically. For \(n^r\le N<(n+1)^r\) the image is exactly the same as for \(n^r\). This proves the theorem.

## 5. Exact formula at tame degrees

Let \(n\ge2\) with \(p\nmid n\), \(S_j=1+n+\cdots+n^{j-1}\), and \(M=\gcd(S_r,q-1)\). For \(P=a_nx^n+\cdots+a_0\) put \(\beta=-a_{n-1}/(na_n)\), and write \(G(z)=P(\beta+z)-\beta=\sum g_i z^i\).

Over an algebraically closed field, the common-iterate structure in this prime-to-characteristic setting is classical (Dorfer and Woracek [6, Theorem 4.3], generalizing Ritt; that result does not by itself supply the exact finite-field Möbius count below). The affine-postcomposition part also follows from [2, Theorem 4.5] applied at each cut. We include an elementary self-contained proof over \(k\) to make the fiber and its count explicit.

**Proposition 5.** The entire fiber of \(P^{\circ r}\) consists of
\[
 Q(\beta+z)=\beta+uG(z),\quad u\in k^\times,\quad
 u^{S_r}=1,\quad u^{n-i}=1\ \text{whenever }g_i\ne0 .
\]
Its size is the gcd of \(M\) and all the displayed differences \(n-i\).

*Proof.* If a polynomial has two decompositions with right factors of the same degree \(e\) and left degree \(b\) prime to \(p\), normalize both right factors to be monic and original (constant zero). If their difference has degree \(j\ge1\), the difference of their \(b\)-th powers has degree \(e(b-1)+j\) with nonzero top coefficient. The two outer leading coefficients agree, and all lower outer terms have degree at most \(e(b-1)\), contradiction. Thus the normalized factors coincide. Apply this observation to each cut in \(P^{\circ r}=Q^{\circ r}\): \(Q^{\circ j}=L_j\circ P^{\circ j}\), with affine \(L_0=L_r=\mathrm{id}\) at the endpoints and affine \(L_j\) for intermediate indices. Right cancellation gives \(Q\circ L_j=L_{j+1}\circ P\). Output affine change does not affect the centroid \(\beta\); precomposition by \(L\) carries the centroid to \(L^{-1}(\beta)\), by comparing the \(x^{n-1}\) coefficients. As \(Q=L_1\circ P\), every \(L_j\) fixes \(\beta\). Writing its slope as \(u_j\), the leading coefficients give \(u_1=u,\ u_{j+1}=uu_j^n\), hence \(u_j=u^{S_j}\). The equation at \(j=1\) gives \(G(uz)=u^nG(z)\), and \(u_r=1\). Conversely the displayed conditions give \(G(u^e z)=u^{en}G(z)\) for all integers \(e\); applying the recursion yields the same \(r\)-th iterate. \(\square\)

For \(s\mid M\) let \(N_s\) count inputs with fiber size divisible by \(s\). Then
\[
 N_1=(q-1)q^n,\qquad N_s=q(q-1)q^{\lfloor n/s\rfloor}\quad(s>1).
\]
Indeed for \(s>1\) choose the centroid and the nonzero leading coefficient; in its coordinates the only additional allowable powers are \(n-s,n-2s,\ldots\) down to positive exponents, since \(\gcd(n,s)=1\). The coefficient at \(n-1\) automatically vanishes and each polynomial has exactly one centroid. By Möbius inversion the number of distinct iterates of exact input degree \(n\) is
\[
 A_{n,r}=\sum_{s\mid M}\frac1s\sum_{s\mid m\mid M}\mu(m/s)N_m.
\]
If \(M=1\) there is no deficit. Otherwise, with \(\ell\) the least prime divisor of \(M\), the leading deficit is \((1-1/\ell)N_\ell\), with remainder \(O_q(\sum_{m\mid M,\ m>\ell}N_m)\), zero for an empty sum. This follows by collecting coefficients of \(N_m\); they are bounded in terms of \(q\), and \(\ell\) is the least nontrivial divisor. This is an exact formula, and gives a sharp first loss on each tame arithmetic class.

## 6. Wild fibers and scope of the estimate

There is a finite exact description of each exceptional fiber using ordinary divisors and linear triangular tests. For a given nonconstant target \(F\) of degree \(n^r\), \(n\ge2\), form all monic degree-\(n\) divisors \(B\) of \(F(X)-F(0)\) with \(B(0)=0\). For each \(a\in k^\times,b\in k\) put \(H=aB+b\). Define the following linear right-quotient operation on a working polynomial \(U\): if the leading positive degree is not divisible by \(n\), reject. For leading degree \(jn\) and coefficient \(c\), subtract \(c\,a^{-j}H^j\) (ordinary power) and add \(c\,a^{-j}Y^j\) to the quotient; strip until constant, adding that constant. This gives the unique \(A\) satisfying \(U=A(H)\), or rejects by degree. Starting with \(F\), take this quotient \(r\) times. Retain \(H\) precisely when the last quotient is \(Y\). This uses only univariate factorization and triangular coefficient elimination; it need not construct any proposed iterate. It enumerates each root once: in a true decomposition \(F=A(H)\), \(H-H(0)\) divides \(F-F(0)\) and its monic associate is \(B\); the successive quotients are forced. Conversely the quotients telescope to the desired identity. Degrees which are not perfect \(r\)-th powers cannot occur. For constant targets there is just the target itself. The fiber of \(ux+v\) with \(u\ne0\) is explicitly
\[
 \{ax+b:\ a^r=u,\ (1+a+\cdots+a^{r-1})b=v\}.
\]

Wild fibers need not be rotations about any centroid or even affine output twists. For every \(a\in\mathbb F_4^\times\), \(P_a=ax^2+x\) has square \(x^4+x\). Distinct members cannot be affine output twists: the linear coefficient would force the multiplier to equal one. These are exactly the roots, since the square of \(ax^2+bx+c\) has linear coefficient \(b^2\), forcing \(b=1\), and constant term then \(ac^2\), forcing \(c=0\).

For contrast, if \(p\mid r\) and \(n\ge1\), the total deficit through degree \(n\) is at least
\[
 (1-1/p)\,q^{\lfloor n/p\rfloor+1}.
\]
For fixed \(v\ne0\) consider \(P=x+B(x^p-v^{p-1}x)\). These commute with the translation by \(v\). Output translation partitions this family into \(p\)-element orbits of equal \(r\)-th powers. This yields the bound regardless of other collisions. For \(q=r=2\) it gives the deficit \(2^{\lfloor n/2\rfloor}\) as a *lower bound*, not a proof of equality.

A concrete wild-degree singleton is \(P=x^8+x^7+x^3+x\) over \(\mathbb F_2\). Its derivative is \((x^3+x+1)^2\). Globally \(P^{[2]}(x)=x^5+x\); at the three roots \(t\) of this irreducible cubic, \(P(t)=t\) and \(P^{[2]}(t)=t^5+t=t^2+1\ne0\), so all three values are clean. In a decomposition of outer/inner degrees \((2,4)\) or \((4,2)\) the derivative degree is at most \(2\) or \(4\), respectively, not \(6\). There is no affine symmetry with nonidentity input: \(P(x+1)-P(x)\) has degree six. Lemmas 2 and 3 therefore give uniqueness for every \(r\). This uses neither a formal coordinate at infinity nor a division by \(r\).

### A restriction on non-affine wild collisions

There is an additional useful bridge between the tame formula and the general sieve. Write \(e=v_p(n)\). If \(P\) is indecomposable over \(k\) and \(n>p^{(r-1)e}\), its fiber is exactly described by the following affine-chain test: take \(L_0=\mathrm{id}\), choose an affine \(L_1\) over \(k\), put \(Q=L_1\circ P\), and require affine \(L_j\) with
\[
 Q\circ L_j=L_{j+1}\circ P\quad(0\le j<r),\qquad L_r=\mathrm{id}.
\]
At each step \(L_{j+1}\), if it exists, is unique from the top and constant coefficients. Sufficiency follows by iteration.

For necessity, use the common-composite theorems of Beals, Wetherell and Zieve [2, Theorems 3.1 and 4.1]: for two degree-\(n\) polynomials \(P,H\) with a common composite, the minimal-degree common composite \(B\) generates both \(k(P)\cap k(H)=k(B)\) and \(k[P]\cap k[H]=k[B]\). Since \(B\in k[P]\) and Theorem 4.1 provides a common composite of degree \(np^b\) for some \(b\ge0\), the minimal degree \(\deg B\) is simultaneously a multiple of \(n\) and a divisor of \(np^b\), hence \(\deg B=np^a\) for some \(a\ge0\). If a common composite has degree \(n^s\), then \(np^a=\deg B\mid n^s\), so \(p^a\mid n^{s-1}\). Moreover, any polynomial \(H\in k(P)\cap k[x]\) must lie in \(k[P]\) (writing \(H=U(P)/V(P)\) with coprime \(U,V\in k[T]\), coprimality persists upon substituting the nonconstant polynomial \(P\), forcing \(V\) to be constant), and equal degrees then force \(H\) to be an affine output twist of \(P\). Hence, if \(H\) is not an affine output twist of \(P\), the field \(k(P,H)\) strictly contains \(k(P)\). Indecomposability of \(P\) over \(k\) then implies \(k(P,H)=k(x)\) by the Lüroth and infinity-pole argument of Lemma 3 (which uses no separability hypothesis). Base extension of a finite-dimensional vector-space spanning set now gives
\[
 n=[k(P,H):k(P)]\le[k(H):k(B)]=p^a\le p^{(s-1)e}.
\]
Apply the contrapositive with \(s=r\) to obtain \(Q=L_1\circ P\). Inductively, once \(Q^{\circ j}=L_j\circ P^{\circ j}\), cancel to get \(P^{\circ(r-j)}=Q^{\circ(r-j)}\circ L_j\). Thus \(P,Q\circ L_j\) have a common composite of degree \(n^{r-j}\) when \(j<r\). The same inequality forces \(Q\circ L_j=L_{j+1}\circ P\), and the final affine map is the identity. For \(r=2\) this covers every degree which is not a pure power of \(p\), for indecomposable \(P\).

In these degrees \(n>p^{(r-1)e}\), the deficit for *exact* input degree \(n\) is \(O_q(q^{n/2})\), including wild \(n\): each nontrivial affine chain forces \(P\circ L_1=M\circ P\), or the input is decomposable. In the decomposition bound there are at most two ordered factorizations with smaller factor two, and at most \(n\) others, with \(u+v\le3+n/3\) by \((u-3)(v-3)\ge0\); hence their total is \(O_q(q^{n/2})\). This order is sharp when \(p=2\), \(n\) is even and \(r\) is even: in the preceding translation family exactly \((q-1)q^{n/2}\) choices have degree \(n\), and at least half this many images are lost. This sharpness statement does not bound the excluded high-valuation degrees by the same expression.

The uniform estimate of Theorem 1 answers the normalized-limit question. Neither a structural normal form for every exceptional wild pair nor the optimal asymptotic order of the general wild deficit is claimed here.

## References

[1] P. Autissier, J.-P. Furter and E. Yasinsky, *Iterated polynomials are dense*, Bull. London Math. Soc. 59, e70595, doi:10.1112/blms.70595; arXiv:2511.21241v1.

[2] R. Beals, J. Wetherell and M. E. Zieve, *Polynomials with a common composite*, Israel J. Math. 174 (2009), 93–117. The structural theorems for common composites are used in Section 6.

[3] J. von zur Gathen, *Counting decomposable univariate polynomials*, Combin. Probab. Comput. 24 (2015), 294–328. Decompositions in that counting problem have independent components.

[4] R. Blankertz, J. von zur Gathen and K. Ziegler, *Compositions and collisions at degree \(p^2\)*, J. Symbolic Comput. 59 (2013), 113–145.

[5] A. M. Masuda and M. E. Zieve, *Rational functions with linear relations*, arXiv:0705.2182, Theorem 1.1.

[6] G. Dorfer and H. Woracek, *Formal power series and some theorems of J. F. Ritt in arbitrary characteristic*, Monatsh. Math. **127** (1999), 277–293, doi:10.1007/s006050050040, Theorem 4.3.

[7] B. Poonen, *Bertini theorems over finite fields*, Ann. of Math. (2) 160 (2004), 1099–1127; arXiv:math/0204002.
