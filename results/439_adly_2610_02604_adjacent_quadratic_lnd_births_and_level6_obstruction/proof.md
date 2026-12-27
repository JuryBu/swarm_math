# Transported births, a binary normal basis, and the first quadratic obstruction at level six

**Abstract.** For the adjacent-quadratic derivations, relabeling into the tail ring (already an isomorphism by Adly, Theorem 21.4) preserves indecomposables, the axial filtration, and every transported top ideal, whereas embedding into the *full* next ring need not preserve indecomposables: both exceptional generators at level five become sums of products in $A_6^{D_6}$. At level five, an independent two-prime descent—without invoking the global closure theorem (Adly, Theorem 13.4 and Corollary 14.3)—yields a free binary normal basis over the four-variable tail kernel $K$ and determines the exact leading-coefficient ideal in every axial degree (settling the previously open odd-degree $q$-envelope bound of Remark 15.2 and proving Conjecture N.1 across all weights). Under the concrete residue-degree convention of Adly's Appendices I and J (comparing the ambient normalized leading coefficient $(\pi^e W)\bmod \pi$ over $\operatorname{Frac}(\text{tail kernel}/(\pi))$), the resonance degrees drop from $(4,2)$ to $(1,1)$ under a Fibonacci-weight homogeneous (non-bihomogeneous) monic pole translation $W' = W + V^4/(p^3 q^5)$ sharing the same local slice $x$ ($D(x)=pq$, normalized $x/(pq)$). For the specific level-six pole of Lemma F.1, the exact pole orders are $(4,7)$ and both normalized residue degrees are $1$, yet an explicit 63-term integral invariant of ordinary degree $14$ and weight $38$ gives an indecomposable of axial degree two (together with five independent quadratic birth directions at degree $14$, refuting a family-wide extrapolation of Conjecture N.1 to level six). Finally, moving beyond the degree-$13$ barrier of Remark G.8, the level-six linear-denominator module has dimensions $93, 124, 164$ in degrees $14, 15, 16$, with respectively $0, 2, 1$ new generators. No unbounded presentation at level six is asserted.

## 1. What the shift preserves

Work over a field $k$ of characteristic zero. Write $A_n=k[a_0,\ldots,a_n]$, $B_n=k[a_1,\ldots,a_n]$, $D_na_i=a_{i+1}a_{i+2}$, where out-of-range variables are zero. Use the weights $w_{n-1}=w_n=1$, $w_i=w_{i+1}+w_{i+2}$. The kernel is graded by both weight and ordinary degree: the derivation preserves the former and increases the latter by one. All definitions and numbered references below are to Ahmed M. Adly, [*Invariant Rings of Adjacent-Quadratic Triangular Derivations*, arXiv:2610.02604v2](https://arxiv.org/abs/2610.02604v2), especially §§4–7, 10, 13–15, 21 and Apps. A, F, G, I, J, N, O.

**Proposition 1 (Conjectures 21.5 and A.14, as stated for the tail).** Relabeling $a_i\mapsto a_{i+1}$ identifies $A_n^{D_n}$ with $B_{n+1}^{D_{n+1}}$ as weight-graded, axially filtered rings. It preserves primitivity relative to lower weights, to any specified transported subalgebra, and to any transported ideal of leading coefficients.

**Proof.** The polynomial map has inverse index subtraction in the tail. The Leibniz rule gives intertwining from equality on the variables, including the two terminal ones. The weight sequences agree after the shift. For $f=\sum c_j a_0^j$, the shifted expansion is $\sum\varphi(c_j)a_1^j$; a nonzero top stays nonzero. For any subalgebra $U$, membership in $U$ is equivalent to membership of the image in $\varphi(U)$, by the inverse. The same statement for ideals holds in their respective coefficient rings. On a connected graded ring the map also identifies the positive ideals and their squares, hence the quotients of positive elements by products. This proves each assertion, including impossibility of the explicit transported-ideal falsifier of A.14. The tail isomorphism itself is already established by Adly, Theorem 21.4 (whose index is the *target* index); the observation here is that the same relabeling automatically carries over indecomposability, axial filtration, and transported top ideals, and works also below the printed range $N\ge6$. An independently enlarged earlier subalgebra is not a transported one. §5 gives counterexamples for the stronger full-ring interpretation. ∎

## 2. The level-five basis

Write $(a,z,y,x,p,q)=(a_0,a_1,a_2,a_3,a_4,a_5)$ and put
$$
U=2pz-y^2,\quad V=2qy-x^2,\quad K=k[p,q,U,V],\quad c=p^2q^4 .
$$
Use the integral normalization $F=105F_0$ and $T=F_{46}^{\rm int}$ (not the normalization divided by 26460):
$$
F=105ca-105pq^3xyz+35pq^2x^3z+35q^2x^3y^2-21qx^5y+3x^7.
$$
Define $P=105q^2V^5U+9V^7$, $B=840q^2U^3V+770U^2V^3$ and
$$
C=40000q^6U^7+193200q^4U^6V^2+325164q^2U^5V^4+148225U^4V^6.
$$
The two monic reductions, obtained from Theorems 7.1 and 10.6, are
$$
 q^4H=F^2+P,\qquad p^2T=H^2+BH+C. \tag{1}
$$
Thus (1) fixes the *polynomials* in use without a long coefficient list. For clarity, elementary expansion data needed below are recorded here:

|polynomial|support size|ordinary degree, weight|leading coefficient in $a$|
|---|---:|---|---|
|$F$|6|7,14|$105p^2q^4$|
|$H$|17|10,24|$11025p^4q^4$|
|$T$|79|18,46|$121550625p^6q^8$|

The numerator of $H$ has no $q$-powers below four; the numerator of $T$ has no $p$-powers below two. At $q=0$, $H$ has degree one in $a$ with coefficient $630p^2x^7$. At $p=0$, $T$ has degree one in $a$; in its $a$-coefficient the monomial $y^5x^{11}q$ has coefficient $-52920$. These finite identities can be checked directly by multiplication: store $a^e$ as its six exponents; for multiplication add $f_e g_d$ at $e+d$, combine equal exponents, discard zeros; apply this rule first to $F^2+P$, shift the sixth exponent by $-4$, then to $H^2+BH+C$, and shift the fifth exponent by $-2$. The accompanying implementation verifies the divisions, supports, degrees and derivatives. Direct differentiation gives $D U=D V=D F=0$; (1) then implies invariance of $H,T$.

After inverting $pq$ the coordinates are $p,q,U,V,F,x$: solve successively for $y=(V+x^2)/(2q)$, $z=(U+y^2)/(2p)$ and $a$ from $F$. In these coordinates $D=pq\,\partial_x$ and $p,q,U,V,F$ are algebraically independent. In particular the localized invariant ring is $K[(pq)^{-1}][F]$. In the tail the corresponding kernel is $K[(pq)^{-1}]$ after localization. Modulo $p$ the three remaining base coordinates specialize to $q,-y^2,2qy-x^2$; modulo $q$ they specialize to $p,2pz-y^2,-x^2$. In each case the three are algebraically independent: $q,y^2$ are independent and $2qy-x^2$ varies with $x$; the other case follows by varying $z$ over $k(p,x^2)$. These embeddings show by clearing powers of $p,q$ that the global tail kernel is exactly $K$.

### Residue degrees without computer-algebra assumptions

The coordinate used in Definition 21.1 and Appendices I and J is $W=F/(105c)=a+\rho \in A_5[(pq)^{-1}]$ (note that while the general prose of Definition 21.1 writes $u\in B_f$, for the variable-deleted tail $B$ one literally has $W\in A_f$ and $W-a_0\in B_f$, which have the exact same normalized residues since $a_0$ has valuation $0$). Throughout we fix the concrete convention of Appendices I and J: using the ambient valuation at $\pi\in\{p,q\}$, we trivialize by the uniformizer $\pi^e$ and take the **normalized leading coefficient** $r_\pi = [\pi^e W]_{\pi=0}$ in the ambient residue field over $\operatorname{Frac}(\text{tail kernel}/(\pi))$. Two typing clarifications are essential: (i) a nonzero initial form of nonzero graded degree $-e$ in an associated graded ring is transcendental over degree zero (its powers lie in distinct grades), so it is the uniformizer-trivialized coefficient $r_\pi$ whose algebraic degree is $2$ or $4$; (ii) if the base residue field were instead taken to be the full invariant residue field rather than the tail-kernel residue field, the normalized numerator (after inverting the complementary prime) would already lie in that field and have degree $1$, failing to reproduce Appendices I and J.

At $q$ the base field is $L_q=k(p,U,x^2)$, and $r_q=x^7/(35p^2)$. Its square is $(x^2)^7/(1225p^4)$; it is not in $L_q$ because changing $x$ to $-x$ fixes the base and negates the nonzero element. At $p$ write $v=2qy-x^2$, $Y=y^2$, $L_p=k(q,Y,v)$, $s=2qy-v$. The scaled residue $b=105q^4 r_p$ is
$$
 b=x^3(35q^2y^2-21qsy+3s^2),\qquad
 Z(y)=b^2=s^3(35q^2y^2-21qsy+3s^2)^2.
$$
In $L_p(y)=k(q,y,v)$ the element $s=2qy-v$ is nonsquare (a simple zero in $v$), and $Y$ is nonsquare in $L_p$. Further $Z(y)\ne Z(-y)$ as polynomials in independent $q,y,v$: at $v=0$ they are $200q^7y^7$ and its negative. Thus $L_p(b^2)=L_p(y)$; $b$ is $x$ times a nonzero element of $L_p(y)$, so $L_p(b)=k(q,x,y)$ has degree four. Its minimal polynomial for $b$ is
$$
 (X^2-Z(y))(X^2-Z(-y)).
$$
The coefficients are fixed by $y\mapsto-y$. Substitution of $105q^4 X$ and making monic gives the minimal polynomial for $r_p$. The analogous scaling for $F\bmod q$ is by $105p^2$. In particular neither order $e_p=2,e_q=4$ is being confused with the corresponding degree $4,2$.

**Theorem 2 (integral normal basis).** Let $m=4k+2j+i$ with $i,j\in\{0,1\}$ and set $E_m=F^iH^jT^k$. Then
$$
 A_5^{D_5}=\bigoplus_{m\ge0}K E_m,\qquad
 \operatorname{LC}_{m}(A_5^{D_5})=
 (p^{2i+4j+6k}q^{4i+4j+8k})\subset K.\tag{2}
$$
Here the leading-coefficient ideal includes zero, and the filtration is degree in $a$, equally degree in $W$.

**Proof.** Over $K[(pq)^{-1}]$ these polynomials have successive degrees $m$ in $F$ and invertible top coefficients, hence are a basis by triangular subtraction. It suffices to show that the reductions of *all* $E_m$ at either prime are linearly independent over the corresponding residual base field. At $p$ the four factors $1,\bar F,\bar H,\bar F\bar H$ are related by an invertible triangular change to $1,\bar F,\bar F^2,\bar F^3$, by the first equation of (1) and invertibility of $q$. They are independent by the quartic calculation above. They lie in $k(q,x,y)$. The element $\bar T$ has a nonzero linear term in the independent variable $a$, hence is transcendental even over $k(q,x,y,z)$. Independence extends to all powers of $\bar T$.

At $q$ the two elements $1,\bar F$ are independent over $L_q$. The element $\bar H$ is linear nonconstant in $a$, hence transcendental over the field generated by $L_q,\bar F$ (even over $k(p,x,y,z)$). The second equation of (1) expresses $\bar T$ as a quadratic in $\bar H$ with leading coefficient $p^{-2}$ and coefficients in $L_q$. Consequently $\bar H^j\bar T^k$ has exact, mutually distinct degree $2k+j$ in $\bar H$; for each such degree the leading factors $1,\bar F$ are independent. This proves independence.

If the coefficients of a localized expansion of a polynomial invariant had a negative $p$-order, multiply by exactly the missing power of $p$ while allowing $q$ inverted. Reduction modulo $p$ would give a nontrivial dependence equal to zero. Do the same at $q$. The coefficients therefore belong to $K$ (a polynomial ring), and the converse inclusion follows from invariance. Different $E_m$ have distinct axial degrees and nonzero leading coefficients given by the table. Only the largest nonzero index can supply the top; multiplication by arbitrary $K$ realizes precisely (2). ∎

**Corollary 3 (Conjecture N.1 at its specified pole and level).** Relative first to $K[F]$ and then to $C_5=K[F,H]$, the first axial degrees outside are respectively $2$ and $4$. There are no further primitive directions. In particular the degree-three top ideal is $(p^6q^8)$ in *all* weights. For every $m$, including odd $m$, the minimum $q$-order of a top is $4\lceil m/2\rceil$.

Indeed $K[F]$ has degree-$m$ top ideal $(c^m)$, so $H$ fails at $m=2$ by its $q$-order. Reduction of powers $F^2$ by (1) yields the $K$-basis $F^iH^r$, $i=0,1$, of $C_5$ (independence by distinct axial degrees). Its top ideal is $J_m=(p^{2m}q^{4\lceil m/2\rceil})$ as in Theorem N.4; $T$ fails it at $m=4$ on the $p$-side. The normal basis includes no $H$ below degree two and no $T$ below degree four. Every basis monomial beyond degree four is an earlier product. Formula (2) gives the bounds with equality. Equivalently, the associated graded algebra is the subalgebra of $K[t]$ generated by the three tops times $t,t^2,t^4$. Relative to Adly's prior level-five results—where Theorem 13.4 and Corollary 14.3 already establish global generation and the two presentation relations (1), Theorem 15.1 and Remark 15.2 establish the even-degree $q$-envelope while leaving odd degrees open, Theorem 15.5 gives a lower $p$-envelope, and Remark N.9 certifies the cubic-top test through weights $38$–$60$—the independent contribution of Theorem 2 and Corollary 3 is a direct two-prime descent bypassing global closure, which simultaneously settles the open odd-degree $q$-envelope bound and extends the $m=3$ top ideal $(p^6 q^8)$ from the bounded census of Remark N.9 to all weights. (If one instead starts from Theorem 13.4 and Corollary 14.3, reducing (1) monically in $F,H$ and comparing axial leading terms recovers the same $K$-basis immediately.) Corollary 3 does not claim that an algebraic residue *creates* an invariant in an arbitrary triangular family; existence here relies on (1).

## 3. Dependence on the pole and the field convention

Under the concrete residue-degree convention of §2 (Appendices I and J), the **Fibonacci-weight homogeneous** (though not bihomogeneous) monic translation
$$
 W'=W+V^4/(p^3q^5)
$$
keeps the coordinate monic, invariant, of Fibonacci weight $8$, and in the same localized polynomial line $K[(pq)^{-1}][W]$. It keeps the same original local slice $x$ (satisfying $D(x)=pq$, with normalized slice $x/(pq)$ after localization) and the same set of pole primes $\{p,q\}$. Note that no nonzero base correction in $K[(pq)^{-1}]$ can preserve *both* ordinary degree $1$ and Fibonacci weight $8$: for every generator $p,q,U,V$ the parity difference $(\text{weight} - \text{ordinary degree})$ is even—namely $(0,0,4,2)$—so every Laurent monomial in $K[(pq)^{-1}]$ has even $(\text{weight} - \text{degree})$, whereas $W$ has ordinary degree $1$ and weight $8$ (odd difference $7$). Thus ordinary degree of $W'$ is inhomogeneous (mixing degrees $1$ and $0$), which Definition 21.1 does not prohibit. The new pole orders are $(3,5)$, and the respective normalized leading coefficients are $\bar V^4/q^5$ at $p$ and $\bar V^4/p^3$ at $q$. Both are nonzero elements of the tail-kernel residue fields, with linear minimal polynomials. Thus the resonance pair drops from $(4,2)$ to $(1,1)$ (and the aggregate drops from $4$ to $1$). This disproves unrestricted pole-element independence under the Appendices I/J normalized-residue convention, while leaving fixed-pole-order invariance intact: for two monic coordinates differing by a localized base element, at any prime where both have the same positive pole order their normalized residues differ by a base-field scalar (possibly zero), so their algebraic degrees coincide. No change-of-slice assertion for a fixed pole is needed.

For comparison at levels three and four, with the variables named as successive tails of level five, the monic pole coordinates can be taken as $y-x^2/(2q)$ and $z-y^2/(2p)$ respectively. At level three the residue $-x^2/2$ is transcendental over $k(p)$ at $q$ (the tail kernel is $k[p,q]$). At level four the tail kernel is $k[p,q,V]$: after inverting $q,p$ this follows by the above coordinate change, and reduction at the primes embeds the uncancelled base coordinates, proving descent. At $p$ the residue $-y^2/2$ is transcendental over $k(q,V)$ since $y$ is transcendental over $k(q,2qy-x^2)$. These natural coordinates have resonance zero under the paper's convention for transcendence.

A separate triangular control (Adly, §19) is
$D=x^3\partial_s+s\partial_t+t\partial_u+x^2\partial_v$.
The pole $v-s/x$ has residue $-s$ at $x$. Direct differentiation annihilates both
$2x^3t-s^2$ and $3x^6u-3x^3st+s^3$, whose residues are $-s^2,s^3$.
Their quotient (second divided by first) is $-s$, so the resonance degree is one.
This check needs no finite-generation assertion.

## 4. A linear resonance but a quadratic birth at level six

Use $p=a_5,q=a_6,x=a_4,y=a_3$. The coefficient ring is now $K_6=B_6^{D_6}$, the transfer of Theorem 2. The residue of this ring modulo either prime embeds in the ambient residue ring: if $g=\pi h$ is invariant then $h$ is invariant. Take exactly $W_6=F_0^{(6)}/(p^4q^8)$ from Lemma F.1; **do not** assume the printed denominator exponents are both pole orders. Its numerator at $p=0$ has the four terms
$$
 y^3x^6q^4/18-119y^2x^8q^3/2880+33yx^{10}q^2/3200-11x^{12}q/12800 .
$$
Dividing by $q^8$ gives a nonzero normalized residue of order four. It belongs to the subfield $k(q,x,y) \subset \operatorname{Frac}(K_6/(p))$: by the quartic primitive-element proof of §2, the reductions modulo $p$ of the transferred $q,U,V,F$ generate $k(q,x,y)$ (strictly inside $\operatorname{Frac}(K_6/(p)) = k(q,x,y)(\bar T)$, since transferred $\bar T \bmod p$ is linear nonconstant in the independent axial variable $a_1$ and hence transcendental over $k(q,x,y)$). This inclusion is all that is needed to place the normalized residue inside $\operatorname{Frac}(K_6/(p))$. At $q$ the numerator is divisible by $q$ *exactly once*, with coefficient $-11x^{12}/12800$; thus the actual order is seven, and the normalized residue is $-11(x^2)^6/(12800p^4)$, in the base because $\bar V=-x^2$. Both residues have minimal polynomial $X-r$ over the relevant field. The complete numerator and its zero derivative are verified by integer expansion in the accompanying code.

**Theorem 4 (failure of the family-wide analogue of N.1).** For this $W_6$ an invariant of axial degree two is nonzero modulo products of positive-degree invariants and modulo all invariants of axial degree at most one. In particular the set $\{1\}$ of exact per-prime resonance degrees misses a primitive birth.

Here is the explicit invariant $Q$. A seven-digit hexadecimal word denotes the exponents of $a_0,\ldots,a_6$ in order (so A means ten); the number after the colon is its coefficient.

```text
0024800:-19926 0104900:39852 0032810:79704 0112910:-159408 0040820:-70704 0120920:123408 0200A20:36000
0025601:166236 0105701:-332472 0033611:-658488 0113711:1303692 0041621:565632 0121721:-924696
0201821:-360000 1002821:92988 1010831:-185976 0026402:-390507 0106502:781014 0034412:1234802
0114512:-2358780 0042422:-126596 0122522:-481896 0202622:1008486 1003622:-743904 0050432:-909640
0130532:1407600 0210632:863028 1011632:1487808 0027203:180978 0107303:-361956 0035213:555520
0115313:-1371378 0043223:-4224472 0123323:9181080 0203423:-650916 1004423:1590462 0051233:3638560
0131333:-5013000 0211433:-4098168 1012433:-1898424 1020443:-2025000 1100543:-1080000 0036014:-482608
0116114:1085868 0044024:971536 0124124:-2101536 0204224:1070307 1005224:-338616 0052034:1653440
0132134:-3704400 0212234:-1677564 1013234:-4668768 0060044:-1764000 0220244:7173900 1021244:8100000
1101344:5400000 0205025:-404838 1006025:-276192 0213035:-116424 1014035:2334384 0221045:1852200
1110155:-16200000 2000066:8100000
```

**Proof by integer certificate.** $Q$ has 63 terms, ordinary degree 14, weight 38 and $a_0^2$-coefficient $8100000p^6q^6$; termwise differentiation gives zero. The following small matrices certify the assertion about products. Put $S_{d,w}=\ker D_6$ in ordinary degree $d$ and weight $w$, $P_{d,w}=(S_+^2)_{d,w}$. Form the matrix on ambient monomials as specified below. At $(14,38)$ there are 458 input columns and rank 447; the submatrix on axial degrees at most one has 445 columns and rank 435. The span of all products has rank 10. Appending the ten low-axial kernel vectors leaves rank 10, whereas appending $Q$ raises it to 11.

For completeness the exact algorithm producing and checking these integers is as follows. It applies to every field of characteristic zero because matrix entries are integers. List all nonnegative exponent vectors of length $n+1$ with $\sum e_i=d,\ \sum w_i e_i=w$ in ascending lexicographic order, with $e_0$ the first loop index. For each vector the output polynomial is
$$
 M(e)=\sum_{i=0}^{n-2} e_i [e-\mathbf e_i+\mathbf e_{i+1}+\mathbf e_{i+2}].
$$
Zero summands are omitted. Encode a monomial $e$ by $j(e)=\sum_i128^i e_i$ (all exponents in the finite calculations are below 128). Maintain an initially empty dictionary of columns indexed by their largest occupied row. For kernel vectors tag the input with a separate coefficient vector using a private negative row $-1-j(e)$; row selection uses only nonnegative keys. For two columns $v,u$ at the same leading row, with respective coefficients $b,a$, replace $v$ by $(av-bu)/\gcd(a,b)$ and divide by the positive content of the resulting column including tags, if nonzero. Store a new pivot when its row has no owner; on exhaustion the remaining tags are a null vector. This is exact elimination: the current column and its labels undergo the same invertible-over-$\mathbb Q$ row cancellation, and dependent columns give a basis by their distinct last input label. The number of owners is the rank.

To construct $P_{d,w}$ do *not* use any conjectural generators. For $1\le t\le\lfloor d/2\rfloor$, $t\le u\le w-(d-t)$, multiply every basis member of $S_{t,u}$ by every member of $S_{d-t,w-u}$, then rank the resulting columns by the same rule. These are all positive-degree products, because all variable weights are at least one. In the nullspace run columns of axial degree at most one come first, so their dependencies form the full filtered basis. The rank comparison proves the result; a general invariant expression can be projected to the target bidegree since both gradings split.

In fact ordinary degree 14 is the **first** quadratic birth, and its five directions modulo the axial-linear filtration are all indecomposable. Eliminate the same columns, now with ordinary degree fixed and no weight restriction, in ascending order of $e_0$. The kernel dimensions at ordinary degrees $0,\ldots,14$ are $1,2,5,8,14,20,30,41,60,82,114,151,200,256,331$. Before 14 all dependent columns have $e_0\le1$; at 14 exactly five have $e_0=2$, at weights $38,40,42,42,46$, and none has larger axial degree. The last column label certifies the degree and weight of each corresponding kernel vector. The table in §6 shows that the smallest ordinary degree of an axial-linear invariant with nonzero linear part is eight. Consequently a positive product of total degree 14 cannot involve two positive-axial-degree factors, and neither factor can have axial degree two. This proves that the five quotient directions survive modulo products. ∎

## 5. Transport into the full next ring is different

The two exceptional invariants in §2 are indecomposable at their birth weights: below weight 24 the algebra is $K[F]$; below 46 it is $K[F,H]$, and their tops exclude membership as shown above. (Multiplying by positive weight cannot keep the same weight.) Proposition 1 proves indecomposability in $B_6^{D_6}$. In contrast the following complete bidegree computations concern $A_6^{D_6}$:

|shifted element|$d,w$|ambient monomials|derivation rank|kernel|positive product rank|
|---|---|---:|---:|---:|---:|
|$H$|10,24|113|105|8|8|
|$T$|18,46|1061|1022|39|39|

The algorithm of §4 gives not just rank agreement but short product identities. Let $K_{d,w}[i]$ denote the zero-indexed $i$th null vector in §4 (integer content normalization after each cancellation, no sign normalization). For $n=6$ set
$[t,u,i,j]_{d,w}=K_{t,u}[i]\,K_{d-t,w-u}[j]$. With all brackets at the bidegree on the left, exact polynomial multiplication gives
$$
 -16\varphi(H)=-21[2,4,0,4]+175[2,4,0,0]-100[1,1,0,2],\qquad
 5\varphi(T)=-21[2,4,0,13]+23373[2,4,0,5]+25[1,1,0,16].
$$
Here vectors from independent pivot insertions are divided by their positive content at storage, and null columns are returned at exhaustion; the supplied program gives the precise coefficient convention and checks both identities by full expansion. For targets $n=3,4,5$ the shifted terminal coordinates, together with the available quadratic generators $V$ and $U$, were checked in exactly the same way: the two terminal degree-one classes always survive, as do $V$ at $n=4,5$ and $U$ at $n=5$. At $n=6$ the classes of $p,q,U,V,F$ survive. This distinction is why the word *tail* in Proposition 1 cannot be dropped.

## 6. The denominator module through degree sixteen

Use the indexing of Theorems G.6–G.7: $m$ is the ordinary degree of $M$, not of its invariant lift. Adly's Theorems G.6–G.7 establish the exact dimensions through $m \le 13$, while Remark G.8 leaves $m = 14$ unresolved due to computational limits; the table below extends the certified dimensions through $m = 14, 15, 16$ beyond Remark G.8 (rather than correcting an established numerical theorem there). Write
$$
 \mathcal M_m=\{M\in (K_6)_m: D_6 N=-a_1a_2M\text{ for some }N\in (B_6)_{m+1}\}.
$$
Then $a_0M+N$ is invariant. Let $G_m$ be the degree-$m$ span over $K_6$ of generators found in strictly smaller degrees. Both spaces are computed over $\mathbb Q$; the table remains valid in characteristic zero. The free column counts the kernel in $B_6$ at degree $m+1$, **not** independent $M$-directions.

|$m$|free|$\dim\mathcal M_m$|$\dim G_m$|new|
|---:|---:|---:|---:|---:|
|0–6|2,5,8,14,20,30,41|0|0|0|
|7|57|3|0|3|
|8|75|7|6|1|
|9|100|14|14|0|
|10|128|23|23|0|
|11|165|35|35|0|
|12|206|50|50|0|
|13|258|68|68|0|
|14|315|93|93|0|
|15|385|124|122|2|
|16|462|164|163|1|

**Proof of the table.** Eliminate the columns $D N$ for *all* degree-$m+1$ tail monomials first. Add the columns $D(a_0M)$ for *all* degree-$m$ tail monomials, keeping $a_0$ in the output rows. This encodes both equations, including $D M=0$. During these additions retain the labels of the $M$ columns: each new dependency gives a projected vector with a distinct last $M$-label. They form a basis of the projection since subtracting these dependencies leaves only earlier free $N$-dependencies, which project to zero. In particular, at $m=14$ the combined kernel dimension is $315+93=408$, not 93. To obtain $G_m$, for each previous new projected basis member in degree $s$, multiply it by the full null basis of $D|_{(B_6)_{m-s}}$. Rank these products, then append the projection basis, recording the pivots that increase rank. All these operations are the integer operations of §4, now enumerating all monomials of a given ordinary degree. The input product-column counts in degrees 8–16 are respectively $6,17,29,50,74,110,153,212,286$. The two generators at 15 have coefficient weights 29, 31; the one at 16 has weight 34. Their lifted weights are 42, 44, 47, their lifted ordinary degrees 16, 16, 17. The polynomial lifts constructed by this elimination have respectively 86, 93, 115 terms; the implementation checks their derivatives directly and can print every coefficient. This certifies the ranks and the induction over $m$, without assuming a presentation in any later degree. ∎

No new generator does *not* imply no syzygy. Indeed the degree-seven directions $p^4q^3$ and $p^4qV$ in Appendix G satisfy the nontrivial ordinary-degree-nine relation $V(p^4q^3)-q^2(p^4qV)=0$. Thus a no-relations reading of G.6 as freeness of the truncated generating family over the ring of coefficients is false; independence of the individual generators over scalars is different.

For orientation, without restricting the axial degree the ordinary-degree $14,15,16$ ambient spaces have dimensions $38760,54264,74613$. Applying the single matrix $M(e)$ of §4 gives ranks $38429,53844,74080$, respectively, hence full invariant dimensions $331,420,533$. None of these total nullities is a denominator-module dimension.

## 7. Scope

The fixed level-five resonance statement is a theorem about two successive subalgebras over $K$ under the concrete normalized-residue convention of Appendices I and J (comparing uniformizer-trivialized coefficients $(\pi^e W)\bmod \pi$ over $\operatorname{Frac}(\text{tail kernel}/(\pi))$), not an intrinsic pole-independent characterization for arbitrary pole coordinates. The counterexample at level six refutes the family-wide extrapolation of Conjecture N.1, not Appendix N's fixed level-five data. The computations extend Adly's certified range beyond Remark G.8 to describe a finite portion of the level-six ring and its denominator module through degrees $14$–$16$, but neither decide finite generation at level six nor produce a complete presentation there. The tail shift result (building on Theorem 21.4) is uniform across all levels, whereas embedding into the full next ring already fails to preserve indecomposability from level five to level six.

## References

1. A. M. Adly, *Invariant Rings of Adjacent-Quadratic Triangular Derivations*, `arXiv:2610.02604v2` (updated 2026-10-08; §§2, 4–7, 10, 13–15, 19, 21, and Appendices A, F, G, I, J, N, O).
2. G. Freudenburg, *Algebraic Theory of Locally Nilpotent Derivations*, 2nd ed., Encyclopaedia of Mathematical Sciences **136**, Springer, Berlin, 2017, `doi:10.1007/978-3-662-55350-3`.
3. A. van den Essen, *An algorithm to compute the invariant ring of a $G_a$-action on an affine variety*, J. Symbolic Comput. **16** (1993), no. 6, 551–555, `doi:10.1006/jsco.1993.1062`.
4. S. Maubach, *Triangular monomial derivations on $k[X_1, X_2, X_3, X_4]$ with kernel generated by four elements*, J. Symbolic Comput. **29** (2000), no. 2, 237–246, `doi:10.1006/jsco.1999.0334`.
5. D. Daigle and G. Freudenburg, *A counterexample to Hilbert's fourteenth problem in dimension 5*, J. Algebra **221** (1999), no. 2, 528–535, `doi:10.1006/jabr.1999.7987`.
6. G. Freudenburg and S. Kuroda, *Cable algebras and the invariant rings of locally nilpotent derivations*, `arXiv:1508.04732`.
