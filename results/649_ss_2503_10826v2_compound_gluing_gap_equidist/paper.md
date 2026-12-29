# A signed-residue criterion for the gaps of iterated numerical-semigroup gluings

## Abstract

Answering the compound-sequence and free-semigroup equidistribution question of Shor and Sim [2, §1.2], we determine all positive moduli for which the gaps of a compound numerical semigroup occur equally often in every residue class. The answer uses the divisors of an explicitly computable genus and, for each candidate, the residues of two short lists of input-derived labels (of length at most twice the length of the input). No gaps, Apéry sets, or roots of unity need to be computed. The same short label test works for all free numerical semigroups, and more generally for every numerical semigroup presented by a binary gluing tree with leaves equal to the nonnegative integers. Building on the general Apéry and polynomial framework of Shor [3], the geometric classification of Shor and Sim [2], and Shor's parity analysis [5], the new ingredients are the contraction-and-highest-vertex algebraic norm obstruction ruling out all nonunit moduli and the compact phase-restored signed-residue test on reduced tree labels. On the unit branch we use the classical Franz independence theorem [6] in the exact congruence form available in Shor and Sim [2, Cor. 4.11].

## 1. The answer for compound sequences

Write \(\mathbb N_0=\{0,1,\ldots\}\). All input parameters are positive integers. Following the positive-parameter convention of Shor–Sim [2, §1.2] (generalizing the stricter \(2\le a_i<b_i\) definition of Kiers–O'Neill–Ponomarenko [4] and the suitable pairs of Gassert–Shor [8]), put \(B_i=\prod_{j\le i}b_j\), \(B_0=1\), and \(g_i=B_i\prod_{j>i}a_j\) for \(0\le i\le k\). Suppose \((a_i,b_j)=1\) whenever \(j\le i\). Let \(S=\langle g_0,\ldots,g_k\rangle\) and \(G=\mathbb N_0\setminus S\). Equidistribution modulo \(m\) means equality of the \(m\) counts of elements of \(G\) in the residue classes.

Keep the indices \(I=\{i:a_i>1,\ B_i>1\}\). For \(i\in I\) set
\[
t_i=\prod_{\substack{j\in I\\j>i}}a_j.
\]
Form multisets (unions count multiplicities)
\[
 U=\biguplus_{i\in I}\{t_i,t_i a_i B_i\},\qquad
 V=\biguplus_{i\in I}\{t_i a_i,t_i B_i\},\qquad
 D=\prod_{i\in I} a_i B_i .
\]
Set \(h=\tfrac12\sum_{i\in I}t_i(a_i-1)(B_i-1)\).

For a list \(L\) of units modulo \(m>1\), write each entry in its least positive residue \(r\). Replace it by \(s=\min(r,m-r)\). Let \(F_m(L)\) be the multiset of all such \(s\), let \(N_m(L)\) be the number of entries with \(2r>m\), and let \(W_m(L)\) be the sum of \(s\) over just these entries. Define
\[
 \sigma_m(L)=\bigl(F_m(L),\ N_m(L)\bmod 2,\ W_m(L)\bmod m\bigr).
\]

**Theorem 1.** If \(I\) is empty, then \(S=\mathbb N_0\) and every \(m\ge1\) works. Otherwise \(h=|G|>0\). The complete set of answers consists of \(1\) and precisely those divisors \(m>1\) of \(h\) satisfying
\[
             \gcd(m,D)=1,\qquad \sigma_m(U)=\sigma_m(V).
\]
For \(m=2\) the signature test following the coprimality check is automatic; this recovers the parity characterization of Shor [5, Thm. 3.5, Cor. 3.7, and Cors. 3.11–3.12] (where for a minimal telescopic presentation parity balance is equivalent to all minimal generators being odd, whereas for redundant presentations one must contract degenerate steps rather than requiring every displayed generator to be odd). For a single candidate the preliminary divisibility test \(m\mid h\) is optional.

Whereas Shor [3, Prop. 3.9] gives a general equidistribution test via an Apéry set coprime to \(m\) (which may be exponentially large in the input) together with the two-generator classification [3, Cor. 5.8], and Shor–Sim [2, Thm. 5.6] classify the geometric specialization \(a_i=a, b_i=b\) across all moduli, Theorem 1 gives a direct classification in terms of the original parameters for arbitrary compound and gluing inputs: once candidate moduli are supplied, each test compares only \(O(k)\) integers without constructing \(G\) or an Apéry set. An alternative modulus-independent union of divisor sets is given in Section 4.

## 2. Gluing and the nonunit obstruction

Let \(F_T(x)=\sum_{n\in T}x^n\) for a numerical semigroup \(T\), \(H_T(x)=\sum_{n\notin T,\ n\ge0}x^n\), and \(P_T(x)=(1-x)F_T(x)=1-(1-x)H_T(x)\). Thus \(P_T\in\mathbb Z[x]\), \(P_T(1)=1\), and \(P_T'(1)=|G(T)|\). As in [3] and [2, §2], the gap counts are equal modulo \(m\) exactly when
\[
 H_T(\xi)=0 \quad\text{for every }\xi^m=1,\ \xi\ne1.
\]
Indeed the remainder modulo \(x^m-1\) has the counts as coefficients; it is a multiple of \(1+x+\cdots+x^{m-1}\) exactly when they are equal. Since \(1+\cdots+x^{m-1}=\prod_{d\mid m,\ d>1}\Phi_d(x)\), every nontrivial divisor order is tested. Equivalently \(P_T(\xi)=1\) at every such root, not merely at one primitive root in general.

Consider a vertex with children \(T_1,T_2\) and labels \(a\in T_2,\ b\in T_1\), positive and coprime, whose semigroup is \(T=aT_1+bT_2\). Write \(\mathrm{Ap}(T_2;a)\) for the least representative in \(T_2\) of each residue modulo \(a\). Every element of \(T\) has a unique form \(a u+b v\) with \(u\in T_1,\ v\in\mathrm{Ap}(T_2;a)\): one transfers multiples of \(a\) from the second argument to multiples of \(b\) in the first, and reduction modulo \(a\) gives uniqueness. This also proves cofiniteness, since \(T_1\) is cofinite. Consequently
\[
 P_T(x)=Q_{a,b}(x)P_{T_1}(x^a)P_{T_2}(x^b),\qquad
 Q_{a,b}(x)=\frac{(1-x)(1-x^{ab})}{(1-x^a)(1-x^b)}
          =P_{\langle a,b\rangle}(x).
\]
In particular \(Q_{a,b}\) is an integral polynomial with value one at 1. This extends the standard Hilbert-series gluing formula of Assi, García-Sánchez and Ojeda [1, Thm. 4.3, pp. 330–331; preprint Thm. 15] directly to possibly nonminimal positive gluing parameters. A vertex with \(a=1\) has \(T_2=\mathbb N_0\) and \(T=T_1\); the case \(b=1\) is symmetric. Contract such vertices without scaling the surviving child.

In the remaining tree every label exceeds one. Give the root scale \(t=1\); at an \((a,b)\)-vertex with scale \(t\), give the left and right children scales \(ta\) and \(tb\). The polynomial at the original root is
\[
                  P_T(x)=\prod_v Q_{a_v,b_v}(x^{t_v}),
\]
the product over the retained internal vertices. Differentiating gives
\[
  2|G(T)|=\sum_v t_v(a_v-1)(b_v-1),
\]
because the quotient for \(Q\), after cancellation at one, has linear coefficient \((a-1)(b-1)/2\) in its expansion at one (expand \(1-x^n\) to second order). In particular a nonempty reduced tree has positive genus.

**Lemma 2 (prime obstruction).** If a prime \(p\) divides any label at a retained vertex, the gaps are not equidistributed modulo \(p\), nor modulo any multiple of \(p\).

*Proof.* Choose an affected vertex closest to the root. Its scale \(t\) is coprime to \(p\). Let \(\xi\) be a primitive \(p\)th root, \(y=\xi^t\). If \(p\mid a\), then \(p\nmid b\), and polynomial evaluation, not division by zero, gives
\[
 Q_{a,b}(y)=b\,\frac{1-y}{1-y^b}.
\]
Indeed \((1-x^{ab})/(1-x^a)=1+x^a+\cdots+x^{a(b-1)}\) has value \(b\). Both \(1-y\) and \(1-y^b\) have field norm \(p\) in \(\mathbb Q(\xi)\), since their conjugates run through all \(1-\xi^j,\ 1\le j<p\). The absolute norm is therefore \(b^{p-1}>1\). If \(p\mid b\), interchange \(a,b\). Every other factor in the polynomial product is an algebraic integer, hence has integral norm, possibly zero. The product of all norms cannot equal one. Thus \(P_T(\xi)\ne1\). A uniform distribution modulo a multiple would project to a uniform distribution modulo \(p\). \(\square\)

Using the *highest* affected vertex matters: if \(p\mid t_v\), the factor at \(v\) is just \(Q_{a_v,b_v}(1)=1\). Nor is it legitimate to apply the obstruction to a contracted label.

## 3. Units and phase

Suppose now that \(m\) is coprime to all retained labels. Put two entries \(t,tab\) into \(U\) and \(ta,tb\) into \(V\) at each vertex. All are units modulo \(m\). For every nontrivial \(m\)th root \(\xi\), equidistribution is thus equivalent to the simultaneous identities
\[
 \prod_{u\in U}(1-\xi^u)=\prod_{v\in V}(1-\xi^v).
\]
There are no vanishing factors. We recall the classical independence theorem of Franz [6, §§9, 12] in the exact polynomial congruence form of Shor and Sim [2, Cor. 4.11]: for two lists of equal length of units modulo \(m\), equality of the products of their factors \((1-\xi^u)(1-\xi^{-u})\) at **every** nontrivial \(m\)th root implies equality of their multisets up to signs. Indeed the respective Laurent polynomials agree modulo \(x^m-1\), since at 1 both sides vanish for positive length. Applying this cited theorem to the displayed identities multiplied by their complex conjugates gives \(F_m(U)=F_m(V)\).

For each entry represented as \(-s\), use \(1-\xi^{-s}=-\xi^{-s}(1-\xi^s)\). After matching the folded factors, the ratio is
\[
          (-1)^{N_m(U)-N_m(V)}\xi^{-(W_m(U)-W_m(V))}.
\]
For \(m>2\), evaluate at a primitive \(\xi\) and at \(\xi^2\ne1\). Dividing these two equations shows \(W_m(U)\equiv W_m(V)\pmod m\), and then the sign must be positive. Conversely these two conditions make the ratio one at every required root. When \(m=2\), every unit folds to 1 without changing sign (matching the parity criterion of [5]). This proves the signature criterion for any reduced gluing tree, including trees with two nontrivial children. The empty tree represents \(\mathbb N_0\), and modulo 1 there is just one residue.

## 4. Two explicit divisor descriptions

One may enumerate divisors of the genus with the signature, as in Theorem 1. Alternatively, write \(U=(u_1,\ldots,u_n), V=(v_1,\ldots,v_n)\). For each permutation \(\pi\) and sign vector \(\epsilon\) with an even number of minus signs put
\[
 b_{\pi,\epsilon}=\gcd\left(\{u_i-\epsilon_i v_{\pi(i)}:1\le i\le n\}
                    \cup\left\{\sum_{\epsilon_i=-1}v_{\pi(i)}\right\}\right)
\]
with nonnegative gcd and all positive integers dividing zero. Take the union of its divisor sets and remove moduli not coprime to the labels. This is the same answer: folded equality supplies a signed matching, and the evaluation at \(\xi,\xi^2\) gives even parity and divisibility of the sum for any such matching, by the same ratio argument. For \(m=2\) one takes all plus signs; \(m=1\) is immediate. Conversely each listed congruence gives the product identity at every root. For a nonempty tree the gcd cannot vanish: since all entries are positive, a zero negative-entry sum forces all plus signs; identical integer lists would give genus zero by the derivative formula. This variant describes all moduli without computing gaps or a polynomial factorization.

For completeness there is a longer but entirely elementary version requiring no independence theorem. For any list \(L\) form the multisets \(E_L,O_L\) of its even- and odd-cardinality subset sums, including the empty sum. On the unit branch build \(A=E_U\uplus O_V\) and \(B=O_U\uplus E_V\). The two binomial products are equal at all nontrivial roots precisely when \(A\) and \(B\) have equal residue multiplicities: expand the products, use equality at 1 as well, and take the remainder modulo \(x^m-1\). Hence one can use all positive divisors of all \(\gcd_j(A_j-B_{\pi(j)})\), over bijections \(\pi\), and apply the same coprimality filter. This proves a root-free, finite classification independently of the compact signed-list theorem. Its lists can be exponentially larger.

## 5. Compound and free semigroups; apparent poles

For the prefix of length \(i\), write \(S_i\) for the compound semigroup formed from that prefix, \(S_0=\mathbb N_0\). Its previous generators get multiplied by \(a_i\); the new generator is \(B_i\). Since \(B_i=b_i B_{i-1}\in S_{i-1}\) and \((a_i,B_i)=1\),
\[
 S_i=a_iS_{i-1}+B_i\mathbb N_0.
\]
Reduction of this chain gives exactly the labels, scales and lists of Section 1. This proves Theorem 1 (with the \(m=2\) specialization aligning with [5, Cors. 3.11–3.12]). More generally, for a telescopic system \(n_0,\ldots,n_k\), set \(d_i=\gcd(n_0,\ldots,n_i)\), \(c_i=d_{i-1}/d_i\), \(d_k=1\). The normalized prefix generated by \(n_j/d_i,\ j\le i\), is \(c_i T_{i-1}+(n_i/d_i)\mathbb N_0\). Coprimality follows from the gcd definition and \(n_i/d_i\in T_{i-1}\) follows by dividing the telescopic relation \(c_i n_i\in\langle n_0,\ldots,n_{i-1}\rangle\) by \(d_{i-1}\). Thus the argument covers all free numerical semigroups (aligning at \(m=2\) with [5, Thm. 3.5 and Cor. 3.7]). Standard binary gluing presentations of complete-intersection numerical semigroups are included by Delorme's structure theorem [7] (reviewed in [1, §1, preprint p. 2]). Arbitrary numerical semigroups lacking such a presentation are not asserted to satisfy the label criterion.

The unreduced compound presentation has the familiar Apéry box (established for compound sequences with \(2\le a_i<b_i\) in Kiers–O'Neill–Ponomarenko [4, preprint Thm. 15 and Cor. 17], and valid verbatim for arbitrary positive parameters with \((a_i,b_j)=1\) for \(j\le i\))
\[
 \mathrm{Ap}(S;g_0)=\left\{\sum_{i=1}^k x_i g_i:0\le x_i<a_i\right\}.
\]
Indeed \(a_i g_i=b_i g_{i-1}\) allows carrying into the preceding digit. The prefix gcds are \(d_i=\prod_{j>i}a_j\), by induction since \(g_i=d_i B_i\) and \((a_i,B_i)=1\). Comparing two digit strings modulo \(g_0\), descending from \(i=k\), shows \(a_i\mid x_i-x'_i\) after division by \(d_i\) and reduction modulo \(a_i\); so the strings coincide. Every element of \(S\) is a unique box element plus a nonnegative multiple of \(g_0\), which proves the assertion even with digits of width one.

With \(A(x)=\sum_{w\in\mathrm{Ap}}x^w\), the gap polynomial is \(1/(1-x)-A(x)/(1-x^{g_0})\). At a nontrivial root \(\xi\) of order dividing \(g_0\), \(A(\xi)=0\), as the box comprises one representative per residue. The removable value is
\[
 H_S(\xi)=\frac1{1-\xi}+\frac1{g_0}\sum_w w\,\xi^w .
\]
This follows by differentiating numerator and denominator of the second fraction. At any other root one may directly use \(A(x)=\prod_i\sum_{j=0}^{a_i-1}x^{j g_i}\). Each factor is \(a_i\) if \(\xi^{g_i}=1\), and otherwise is \((1-\xi^{a_i g_i})/(1-\xi^{g_i})\), possibly zero. The polynomial proof above handles both mechanisms at once.

**Examples.** For \(a=(2,3), b=(1,5)\) the original generators are \(6,3,5\); only the glue \((3,5)\) survives. The four gaps \(1,2,4,7\) are equidistributed modulo 2 and 4 although \(2\mid g_0\). In the formula at \(-1\) the weighted box sum is \(-3\); it cancels \(1/2\) exactly. Thus testing coprimality of every displayed generator would be wrong.

For \(a=(2,5),b=(3,3)\) the generators are \(10,15,9\). At \(m=7\) the numerator residues are \(1,3,5,2\); the denominator residues are \(5,2,3,1\). They match globally, and each class has three gaps. Neither two-generator factor separately has gap equidistribution at 7 (compare [3, Cor. 5.8]): neither entry of either active pair \((2,3),(5,9)\) is 1 modulo 7. Gluing-by-gluing acceptance is not necessary.

For \(S=\langle4,6,9\rangle\) at \(m=7\), the folded lists agree, but the numerator and denominator folded-negative weights are \(5,4\bmod7\), respectively. Omitting phase gives the wrong result. At \(m=6\), even genus divisibility is insufficient: the residue counts are \(0,2,1,1,0,2\).

## References

1. A. Assi, P. A. García-Sánchez and I. Ojeda, *Frobenius vectors, Hilbert series and gluings of affine semigroups*, J. Commut. Algebra **7** (2015), no. 3, 317–335. [DOI](https://doi.org/10.1216/JCA-2015-7-3-317); [preprint](https://arxiv.org/abs/1311.1988).
2. C. M. Shor and J. H. Sim, *Equidistribution conditions for gaps of geometric numerical semigroups*, J. Number Theory **281** (2026), 615–647. [DOI](https://doi.org/10.1016/j.jnt.2025.10.008); [preprint, version 2](https://arxiv.org/abs/2503.10826v2).
3. C. M. Shor, *Equidistribution of numerical semigroup gaps modulo m*, Discrete Math. **345** (2022), 112995. [Preprint](https://arxiv.org/abs/2101.01760).
4. C. Kiers, C. O'Neill and V. Ponomarenko, *Numerical semigroups on compound sequences*, Comm. Algebra **44** (2016), no. 9, 3842–3852. [DOI](https://doi.org/10.1080/00927872.2015.1087013); [preprint](https://arxiv.org/abs/1503.05993).
5. C. M. Shor, *Parity distributions among gaps of free numerical semigroups*, Comm. Algebra, published online 2026. [DOI](https://doi.org/10.1080/00927872.2026.2640166); [preprint](https://arxiv.org/abs/2511.05806).
6. W. Franz, *Über die Torsion einer Überdeckung*, J. Reine Angew. Math. **173** (1935), 245–254. [DOI](https://doi.org/10.1515/crll.1935.173.245).
7. C. Delorme, *Sous-monoïdes d'intersection complète de \(\mathbb N\)*, Ann. Sci. Éc. Norm. Supér. (4) **9** (1976), no. 1, 145–154. [DOI](https://doi.org/10.24033/asens.1307).
8. T. A. Gassert and C. M. Shor, *On the Frobenius number of numerical semigroups generated by compound sequences*, J. Number Theory **179** (2017), 320–345. [DOI](https://doi.org/10.1016/j.jnt.2017.03.025).
