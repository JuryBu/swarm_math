# Local degrees and the polynomial closure of bounded-degree algebraic integers

## Abstract

The image at an algebraic integer $a$ of the rational polynomials integral-valued on all algebraic integers of degree at most $n$ is the intersection of the localizations of $\mathcal O_{\mathbb Q(a)}$ at the primes of local degree at most $n$. In particular, $a$ is in the polynomial closure if and only if *every* finite local degree is at most $n$. An explicit tower of multiquadratic fields has local degrees at most two everywhere. The conjectured closedness therefore holds exactly for $n=1$; already the closure for $n=2$ contains elements of unbounded degree. An elementary polynomial cutoff gives exact interpolation of a prescribed value and constructive separation at a specified prime.

## 1. The question

Let $A_n=\{a\in\overline{\mathbb Z}:[\mathbb Q(a):\mathbb Q]\le n\}$. In [1, Conjecture 6.8], Peruginelli and Werner state: “For each $n\ge1$, $\mathcal A_n$ is polynomially closed in $\overline{\mathbb Z}$.” Here $\overline{\mathbb Z}$ denotes the algebraic integers in a fixed algebraic closure of $\mathbb Q$. For a subset $S$ of this ring put
$$
 R(S)=\{f\in\mathbb Q[X]:f(S)\subseteq\overline{\mathbb Z}\},\qquad
 \widehat S=\{a\in\overline{\mathbb Z}:(\forall f\in R(S))\ f(a)\in\overline{\mathbb Z}\}.
$$
The latter is the largest superset with the same ring. In general $R(S)$ need not preserve $S$; for $S=A_n$ the two conditions coincide because $f(s)\in\mathbb Q(s)$. Write $R_n=R(A_n)$.

For $K=\mathbb Q(a)$ and a finite prime $P$ of $K$ above $p$, put $d_P=[K_P:\mathbb Q_p]$. Our principal formula is
$$
                       R_n(a)=\bigcap_{d_P\le n}(\mathcal O_K)_P.                 \tag{1}
$$
The intersection is inside $K$; its factors are localizations, **not** completions. For $n=1$ this is McQuillan's theorem [2]. Frisch and Halter-Koch [3, Proposition 2.2 and Corollary 2.3] compute analogous images for integer-valued polynomials of a *fixed* ring of integers, using closure at a prime. Peruginelli's adelic uniqueness theorem [4, Theorem 2.21] already supplies the separation principle for locally bounded closed sets. We explain its relationship with the closure formula below. The following direct proof of (1) gives exact, not approximate, interpolation.

## 2. A local model for the test set

In a fixed algebraic closure of $\mathbb Q_p$ normalize $v(p)=1$, $v(0)=+\infty$, and put
$$
 U_{p,n}=\{x:v(x)\ge0,\ [\mathbb Q_p(x):\mathbb Q_p]\le n\}.
$$
It is the union of the integer rings of the subfields of degree at most $n$. For integral $a$, the $\mathbb Q_p$-irreducible factors of its minimal polynomial $m_a$ correspond to $P\mid p$: tensoring $\mathbb Q[X]/(m_a)$ with $\mathbb Q_p$ gives the product of the factor fields, equivalently $\prod_{P\mid p}K_P$. Thus a root of the factor for $P$ generates the completion, of degree $d_P=e_Pf_P$. The roots and the factors' coefficients are integral.

**Lemma 1 (density and compactness).** The union of the images of $A_n$ under embeddings into $\overline{\mathbb Q}_p$ is dense in $U_{p,n}$, and $U_{p,n}$ is compact.

*Proof.* A global polynomial relation is also a local relation, giving one inclusion. Conversely take $x\in U_{p,n}$ of local degree $d$, with minimal polynomial $g\in\mathbb Z_p[X]$. Approximate its coefficients modulo $p^M$ by a monic $h\in\mathbb Z[X]$ of degree $d$. Then $v(h(x))\ge M$. Writing $h=\prod_{i=1}^d(X-b_i)$ gives $\max_i v(x-b_i)\ge M/d$; if $h(x)=0$ use $x$ itself. Every $b_i$ is an image of a global algebraic integer of degree at most $d$. This estimate is valid at primes dividing a discriminant and does not require irreducibility of the approximant.

For compactness, given a sequence $x_j\in U_{p,n}$, pass to a subsequence of common degree $d$ and then to one on which all coefficients of the minimal polynomials converge in $\mathbb Z_p^d$, to those of a monic $g$. Evaluation on integral points gives $v(g(x_j))\to+\infty$. The same product estimate selects a root of $g$ within distance tending to zero; some fixed root is selected on a subsequence. It is integral of degree at most $d$. Sequential compactness is compactness in this metric. No local compactness of the algebraic closure is asserted. Alternatively the finiteness theorem for extensions of a local field gives finitely many extensions of degree at most $n$ up to isomorphism, each with at most $n$ embeddings, so the union is a finite union of compact integer rings. ∎

By continuity and the finite-place criterion for integrality in a number field,
$$
 h\in R_n\quad\Longleftrightarrow\quad
 v_p(h(x))\ge0\quad\text{for all }p,\ x\in U_{p,n}.                         \tag{2}
$$
Indeed, a value is integral iff it belongs to every finite valuation ring of its number field, by factorization of fractional ideals. Embeddings at all primes give precisely these tests. The integral ball is closed, so Lemma 1 allows passage to the local closure. In particular, the inclusion from left to right in (1) follows.

## 3. A cutoff on valuation layers

**Lemma 2.** Fix $p,n$ and integers $J\ge0$, $H\ge1$. Set $D=\operatorname{lcm}(1,\ldots,n)$, $C=p^D-1$. There is an explicit $S\in\mathbb Z[1/p][Y]$ with $S(0)=1$ such that for every integral $y$ of local degree at most $n$,
$$
 Dv(y)\le J\ \Longrightarrow\ v(S(y))\ge H,\qquad
 Dv(y)>J\ \Longrightarrow\ v(S(y))=0 .
$$
The second assertion does not require the degree bound.

*Proof.* For $j=J,J-1,\ldots,0$ define positive integers
$$
 w_j=n\left(H+C\sum_{k=j+1}^J(k-j)w_k\right),\qquad
 S(Y)=\prod_{j=0}^J\left(1-(Y^D/p^j)^C\right)^{w_j}.
$$
For finite $t=Dv(y)$, the ramification index $e\le n$ divides $D$, so $t$ is a nonnegative integer. When $t=j$, $y^D/p^j$ is a unit. Its residue has order dividing $p^f-1\mid C$, since the residue degree $f\le n$ divides $D$. The $j$-th parenthesis has valuation at least $1/e\ge1/n$. Those with $k<j$ have valuation zero; those with $k>j$ have valuation exactly $-C(k-j)$. The recursion gives $v(S(y))\ge H$, also if a factor vanishes. If $t>J$, all parentheses are units, whether or not $t$ is integral; this includes $y=0$. ∎

Higher-index factors carry *negative* valuations: an unweighted product over a finite net would not by itself prove separation.

## 4. Evaluation and individual separation

**Theorem 3.** Formula (1) holds for every algebraic integer $a$ and $n\ge1$.

*Proof.* It remains to realize $b$ on the right of (1). Choose $h\in\mathbb Q[X]$ with $h(a)=b$, possible since $\mathbb Q[a]=K$, and write $h=h_0/d$ with $h_0\in\mathbb Z[X]$, $d$ a positive integer. Put $m=m_a$. For each $p\mid d$, consider
$$
 B_p=\{x\in U_{p,n}:v(h(x))<0\}.
$$
This is compact: the integral ball is both open and closed. No root of $m$ lies in $B_p$: any such root in $U_{p,n}$ corresponds to a prime with $d_P\le n$, where the corresponding image of $b$ is integral. If $B_p$ is empty set $S_p=1$. Otherwise $m(B_p)$ is compact and avoids zero, so choose an integer $J\ge0$ bounding $Dv(m(x))$ there. Use Lemma 2 with this $J$ and $H=v_p(d)$ to define $S_p$. On $B_p$, $h(x)S_p(m(x))$ is integral since $v(h(x))\ge-H$. It is also integral on the complement in $U_{p,n}$, where both factors are integral: $m(x)\in\mathbb Q_p(x)$, so its degree does not exceed $n$. Set
$$
                       F(X)=h(X)\prod_{p\mid d}S_p(m(X)).
$$
At each prime all cutoff factors belonging to other primes are integral-coefficient polynomials locally. Equation (2) now gives $F\in R_n$. Since every $S_p(0)=1$, one has $F(a)=b$. This includes the case when some, but not all, primes above the same $p$ have small degree. ∎

**Corollary 4.** An algebraic integer belongs to $\widehat A_n$ if and only if $d_P\le n$ at every finite prime of its field.

*Proof.* If the bound holds, (1) is $\mathcal O_K$. If $d_P>n$, the fractional ideal $P^{-1}$ strictly contains $\mathcal O_K$ since $PP^{-1}=\mathcal O_K$. Any element in their difference is integral away from $P$ and has negative valuation there; it belongs to the right of (1). ∎

There is also an effective separator guaranteeing a pole at a specified bad local factor (while remaining integral on all of $U_{p,n}$ and at every other rational prime; note that we distinguish *having an exact pole at $P$* from *having a pole exclusively at $P$*: the resultant separator below does not rule out simultaneous poles at other primes $P'\mid p$ of degree $>n$, whereas isolating $P$ alone among all places above $p$ is obtained by choosing $b\in P^{-1}\setminus\mathcal O_K$ and applying Theorem 3). Specify the bad place by finite algebraic data—for instance, the global minimal polynomial $m_a\in\mathbb Z[X]$ together with a distinguished $\mathbb Q_p$-irreducible factor $g\in\mathbb Z_p[X]$ of degree $>n$ (or equivalent prime-ideal data), so that $g\bmod p^k$ can be computed to any requested precision $k$ by standard $p$-adic factorization. Choose $k\ge1$ such that no monic polynomial $T$ of degree $1,\ldots,n$ modulo $p^k$ has $\operatorname{Res}(T,g)=0\bmod p^k$. Increase $k$ and test a finite list each time: on each compact coefficient space $\mathbb Z_p^i$ the resultant is continuous and never zero, by irreducibility of $g$ and $i<\deg g$; there are finitely many degrees. Thus the search terminates. For $x\in U_{p,n}$ take its local minimal polynomial for $T$. Its conjugates are integral, so the product defining the resultant gives $v(g(x))<k$. Lift $g\bmod p^k$ to monic $G\in\mathbb Z[X]$; now $v(G(x))=v(g(x))<k$ throughout $U_{p,n}$, but $v(G(a_P))\ge k$. In Lemma 2 take $J=Dk-1$ and $H=1$; the polynomial
$$
                         f(X)=S(G(X))/p
$$
lies in $R_n$ and has $v(f(a_P))=-1$. Indeed $Dv(G(x))$ is integral for $x\in U_{p,n}$, and at other primes the coefficients of $f$ are integral.

For comparison, apply [4, Theorem 2.21] to the adelic products with components $U_{p,n}$, respectively $U_{p,n}$ enlarged by all $p$-adic images of $a$. The products are closed, locally bounded, and Galois-stable in each component. By (2) the associated rings are $R_n$ and $R(A_n\cup\{a\})$. That theorem equates these rings precisely when their components agree, reproving Corollary 4. Adding just one local orbit at a specified $p$ similarly provides a polynomial with a pole at that orbit if it is outside $U_{p,n}$: the enlarged ring is a proper subring and denominators at every original component remain admissible.

There is thus a second, structural derivation of (1), using the overring argument of [3, Corollary 2.3]. Loper and Werner [5, Theorem 3.9] prove that $R_n$ is Prüfer. Its evaluation image $B$ is a domain quotient by a prime, hence Prüfer: its localizations at maximal ideals are prime quotients of valuation domains and are again valuation domains. Thus $B$ is integrally closed and, since $\mathbb Z[a]\subset B\subseteq K$, it contains $\mathcal O_K$. An overring of the Dedekind domain $\mathcal O_K$ inside $K$ equals the intersection of all $(\mathcal O_K)_P$ containing it: localize the overring at its maximal ideals; a nonfield such localization dominates the DVR at its contracted prime and equals that DVR, as the only proper overring of a DVR in its field is the field. By (2) and the single-orbit test just given these primes are precisely $d_P\le n$. The constructive proof above avoids both the adelic uniqueness theorem and the Prüfer-domain machinery.

## 5. An infinite tower inside the closure

Choose distinct primes $q_i\equiv1\bmod8$ that are quadratic residues of each other. Start, for example, with 17 and 89, then take the least prime congruent to 1 modulo $8\prod_{i\le s}q_i$ at each step. Existence here needs only the elementary special case of Dirichlet's theorem for residue 1: given the modulus $M>1$, choose a sufficiently large multiple $u$ of $M$; a prime $\ell$ dividing $\Phi_M(u)>1$ cannot divide $u$ because $\Phi_M(0)=1$. In particular $\ell\nmid M$, so the reduction of $X^M-1$ is squarefree; its distinct cyclotomic factors have no common root. The residue of $u$ therefore has order exactly $M$ modulo $\ell$, forcing $\ell\equiv1\bmod M$. Quadratic reciprocity makes splitting mutual. Alternatively $17,89,257,769$ form a smaller initial segment, after which the same recursion works.

Put $K_r=\mathbb Q(\sqrt{q_1},\ldots,\sqrt{q_r})$ and $a_r=\sum_{i=1}^r\sqrt{q_i}$. (Sums of square roots of distinct primes giving elements of degree $2^r$ with uniformly bounded local degrees already appear in [1, Example 5.2] to exhibit unbounded-degree sets with nontrivial integral-valued polynomial rings; however, unscreened choices such as $\sqrt{2}+\sqrt{3}$ have local degree $4$ at $p=2$ and do not lie in $\widehat A_2$, whereas the mutually-splitting congruence condition above forces the uniform local-degree bound $2$ everywhere and thereby places $\mathcal O_{K_r}$ inside $\widehat A_2$. The biquadratic base step of combining two mutually completely splitting cyclic extensions of degree $q$ to obtain a degree-$q^2$ field with all local degrees at most $q$ also already occurs in the proof of [7, Theorem 3.2] for $q=2$.) Its Galois group consists of all $2^r$ independent sign changes. Indeed, inductively the radical monomials indexed by subsets form a basis of $K_s$, on which sign changes act by different characters. If $\sqrt{q_{s+1}}$ were already in $K_s$, every automorphism would act on it by a sign; its basis expansion would have exactly one nonzero term. Squaring contradicts the odd valuation at $q_{s+1}$. This proves the induction (the empty set gives the initial basis); after adjoining a new independent root each sign change extends in both ways. No nontrivial sign change fixes the sum, so $a_r$ is integral of degree $2^r$.

At 2 all the radicands are squares: an odd unit congruent to 1 modulo 8 has a root in $\mathbb Z_2$ by successive lifting. Given an odd root modulo $2^k$, $k\ge3$, adding $2^{k-1}$ toggles the $2^k$-bit of its square while preserving its residue modulo $2^{k-1}$; the lifts are Cauchy. At $p=q_j$ the other radicands are square units: a simple root modulo an odd prime lifts by correcting one digit at a time, since twice the root is invertible. Adjoining $\sqrt{q_j}$ gives a ramified quadratic extension (odd valuation). At any remaining odd prime the units have just two squareclasses, by the same lifting argument and the two squareclasses in $\mathbb F_p^*$. Their square roots give at most one unramified quadratic field. Every completion thus has degree at most two. In particular **all** integers of $K_r$ belong to $\widehat A_2$, since completions of subfields have no larger degree.

For $n\ge2$ take the least $r$ with $2^r>n$. Then $a_r\in\widehat A_2\subseteq\widehat A_n$ but $a_r\notin A_n$; letting $r$ grow gives unbounded degree. The case $n=1$ is [1, Proposition 6.7]; equivalently, a nontrivial number field cannot have local degree one everywhere. Otherwise there would be no finite ramification and its absolute discriminant would be one, impossible by Minkowski's discriminant bound in degree greater than one.

The field-theoretic phenomenon itself predates the question. Kisilevsky and Sonn [8] even construct an abelian extension with local degree *equal* to two at every finite prime; the elementary tower above only needs an upper bound and splits at 2. Guralnick, Schacher and Sonn [7, Theorem 3.2] construct irreducible polynomials of every composite degree which are reducible over every $\mathbb Q_p$ (stronger than reducibility modulo every $p$).

**Least counterexample degree.** For $n\ge2$ the least global degree of a member of $\widehat A_n\setminus A_n$ is the least composite integer $d>n$. Indeed, a transitive group of prime degree $\ell$ has order divisible by $\ell$ and hence contains an $\ell$-cycle. Chebotarev in the splitting field supplies unramified primes with this Frobenius, giving local degree $\ell$. Thus prime degrees $>n$ cannot occur. If $n+1$ is composite, [7, Theorem 3.2] gives a degree-$n+1$ field with every local factor of degree at most $n$. A primitive generator can be scaled to be integral without changing any degrees. If $n+1$ is prime, $d=n+2=2m$ and $m\ge2$. Use a locally cyclic realization over $\mathbb Q$ of the solvable dihedral group $C_m\rtimes C_2$ with inversion action (for $m=2$, the Klein four group). Such realizations for finite solvable groups follow from Shafarevich's construction, as stated in [9, §5, Theorem 5.1 (Shafarevich)]. Every decomposition group is cyclic and every element has order at most $m$; thus this Galois field has every local degree at most $m\le n$. Applying Corollary 4 completes the proof. This optimal degree statement uses the cited existence theorems; the explicit tower proving the dichotomy does not. If a deterministic defining equation of *minimal* degree is needed, enumerate monic integral polynomials of degree $d$ in increasing coefficient height, lexicographically within each shell. Discard reducible ones. For each remaining polynomial compute its finite Galois group on the roots, reject if any permutation has a cycle longer than $n$, and factor over $\mathbb Q_p$ at the finitely many primes dividing its discriminant, rejecting factors of degree $>n$. The first survivor is a minimal-degree example: the cycle test is necessary by Chebotarev and sufficient at every prime outside the discriminant by the Frobenius factorization rule. The preceding existence proof ensures termination. This prescription is not an efficiency claim.

## 6. Examples and diagnostics

* For $a=\sqrt{17}+\sqrt{89}$, $m_a=X^4-212X^2+5184$. The reciprocal residue symbols at 17 and 89 are $+1$ since $89\equiv4\bmod17$. In $\mathbb Q_{17}(\sqrt{17})$ fix the square root $s$ of 89 reducing to 2. For every $M$, take an integer $b_M\equiv s\bmod17^M$. The *global quadratic* integer $\sqrt{17}+b_M$ approximates the chosen image to valuation at least $M$. Sign changes cover the other choices. At 3 both units are nonsquares, but $89/17$ is a square unit: for $c^2=89/17$ approximate $c$ by ordinary integers $c_M$; $(1+c_M)\sqrt{17}$ is another sequence in $A_2$. At 2 both radicals are approximated by integers.
* For $a=\sqrt5+\sqrt{-11}$ the polynomial is $X^4+12X^2+256$. At 5 and 11 the companion unit is a square. At 2 both radicands are 5 modulo 8 and their product is 1 modulo 8, so they give the **same** quadratic field, not independent local extensions. Other odd primes are covered by the unit argument. For $17,89,257$ the residues $257\bmod17=2$ and $257\bmod89=79$ are squares, so degree eight already occurs.
* The polynomial $F=(X^4-X)(X^2-X)/2$ separates two cubic phenomena at 2. In an unramified local field of degree at most two the residue lies in $\mathbb F_4$ and $e=1$; in a ramified quadratic field the residue lies in $\mathbb F_2$ and each factor contributes at least $1/2$. Hence $F\in R_2$, also by [1, Lemma 4.2]. At $\sqrt[3]{2}$ the factors have valuation $1/3$ each, giving $-1/3$ after division. At a root of $X^3+X+1$ reduction generates $\mathbb F_8$, is in neither $\mathbb F_4$ nor $\mathbb F_2$, and gives valuation $-1$.
* Not every biquadratic field works: let $a=\sqrt2+\sqrt3$. At 2 the squareclasses of 2 and 3 are independent. Write $m=X^4-10X^2+1$. For $x\in U_{2,2}$ put $z=x-1$; then $m(1+z)=z^4+4z^3-4z^2-16z-8$. Its valuation is $0,2,3$ according as $v(z)=0,\ v(z)=1/2,\ v(z)\ge1$, by a unique term of least valuation in each case. Thus $S(m)/2$, with $p=n=2,J=6,H=1$ in Lemma 2, lies in $R_2$ and takes the nonintegral value $1/2$ at $a$. Testing only unramified primes outside the discriminant would miss this obstruction.

* A mixed prime tests the distinction between a prime of $K$ and the rational prime beneath it. Let $a$ be a root of $m=X^4+3X^2+3X+6$, Eisenstein at 3. Modulo 2 this is the squarefree product $X(X^3+X+1)$, giving local degrees 1 and 3. For $n=2$, $a/2$ is integral at the linear prime and has valuation $-1$ at the cubic prime. It is attained *exactly*: put $B=1+X+X^2+X^3+X^4$ and $Z=X+Bm$. Modulo 2, $(X^4-X)(X^2-X)$ divides $Z$ (indeed the quotient modulo 2 is $X^2$). Thus $Z/2\in R_2$ by the preceding cubic example, while $Z(a)/2=a/2$.

## References

1. G. Peruginelli and N. J. Werner, *Nontriviality of rings of integral-valued polynomials*, Math. Nachr. **298** (2025), 3974–3994. [DOI](https://doi.org/10.1002/mana.70057); [arXiv:2407.09351v2](https://arxiv.org/abs/2407.09351v2).
2. D. McQuillan, *Split primes and integer-valued polynomials*, J. Number Theory **43** (1993), 216–219.
3. S. Frisch and F. Halter-Koch, *P-adic approximation of algebraic integers and residue class rings of rings of integer-valued polynomials*, Springer Proc. Math. Stat. **477** (2025), 241–247. [arXiv:2412.16350](https://arxiv.org/abs/2412.16350).
4. G. Peruginelli, *Polynomial Dedekind domains with finite residue fields of prime characteristic*, Pacific J. Math. **324** (2023), 333–351, esp. §2C. [Full text](https://msp.org/pjm/2023/324-2/pjm-v324-n2-p06-p.pdf).
5. K. A. Loper and N. J. Werner, *Generalized rings of integer-valued polynomials*, J. Number Theory **132** (2012), 2481–2490.
6. G. Peruginelli, *Integral-valued polynomials over sets of algebraic integers of bounded degree*, J. Number Theory **137** (2014), 241–255. [DOI](https://doi.org/10.1016/j.jnt.2013.11.007).
7. R. Guralnick, M. Schacher and J. Sonn, *Irreducible polynomials which are locally reducible everywhere*, Proc. Amer. Math. Soc. **133** (2005), §3. [arXiv:math/0404069](https://arxiv.org/abs/math/0404069).
8. H. Kisilevsky and J. Sonn, *Abelian extensions of global fields with constant local degrees*, [arXiv:math/0412176v4](https://arxiv.org/abs/math/0412176v4).
9. K.-S. Kim and J. König, *On Galois extensions with prescribed decomposition groups*, J. Number Theory **222** (2021), 249–271. [DOI](https://doi.org/10.1016/j.jnt.2020.06.010).
