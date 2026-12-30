# Binary product delays and the failure of meets for confining subsets

## Abstract

Two confining subgroups of a finitely generated solvable group need not have a greatest common lower bound among *all* confining subsets, even after adjoining the lineal bottom class. We construct the pair in an iterated restricted wreath product. At a succession of increasingly deep sites each subgroup supplies one of two involutions. A lower bound must absorb an alternating word of length twice as large after a fixed translation; other common lower bounds permit arbitrarily slow exponential growth at those sites. The construction works over every nonzero character of every positive-rank free abelian group. More generally we describe a cofinal sequence of lower bounds for any pair and a stabilization criterion for the existence of its meet.

## 1. Order conventions

Write the acting group additively, as $\Lambda=\mathbb{Z}^n$. For an internal semidirect product $G=H\rtimes\Lambda$ use **right** conjugation, writing $\sigma_z(x)=x^z$. Fix a nonzero homomorphism $\rho:\Lambda\to\mathbb{R}$. A subset $P$ of $H$ is $\rho$-confining if it is symmetric and has the following three properties:

* $\sigma_z P\subseteq P$ whenever $\rho(z)\ge 0$;
* for every $x\in H$ some $\sigma_z(x)$ belongs to $P$;
* for some $w\in\Lambda$, $\sigma_w(PP)\subseteq P$.

In particular $1\in P$. Choose $a\in\Lambda$ of positive height, and abbreviate $\sigma_a$ by $T$. The generating-set preorder of Balasubramanya, Fournier-Facio and Zaremsky is characterized by
$$ P\preceq Q \quad\Longleftrightarrow\quad T^uQ\subseteq P\text{ for some integer }u\ge 0. \tag{1} $$
For clarity, the original bounded-word-length definition uses the alphabet consisting of $P$ and the slab of $z$ with $|\rho(z)|\le C$, for $C$ an attained positive value at least the absolute heights of the chosen basis. The characterization also follows directly: a shifted inclusion bounds word lengths by conjugation. Conversely if all elements of $Q$ have length $\le L$ in this alphabet, collecting the $\Lambda$ letters leaves at most $L$ conjugates of $P$ by shifts of height at least $-LC$ (the total $\Lambda$-component vanishes). Translating all by one fixed positive power of $a$ puts every factor in $P$. A second common translate absorbs all products of at most $L$ factors into $P$ by repeated use of the third axiom. Here and below $w$ in that axiom may always be replaced by $da$, $d\ge 0$ an integer, by increasing its height. These arguments do not require $\rho(\Lambda)$ discrete.

The equivalence relation is mutual domination in (1). Its quotient is $\mathrm{Conf}_\rho(G)$; the class of $H$ is its smallest element. Intersections give joins, not meets. Our concern is with the *full* poset, not just with its subposet of strict classes or of subgroups.

**Theorem.** For every $n\ge 1$ there is a finitely generated solvable $G=H\rtimes\mathbb{Z}^n$ such that for every nonzero $\rho:\mathbb{Z}^n\to\mathbb{R}$ there are two $\rho$-confining subgroups with no meet in $\mathrm{Conf}_\rho(G)$.

## 2. A general delay criterion

For any pair $P,Q$ let $U=P\cup Q$, and for each integer $k\ge 0$ form
$$ D_k^0=U,\qquad D_k^{i+1}=D_k^i\cup T^k(D_k^iD_k^i),\qquad D_k=\bigcup_{i\ge 0}D_k^i. $$
Each stage is symmetric and stable under the nonnegative-height translations ($\Lambda$ is abelian); absorption of single elements already holds in $U$. Increasing union ensures that any two elements of the union lie in a common stage, so $T^k(D_kD_k)\subseteq D_k$. Therefore $[D_k]$ is a common lower bound. Larger delays produce smaller sets by stability, hence $[D_k]$ is increasing. If $M$ is any common lower bound, (1) and stability give a single $s\ge 0$ such that $T^sU\subseteq M$. Choose $d\ge 0$ with $T^d(MM)\subseteq M$. Induction gives $T^sD_d^i\subseteq M$ for every $i$, and consequently $[M]\le [D_d]$. This is cofinality among common lower bounds, not just among subgroup lower bounds.

It follows that the meet exists exactly when the sequence of classes is eventually constant. Indeed a greatest lower bound would itself be dominated by some $[D_d]$ and so would equal it and every subsequent class; conversely the stable value dominates every lower bound. In particular *any* failure of a binary meet is witnessed by an increasing sequence, although a priori the collection of lower bounds might have arbitrary cardinality. In the construction below we need not calculate these canonical hulls: explicit test lower bounds will show they cannot stabilize.

## 3. A group with arbitrarily deep alternation sites

Let $B=\langle u,v \mid u^2=v^2=1\rangle$ be the infinite dihedral group. Let $\Gamma=B\wr\mathbb{Z}$ denote the restricted wreath product, with base $\bigoplus_{j\in\mathbb{Z}}B_j$ and an inner shift. The group in the theorem is the restricted wreath product
$$ G=\Gamma\wr\Lambda,\qquad H=\bigoplus_{x\in\Lambda}\Gamma_x. $$
Choose the outer shift convention so that $\sigma_z$ transports the contents of the outer site $x$ to $x+z$ without changing the inner indices $j$. This specifies an ordinary semidirect product (the left action uses the opposite translation). The two restrictions to finite support are important. The three generators $u,v$ at inner site zero and the inner shift generate $\Gamma$. Copies of these three at outer site zero and the $n$ outer basis shifts generate $G$. The dihedral group is virtually cyclic and solvable (its derived subgroup is cyclic); restricted direct sums of groups of bounded derived length have the same bound, and extension by an abelian group increases the bound by at most one. Thus $G$ is solvable. No finite generation of the base $H$ is claimed or required.

Normalize $h(x)=\rho(x)/\rho(a)$, so $h(x+a)=h(x)+1$. At a nonnegative outer height we always allow an arbitrary element of $\Gamma$, including its inner shift. For $h(x)<0$ say inner site $j$ is active when $j+h(x)\ge 0$. Define $Q_u$ at each negative outer site to allow exactly the finitely supported inner functions with values in $\langle u\rangle$ at active sites and identity elsewhere; the inner shift component must be zero. Define $Q_v$ by replacing $u$ with $v$. The outer tuples in each definition have finite support. These are subgroups by the coordinatewise group law at negative sites. Any nonnegative translation enlarges the active set and never moves a nonnegative site to a negative one. Any finite outer support eventually lies in nonnegative heights under powers of $T$. Product absorption for subgroups has delay zero. Thus both are confining. Both are strict: for example there are unrestricted elements at outer site $0$ that cannot be obtained there by translating from outer site $-a$, where the inner shift component must vanish.

For each $k\ge 1$ define $S_k$ by the same outer rules, but at each active negative site allow every element of $B$ of word length in $\{u,v\}$ at most
$$ 2^{\lfloor(j+h(x))/k\rfloor}. \tag{2} $$
Retain the prohibition on inner shifts at negative heights. In particular $Q_u\cup Q_v\subseteq S_k$. Symmetry, monotonicity under nonnegative translations and pointwise absorption are as above. If two tuples in $S_k$ are multiplied at a site that remains negative after translation by $ka$, both factors there are base functions. At each formerly active inner coordinate subadditivity of word length bounds the length of the product by twice its former bound. The exponent in (2) grows by exactly one. Newly active coordinates were trivial; sites becoming nonnegative are unrestricted. Hence $T^k(S_kS_k)\subseteq S_k$ and $[S_k]$ is a common lower bound.

In fact $[S_k] < [S_{k+1}]$. Inclusion gives the weak inequality. For every proposed comparison shift $l\ge 0$ choose $r>l$ and $j>kr+l$. At outer site $(-j+kr)a$, inner index $j$, the alternating word of length $2^r$ is allowed in $S_k$. After shifting by $l$ its excess is $kr+l<(k+1)r$, and its height is still negative; it is excluded from $S_{k+1}$. Hence no translate as in (1) gives the reverse comparison. Strict increase alone would *not* exclude a greatest lower bound.

## 4. There is no greatest common lower bound

Let $M$ be **any** confining set giving a common lower bound. No coordinate splitting, subgroup assumption or word-length balls are assumed for $M$. Fix $s,d\ge 0$ as in Section 2. Set $k=d+1$. We show that $[S_k]$ is not below $[M]$. For this it suffices, for every integer $l\ge 0$, to exhibit an element of $T^lM$ outside $S_k$.

Fix $l$. Choose an integer $t\ge 1$ with $kt>s+dt+l$ and then an integer $j>s+dt+l$. At the outer site $-ja$ the inner coordinate $j$ is active at the boundary, since its excess $j+h(-ja)$ is zero. The two single-coordinate involutions at this location belong respectively to $Q_u$ and $Q_v$. At outer site $(-j+s)a$ the translated copies of both belong to $M$. Inductively, at site $(-j+s+rd)a$ every word of length $2^r$ in the two involutions (at fixed inner coordinate $j$, with no other entries) belongs to $M$: split a word in half, multiply the two corresponding configurations at the preceding site, and translate by $da$. This induction uses only the two inclusions defining $s,d$, and remains valid for $d=0$ or $s=0$.

Take the alternating word of length $2^t$. Its length is exactly $2^t$ by the free product normal form. Translate the resulting element of $M$ by $la$. The final outer height is $-j+s+dt+l<0$ and its excess at $j$ is $s+dt+l$. The exponent in (2) is strictly less than $t$, so the element is not in $S_k$. This holds for all $l$; by (1) the common lower bound $[S_k]$ is not dominated by $[M]$. In particular $[M]$ cannot be greatest. This proves the theorem and answers Question 11.1 negatively.

Only integral multiples of $a$ are needed for witnesses, but all axioms were checked for the *whole* $\Lambda$, including its kernel under $\rho$ and positive elements of arbitrarily small height. Hence rank one with the usual integer-valued height suffices to disprove the universal assertion, and in rank two even $\rho(m,n)=m+\sqrt{2}\,n$ fails on the displayed group. The mechanism is noncommutative: the length of a product of alternating involutions is unbounded while each of the two cyclic factors has diameter one. In contrast, if $H$ is abelian the product $PQ$ gives a meet: positive translations preserve it, its square is absorbed by shifting both $P^2$ and $Q^2$ into the respective factors, and any common lower bound absorbs a uniform shift of $PQ$ by the same two-step argument used above. This is the product construction of Abbott, Balasubramanya and Rasmussen in the cyclic abelian-by-cyclic setting; it does not apply to the negative-site dihedral factors.

### References

C. Abbott, S. Balasubramanya and A. J. Rasmussen, *Valuations, completions, and hyperbolic actions of metabelian groups*, J. London Math. Soc., DOI 10.1112/jlms.12916, especially Lemmas 4.3 and 4.5.

S. H. Balasubramanya, *Hyperbolic structures on wreath products*, J. Group Theory **23** (2020), no. 3, 493–514, DOI 10.1515/jgth-2018-0176, especially Theorem 1.4 (reproduced as Citation 6.7 of Balasubramanya–Fournier-Facio–Zaremsky for the tail-subgroup embedding construction).

S. Balasubramanya, F. Fournier-Facio and M. C. B. Zaremsky, *Hyperbolic actions of Thompson's group $F$ and generalizations*, Algebraic Combinatorics **9** (2026), 901–952, DOI 10.5802/alco.506, especially Definition 2.1, Corollary 2.8, Proposition 2.9, doubled-ball Example 6.6, Citation 6.7, iterated wreath product Example 6.9, and Question 11.1.
