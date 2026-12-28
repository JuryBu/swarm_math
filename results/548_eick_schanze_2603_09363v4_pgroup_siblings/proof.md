# Subquotient siblings among groups of orders $p^4$ and $p^5$

## Abstract

For each prime $p>3$ we determine all nonsingleton equivalence classes of the subgroup-and-quotient fingerprint of Eick and Schanze (*Groups Complexity Cryptology* **18** (2026), no. 2, article 3, arXiv:2603.09363v4) at orders $p^4$ and $p^5$, settling Conjecture 1.3(a) and (b). In particular, there are exactly $14$ distinct fingerprint classes among the $15$ isomorphism types of order $p^4$ (with rows 9 and 10 forming the sole nonsingleton pair), and exactly $67$ distinct fingerprint classes among all $2p + 2\gcd(p-1,3) + \gcd(p-1,4) + 61$ isomorphism types of order $p^5$. At order $p^5$, the variable-length classes arise from two matrix pencils ($\Phi_6$ and $\Phi_4$) and from power-coset families in groups of maximal class ($\Phi_9$ and $\Phi_{10}$), alongside the isolated pair (rows 22 and 23). The proof distinguishes complete isomorphism types of sections, not merely their own coarse fingerprints, relies on the established classification of prime-power groups of order at most $p^5$, and requires no character-table assertion.

## 1. Statement and conventions

We prove Conjecture **1.3** of the published Eick--Schanze paper [ES, v4], both parts (a) and (b). A class here is a maximal equivalence class of the fingerprint relation, not an arbitrary subtuple. The fingerprint data consist of:

1. the multiset of pairs (abstract isomorphism type of a nontrivial proper subgroup, length of its conjugacy class), one entry per conjugacy class;
2. the multiset of proper quotient isomorphism types $G/N$ indexed by nontrivial proper normal subgroups $N$ (counted with multiplicity by kernel $N$; including the trivial quotient uniformly has no effect); and
3. the marked isomorphism types of the Frattini subgroup $\Phi(G)$ and the proper terms of the lower central series $\gamma_i(G)$ and upper central series $Z_i(G)$, understood as markings realized **simultaneously by a single conjugacy-preserving bijection on nontrivial proper subgroups**. In particular, whenever a Frattini term coincides with a central-series term in $G$, the bijection must match that single subgroup simultaneously for both markings rather than picking two separate isomorphic copies. For example, in order-$p^4$ rows 9 and 10 one has $\Phi(G)=\gamma_2(G)=Z_2(G)\simeq C_p^2$, whereas in order-$p^5$ rows 22 and 23 one has $\gamma_2(G)=\langle z,w\rangle \neq \Phi(G)=\langle z,t\rangle$. Throughout all positive families proved below, the coincidence pattern among marked characteristic layers is constant within each family.

Notice that two nonisomorphic sections of order $p^4$ with identical fingerprints (rows 9 and 10) must still be distinguished by their exact isomorphism types when appearing as subgroups or quotients at order $p^5$.

We use Girnat [G, Thms. 6.4, 6.5] for the lists of isomorphism types; row numbers below refer to that source separately at orders $p^4$ and $p^5$. A superscript on a row with a parameter does not prescribe a representative of a power coset: always take one representative per coset (see Section 5 and the Appendix). Write $D=G'$, $K=\Phi(G)$, $Z=Z(G)$. Proper cyclic subgroup counts recover numbers of elements of each order by summing class lengths and multiplying by Euler's function $\varphi$. The cyclic group is identifiable by having a single maximal subgroup. Abelian groups are distinguished by their elementary divisors, recoverable from these element counts. Nonabelian groups have proper derived and center terms; nilpotency class is recoverable from the marked central series. The abelianization $G/D$ is recognizable as the largest abelian quotient. Thus every classification filter used below depends solely on information carried by the fingerprint; we do not assume that the fingerprint records incidence between arbitrary sections.

We occasionally use additive Lie notation for groups of nilpotency class less than $p$, via the Lazard correspondence (valid for all $p>3$ since all groups of order $\le p^5$ have class $\le 4 < p$). Subgroups, normal subgroups, $p$-th powers, and conjugation correspond to Lie subrings, ideals, multiplication by $p$, and the exponential of an inner derivation (up to the choice of side for conjugation). All denominators involved are units in $\mathbb{Z}_p$, including at $p=5$ in class four. A central elementary abelian layer is a vector space over $k=\mathbb{F}_p$. Brackets with an entry in the next commutator layer do not depend on how a lift is chosen modulo deeper layers at the indicated associated-graded level. In the class-three pencils we use an actual bracket generator rather than the logarithm of the corresponding group commutator; they differ by a central term. In the class-four models, replacing the second and third bracket generators by iterated Lie brackets is a unitriangular change of basis; corrections to the second generator lie in the third layer, which commutes with the distinguished second generator, so the top bracket and the extra bracket into the top layer are unchanged. In order-$p^5$ row 24, where the pc presentation simultaneously sets $[g_2,g_1]=g_3$ and $g_2^p=g_3$ together with $g_1^p=g_4$, $g_3^p=g_5$, $[g_3,g_1]=g_5$, and $[g_4,g_2]=g_5^{-1}$, we write $t=px$, $z=py$, $w=pz$ in the Lie ring; the Baker--Campbell--Hausdorff formula yields $[y,x]=z+\epsilon w$ for a scalar $\epsilon\in k$ while $[y,t]=w$, so replacing $x$ by $x'=x-\epsilon t$ simultaneously achieves $px'=t$, $[y,x']=z$, $[z,x']=w$, and $[t,y]=-w$ without altering the isomorphism class or the partition invariants of row 24. This justifies reading the displayed power and commutation parameters directly from the pc presentations.

**Theorem.** Let $p>3$ be prime.
1. *(Order $p^4$, Conjecture 1.3(a)).* Among the $15$ isomorphism types of groups of order $p^4$, the unique nonsingleton fingerprint class is the pair consisting of rows 9 and 10, giving $14$ distinct fingerprint classes.
2. *(Order $p^5$, Conjecture 1.3(b)).* Among the $2p + 2\gcd(p-1,3) + \gcd(p-1,4) + 61$ isomorphism types of groups of order $p^5$, the nonsingleton fingerprint classes are precisely:
   * the split regular semisimple class of size $(p-1)/2$ and the nonsplit regular semisimple nonscalar class of size $(p+1)/2$ in the rank-two, class-three pencil of Section 3 ($\Phi_6$);
   * the split regular semisimple class of size $(p-1)/2$ and the nonsplit regular semisimple nonscalar class of size $(p+1)/2$ in the rank-three, class-two pencil of Section 4 ($\Phi_4$);
   * the isolated pair consisting of rows 22 and 23 (size $2$);
   * the quartic power family in row 33, of size $\gcd(4,p-1)$;
   * the two cubic power families in rows 29 and 32, each of size $3$ when $3\mid p-1$ and singleton otherwise.

   Consequently, the total number of distinct fingerprint classes at order $p^5$ is
   $$
   \bigl(2p + 2g + h + 61\bigr) - \Bigl(2\cdot\frac{p-3}{2} + 2\cdot\frac{p-1}{2} + 1 + (h-1) + 2(g-1)\Bigr) = 67,
   $$
   where $g=\gcd(3,p-1)$ and $h=\gcd(4,p-1)$.

At $p=5$ several class sizes agree, yet the indicated families remain mutually separate.

**Attribution to prior work.** The positive pair at order $p^4$ (rows 9 and 10) and the positive quartic family at order $p^5$ (row 33) are already established in [ES, Theorem 1.2 and the proof of Theorem 1.5]. Moreover, the nonsplit regular semisimple class of the rank-three, class-two pencil ($\Phi_4$, Section 4) is already covered by L. Blanchi [B, Theorem 2 and equations (4)--(5) in Section 4] upon specializing his abelian-by-cyclic construction to dimension $n=2$: in his power basis the commutator map is the irreducible matrix $A$, while in our commutator basis the power map is $A^{-1}$ up to a common sign; his lower bound $p/2$ forces at least $(p+1)/2$ pairwise nonisomorphic sibling types, matching the exact size of the nonsplit projective similarity class. We provide a self-contained matching in Section 4 to handle both semisimple branches and all remaining matrix types uniformly. Neither [ES] nor [B] establishes the remaining positive classes at order $p^5$ or the complete exclusion proof at orders $p^4$ and $p^5$.

## 2. Groups of order $p^4$

Among the $15$ rows of [G, Thm. 6.4], rows $1,2,5,11,15$ are abelian (with exponent partitions $4, 22, 31, 211, 1111$, respectively) and are separated by their element-order counts. Of the class-two rows, $3,4,6$ have generator rank two, while $12,13,14$ have generator rank three. Row 6 alone has exponent $p^3$; rows 3 and 4 have power images of orders $p$ and $p^2$, respectively (so their kernels of the $p$-th power map have different sizes). Among $12,13,14$, only row 12 has exponent $p$; rows 13 and 14 have elementary abelian ($C_p^2$) and cyclic ($C_{p^2}$) center, respectively. These assertions follow directly by computing the center of each class-two row as the preimage of the radical of its commutator form and reading the power relations: e.g., in row 14 the extra central generator has nontrivial $p$-th power equal to the commutator; in row 3 the power is independent of the commutator, whereas in row 4 both independent central generators are $p$-th powers.

The remaining class-three rows ($7,8,9,10$) share $[y,x]=z$, $[z,x]=w$, with all other brackets zero. Row 7 has exponent $p$; row 8 has $px=w, py=0$; rows 9 and 10 have $px=0, py=sw$ for square and nonsquare units $s\in k^*$. The unique abelian maximal subgroup is $\langle y,z,w\rangle$, which is elementary abelian in row 8 and non-elementary ($C_{p^2}\times C_p$) in rows 9 and 10. For rows 9 and 10, the subgroup data in [ES, Table 1] consist of the following triples (type, class length, number of classes):
$$
(C_p,1,1),\ (C_p,p,1),\ (C_p,p^2,1),\ (C_{p^2},p,p),\ (C_p^2,1,1),\ (C_p^2,p,1),\ (C_{p^2}\times C_p,1,1),\ (H,1,1),\ (M,1,p-1),
$$
where $H$ and $M$ denote the nonabelian groups of order $p^3$ and exponents $p$ and $p^2$, respectively. Every nontrivial normal subgroup contains $w$ (the unique minimal central subgroup), so the quotient deck (counted by kernel: $p+1$ copies of $C_p$ and one each of $C_p^2$ and $H$) and the marked subgroups $\Phi=\gamma_2=Z_2\simeq C_p^2$, $\gamma_3=Z_1\simeq C_p$ are independent of $s$. Nonisomorphism of rows 9 and 10 follows because under any change of adapted generators, the ratio of $py$ to $[[y,x],x]$ scales by an inverse square in $k^*$.

For an arbitrary class-three section of order $p^4$ appearing inside a group of order $p^5$, this gives a canonical identification test: pick $y$ spanning the centralizer line of $D$ modulo $K$ and $x$ independent of $y$ modulo $K$. If $py\neq 0$, the square class of $py/[[y,x],x]\in k^*/(k^*)^2$ distinguishes rows 9 and 10; if $py=0$, the exponent separates rows 7 and 8. This completes the proof of Conjecture 1.3(a).

## 3. A rank-two, class-three pencil ($\Phi_6$)

Rows 3--12 (including parameter rows) of [G, Thm. 6.5] have additive layers $V=k^2$, $kz$, $W=k^2$, with $[u,v]=\omega(u,v)z$ on a basis of lifts, $[z,v]=v_W$, $W$ central, and $pv=(Av)_W$ for a linear map $A:V\to V$. Here $pz=pW=0$; the notation specifies relations on lifts, not an additive splitting when powers are nonzero. Fix the same volume form $\omega$ and identifications throughout. These are the groups of James's isoclinism family $\Phi_6$.

An induced basis change on the three layers has the form $(T, \det T, (\det T)T)$, so the power matrices transform by twisted similarity $A\mapsto (\det T)^{-1} T A T^{-1}$. Lift changes do not affect the power map. Conversely, any such transformation yields an isomorphism by the defining relations. For an invertible regular semisimple map $A$, the centralizer of $A$ in $\mathrm{GL}_2(k)$ has surjective determinant: diagonal matrices in the split case, and the norm map $\mathbb{F}_{p^2}^*\to \mathbb{F}_p^*$ in the nonsplit case. Its twisted similarity class therefore coincides with its projective similarity class. In the split regular nonscalar case, the eigenvalue ratio runs through $k^*\setminus\{1\}$ modulo inversion ($r\sim r^{-1}$), giving $(p-1)/2$ classes. In the nonsplit case, the eigenvalue ratio lies in the norm-one subgroup of $\mathbb{F}_{p^2}^*$ minus $\{1\}$ modulo inversion, giving $(p+1)/2$ classes; every ratio occurs because $u\mapsto u^{1-p}$ surjects onto the norm-one subgroup, and conjugate ratios lie in the same class since the remaining scalar between eigenvalues lies in $k^*$. The unique involution ratio $-1$ (trace zero) occurs once in *each* splitting type, corresponding to two distinct projective similarity classes (rows 11 at $k=(p-1)/2$ vs. row 10; see the Appendix).

Put $q(a)=\omega(a,Aa)$. For invertible regular semisimple nonscalar maps, we match the projective lines $ka\subset V$ according to the square character of $q(a)\in k$, counting $q(a)=0$ separately. The counts depend only on the splitting type: in the split case the two eigenlines are the zeros of $q$, and in eigenbasis coordinates $q(X,Y)=cXY$ takes each nonzero square class on $(p-1)/2$ lines; in the nonsplit case $q$ is a scalar multiple of the quadratic norm form, which vanishes on no line and takes each nonzero square class on $(p+1)/2$ lines. Scaling $a$ leaves the square character of $q(a)$ invariant.

Every proper subgroup projects into at most one line $ka\subset V=G/K$. Given matched lines $ka$ in $G$ and $ka'$ in $G'$, compare their full preimages. If $q(a)\neq 0$, choose $d\in k^*$ with $d^2=q'(a')/q(a)$ and define $T\in\mathrm{GL}(V)$ by $Ta=a'$ and $T(Aa)=A'a'/d$; then $\det T=d$. If instead $Aa=\lambda a$ and $A'a'=\lambda' a'$ ($\lambda,\lambda'\neq 0$), extend $Ta=a'$ arbitrarily to $T\in\mathrm{GL}(V)$ with $\det T=\lambda'/\lambda$. In both cases $A'Ta=(\det T)TAa$. Define the additive bijection on the full preimage of $ka$ to the full preimage of $ka'$ by $\hat a\mapsto \hat a'$, $z\mapsto dz'$, $W\mapsto dTW'$. Because only the power relation on $ka$ enters this preimage, this map is an isomorphism of Lie subrings (hence of subgroups). Crucially, it also **intertwines all ambient inner derivations**: for any lift $u\in V$ (including directions outside $ka$),
$$
F([u,\hat a]) = d\omega(u,a)z' = \omega(Tu,a')z' = [Tu,\hat a'], \qquad F([z,u]) = d(Tu)_{W'} = [dz',Tu],
$$
and brackets with $z$ and $W$ similarly commute with $F$. Exponentiating $\operatorname{ad}$ yields equality of the full sets of ambient conjugation actions on the preimage without requiring the complementary direction's $p$-th power to match. Because inner automorphisms act trivially on $G/K$, conjugacy orbits of subgroups projecting onto $ka$ stay inside the preimage of $ka$, so all such subgroups match in isomorphism type and conjugacy class length. Subgroups contained in $K=kz+W$ and their ambient orbits are independent of $A$.

For quotients, any ideal meeting $K\setminus W$ contains $W$ by bracketing with $V$, and any ideal projecting nontrivially to $V$ contains an element with nonzero $z$-component and hence contains $K$. Thus aside from central kernel lines $ka_W\subset W$, all proper quotient data reduce to the fixed quotient $G/W$. For a central line $ka_W$, choose $b\in V$ independent of $a$. In the resulting class-three quotient $G/ka_W$ of order $p^4$, the image of $a$ centralizes the derived subgroup and the ratio of its power to $[[a,b],b]$ is $q(a)/\omega(a,b)^2$ up to a single uniform orientation sign. If $a$ is an eigenvector of $A$, invertibility forces nonzero power on $b$ modulo $ka_W$, giving order-$p^4$ type 8; otherwise the square character of $q(a)$ selects exact type 9 or 10. Thus the central-line quotient counts are $(2,(p-1)/2,(p-1)/2)$ for types $(8,9,10)$ in the split regular case and $(0,(p+1)/2,(p+1)/2)$ in the nonsplit case. The marked terms $K=D=Z_2=kz+W$ and $\gamma_3=Z_1=W$ are fixed throughout. This proves full fingerprint equality within each of the two regular semisimple classes.

For exhaustiveness inside $\Phi_6$, the rank of $A$ is read from the count of elements of order $p$. The maximal subgroup over $ka$ has commutator $ka_W$, elementary center $W$, and sole possible power direction $kAa$; by Section 2 its order-$p^4$ type is 12 if $Aa=0$, 13 if $a$ is a nonzero eigenvector, and 3 otherwise. Rank zero gives row 3. In rank one, the semisimple map (row 4) has a nonzero eigenvalue, unlike the two nilpotent maps (rows 5 and 6); for nilpotents, all nonzero values of $q$ carry a single square character, opposite in rows 5 and 6 since their nilpotent entries differ by a nonsquare, so their central-line quotients of types 9 and 10 separate them. In rank two, the eigenline counts are $p+1, 1, 2, 0$ for scalar (row 7), Jordan (rows 8 and 9), split regular, and nonsplit regular, respectively. In rows 8 and 9, the scalar part drops out of $q(a)=\omega(a,Aa)$, leaving opposite square characters on all $p$ non-eigenlines and separating them via their type 9 vs. 10 central-line quotients. No other rows occur by the classification (or directly from the determinant-square centralizer of a single Jordan block).

## 4. A rank-three, class-two pencil ($\Phi_4$)

The fourth isoclinism family $\Phi_4$ has $V=kx\oplus T$ ($\dim T=2$), central elementary abelian layer $W=T_W$, and brackets $[t,x]=t_W$, $[T,T]=0$. The $p$-th power map is $P(x)=h$ and $P|_T=A$ into $W$. Here $W=D=K=Z$. When $A$ is invertible, replacing $x$ by $x-A^{-1}h$ sets $h=0$. Because $T$ is the unique abelian plane in $V$, automorphisms act by conjugating $A$ via $\mathrm{GL}(T)$ together with a free nonzero scalar from scaling $x$. Hence the invertible isomorphism classes correspond to projective similarity classes, yielding the same counts $(p-1)/2$ (split regular) and $(p+1)/2$ (nonsplit regular) as in Section 3.

To match all subgroup conjugacy classes (not merely maximal ones), specify a projection $S\le V$ and a central intersection $B\le W$. A lift $U\le G$ with projection $S$ and $U\cap W=B$ exists if and only if $P(S)+[S,S]\le B$. In $G/B$, the preimage of $S$ is elementary abelian, and its complements to $W/B$ form an affine space over $\operatorname{Hom}(S,W/B)$ of size $p^{\dim S(2-\dim B)}$. Conjugation translates these complement graphs by the image of $V\to\operatorname{Hom}(S,W/B)$, $u\mapsto (s\mapsto [s,u]\bmod B)$. Every such subgroup therefore has conjugacy class length equal to the size of this translation image, and the number of conjugacy classes for a given pair $(S,B)$ is $p^{\dim S(2-\dim B)}$ divided by that length. Its isomorphism type depends solely on $(S,B,P|_S,[S,S])$; translating a section by a central homomorphism does not alter its isomorphism type.

Apply this counting rule for invertible $A$ with $h=0$:
* For $S=0$ or $S=T$ (forcing $B=W$), nothing depends on $A$.
* For a line $S=ka\subset T$, we must have $Aa\in B$; the lifts are abelian with a single nonzero power direction, and the translation image is spanned by $a_W\bmod B$. Thus the type and class length depend only on whether $a$ is an eigenvector of $A$.
* For an outside line $S=k(x+t)$ ($t\in T$), the power $At$ vanishes iff $t=0$, and conjugators from $T$ span all of $W/B$, independent of $A$.
* For an outside plane $S=\langle a, x+t\rangle$ ($a\in T\setminus\{0\}$, $t\in T/ka$): if $t\notin ka$, then $P(S)=W$ forces $B=W$ and maximal subgroup type 4 (giving $p^2-1$ subgroups); if $t\in ka$, take $t=0$, requiring $a_W, Aa\in B$. With $B=W$, the maximal subgroup has type 13 if $a$ is an eigenvector and type 3 otherwise. The sole remaining option is $B=ka_W$ for an eigenline $ka$, which yields $p^2$ nonabelian lifts of order $p^3$ and exponent $p^2$ ($M$) grouped into $p$ conjugacy classes of length $p$ (the translation at $x$ ranges over $W/B$ while that at $a$ is zero).
* Full projection $S=V$ forces $B=W$, giving only $G$.

Hence the entire subgroup-class multiset depends only on the number $e\in\{2,0\}$ of eigenlines of $A$.

For quotients, kernels containing $W$ yield the fixed elementary abelian quotient deck of $V$. One-dimensional central kernels $\ell=ka_W\subset W$ give class-two order-$p^4$ quotients of generator rank three whose center projects to $ka\subset T$ and whose power map is nonzero; the quotient has exact type 13 if $a$ is an eigenvector and type 14 otherwise. Any noncentral proper normal kernel $N$ not containing $W$ must project into $T$ (otherwise $[N,T]=W\le N$), onto a line $ka\subset T$ with $B=ka_W$ and $Aa\in ka_W$. For each eigenline $ka$, all $p$ lifts with $B=ka_W$ are normal, and each produces a nonabelian quotient of order $p^3$ and exponent $p^2$ ($M$) because $A$ induces an invertible map on $T/ka$ (giving $2p$ such quotients in the split regular case and $0$ in the nonsplit case). The marked layers $K=D=Z=W$ are fixed. This proves full fingerprint equality within both regular semisimple classes.

Conversely, inside $\Phi_4$, the unique abelian maximal subgroup records $r=\operatorname{rank} A$, and the count of elements of order $p$ records $s=\operatorname{rank} P$. For each central line $\ell\subset W$, the quotient $G/\ell$ has type 12 if $P(V)\subset \ell$, type 13 if $P(V)\not\subset \ell$ and $A\ell\subset \ell$, and type 14 otherwise. Thus the number $e$ of eigenlines of $A$ (including eigenvalue $0$) equals the total number of order-$p^4$ quotients of types 12 and 13. In Girnat's row order, the triples $(r,s,e)$ for the non-invertible rows are
$$
34:(0,0,p+1),\quad 36:(1,1,2),\quad 38:(0,1,p+1),\quad 39:(1,1,1),\quad 41:(1,2,1),\quad 42:(1,2,2).
$$
For invertible maps (rows 44, 46, split regular 48, and nonsplit regular 49--50), $r=s=2$ and $e=p+1, 1, 2, 0$, respectively. All ten triples are pairwise distinct for $p>3$. (Here $x$ is the common generator of the two nonzero basic commutators and $T$ is spanned by the other two generators; a rank-one $2\times 2$ matrix has two eigenlines iff its trace is nonzero.)

## 5. Maximal class ($\Phi_9, \Phi_{10}$) and the isolated pair (rows 22 and 23)

For rows 28--33, normalize the Lie brackets to $[y,x]=z$, $[z,x]=t$, $[t,x]=w$, $[z,y]=\beta w$, with $\beta=0$ for rows 28--30 ($\Phi_9$) and $\beta=1$ for rows 31--33 ($\Phi_{10}$). The only possible nonzero $p$-th powers are given by a linear functional $P:kx\oplus ky\to kw$, which vanishes in rows 28 and 31, is supported on $y$ in rows 29 and 32, and is supported on $x$ in rows 30 and 33.

An adapted top-layer change has $x\mapsto ax+by$ and $y\mapsto dy\bmod D$ ($a,d\in k^*$), since $ky$ is characterized by its bracket with $z$ modulo $w$. The induced scalings on $z,t,w$ are $ad, a^2d, a^3d$, respectively. When $\beta=1$, comparing $[z,y]=w$ gives $ad^2=a^3d$, forcing $d=a^2$. Relative to $w$, the coefficient of $py$ therefore scales by $d/(a^3d)=a^{-3}$ (for both $\beta=0$ and $\beta=1$), while when $py=0$ and $\beta=1$ the coefficient of $px$ scales by $a/(a^3a^2)=a^{-4}$; when $py=0$ and $\beta=0$, $a$ and $d$ are independent so $a/(a^3d)=a^{-2}d^{-1}$ takes all values in $k^*$, leaving a single isomorphism type in row 30. Diagonal changes realize every such factor. Thus the parameter orbits are:
* $\gcd(3,p-1)$ cubic cosets in each of rows 29 and 32;
* $\gcd(4,p-1)$ quartic cosets in row 33;
* singletons in rows 28, 30, and 31.

Notice that cubic and quartic cosets must be indexed by consecutive powers of a primitive root modulo $p$, not by arbitrary elements of the power-map kernel (for instance, at $p=7$ the cube roots of unity are $1,2,4$, whose integer exponents do not cover three distinct residues modulo $3$). This normalization clarifies [G, Thms. 5.39--5.40, 6.5] while preserving all orbit counts.

Now fix one of the three parameter families (29, 32, or 33) and scale its functional $P$ by a unit $c\in k^*$. Because $Z(G)=kw$ is the unique minimal normal subgroup, every nontrivial normal kernel contains $w$, so the quotient deck is fixed. Subgroups containing $w$ correspond canonically via $G/kw$ with identical conjugacy class lengths. To verify that their isomorphism types match, note that any proper subgroup projecting nontrivially to $G/K$ projects onto a single line $kv$; in its preimage, the bracket action of a lift $v$ on the elementary abelian ideal $K=\langle z,t,w\rangle$ is fixed. Scaling all of $K$ by $c$ while sending the lift $v$ to the corresponding lift in the scaled group preserves brackets with $v$ and converts $P(v)$ to $cP(v)$, yielding an isomorphism on every subgroup containing $w$ (and on subgroups inside $K$). Any subgroup missing $w$ must project into $\ker P\le G/K$; on the preimage of $\ker P$, the additive, power, and bracket laws are unchanged, and all ambient inner derivations act purely via brackets and their iterates without involving the $p$-th power of the complementary generator, so subgroup types and conjugacy class lengths match identically. The marked characteristic layers coincide with the fixed lower and reversed upper central series, with $K=D$. This establishes full fingerprint equality within rows 29, 32, and 33.

To separate the six rows 28--33, consider the exceptional maximal subgroup over $ky$: it is abelian for $\beta=0$ (elementary abelian in rows 28 and 30; exponent $p^2$ in row 29) and class-two nonabelian for $\beta=1$ (order-$p^4$ type 12 in rows 31 and 33; type 13 in row 32). For the other $p$ maximal subgroups over $v=x+jy$, the derived centralizer is elementary abelian, so each has order-$p^4$ type 7 if $P(v)=0$ and type 8 if $P(v)\neq 0$. This separates row 28 from 30, and row 31 from 33.

Finally, for rows 22 and 23, take additive generators $x,y,z,t,w$ with $px=t$, $pt=w$, $py=pz=pw=0$ and brackets $[y,x]=z$, $[z,x]=[z,y]=cw$ where $c$ runs over square and nonsquare units in $k^*$ (a central shift of $z$ clears the BCH correction). Here $K=\langle z,t\rangle$, $D=\langle z,w\rangle$, and $Z=\langle t\rangle$ has unique minimal subgroup $kw$. The kernel line of $p:V\to K/(D+pK)$ is $ky$; under an adapted change $y\mapsto dy$, $x\mapsto ax+by\bmod K$, the element $w=p^2x$ scales by $a$ and $z$ scales by $ad$, so comparing $[z,y]=cw$ forces $c$ to change by $d^2$. Hence rows 22 and 23 are nonisomorphic. Quotients and conjugacy class lengths of subgroups containing $w$ match via the common quotient $G/kw$. For isomorphism types of proper subgroups containing $w$: each projects onto at most one line $k(ex+fy)$ modulo $K$; inside its preimage, changing $c$ merely scales the bracket into $kw$ while leaving additive and power relations unchanged. Thus abelianness, exponent, and all abelian types (and all subgroups of order $\le p^3$) match; at order $p^4$, the preimage has type 6 if $e\neq 0, e+f\neq 0$, abelian type $C_{p^3}\times C_p$ if $e\neq 0, e+f=0$, and type 14 if $e=0$. Any nontrivial subgroup missing $w$ cannot contain an element of order $>p$ (whose cyclic subgroup would contain $w$ via the chain $px=t, pt=w$), so it must be cyclic of order $p$ inside the exponent-$p$ Heisenberg subgroup $\langle y,z,w\rangle$. There are $p^2$ lines with nonzero $y$-coordinate, each having centralizer index $p^2$ (independent commutation constraints against $x$ and $z$), and $p$ remaining noncentral lines with nonzero $z$-coordinate, each having centralizer index $p$. Since the normalizer of a subgroup of order $p$ in a $p$-group equals its centralizer, these form one conjugacy class of length $p^2$ and one of length $p$, independent of $c$. All marked layers $K,D,Z,Z_2$ have identical types and coincidence pattern. Thus rows 22 and 23 form a nonsingleton fingerprint pair.

## 6. The complete exclusion table

We partition **all** rows of [G, Thm. 6.5] into coarse buckets determined by the tuple $(K, D, Z, G/D)$ of abelian isomorphism types, together with nilpotency class (2 vs. 3) to split one bucket. For an abelian $p$-group we write its *column* partition: e.g., `21` means $C_{p^2}\times C_p$, `3` means $C_p^3$, `11` means $C_{p^2}$, `211` means $C_{p^3}\times C_p$. Each abelian row is already uniquely determined by its partition. Parameter rows in a range are included in full.

| Rows of [G, Thm. 6.5] | Four partitions $(K, D, Z, G/D)$ |
| :-- | :-- |
| Abelian: 1, 13, 26, 43, 51, 66, 70 | abelianizations `11111`, `221`, `2111`, `32`, `311`, `41`, `5` |
| 2 | `3, 1, 3, 22` |
| 3--12 ($\Phi_6$) | `3, 3, 2, 2` |
| 14 | `21, 1, 21, 22` |
| 15, 25 | `21, 1, 21, 211` |
| 16--18, 20, 21 | `3, 2, 2, 21` |
| 19, 22, 23 | `21, 2, 11, 21` |
| 24 | `21, 11, 1, 21` |
| 27 | `111, 1, 111, 211` |
| 28--33 ($\Phi_9, \Phi_{10}$) | `3, 3, 1, 2` |
| 34, 36, 38, 39, 41, 42, 44, 46, 48--50 (class 2, $\Phi_4$); 54, 56--58 (class 3) | `2, 2, 2, 3` |
| 35, 45, 47 | `2, 1, 21, 31` |
| 37, 40 | `2, 1, 3, 31` |
| 52 | `11, 1, 111, 31` |
| 53 | `11, 1, 21, 31` |
| 55 | `2, 2, 11, 3` |
| 59--63 | `2, 2, 1, 3` |
| 64, 67 | `1, 1, 3, 4` |
| 65, 69 | `1, 1, 1, 4` |
| 68 | `1, 1, 21, 4` |

**Verification of the partition table.** From the presentations in the Appendix, $D$ is spanned by the listed commutators and their iterated commutators with generators, and $K$ is obtained by adjoining all listed $p$-th powers. Killing $D$ yields the power chains of $G/D$, whose transposed lengths give the fourth partition. In class two, $Z$ is obtained by imposing the linear commutator equations on the top coordinates and adjoining central tails (for row 24, apply the $x'=x-\epsilon t$ normalization of Section 1: $D=\langle z,w\rangle\simeq C_{p^2}$ since $pz=w$, and the commutator equations against $x',y$ independently kill the $z,t$ coordinates modulo $w$, leaving $Z=kw$). For $\Phi_6$ and maximal class, the centers were computed in Sections 3 and 5. In rows 16--23, writing $[y,x]=z$, $[z,x]=uw$, $[z,y]=vw$ ($u\neq 0$), centralizing $x,y$ forces both top coordinates and the $z$-coordinate to vanish, leaving the $t,w$ chain (cyclic iff $pt=w$). In rows 54--63, with $d=[y,x]$ and $[d,y]$ spanning $w$, the first two top coordinates vanish modulo $K$ in $Z$; in 54--58 the third lift commutes with all generators, giving $Z$ of order $p^2$ (cyclic only in 55), whereas in 59--63 its commutator with $x$ and $[d,y]$ impose two independent equations, leaving $Z=kw$. In class two with cyclic derived subgroup, the alternating form has rank 2 except in rows 65 and 69 where it has rank 4. Restricting the power relations to the radical lifts and central tails yields the isomorphism type of $Z$ (e.g., in rows 35 and 45 the radical is the third top generator with nonzero power, whereas in 37 and 40 it is the first with zero power). Every check relies solely on nonzero constants and triangular power relations, uniformly for all primes $p>3$.

It remains to separate the members of the short non-pencil, non-maximal-class buckets:

1. **Rows 15 vs. 25.** The unique maximal subgroup projecting onto the line without $x$-component is abelian of type $C_{p^2}\times C_p^2$ in row 15 and $C_{p^2}^2$ in row 25 (containing $t\mapsto w$ together with $py$, which is $0$ vs. $z$). Every other maximal subgroup has an element of order $p^3$ (since $x$ has order $p^3$). Thus the maximal subgroup decks differ.
2. **Rows 16--18, 20, 21.** Write $[y,x]=z$, $[z,x]=uw$, $[z,y]=vw$, $px=t$, $py=cw$ with central elementary abelian $\langle t,w\rangle$. Over a line $ex+fy$, the maximal subgroup has commutator $\langle (ue+vf)w\rangle$ and power direction $\langle et+cfw\rangle$. This distinguishes row 16 (possesses an elementary abelian maximal subgroup), row 20 (possesses a nonabelian maximal of exponent $p$), and row 21 (possesses a nonabelian maximal whose sole nonzero power lies in its derived subgroup, type 13). In rows 17 and 18, the abelian maximal is non-elementary and every nonabelian maximal has power independent of commutator; here $v=0$ and $c\neq 0$. Killing any central line other than $kw$ yields a class-three order-$p^4$ quotient whose ratio $c/u$ on the derived-centralizer generator $y$ (Section 2) has opposite square characters in rows 17 and 18 (giving distinct exact types 9 vs. 10), while killing $kw$ gives a class-two quotient.
3. **Row 19 vs. pair 22, 23.** The unique abelian maximal subgroup lies over $ue+vf=0$: its exponent is $p^2$ in row 19 ($v=0$, so $e=0$) and $p^3$ in rows 22 and 23 ($v=u$, so $e\neq 0$ and $pt=w$).
4. **Rows 35, 45, 47; and rows 37 vs. 40.** The dimension of the total $p$-th power image (from element counts of order $p$) is $1, 2, 2$ for rows $35, 45, 47$, respectively, and $1, 2$ for rows $37, 40$. Between 45 and 47, let $R$ be the radical line of the commutator form in $G/K$: its $p$-th power equals $D$ in row 45 and is independent of $D$ in row 47. For a quotient of order $p^4$ and generator rank three, the kernel must be a line inside $K$ distinct from $D$; its center is elementary abelian (type 13) iff the kernel kills the power of $R$. Thus quotient type 13 occurs in row 47 but not in row 45.
5. **Rows 54, 56, 57, 58.** These are the direct products of $C_p$ with order-$p^4$ rows $7, 8, 9, 10$, respectively (inverting a nonsquare preserves its square character). Any class-three maximal subgroup must project onto the full nonabelian factor (as every proper subgroup of that factor has class $\le 2$, and any subgroup of its direct product with a central factor then also has class $\le 2$), so projection is an isomorphism onto that exact order-$p^4$ type. Hence the class-three maximal subgroup deck separates all four rows.
6. **Rows 59--63.** Take top basis $x,y,z$ with $d=[y,x]$, $[d,y]=cw$, $[z,x]=cw$, and all other brackets zero up to a central shift of $d$. A maximal subgroup has class three iff it projects onto the graph of a linear map $\langle x,y\rangle\to kz$ (otherwise the commutator image in $kd$ vanishes). Writing a basis of such a graph as $X=x+iz$, $Y=y+jz$, the derived centralizer direction is $X$. In row 59 every class-three maximal has exponent $p$ (type 7). In row 61, $pX=0, pY=w$ yields only type 8. In rows 62 and 63, $pX=w$ and $[[X,Y],Y]$ is a fixed sign times $cw$, yielding opposite square characters and hence exact types 9 and 10, uniformly across all graphs. In row 60, $pX=iw$ and $pY=jw$, so both exponent-$p$ and exponent-$p^2$ class-three maximals occur.
7. **Rows 64 vs. 67; and rows 65 vs. 69.** In each pair, the first group has exponent $p$ and the second has exponent $p^2$.

All remaining buckets are singletons. Combining Sections 3--6 completes the proof of Conjecture 1.3(b) for every prime $p>3$.

## Appendix. Catalog audit key and matrix-pencil dictionary

To make the row indexing self-contained, we record the compact presentation data from [G, Thms. 6.4--6.5]. Digits $i j k$ specify $[g_i,g_j]=g_k$; digits $i k$ specify $g_i^p=g_k$; omitted relations are trivial. Repeated left sides concatenate right sides in displayed order. Superscript `*` denotes a fixed primitive-root coefficient $w\in\mathbb{F}_p^*$ and `-` denotes coefficient $-1$. A semicolon terminates each row.

**Order $p^4$ (15 rows):**

```text
1:12 23 34; 2:13 24; 3:213 14; 4:214 13 24; 5:13 34; 6:13 34 214;
7:213 314; 8:213 314 14; 9:213 314 24; 10:213 314 24*; 11:14;
12:214; 13:214 14; 14:214 34; 15:empty.
```

**Order $p^5$, fixed rows (61 rows, three per line):**

```text
1:12 23 34 45; 2:213 14 25; 3:213 314 325;
4:213 314 325 25; 5:213 314 325 24; 6:213 314 325 24*;
7:213 314 325 14 25; 8:213 314 315 325 14 25; 9:213 314 315* 325 14 25;
13:13 24 35; 14:13 24 35 215; 15:213 14 45;
16:213 14 315; 17:213 14 315 25; 18:213 14 315* 25;
19:213 14 315 45; 20:213 14 315 325; 21:213 14 315 325 25;
22:213 14 315 325 45; 23:213 14 315* 325* 45; 24:213 23 14 315 425- 35;
25:213 23 14 45; 26:13 34 45; 27:13 34 45 215;
28:213 314 415; 30:213 314 415 15; 31:213 314 415 325;
34:214 315; 35:214 35; 36:214 325 35;
37:324 35; 38:314 325 35; 39:214 325 34;
40:325 24 35; 41:314 325 24 35; 42:214 325 24 35;
43:24 35; 44:214 315 24 35; 45:215 24 35;
46:214 215 315 24 35; 47:315 24 35; 51:14 45;
52:14 45 325; 53:14 45 315; 54:214 425;
55:214 425 35; 56:214 425 25; 57:214 425 15;
58:214 425* 15; 59:214 425 315; 60:214 425 315 35;
61:214 425 315 25; 62:214 425 315 15; 63:214 425* 315* 15;
64:215; 65:215 435; 66:15;
67:215 15; 68:215 35; 69:215 435 45;
70:empty;
```

**Matrix-pencil dictionary for Girnat rows 10--12 ($\Phi_6$) and 48--50 ($\Phi_4$).** Let $w\in\mathbb{F}_p^*$ be a fixed primitive root. In the original power basis of [G, Thm. 6.5], the $2\times 2$ structure matrices correspond to the projective similarity branches of Sections 3 and 4 as follows:

| Girnat rows ($\Phi_6$ / $\Phi_4$) | Matrix representative in power basis | Parameter range | Branch & count |
| :-- | :-- | :-- | :-- |
| **11 / 48** | $\operatorname{diag}(1, w^k)$ | $1\le k\le (p-1)/2$ | Split regular semisimple, $(p-1)/2$ classes (unique trace-zero split class at $k=(p-1)/2$, where $w^{(p-1)/2}=-1$) |
| **10 / 49** | trace zero, square equal to $wI$ (e.g., $\begin{pmatrix}0 & w\\ 1 & 0\end{pmatrix}$) | single row | Nonsplit regular semisimple, unique trace-zero nonsplit class ($1$ class) |
| **12 / 50** | diagonal entries $1$, product of off-diagonal entries $w^{2k-1}$ (e.g., $\begin{pmatrix}1 & w^{2k-1}\\ 1 & 1\end{pmatrix}$) | $1\le k\le (p-1)/2$ | Nonsplit regular semisimple, nonzero trace, $(p-1)/2$ classes |

In rows 12 and 50, $w^{2k-1}$ ranges over all $(p-1)/2$ nonsquares in $\mathbb{F}_p^*$; normalizing the trace to $2$ shows that the off-diagonal product (equivalently, the discriminant $4w^{2k-1}$) distinguishes all $(p-1)/2$ nonzero-trace nonsplit classes, and together with row 10 / 49 they exhaust all $(p+1)/2$ nonsplit regular semisimple projective similarity classes. In particular, the two trace-zero classes (row 11 at $k=(p-1)/2$ vs. row 10, and row 48 at $k=(p-1)/2$ vs. row 49) have opposite splitting types (eigenvalue ratio $-1$ in $k^*$ vs. in the norm-one subgroup of $\mathbb{F}_{p^2}^*$, equivalently determinant $-1$ vs. $-w$) and cannot be merged. For $\Phi_6$, the two columns of the corresponding power matrix $A$ give the $p$-th powers of generators $g_1, g_2$ in basis $g_4, g_5$ added to row 3; for $\Phi_4$, they give the $p$-th powers of $g_2, g_3$ in basis $g_4, g_5$ added to row 34. Inverting an invertible $2\times 2$ matrix preserves its splitting type and projective similarity partition.

For maximal class parameter rows: row 29 adds $g_2^p = g_5^{w^j}$ ($0\le j < \gcd(3,p-1)$) to row 28; row 32 adds the same power to row 31; row 33 adds $g_1^p = g_5^{w^j}$ ($0\le j < \gcd(4,p-1)$) to row 31.

**Isoclinism cross-check (James's ten families $\Phi_1,\dots,\Phi_{10}$):**
1. $\Phi_1$: the $7$ abelian rows (size $7$);
2. $\Phi_2$: rows $2,14,15,25,27,35,37,40,45,47,52,53,64,67,68$ (size $15$);
3. $\Phi_3$: rows $16\text{--}23$ and $54\text{--}58$ (size $13$);
4. $\Phi_4$: the class-two pencil (size $p+8$);
5. $\Phi_5$: rows $65, 69$ (size $2$);
6. $\Phi_6$: the class-three pencil (size $p+7$);
7. $\Phi_7$: rows $59\text{--}63$ (size $5$);
8. $\Phi_8$: row $24$ (size $1$);
9. $\Phi_9$: rows $28\text{--}30$ (size $2+\gcd(3,p-1)$);
10. $\Phi_{10}$: rows $31\text{--}33$ (size $1+\gcd(3,p-1)+\gcd(4,p-1)$).

The sum of these ten family sizes is $2p + 2\gcd(3,p-1) + \gcd(4,p-1) + 61$. This cross-index is provided solely as a structural check and is not used as an additional hypothesis in the exclusion proof.

## References

[ES] B. Eick and H. Schanze, *The group identification problem for $p$-groups of small order*, Groups Complexity Cryptology **18** (2026), no. 2, article 3, DOI `10.46298/jgcc.2026.18.2.17698`, arXiv:2603.09363v4. Algorithm 1.1 (Fingerprint), Theorems 1.2 and 1.5, Conjecture 1.3.

[G] B. Girnat, *Die Klassifikation der Gruppen bis zur Ordnung $p^5$*, arXiv:1806.07462, Theorems 5.27, 5.39--5.40, 5.123, 6.4, and 6.5.

[J] R. James, *The groups of order $p^6$ ($p$ an odd prime)*, Math. Comp. **34** (1980), 613--637, DOI `10.1090/S0025-5718-1980-0559207-0`. See also A. Hoshi, M.-c. Kang, and B. E. Kunyavskii, arXiv:1202.5812 §4, and E. A. O'Brien, S. K. Prajapati, and A. Udeep, arXiv:2308.04443 §§1--2 (for $p^6$ corrections and Girnat's $\le p^5$ reference).

[B] L. Blanchi, *Finite Homomorphism Tests for Group Extensions and Subgroup Profiles of $p$-Groups*, Hexagon:2612.03179v1 (December 2026), Theorem 2 and Section 4 equations (4)--(5); and *Strong sibling constructions*, Hexagon:2612.03210v1 (orders $p^{4n+4}$, $n\ge 3$).
