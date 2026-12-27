# The first obstruction on every coordinate axis of a quadratic-cover coefficient system

## Abstract

We classify the coordinate axes on which the first overdetermined equation of a weighted polynomial differential system is nonzero. For every integer degree parameter $q\ge2$, on either characteristic-zero branch, the answer for the axis of weight $r$ is exactly $r\mid 2q+2$. In particular, there are no exceptional degrees on the axis of weight one. The main ingredient is a positive comparison sequence for a nonlinear coefficient recursion up to a moving diagonal. The weight-one axis requires an additional terminal correction absent from all other divisible axes. For $q=8$ and $q=9$ we exclude both the hypersurface $v_2=v_1^2$ and the boundary $v_1=0$ from the common weighted projective zero set of the $q-1$ upper rows through weight $3q$. The unrestricted projective zero scheme is consequently finite in each of these degrees. A congruence test also gives disconnected support bands in arbitrary degree. We do not determine the unrestricted zero set at either degree.

## 1. The equations

Let $q\ge2$, $d=2q+1$, $A=4q+1$, and $N=d+1$. Over a field of characteristic zero, extend scalars if necessary to choose a root $\lambda$ of $A\lambda^2+6\lambda-3=0$. Put
$$
 u=1+\sum_{i=1}^{q-1}v_iT^i,\qquad
 f=\lambda+\sum_{i=1}^{d-1}f_iT^i-bT^d .
$$
For a polynomial $g$ let $g[k]=[T^k]g$, zero outside its support. Define
$$
 E_k=(k-A)(f^2)[k]-6(u^2f)[k]+3(u^4)[k]
       +b(f-3u^2)[k-d].                                      \tag{1}
$$
These are the upper coefficient equations of the reversed identity associated with
$p(p-2sp')-6sU^2p+bp+3s^2U^4-3bsU^2-3s=0$,
where $T=1/s, u=U/s^q, f=p/s^d$. The omitted term from $-3s$ occurs only at index $2d-1>3q$. Nothing below assumes an equivalence of this identity to the general Jacobian conjecture.

Set $x=1/\lambda$, $K=3x(x-1)=A+3x$. Then
$$
 A=3x^2-6x,\qquad x=1\pm\sqrt{4(q+1)/3},\qquad h=A\lambda+3=3(x-1).
$$
Row $k<d$ has pivot $a_k=2(k-K)/x$ for $f_k$ when $k\ge1$; after imposing $f_d=-b$, row $d$ has pivot $h$ for $b$. All are nonzero: writing $y=|x-1|\ge2$, we have $K\ge 3y(y-1)\ge 3y^2/2=N>d-1$. Thus (1) determines homogeneous coefficients of weights $k$ and $d$ if $v_i$ has weight $i$. Denote the remaining rows by $R_k$.

**Theorem 1.** On the coordinate axis $u=1+v_rT^r$, $1\le r<q$, the polynomial $R_N$ is zero if $r\nmid N$, and is a nonzero multiple of $v_r^{N/r}$ otherwise. This holds on each branch.

The zero assertion follows from weights. Henceforth put $m=N/r\in\mathbb Z$ (necessarily $m\ge3$) and set $v_r=1$. For $r>1$, $r\nmid d$, so $b=0$ on the axis. This reasoning cannot be used for $r=1$.

## 2. A continued formal recursion and its comparison principle

Temporarily discard the $b$-terms and the degree cutoff. Write the resulting series as $Y(z)=\lambda\sum u_j z^j, z=T^r$; the scalar coefficients $u_j$ here are not the polynomial $u(T)$. Let
$$
 t=(x-1)^{-1},\quad k_0=K/r=2m(1+t),\quad
 a_0=A/r=2m(1-t^2),\quad H=k_0-a_0,\quad L=2m(1+t)^2 .
$$
Writing $u_0=1$, the original convolution gives
$$
 2(k_0-j)u_j=(j-a_0)\sum_{i=1}^{j-1}u_i u_{j-i}
 -2H\sum_{i=1}^{\min(j,2)}{2\choose i}u_{j-i}
 +L{4\choose j}.                                                \tag{2}
$$
Only denominators actually needed will be used. Set $a=u_1,b_2=u_2,\delta=b_2-a+1$; for $j\ge3$ set $e_j=-(-1)^j u_j$. For $5\le j\le m$, collecting the first and second neighbors gives
$$
 e_j=L_1 e_{j-1}-L_2 e_{j-2}
      +\frac{a_0-j}{2(k_0-j)}\sum_{i=3}^{j-3}e_i e_{j-i},       \tag{3}
$$
where $w=(a_0-j)/(k_0-j)$, $L_2=1+w(b_2-1)$, and $L_1=2+w(b_2-1)-w\delta$. In particular the nonlinear part is nonnegative as soon as its earlier factors are positive and $a_0,k_0>m$.

Here is the comparison used twice below. Write $g=1+3/(2k_0)$, $D=L_2/g^2$, $V=1+D-L_1/g$. Suppose $e_3>0, e_4/(g e_3)\ge1-c/k_0$, and throughout the range $0\le D\le1, V\le v/k_0^2$. Suppose also
$$
 J_i=1-ci/k_0-v i(i-1)/(2k_0^2)>1/10\qquad (0\le i\le m-3)
$$
with $c,v>0$. Then $e_j>0$ and $e_j/e_{j-1}>1/10$ for $4\le j\le m$. Indeed $J_i$ is decreasing and
$J_i\le(2-v/k_0^2)J_{i-1}-J_{i-2}$, since $J_{i-1}\le1$. Inductively compare successive ratios of $e_{i+3}/g^i$ with $J_i/J_{i-1}$. If the previous normalized ratio is $z\ge J_{i-1}/J_{i-2}>0$, (3) gives the new ratio at least
$$
 1 -V +D(1-1/z)\ \ge\ 2-v/k_0^2-J_{i-2}/J_{i-1}.
$$
The second inequality follows separately for $z\ge1$ and $z<1$. This proves the claim, including the signs needed to apply (3). It uses no coefficient positivity assumption on either algebraic branch.

## 3. Uniform inequalities on the moving diagonal

For $q\ge299$ we have $0<|t|\le1/20$. For $m\ge5$ use
$$
 c=7/10+4/m,\qquad v=7/2+2/m .
$$
The following table is a finite polynomial sign certificate. The expressions $a,b_2,e_3=u_3,s=-u_4/u_3$ are obtained by the four steps of (2); the table does not use interpolation. Each entry is strictly positive on $m\ge5, |t|\le1/20$.

| Entries | Number |
|---|---:|
| $k_0-m,\ a_0-m,\ e_3,\ k_0(s/g-1)+c$ | 4 |
| $L_2,\ g^2-L_2,\ v-k_0^2 V$ at $j=5,m$ | 6 |
| $1-cz-vz^2/2-1/10, z=(m-3)/k_0$ | 1 |

**Reproduction of the sign proof.** In each rational expression substitute $m=5+X, t=\sigma(Y-1)/(20(Y+1))$ for $\sigma=1,-1$. For each numerator and denominator polynomial $P=\sum p_{ij}m^it^j$ of $t$-degree $D_P$, form
$$
 \sum_{ij} p_{ij}(5+X)^i\sigma^j(Y-1)^j20^{D_P-j}(1+Y)^{D_P-j}. \tag{4}
$$
For all eleven pairs, for each sign, the two resulting coefficient arrays have the same weak sign and both constant terms are nonzero of that sign. The supplementary verifier implements the same substitution before expansion, retaining denominator factors and checking their signs individually. Thus it uses a specified rational presentation rather than requiring a canonical coprime numerator and denominator; (2), the table and (4) also give a direct reconstruction. The two signs include both closed endpoints at $Y=0$. At $m=3,4$ the same test gives $u_3>0$ in both cases and $-u_4>0$ at $m=4$, substituting $m$ directly rather than translating it. The fractional linear function $w(j)$ is monotone or constant because its denominator has no zero. The three expressions in the middle row are affine functions of $w$, so their endpoint bounds suffice. The last entry gives the required quadratic barrier floor. It follows that $e_m>0$.

If $r>1$, only coefficients $z^j$ with $j<m$ fit inside the prescribed degree $d$. The actual obstruction is therefore $-a_N\lambda u_m$. It is nonzero because $K>N$ in this range. This proves Theorem 1 for these axes and degrees.

## 4. The terminal correction on the first axis

We now treat only the remaining asymptotic case $q\ge299$, with $r=1$, $k_0=K$ and $m=N$. In particular $K>N$. In fact the inequality from Section 1 is strict except when $|x-1|=2$ on the negative branch. The unique resonant triple $(q,x,\lambda)=(2,-1,-1)$ has $K=N=6$ and belongs entirely to Section 5: neither the continued coefficient $y_N$ nor the quotient $B/a_N$ is used there. Let $y_i=\lambda u_i$ denote the continued coefficients. Row $d$ implies $b=a_d y_d/h$, since the correction to its continued version is $a_d(-b-y_d)+b(\lambda-3)$. The actual first residual is
$$
 R_N=-a_N y_N+B y_d,\qquad
 B=(2(N-A)y_1-12)(-a_d/h-1)+(a_d/h)(y_1-6)
   =\frac{2(3x^2-2x+1)}{x(x-1)(K-1)}.                           \tag{5}
$$
The $b$-term in (1) and the change of $f_d$ both enter this formula. In particular it would be incorrect simply to read the continued coefficient at $N$. Since $N$ is even,
$$
 R_N=\frac{2(N-K)}{x^2}\bigl(e_N+(B/a_N)e_d\bigr).
$$
Indeed $y_N=-e_N/x$, $y_d=e_d/x$ and $a_N=2(N-K)/x$. Thus the factor $1/x^2$ is necessary and strictly positive for both real choices of the root (including split rational degrees such as $q=299$, distinct from the irreducible-field conjugacy used at $q=8$ and $q=9$). One direct identity check avoids even expanding the lower coefficients. Write $C$ for the original row $N$ with $b=f_d=f_N=0$, $L_*=2(N-A)y_1-12$ and $Y=y_d$. The free row gives $a_N y_N=-C-L_*Y$, whereas the actual row is $C-L_* b+b(y_1-6)$ with $b=a_dY/h$. Substitution makes the displayed formula identical coefficient by coefficient in the independent placeholders $C,Y$. At $q=299,x=21$ omitting $1/x^2$ produces exactly 441 times the actual, nonzero residual. Section 5 and the supplement also compare actual row values on rationally split branches.

For $q\ge299$, $e_N/e_d>1/10$ by Section 3. On both rays $x=1\pm(20+Z),\ Z\ge0$, the rationals $1\pm10 B/a_N$ are strictly positive: upon translation the numerator and denominator each have coefficients of one sign with the same sign of the nonzero constant terms. This is a univariate instance of (4), verified in the supplement. Consequently $R_N<0$ for both real branches in this range. As an independent check, the supplement verifies the first-axis comparison with $c=7/10, v=7/2, N/K<8/15$; the resulting barrier floor is at least $29/225$.

## 5. The finite initial interval

For $2\le q\le298$ the supplement performs exact reductions of (1). Starting at 1009, choose the first odd prime for which the quadratic has two distinct roots, its leading coefficient and every triangular pivot are units at both roots, and both residuals are nonzero. On the first axis use (1) with the actual $f_d=-b$; on the other divisible axes one may equally use (2) up to $m-1$ without dividing the final residual by a putative continuation pivot. The inclusive *degree range* is $2,\ldots,298$. The *case counts* are 297 first-axis pairs $(q,1)$ and 1,833 other pairs $(q,r)$ with $1<r<q$, $r\mid 2q+2$; each pair is tested at both roots. The largest witness prime is 1373 (attained at $q=277$, $r\in\{1,2,4,139\}$). The canonical ASCII/LF witness digest over all 2,130 cases (`q r p root0 residue0 root1 residue1`) is `d7f963f26eb087a557c9e9a95fb304c48b6b2cd1181db5420c8d5b63830d6f7c`. In addition, the companion verifier explicitly tests the nonresonant identity (5) across the seven rational split branches $(q,x)\in\{(2,3),(11,5),(11,-3),(26,7),(26,-5),(299,21),(299,-19)\}$ (excluding the resonant $(2,-1)$ case handled directly by (1)) and explicitly verifies that omitting the $1/x^2$ factor at $(299,21)$ produces a $441\times$ erroneous scale. The supplement directly solves (1) on the support $\{r\}$, retaining precisely the terms with indices divisible by $r$, and does not invert the $N$-pivot. In particular at $q=2$ it gives
$$
 R_6(1)=-1416/15625\quad(\lambda=-1),\qquad
 R_6(1)=-48281373/9655027600\quad(\lambda=1/3).
$$
The first is the resonant branch, not an exceptional zero. Every case produces a witness. A zero in characteristic zero would map to zero wherever its denominators are units. For rationally split branches both factors are tested; for an irreducible quadratic even one nonzero reduction would suffice. Thus the finite computations are nonvanishing certificates, not heuristic specialization of hypothetical solution points. With Sections 2–4 this proves Theorem 1 for every $q$. The field of definition embeds into any characteristic-zero branch field, so no ordering of that field is needed.

**Corollary (narrow support bands).** Suppose the nonzero input has least active weight $r$ dividing $N$, and largest active weight strictly less than $N/(m-1)$, with $m=N/r$. Then $R_N$ is nonzero on that entire stratum. A weight-$N$ monomial cannot have fewer than $m$ factors by the upper bound, nor more by the lower bound. With exactly $m$ factors they must all have weight $r$. Theorem 1 supplies the nonzero coefficient. The statement is not a criterion for unrestricted supports.

**Theorem 2 (gapped supports).** Let $r\mid N$ be the least active weight, $m=N/r$. For support $\{r,s\}$, the pure power $v_r^m$ is the unique *possible* monomial of weight $N$ if and only if $\operatorname{lcm}(r,s)>N$. Whenever this strict inequality holds, $R_N$ never vanishes on the stratum. More generally, suppose all the other active weights are congruent to $c$ modulo $r$ and their minimum is $s$. Then the same conclusion holds if $s r/\gcd(r,c)>N$. This includes three-weight supports with no upper bound on their width apart from the original variable range.

*Proof.* A non-pure monomial on two weights would have $a r+b s=N$ with $b>0$. Hence $r/\gcd(r,s)\mid b$. The least possible off-axis weight is $\operatorname{lcm}(r,s)$, and if it is at most $N$ one can fill out the remaining multiple of $r$ with copies of $v_r$. This proves the equivalence about possible monomials, not a claim of cancellation or actual zeros in the complementary case. In the general case let $b>0$ count all off-axis factors, with multiplicity. The congruence $bc\equiv0\pmod r$ forces their total weight to be at least $s r/\gcd(r,c)$. The only surviving monomial under the stated bound is $v_r^m$, whose coefficient is nonzero by Theorem 1.

This is not a rephrasing of the preceding width bound. For every $r\ge6$ take $q=3r-1$, $N=6r$ and the three weights $r,r+1,2r+1<q$. The off-axis weights are both $1\pmod r$ and need at least $r$ factors of weight $\ge r+1>6$. Yet the largest weight is greater than the older cutoff $6r/5$. For instance the support $6,7,13$ at $q=17$ is included.

## 6. A full-support hypersurface at degree eight

Here a *full-support hypersurface* means a section in the ambient weighted projective space with all input coordinates allowed (not restricted to the dense torus; the boundary exclusion $v_1=0$ is therefore essential).

**Theorem 3.** For $q=8$, the weighted projective intersection of $R_{18},\ldots,R_{24}$ with $v_2=v_1^2$ is empty on both branches. There is a nonzero polynomial of degree at most 86,244 over the branch field that vanishes at $v_2/v_1^2$ for every unrestricted common zero with $v_1\ne0$.

**Good reduction and orientation.** Put
$$
 S=\left(\mathbb Z[L]/(11L^2+2L-1)\right)
    [1/33,a_1^{-1},\ldots,a_{16}^{-1},h^{-1}],
 \quad a_i=2(i-33)L-6,\quad h=33L+3 .
$$
The primitive polynomial is irreducible (discriminant 48). The lower rows of (1) define the seven $R_k$ over this integral domain, with no division by any further pivot. Reduction at $(59,L-14)$ is defined: the ordered residues of the $f$-pivots are
$$42,11,39,8,36,5,33,2,30,58,27,55,24,52,21,49;$$
the $b$-pivot is $52$. The prime is odd, 33 is a unit and the primitive quadratic has a simple root there. Our matrix has one **row** for each generator multiple and one **column** for each target monomial; its transpose represents the multiplication map on column vectors. Thus full *column* rank of the displayed array means surjectivity of the map. Work first in variables of weights $1,3,4,5,6,7$, substituting $v_2=v_1^2$. In weight 61 the multiplication map sending $(g_k)_{k=18}^{24}$ to $\sum g_kR_k$, with each $g_k$ homogeneous of weight $61-k$, has the following exact dimensions and rank:
$$
     9,429\text{ source monomials},\quad 7,187\text{ target monomials},
       \quad\operatorname{rank}_{\mathbb F_{59}}=7,187 .
$$
The verifier constructs the generators from (1), recomputing every solved lower row. For the five small matrices it eliminates the original monomial multiples directly. For the large matrices it produces distinct leading target monomials of homogeneous combinations of the original rows; the construction is detailed in Section 7. In both cases each certified pivot comes from the image, rather than a rank prediction. Thus a maximal minor is nonzero modulo a prime of the branch field, hence nonzero in characteristic zero. In particular $v_1^{61}$ belongs to the characteristic-zero ideal. This suffices on $v_1\ne0$.

For completeness, at $v_1=v_2=0$ use the same construction on weights $3,4,5,6,7$. The triples (weight, source dimension, target dimension) are $(51,369,265),(52,405,282),(50,334,247),(54,487,320),(56,577,358)$; each map has full target rank. The five weights respectively divide these test degrees, so a positive power of each variable lies in the ideal. This handles the boundary independently. All rank transfers are upward from *maximal* rank, not from a rank drop. Conjugacy gives the second branch.

The entire boundary $v_1=0$, without setting $v_2=0$, can also be checked in just two weights: the maps at 60 and 63 have ranks $3479/3479$ and $4240/4240$ (source dimensions 4494 and 5942). Weight 60 is divisible by 2 through 6, and 63 by 7. As a consequence the unrestricted projective support is finite, possibly empty: it is proper and lies entirely in the affine chart $v_1\ne0$. This finiteness already follows from the boundary statement alone and is not an emptiness test.

Finally replace $v_2=v_1^2$ by $v_2=Cv_1^2$ in the weight-61 matrix and use the successful minor at $C=1$. Its determinant is a nonzero polynomial in $C$. Each matrix entry has degree at most 12 in $C$, by homogeneity of the seven generating rows, so the determinant has degree at most $12\cdot7187$. At any common zero with $v_1\ne0$, surjectivity is impossible because evaluation of $v_1^{61}$ is nonzero. Therefore the determinant vanishes at the actual ratio. Its degree bounds the number of distinct ratios, not the number of points in any individual fiber. The projective finiteness statement uses the separately verified empty boundary, not this degree bound. This argument defines an eliminant, not a proof that it is a nonzero constant. In particular, neither the existence nor the nonexistence of a solution at a different ratio is asserted. No conclusion about arbitrary multivariable degrees or the plane Jacobian conjecture is drawn.


## 7. Two full-target-rank sections at degree nine

**Theorem 4.** At $q=9$, on either characteristic-zero branch, neither $v_1=0$ nor $v_2=v_1^2$ meets the weighted projective common zero scheme of $R_{20},\ldots,R_{27}$. This scheme is finite, possibly empty. There is a nonzero polynomial of degree at most $600{,}457$ vanishing at every ratio $v_2/v_1^2$ attained on it.

*Proof.* The irreducible primitive polynomial is $37L^2+6L-3$ (discriminant $480$). Invert 37, the eighteen lower $a_i=2(i-37)L-6$ and $h=37L+3$. At the place $(71,L-17)$ the ordered $f$-pivots and final $b$-pivot are
$$
 (48,11,45,8,42,5,39,2,36,70,33,67,30,64,27,61,24,58);\qquad 64 .
$$
The quadratic is separable at that root. Restrict to weights $3,4,5,6,7,8$ and form the same homogeneous maps. The supplement proves full target rank in the following degrees:

| degree | source rows | target columns | certified rank mod 71 |
|---:|---:|---:|---:|
| 64 | 1920 | 1364 | 1364 |
| 65 | 2098 | 1446 | 1446 |
| 66 | 2288 | 1544 | 1544 |
| 70 | 3188 | 1959 | 1959 |
| 72 | 3735 | 2201 | 2201 |

Degrees 70 and 72 alone cover all six variables: 5 and 7 divide 70; 3, 4, 6 and 8 divide 72. Positive pure powers therefore lie in the characteristic-zero ideal. Conjugacy gives the other embedding. No maximal-rank inference is made from source or target dimensions alone.

On the full boundary $v_1=0$ keep all seven weights $2,\ldots,8$. On the second section keep $1,3,4,5,6,7,8$ and substitute $v_2=v_1^2$ *before* constructing the generators. The following ranks use the same simple place, rows and orientation; the first row on the second section and the last two rows on the boundary suffice.

| section | degree | source rows | target columns | certified rank mod 71 |
|---|---:|---:|---:|---:|
| $v_2=v_1^2$ | 77 | 65,357 | 46,189 | 46,189 |
| same | 78 | 71,190 | 49,250 | 49,250 |
| same | 79 | 77,448 | 52,471 | 52,471 |
| $v_1=0$ | 77 | 34,082 | 23,794 | 23,794 |
| same | 80 | 43,819 | 28,857 | 28,857 |
| same | 84 | 60,289 | 36,800 | 36,800 |

Weight 80 contains pure powers of weights $2,4,5,8$; weight 84 contains pure powers of $3,6,7$. These certificates exclude the entire boundary in characteristic zero. On $v_2=v_1^2$, weight 77 puts $v_1^{77}$ in the ideal; the boundary already proved empty covers the remaining case. The unrestricted weighted projective scheme is proper and is a closed subscheme of the affine chart $v_1\ne0$, hence finite. Finally, replacing $v_2$ by $Cv_1^2$ and taking a maximal minor supported at $C=1$ gives a nonzero polynomial of degree at most $\lfloor27/2\rfloor\,46189=600457$. At an attained ratio the evaluation functional kills every generator multiple but not $v_1^{77}$, so the minor vanishes. No conclusion on fiber cardinality or unrestricted emptiness follows from this eliminant. The same proof works after either field embedding.

**A caution about changing the place.** The place $(101,L-47)$ also has unit triangular pivots. Yet on the pure weight-eight axis every $R_k$ reduces to zero there: only weight 24 could contribute and its coefficient is zero modulo 101, whereas at $(71,L-17)$ it is $69$. At $(101,L-47)$, one must distinguish (i) characteristic-zero full target rank (lifted only from a full-rank good prime such as $71$), (ii) a modular echelon lower bound, and (iii) an exact exceptional modular rank certified by a matching upper-bound evaluation functional. Specifically, on the full $v_1=0$ wall mod 101, the exact ranks are $23794/23794$ at $D=77$ (corank 0), $28856/28857$ at $D=80$ (exact corank 1), and $46481/46482$ at $D=88$ (exact corank 1): echelon elimination provides the lower bounds and evaluation at the nonzero pure-$v_8$ axis point provides matching upper bounds whenever $8\mid D$. Even a full weight-77 target at this exceptional place cannot detect that axis, because $8\nmid 77$ and evaluation vanishes on the entire weight-77 target.

**Construction of the large rank certificates.** At each fixed weight order exponent vectors by increasing base-256 code (the exponent of the first listed variable is the least significant digit). This order is additive on the degrees in use; the first nonzero monomial is called the pivot. Each stored rule $m\rightsquigarrow t$ satisfies $m-t\in I$ and has only terms strictly later than $m$ on the right. To process a degree, mark every target multiple of an already known leading monomial. In reverse order, express these marked monomials modulo $I$ in the as yet unmarked symbols by substituting the corresponding multiplied rules. This is triangular: no reduction assumes independence of the unmarked symbols. Reduce new generators and selected differences of two rule multiples with the same leading term against this table, then eliminate their coefficient vectors over the residue field. Each new pivot produces a further rule with leading coefficient one. Distinct leading terms give linearly independent ideal elements in that degree, including the initially marked ones. Reaching the target dimension certifies full rank. Skipping redundant or even nonredundant pairs could only reduce the lower bound; we do not infer nonmembership from an unmarked monomial. Homogeneity identifies the ideal piece with the span of the rows in Section 6. The Python implementation packs several small nonnegative integer coordinates into disjoint fixed-width lanes but all operations remain integer operations; no hardware floating-point assumptions enter.

**Reproduction.** The accompanying Python 3.9 standard-library program `verify_jc2_all_axis_q8_q9.py` runs the polynomial sign certificates, finite cases, rational terminal identities, all eight dimensions and the five small degree-eight ranks by default. Use `--rank-all` for the three remaining degree-eight ranks and `--q9-slice` for the six-variable degree-nine slice. The transparent `--q9-full` path additionally replays all six large degree-nine ranks using pure Python integers; it is deliberately not the default. The tabulated large degree-nine ranks are independently reproduced by the accompanying self-contained pure-Python standard-library verifier `verify_jc2_all_axis_q8_q9.py --q9-full` (using the exact same triangular row-span argument over the residue field). The nonzero finite witnesses are emitted as a digest of lexicographically enumerated case lines in ASCII, each of the form `q r p root0 residue0 root1 residue1` followed by LF; ascending roots and the first successful prime at or above 1009 fix every byte. The optional `--exact-299` expands the two large rational residuals, whereas the default checks the exact linear-form identity and both modular nonzero values. The `--mutate` option tests real modified source files under both ordinary and optimized interpreter modes. This verifies the disclosed checks, not the absence of every programming error.

## References

See the complete bibliography (`[1]`–`[18]`, including Valqui–Guccione–Guccione [15], Azofeifa [3], Faugère–Safey El Din–Verron [5], Albert `github.com/itpplasma/jc2` [17], and Cai `doi:10.5281/zenodo.25636147` [18]) in the companion `proof.md` in this directory.
