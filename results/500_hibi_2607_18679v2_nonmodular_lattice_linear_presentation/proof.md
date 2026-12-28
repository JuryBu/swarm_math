# A Polygon Face Lattice with a Linearly Presented Join–Meet Ideal

**Abstract.** The face lattice of an ordinary convex pentagon is nonmodular. Over every field $K$, its join–meet ideal $I(P)$ has $35$ minimal quadratic generators and $149$ minimal first syzygies, all of internal degree $3$ (linear coefficients), with $\beta_{1,j}(I(P)) = 0$ for all $j \ne 3$. This refutes Conjecture 2.4 of Hibi and Seyed Fakhari (`arXiv:2607.18679v2`). We provide a finite, characteristic-independent Gröbner–Schreyer certificate using integral unit-pivot elimination, an independent signed-graph integral cycle certificate, and a directly reproducible Singular specification. We also explain why the embedded five-element pentagon $N_5$ fails to inherit its quartic syzygy (not being an induced sublattice in the sense of Dinu–Ene–Hibi [2, Proposition 2.1]), and record an even smaller $11$-element nonmodular counterexample ($28$ quadrics, $102$ linear first syzygies over every field) discovered during independent verification, which is minimal in order across all $7{,}367$ unlabeled lattices of orders $5$ through $10$.

## 1. The 12-Element Pentagon Face Lattice Counterexample

For a finite lattice $P$, let $S = K[x_a : a \in P]$ be the standard graded polynomial ring over an arbitrary field $K$, and define its join–meet ideal by
$$
 I(P) = \bigl(x_a x_b - x_{a \wedge b} x_{a \vee b} : a \parallel b\bigr) \subseteq S.
$$
A quadratically generated homogeneous ideal $I$ is **linearly presented** (termed *linearly related* in [1, Section 2]) if $\beta^S_{1,j}(I) = 0$ for every $j \ne 3$. This is strictly weaker than having a linear resolution.

**Theorem 1.** Let $P$ be the $12$-element face lattice of a convex pentagon, consisting of the empty face $b$, the five vertices $v_0, \ldots, v_4$, the five edges $e_i = \{v_i, v_{i+1}\}$ (subscripts modulo $5$), and the whole polygon $t$, ordered by inclusion. Over every field $K$, there is a minimal graded presentation
$$
 S(-3)^{149} \longrightarrow S(-2)^{35} \longrightarrow I(P) \longrightarrow 0.
$$
Moreover, $P$ is nonmodular. Hence Conjecture 2.4 in `arXiv` v2 of [1] ("The join–meet ideal of a nonmodular lattice is not linearly related") is false.

**Proof of lattice structure, minimal generators, and nonmodularity.** Ordering faces by inclusion yields a unique meet and join for every pair: two distinct vertices join to their unique common edge if adjacent and to $t$ otherwise; two distinct edges meet at their unique common vertex if adjacent and at $b$ otherwise; a nonincident vertex and edge have meet $b$ and join $t$. This gives $10 + 10 + 15 = 35$ incomparable pairs and hence $35$ nonzero binomial generators. Because each incomparable-pair monomial appears with nonzero coefficient in its own generator and never as the comparable-pair monomial of any generator, these $35$ quadrics are linearly independent in degree $2$ and form a minimal generating set over every field.

The subset $\{b, v_0, e_0, v_3, t\}$ with $b < v_0 < e_0 < t$ forms a pentagon sublattice $N_5$ because $v_3$ is a common complement of $v_0$ and $e_0$, giving
$$
 v_0 \vee (v_3 \wedge e_0) = v_0 \ne e_0 = (v_0 \vee v_3) \wedge e_0.
$$
Thus $P$ is nonmodular. Note also the scope of the nearby results in [1, Section 2]: Theorem 2.13(2) of [1] explicitly excludes lattices whose proper-part cover graph is a cycle or a path from its nonlinearity conclusion, whereas Conjecture 2.4 imposes no such exclusion (nor any distributivity, geometricity, semimodularity, or planarity restriction).

## 2. Characteristic-Independent Gröbner–Schreyer Certificate

To prove $\beta_{1,j}(I(P)) = 0$ for all $j \ne 3$ over **every** field $K$ without relying on black-box homological software, let $A = S/I(P)$ and construct a graded free complex $F_3 \to F_2 \to F_1 \to F_0 = S$ exact through $F_2$ via Buchberger completion followed by two applications of Schreyer's syzygy theorem [3, Chapter 15]. After tensoring with $K = S/S_+$, let $r_i(d)$ denote the rank of the constant degree-$d$ block of the differential $F_i \to F_{i-1}$. Then
$$
 \beta_{1,d}(I(P)) = \beta_{2,d}(A) = \# F_{2,d} - r_2(d) - r_3(d),
$$
where $\# F_{i,d}$ counts free summands of shift $d$.

The complete all-degree shift trace is as follows (all unlisted shifts in $F_1, F_2, F_3$ are absent):

| Shift $d$ | $\# F_1$ | $\# F_2$ | $\# F_3$ | $r_2(d)$ | $r_3(d)$ | $\beta_{1,d}(I(P))$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 35 | 0 | 0 | 0 | 0 | 0 |
| 3 | 11 | 160 | 0 | 11 | 0 | 149 |
| 4 | 0 | 96 | 356 | 0 | 96 | 0 |
| 5 | 0 | 40 | 397 | 0 | 40 | 0 |
| 6 | 0 | 0 | 200 | 0 | 0 | 0 |
| 7 | 0 | 0 | 6 | 0 | 0 | 0 |

**Construction and universal validity over every field.** Order the variables as $b, v_0, \ldots, v_4, e_0, \ldots, e_4, t$ and use graded reverse lexicographic monomial order (`grevlex` with $b$ first). Note that [1, Lemma 2.6] computes a reduced Gröbner basis for the cycle family under a **different** variable ordering (putting the cyclic interior variables first and $b, t$ last), so its Gröbner table is not used as a certificate here; instead, we construct the reduced Gröbner basis and both Schreyer levels directly in the present order:

1. **Reduced monic Gröbner basis ($F_1$)**: Starting from the $35$ monic incomparable-pair binomials, complete all non-coprime S-pairs by monic integral reductions, discard redundant leading terms, and interreduce tails. This yields exactly $46$ reduced monic generators: the $35$ original quadrics and $11$ cubics.
2. **Two monic Schreyer lifts ($F_2$ and $F_3$)**: For ordered monic columns $g_j$ with leading module terms $m_j e_{p(j)}$, form $q_k = \operatorname{lcm}(m_k, m_j)/m_j$ for each $k < j$ with $p(k) = p(j)$, retain one earliest $k$ per divisibility-minimal quotient $q_k$, and lift $q_k E_j - (q_k m_j / m_k) E_k$ to zero via the induced Schreyer order (breaking ties in favor of the larger column index). By Schreyer's theorem, these monic integral lifts generate the full syzygy module in **all** degrees—not only within a truncated degree window—and remain valid monic reductions after base change to any field $K$.
3. **Integral unit-pivot rank certification**: Extract the constant integer blocks of $d_2$ and $d_3$ at each shift $d$. Repeatedly select a unit entry $\pm 1$, clear its column by unimodular integer row operations, and delete the pivot row and column. Every block terminates with zero residual matrix, yielding exact unit invariant-factor ranks $r_2(3) = 11$, $r_3(4) = 96$, and $r_3(5) = 40$. Because every pivot is $\pm 1$, these ranks hold identically over **every** field $K$ regardless of characteristic (no prime torsion can appear). Substituting into $\beta_{1,d}(I(P)) = \# F_{2,d} - r_2(d) - r_3(d)$ gives $\beta_{1,3}(I(P)) = 149$ and $\beta_{1,d}(I(P)) = 0$ for all $d \ne 3$. $\square$

## 3. Independent Signed-Graph Certificate, Sublattice Comparison, and Singular Script

### 3.1 Independent Degree-by-Degree Graph Cycle Certificate over $\mathbb{Z}$

An independent check uses no Gröbner basis or Schreyer complex. For each degree $d \ge 2$, build the directed graph whose vertices are degree-$d$ monomials in $S$ and whose edges correspond to all monomial multiples of the $35$ defining quadrics (oriented from the incomparable side to the comparable side). Its signed incidence matrix is the degree-$d$ presentation map $S_{d-2}^{35} \to S_d$. Choosing a spanning forest yields an integral fundamental-cycle basis for the kernel $Z_d$ over every field, and projecting variable multiples $S_1 Z_{d-1}$ onto the chord coordinates measures the subspace of degree-$d$ syzygies generated in lower degrees:

| Degree $d$ | Integral cycle rank $\dim Z_d$ | Unit-pivot rank of $S_1 Z_{d-1}$ over $\mathbb{Z}$ (and $\mathbb{F}_2$) | New minimal syzygies |
|---:|---:|---:|---:|
| 2 | 0 | 0 | 0 |
| 3 | 149 | 0 | 149 |
| 4 | 1,528 | 1,528 | 0 |
| 5 | 8,625 | 8,625 | 0 |

Both over $\mathbb{F}_2$ and via unimodular integral unit-pivot triangularization over $\mathbb{Z}$, the image $S_1 Z_{d-1}$ saturates $Z_d$ completely in degrees $4$ and $5$. Combined with [1, Lemma 2.8] (which proves $\operatorname{reg}(I(P)) = 4$ for the cycle-cover family $C_{2n}$ with $2n \ge 8$, excluding $\beta_{1,j}(I(P)) \ne 0$ for all $j \ge 6$), this supplies a second, completely independent characteristic-free proof that $I(P)$ is linearly presented.

### 3.2 Contrast with $N_5$ and Dinu–Ene–Hibi's Retract Criterion

In the five-element pentagon lattice $N_5$ alone, the two defining quadrics $f = x z - b t$ and $g = y z - b t$ form a regular sequence over every field (any common factor would divide $f - g = z(x - y)$, whereas neither $z$ nor $x - y$ divides $f$), so its unique minimal first syzygy lies in degree $4$. Inside the $12$-element face lattice $P$, that same quartic Koszul syzygy on $\{b, v_0, e_0, v_3, t\}$ is no longer minimal because it is generated by cubic (linear-coefficient) syzygies of $I(P)$.

This does not conflict with Dinu–Ene–Hibi [2, Proposition 2.1], which shows that minimal Betti numbers inherit from **induced** sublattices (sublattices $Q \subseteq P$ such that whenever $a \wedge b \in Q$ and $a \vee b \in Q$ for $a, b \in P$, one has $a, b \in Q$). The sublattice $Q = \{b, v_0, e_0, v_3, t\} \subset P$ is an ordinary sublattice, **not** an induced sublattice in the sense of [2, Proposition 2.1]: for the outside vertices $v_1, v_4 \in P \setminus Q$, both $v_1 \wedge v_4 = b \in Q$ and $v_1 \vee v_4 = t \in Q$.

### 3.3 Independent Computer Algebra Reproduction (Singular)

The following self-contained Singular script builds $I(P)$ directly from incidence (shifting indices by $i \mapsto i + 1$ to $v(1\dots 5), e(1\dots 5)$ so $e(j)$ joins $v(j)$ and $v(1 + (j \bmod 5))$). Running it in Singular 4.4.1 prints `149` (number of minimal first syzygies) followed by `0` (number of nonlinear minimal first syzygies):

```singular
ring R=0,(b,v(1..5),e(1..5),t),dp;
ideal I; int i,j; int k=0;
for(i=1;i<=5;i++){
  for(j=i+1;j<=5;j++){
    k++;
    if(j==i+1){I[k]=v(i)*v(j)-b*e(i);}
    else{if(i==1 && j==5){I[k]=v(i)*v(j)-b*e(5);}
         else{I[k]=v(i)*v(j)-b*t;}}
    k++;
    if(j==i+1){I[k]=e(i)*e(j)-t*v(j);}
    else{if(i==1 && j==5){I[k]=e(i)*e(j)-t*v(1);}
         else{I[k]=e(i)*e(j)-b*t;}}
  }
  for(j=1;j<=5;j++){
    if(i!=j && i!=1+(j%5)){k++; I[k]=v(i)*e(j)-b*t;}
  }
}
module M=minbase(syz(I));
print(ncols(M));
int wrong=0;
for(i=1;i<=ncols(M);i++){if(deg(M[i])!=1){wrong++;}}
print(wrong);
```

## 4. Remark on Minimal Order: An 11-Element Counterexample

The $12$-element pentagon face lattice above is not claimed to be of minimum cardinality among nonmodular counterexamples. Indeed, independent verification discovered an even smaller **$11$-element nonmodular counterexample** $P_{11}$ (not a polygon face lattice): start with the $10$-element face lattice of a square (which by itself has $20$ quadrics and $8$ minimal quartic syzygies) and adjoin one new element $u$ satisfying $b < u < t$ that is incomparable with all eight proper faces of the square. The resulting lattice $P_{11}$ is nonmodular and nonpure, and over **every** field $K$ its join–meet ideal $I(P_{11})$ has a minimal linear presentation
$$
 S(-3)^{102} \longrightarrow S(-2)^{28} \longrightarrow I(P_{11}) \longrightarrow 0
$$
(Schreyer shifts $(2..7)$: $\#F_1 = (28, 10, 0, 0, 0, 0)$, $\#F_2 = (0, 112, 80, 32, 0, 0)$, $\#F_3 = (0, 0, 217, 295, 140, 7)$, integral unit ranks $r_2(3) = 10$, $r_3(4) = 80$, $r_3(5) = 32$, hence $\beta_{1,3} = 102$ and $\beta_{1,d} = 0$ for all $d \ne 3$).

Furthermore, screening all $7{,}367$ unlabeled finite lattices of orders $5$ through $10$ in Malandro's exhaustive catalog (via induced-interval obstructions using [2, Theorem 2.2], degree-$4$ monomial-component dimension bounds, and fraction-free rational Schreyer ranks, which specialize monotonically to every field) confirms that no nonmodular lattice of order $\le 10$ has a linearly presented join–meet ideal over any field. Hence $11$ is the minimum order of a counterexample to Conjecture 2.4.

## References

1. T. Hibi and S. A. Seyed Fakhari, *Regularity and depth of binomial ideals arising from combinatorics*, [arXiv:2607.18679v2](https://arxiv.org/pdf/2607.18679v2), Section 2 (Conjecture 2.4, Lemmas 2.6 & 2.8, Theorem 2.13(2)), 2026.
2. R. Dinu, V. Ene, and T. Hibi, *On the regularity of join-meet ideals of modular lattices*, J. Commut. Algebra **13** (2021), 479–488, Proposition 2.1 and Theorem 2.2, [DOI:10.1216/jca.2021.13.479](https://doi.org/10.1216/jca.2021.13.479).
3. D. Eisenbud, *Commutative Algebra with a View Toward Algebraic Geometry*, Graduate Texts in Mathematics **150**, Springer, 1995, Chapter 15 (Schreyer's syzygy theorem).
