# Order, packing and domination in maximal outerplanar graphs

## Abstract

Except for the six-vertex sun, every maximal outerplanar graph on at least
three vertices satisfies \(4\gamma\le n+\rho\), where \(\gamma\) is its
domination number and \(\rho\) its distance-two packing number (the trivial
graphs \(K_1,K_2\) have \(\gamma=\rho=1\) and \(n+\rho<4\)). Consequently the
least order with \((\rho,\gamma)=(k,2k-1)\) is \(7k-4\), for every \(k\ge2\).
The upper construction and the small-order cases are due to earlier authors;
the contribution here is the order inequality and its all-order lower bound.
We give a simultaneous proof of the previously reported strict ratio bound
\(\gamma\le2\rho-1\) (likewise for all \(n\ge3\) except the six-vertex sun). The proof uses two one-sided induction certificates.
For pieces with at least seven vertices their bases have respectively nine
and eighteen elements. All their entries and production witnesses are printed
below. An exact grammar also recognizes all equality cases.

## 1. Statements and provenance

All graphs are finite and simple. A dominating set meets every closed
neighborhood \(N[v]\); a packing is a set of vertices whose closed
neighborhoods are pairwise disjoint, equivalently whose pairwise distances
are at least three. The minimum cardinality in the first definition is
\(\gamma\); the maximum in the second is \(\rho\). An outerplanar graph has
a plane drawing with all vertices on the unbounded face. It is maximal if
no missing edge can be added while retaining outerplanarity. Write \(S\) for
a triangle with a distinct extra vertex attached to each of its three edges,
adjacent to the ends of that edge only.

**Theorem 1.** If \(G\) is maximal outerplanar, \(n=|V(G)|\ge3\), and
\(G\not\cong S\), then
\[
                  n+\rho(G)-4\gamma(G)\ \ge 0,\qquad
                  2\rho(G)-\gamma(G)\ \ge 1.
\]
For \(S\) the two left sides are respectively \(-1\) and \(0\).

**Theorem 2.** For every integer \(k\ge2\),
\[
 \min\{\, |V(G)|:G\text{ maximal outerplanar},\
                    \rho(G)=k,\ \gamma(G)=2k-1\,\}=7k-4 .
\]
In particular the first inequality of Theorem 1 is sharp in infinitely
many orders, as well as at \(K_3\).

Gómez and Gutiérrez [1] proved the factor three for maximal outerplanar
graphs; in the published version (*Discrete Mathematics* **348**, 2025,
114393, Conjecture 3, p. 8, as quoted in [6], sharpening the weaker
\(\gamma\le2\rho\) conjecture of the arXiv v2 preprint) they conjectured a
\(3/2\) ratio. Bonamy, Csikós, Gujgiczer and Yuditsky [2, Thm. 1.9] obtained a
factor equal to the treewidth, in particular two here. Boyer, Goddard and
Henning [3] discuss the equality question. He [4] (whose surviving DataCite
metadata abstract states the inequality; we have not verified the deposited
archive file) and a public certificate [5] already report the second
inequality of Theorem 1. The latter also gives graphs of orders \(7j+3\) with
invariants \(j+1,2j+1\). Shankar [6] explicitly refuted the published
\(3/2\)-ratio conjecture, constructed the family used here, found the least
orders for \(k=2,3,4\), and asked whether the formula persists. His own
account distinguishes his construction from the earlier examples with
identical parameters. The earlier certificate [5] also uses shifted one-sided
profiles for the ratio; our order-sensitive matrix uses different packing
coordinates and includes a separate objective. Classical order bounds in
terms of the number of degree-two ears \(t\) (Campos–Wakabayashi [7] and
Tokunaga [8]: \(\gamma\le\lfloor(n+t)/4\rfloor\)) and essential pairs \(e\)
(Plummer–Ye–Zha [9, Thm. 1.3]: ceiling bound \(\gamma\le\lceil(n+e)/4\rceil\)
with \(e\le\rho\)) do not yield the integer floor \(\lfloor(n+\rho)/4\rfloor\)
of Theorem 1 by direct substitution. For example, on the 9-vertex maximal
outerplanar graph with outer cycle \(0,1,\ldots,8\) and chords
\(02,03,05,06,07,35\) (ears \(1,4,8\), cyclic gaps \(3,4,2\)), one has
\(t=3\), \(e=2\), and \(\gamma=\rho=2\): both prior integer bounds give
\(\lfloor(9+3)/4\rfloor=3\) and \(\lceil(9+2)/4\rceil=3\), whereas Theorem 1
gives the sharp integer bound \(\lfloor(9+2)/4\rfloor=2\).
We claim neither these examples, the strict ratio bound, nor the
order-seventeen count as new. The two theorems below do not depend on
the correctness or availability of any external certificate. No assertion
of exhaustive bibliographic priority is needed.

## 2. Polygon algebra and metric locality

A maximal outerplanar graph of order at least three is a triangulated
polygon. Here are the elementary embedding details. Distinct components can
be joined in the outer face. At a cutvertex the outer facial walk has a
corner between two successive incident edges in different components of the
vertex-deleted graph: the walk moves between blocks around the cutvertex.
Joining their other ends across this corner closes an empty triangle, leaves
the cutvertex exposed at another outer corner, and adds a missing edge.
Thus the graph is two-connected. Its outer boundary is a simple cycle
(a repeated vertex on a face boundary of a connected plane graph separates
the two sectors of that face). Its inner edges are noncrossing chords in
this cyclic order; equivalently they may be drawn straight in a convex
polygon, since alternating endpoints force a crossing. A nontriangular face
can be split by a diagonal. Conversely, in a triangulated polygon the edge
count is \(2n-3\): if \(f\) counts triangles, \(3f=2m-n\) and \(n-m+f=1\).
This is the outerplanar maximum (triangulate any maximal extension), so the
graph is maximal.

Orient one polygon side \(uv\). Its incident triangle has third vertex \(w\).
The intervals on the complementary boundary arc determine two rooted pieces
\(L=(u,w)\), \(R=(w,v)\); an interval consisting of a single side means the
edge \(E\). Conversely \(T(L,R)\) identifies the two copies of \(w\), adds
\(uv\), and has \(n_L+n_R-1\) vertices. This is a binary grammar for all
rooted polygons, unambiguous for vertices in fixed cyclic order. Ordered
children matter. A child meets its complement only at the ends of its
root edge.

**Metric lemma.** A piece attached through the ends of an edge is isometric
in the whole graph. Excursions of a path out of the piece return to the
same end (delete the excursion) or to the other end (use the edge instead).
This proves the assertion even when there are many excursions. For a point
strictly inside each child (here and below “inside” means *not a terminal*,
not a point off the outer face), any path of length at most two between
them has to go through \(w\), with each point adjacent to \(w\). Indeed
a path avoiding \(w\) must traverse \(uv\); reaching \(u\) and leaving
\(v\) already require at least one edge each. If \(w\) is selected, every
other selected point must instead have distance at least three from \(w\)
in its own child, and this condition suffices: routes through \(w\) then
have length at least six, and routes through \(uv\) have length at least
five. These statements treat paths leaving and re-entering a child as well
as paths between children. They are the distance-two locality used below.

## 3. Two exact boundary calculations

### 3.1 Domination, with downward guarantees

Use the order \(0<1<2\) for guarantees: 0 requires selection, 1 requires
domination (selection allowed), and 2 imposes no requirement. In all
cases every nonterminal must be dominated. The vector \(d\) of least costs
is indexed in the order
\[
     {\cal D}=(00,01,10,11,12,21,22).
\]
The omitted requests \(02,20\) are equivalent to \(01,10\) because the
terminals are adjacent. In \(E\), \(d=(2,1,1,1,1,1,0)\), and in any
piece \(\gamma=d_{11}\). Put \(d_*=d_{22}\) and \(D=d-d_*\).
All entries of \(D\) lie in \(\{0,1,2\}\): take a witness for \(d_*\)
and insert both terminals.

For a parent request \(ij\), use left request \(ab\) and right request
\(ce\) from \({\cal D}\). Retain a pair precisely when
\[
 (b=0)\Leftrightarrow(c=0),\qquad \min(b,c)<2,\qquad
 \min(a,1+e)\le i,\quad \min(e,1+a)\le j.                 \tag{1}
\]
Then \(d'_{ij}\) is the minimum of
\(d^L_{ab}+d^R_{ce}-[b=0]\) over these pairs.
To see the upper bound take the union of two witnesses. The internal
point \(w\) is dominated, the new edge supplies the indicated endpoint
guarantees, and a forced shared selection is counted only once. An
unforced shared selection can only decrease the cost. Conversely restrict
an optimal parent set to both children and assign each child terminal its
*actual* status: selected, dominated but unselected in the child, or neither.
The shared point has matching selection status, and unless selected it is
dominated in at least one child. The only new adjacency is \(uv\), so (1)
holds and restriction counts the original set exactly. This proves the
minimum formula for the relaxed requests, not just for exact labels.

### 3.2 Packing, with two boundary exchanges

For \(i,j\in\{1,2\}\), let \(B_{ij}\) be the largest size of an interior
packing at distances at least \(i,j\) from the two terminals. The empty
set has infinite distance. Write \(s=B_{22}\); call its feasible
packings deep. Let \(C_u,C_v\) be the largest size of a deep packing
also at distance at least three from the indicated end. Instead of
the potentially unbounded loss \(s-C_u\), keep
\[
     U=\max(s,1+C_u),\qquad V=\max(s,1+C_v).
\]
Thus \(U-s=[C_u=s]\) and similarly for \(V\). A packing containing \(u\)
consists of \(u\) and an interior packing at distance at least three from
\(u\), automatically at least two from \(v\). Therefore
\[
             \rho=\max(B_{11},U,V).                          \tag{2}
\]
The addition of the alternative \(s\) does not change this maximum.

Here is the boundary exchange underlying the truncation. In a larger
polygon attached along \(uv\), suppose a packing uses \(u\) but its
restriction to the piece has size at most \(s\). Replace that restriction,
including \(u\), by any maximum deep packing. Every selected vertex
outside the piece is at distance at least three from \(u\), hence at least
two from \(v\). A path from an inserted point to such a vertex meets one
of the terminals and has length at least four, by isometry and separation.
No outside vertex is lost and cardinality cannot decrease. This exchange
does **not** say that distance three is irrelevant when a terminal is
selected; the Boolean test \(C_u=s\) preserves exactly the profitable
case. No exact unbounded deficit is propagated.

Use the following six coordinates, in the indicated order:
\[
       p=(B_{11},B_{12},B_{21},B_{22},U,V),\qquad P=p-s .
\]
At \(E\), \(P=(0,0,0,0,1,1)\) and \(s=0\). Deleting at most one selected
neighbor per terminal changes a packing to a deep packing: two neighbors
of the same terminal are at distance at most two. Thus \(P_{12},P_{21}\)
are bits, \(P_{11}\) lies between their maximum and their minimum plus
one, \(P_{22}=0\), and the last two entries are bits. In particular there
are at most \(6\cdot4=24\) choices (when the two middle bits agree there
are two possible first entries, otherwise one).

**Joining rule.** First form, for \(i,j=1,2\),
\[
 M_{ij}=\max(B^L_{i2}+B^R_{1j},\ B^L_{i1}+B^R_{2j}).
\]
Put \(B'_{ij}=M_{ij}\) except that
\[
 B'_{11}=\max(M_{11},V^L+U^R-1).
\]
Finally
\[
 s'=B'_{22},\quad U'=\max(s',U^L+s_R),\quad
 V'=\max(s',s_L+V^R).                                      \tag{3}
\]
In the first case \(w\) is unselected. The metric lemma says that at
least one side must avoid its neighbors. An interior point from the
opposite child is automatically at distance at least two from the remote
terminal, and distances within a child do not shorten. This proves the
formula for \(M\), in both directions. If \(w\) is selected the output
thresholds must be \(11\), and the exact competing score is
\(1+C^L_w+C^R_w\). The relaxed expression \(V^L+U^R-1\) agrees with it
if both flags are one. Otherwise both the relaxed and the exact candidate
are at most \(s_L+s_R\le M_{11}\). For \(C'_u\), the left child must avoid
the two-neighborhood of \(u\); the right child must be deep, as both
\(v\) and \(w\) are adjacent to \(u\). These conditions also suffice:
they force depth two at \(v\), exclude conflicts through \(w\), and block
every shortcut to \(u\). Thus \(C'_u=C^L_u+s_R\). Since
\(s'\ge s_L+s_R\), taking \(\max(s',1+C'_u)\) gives (3); interchange left
and right for \(V'\). This proof establishes exactness before any finite
table is used.

## 4. A small one-sided induction

Exact signatures need not be distinct induction hypotheses. The reason
is a product order in which replacing a joint profile by a worse one is
always safe. This step is useful for a paper certificate: it eliminates
the search for any fixed point from the proof of Theorems 1 and 2.

Fix coefficients \((a,b,c)=(1,1,4)\) or \((0,2,1)\). With each piece
associate its size tag \(t=\min(7,n)\) and its \(7\)-by-\(6\) array
\[
 X_{ij}=an-cd_i+bp_j
       =h-cD_i+bP_j,\qquad h=an-cd_*+bs .                   \tag{4}
\]
Its terminal value is
\[
       F(X)=\max_{j\in\{11,U,V\}}X_{11,j}
            =an+b\rho-c\gamma .                              \tag{5}
\]
A template \((t,D,P,h)\) describes the right-hand array of (4);
it need not be the array of the piece being labeled. It suffices that
it is a coordinatewise **lower** bound and has the right tag.

**Monotonicity lemma.** There is a join of arrays monotone in both inputs.
Indeed (1) computes each \(-cd'_i\) as a maximum of sums of child
coordinates with constants \(c[b_w=0]\) (where \(b_w\) denotes the left
child's shared-vertex status in (1), distinct from the objective coefficient \(b\)). Equation (3) computes each
\(bp'_j\) as a maximum of sums with constants \(0\) or \(-b\):
expand \(s'=B'_{22}\) when needed. Each domination choice may be paired
with each packing choice; the vectors concern *independent* sets, not a
set simultaneously realizing both. Adding the two maxima is a maximum
over their Cartesian product. Thus every parent coordinate is a maximum
of sums of two child array entries plus constants, including the order
correction \(-a\). In particular lowering any child array cannot raise
the result. The formula is valid for arbitrary separable arrays of the
form (4), so a template need not come with a graph witness.

Here are instructions for one row entry of the certificate. Given two
templates \(l,r\), apply the absolute rules (1),(3) to their *normalized*
vectors \(D_l,D_r\) and \(P_l,P_r\). Subtract the resulting \(22\) values
\(\delta,\sigma\) to obtain normalized outputs \(D',P'\). Equivalently
for packing, evaluate \(M\) on normalized entries, take the maximum in
the \(11\) entry with \([P_{l,V}=P_{r,U}=1]\), and let \(\sigma=M'_{22}\).
The output flags are \(P_{l,U}[\sigma=0]\), \(P_{r,V}[\sigma=0]\).
The term involving the two flags is immaterial when both are zero since
\(M_{11}\ge0\). The join array has scalar
\[
             z=h_l+h_r-a-c\delta+b\sigma .
\]
A proposed result letter \(k\) is valid precisely when its tag is
\(\min(7,t_l+t_r-1)\) and
\[
 h_k-z
  +c\max_i(D'_i-D_{k,i})
  +b\max_j(P_{k,j}-P'_j)\ \le 0 .                            \tag{6}
\]
This is the maximum of the 42 entrywise differences. For example, in
the first certificate the pair \(U,V\) gives \((D',P')=(D_1,100000)\),
\((\delta,\sigma)=(1,0)\) and \(z=1\). The letter \(O\) has \(h=0\),
the same domination profile, and packing word \(000001\). The two maxima
in (6) are \(0,1\); hence the comparison is tight even though the
packing words differ. Reversing the children gives
\((D_8,000011)\), \((0,0)\), \(z=5\), and again \(O\), now with
left side \(0-5+4+0=-1\). A pure comparison of marginal packing words
would miss the first replacement.

**Finite arithmetic certificate.** Tables I–III give the complete
certificate. Each domination row in I is obtained by the minimum in
(1); the digit in a product cell is the output row, the suffix is
\(\delta\), with \(=,+,-\) denoting \(0,1,-1\). For example two \(D_8\)
give \(D_1\) and \(+1\): both children are at the edge profile,
and the triangle has absolute vector \((2,1,1,1,1,1,1)\).
In II–III, the columns are letter, tag, domination row, six packing
digits, scalar \(h\), and the value (5). A word in a row lists one
witness for each possible right child, in the displayed alphabet order.
In particular the tables give *inequalities*, not a claim that the
representative equals the actual profile.

For clarity, the whole arithmetic identity recorded by a witness row
\(i\) with letters \(k(j)\) is
\[
 \sum_{j}\max\{0,\ h_{k(j)}-z_{ij}
   +c\max(D'_{ij}-D_{k(j)})+b\max(P_{k(j)}-P'_{ij})\}=0.   \tag{7}
\]
Vector maxima in (7) are entrywise differences followed by a maximum;
no matrix inversion, exhaustive graph generation or numerical tolerance
is involved. This gives a direct check of each row from I and (3).
There are \(22^2=484\) and \(31^2=961\) single-letter comparisons;
each has the tag prescribed above and satisfies (6). The displayed
witnesses, rather than a digest of a computation, specify the complete
case split. The companion verifier also checks the 42 separate entries
for every displayed letter.

**Table I.** The seven-digit profile is followed by its nine products, with right rows 0 through 8.

```text
0 0000000 0- 2- 2- 0= 0= 2= 2= 2= 2=
1 1000000 3- 4- 5- 0= 1= 2= 2= 2= 2=
2 1010000 0= 0= 2= 0= 2= 2= 2= 2= 2=
3 1100000 3- 5- 5- 3= 3= 5= 5= 5= 5=
4 1110000 0= 1= 2= 3= 4= 5= 6= 5= 6=
5 2110000 3= 3= 5= 3= 5= 5= 6= 5= 6=
6 2111010 3= 3= 5= 3= 5= 5= 6= 1+ 1+
7 2111100 3= 3= 5= 3= 7= 7= 8= 7= 8=
8 2111110 3= 3= 5= 3= 7= 7= 8= 1+ 1+
```

**Table II.** Coefficients (1, 1, 4).

```text
key   n   D   P      h  terminal
A    2   8   000011    2   -1
B    3   1   100011   -1    0
C    4   2   110011    0    1
D    4   3   101011    0    1
E    5   2   110011    1    2
F    5   3   101011    1    2
G    5   4   111011    1    2
H    5   5   000000    2    2
I    6   0   211011   -2    0
J    6   2   110011    2    3
K    6   3   101011    2    3
L    6   6   000000    3   -1
M    6   7   000000    3   -1
N    7   0   211000   -2    0
O    7   1   000001    0    1
P    7   1   000010    0    1
Q    7   1   100000    0    1
R    7   2   110000    0    1
S    7   3   101000    0    1
T    7   5   000000    2    2
U    7   6   000001    3    0
V    7   7   000010    3    0
child labels: ABCDEFGHIJKLMNOPQRSTUV
A BDHFLKMMSTNPPSSSSTSVOP
B CGLITNQRSONRRSTTTTNRRR
C EIRNRNRRNRNRRNNNNRNRRR
D HLTSOSSTSOSTTSTTTTSTTT
E JNRNRNRRNNNNNNNNNRNRNN
F LTOSOSSTNONTTNOOOOSTTT
G LQRSRSTTNNNUTNOOORSTUT
H LSTSTSTTSTNUTSSSSTSTOT
I RRRNNNNRNNNRRNRRRRNRRR
J NNRNNNNNNNNNNNNNNRNNNN
K TOOSONNTNNNOONOOOOSTOO
L OSTSTNTTSONOOSSSSTSTOO
M OSTSTNVVSONOOSSSSTSVOO
N RRRNNNNRNNNRRNRRRRNRRR
O RTTNONORSONRRSTNNTNRRR
P RTTNONORSONRRSTTNTNRRR
Q RTTNONORSONRRSNNNTNRRR
R RNRNRNRRNRNRRNNNNRNRRR
S TTTSOSSTSOSTTSTTTTSTTT
T USTSTSTTSTNUTSSSSTSTOT
U OSTSTNTTSONOOSSSSTSTOO
V OSTSTNVPSONOOSSSSTSPOO
```

**Table III.** Coefficients (0, 2, 1).

```text
key   n   D   P      h  terminal
A    2   8   000011    0    1
B    3   1   100011   -1    1
C    4   2   110011   -1    1
D    4   3   101011   -1    1
E    5   2   110011   -1    1
F    5   3   101011   -1    1
G    5   4   111011   -1    1
H    5   5   000000    1    1
I    6   0   211011   -2    2
J    6   2   110011   -1    1
K    6   3   101011   -1    1
L    6   6   000000    1    0
M    6   7   000000    1    0
N    7   0   101001   -1    1
O    7   0   110010   -1    1
P    7   0   211000   -1    3
Q    7   0   211011   -2    2
R    7   1   000001    0    2
S    7   1   000010    0    2
T    7   1   100000    0    2
U    7   2   000011    0    2
V    7   2   100001    0    2
W    7   2   110000    0    2
X    7   2   110011   -1    1
Y    7   3   000011    0    2
Z    7   3   100010    0    2
a    7   3   101000    0    2
b    7   3   101011   -1    1
c    7   4   111000    0    2
d    7   5   000000    1    1
e    7   5   100011    0    2
child labels: ABCDEFGHIJKLMNOPQRSTUVWXYZabcde
A BDHFLKMMadbSSbbQaYZZebXdYZZbXSb
B CGLIdQTOadQOOQbQaOOOXXXdOOOQQOX
C EIWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
D HLdadaaXadaXXQbQaXXXXXXdbbQaQXd
E JQWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
F LddadaaXadaXXQbQaXXXXXXdbbQaQXd
G LTWaWacXPWaXXQQPPXXQXQQWbQQaQXT
H LNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
I WWWPWPPQPWPQQPQPPQQQQQQWQQPPPQW
J XQWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
K dddadaaXadaXXQbQaXXXXXXdbbQaQXd
L RNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
M RNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
N XXXQXQQNQXQNNNNNQNNNNNNXNNNQNNX
O XQQQQQQOPQQOONNNPOOOONNQOOOQNOQ
P QQQPQPPNPQPNNNNNPNNNNNNQNNNPNNQ
Q WWWPWPPQPWPQQPQPPQQQQQQWQQPPPQW
R VNXNXNXXQXNXXNNNQRQQRNNXQQQNNXN
S UNXNXNXSQXNSSNNNQRSQRNNXRQQNNSN
T VNXNXNQQQXNQQNNNQQQQRNNXQQPNNQN
U UNXNXNXSQXNSSNNNQRQQUNNXQQQNNSN
V VNXNXNQQQXNQQNNNQQQQVNNXQQPNNQN
W VNQNQNQQPQNQQNNNPQQPVNNQQPPNNQN
X XQWQWQWOPWQOOQQPPOOOXQQWOOOQQOQ
Y ebXbXbbSQXbSSNNNQRSSRNNXYZZbNSb
Z XXXQXQQOQXQOONNNQOOOONNXOOOQNOX
a XXXQXQQNQXQNNNNNQNNNNNNXNNNQNNX
b dddadaaXadaXXQbQaXXXXXXdbbQaQXd
c XQQQQQQNPQQNNNNNPNNNNNNQNNNQNNQ
d RNXNXNXXQXNXXNNNQRbQRNNXRQQNNXN
e XbdQdQTOadQOOQbQaOOOXXXdOOOQQOX
```

**Completion of the induction.** In either table \(E\) has the exact
array of \(A\). Label the children by induction, join their lower
bounds by monotonicity, then take the lower bound named in the row.
Thus every piece has a label and (5) is at least its label's terminal
value. For tag seven the first table has only nine rows, all nonnegative;
the second has eighteen rows, all at least one. Tag seven means every
order *at least* seven, with no upper cutoff.

Note that the tag-6 letters \(L\) and \(M\) in Tables II–III are one-sided
lower-bound templates rather than recognizers of the six-vertex sun \(S\):
non-sun hexagons (both the 6-vertex fan and the chain hexagon with
\((\gamma,\rho)=(2,2)\)) can also receive label \(L\) or \(M\) depending on
their root edge. Accordingly, for the exceptional small orders no template
exclusion is used; we classify actual small-order graphs directly. A
triangle, quadrilateral or triangulated pentagon has a universal vertex:
in a pentagon the two noncrossing diagonals share an end. Hence
\((\gamma,\rho)=(1,1)\). Every hexagon triangulation has an ear:
the dual graph of its triangles is a tree (split along a diagonal,
or count its edges); a leaf triangle has two polygon sides. Removing
an ear leaves the pentagon with boundary \(c,a,b,d,e\), with \(c\)
universal. Up to reflection the edge receiving the ear \(x\) is
\(ca,ab,\) or \(bd\). On \(ca\), \(c\) remains universal. On \(ab\),
no vertex is universal, \(\{c,a\}\) dominates, and \(x,e\) have
disjoint closed neighborhoods; thus \(\gamma=\rho=2\) (any dominating
set needs one vertex in each of the disjoint neighborhoods of a packing).
On \(bd\) the result is \(S\), with core \(c,b,d\); it has diameter two,
no universal vertex, and two core vertices dominate. This proves the
uniqueness assertion for actual graphs, not just for their labels,
and completes Theorem 1.

## 5. Sharpness and least order

We give the ear construction of Shankar [6], with direct witnesses in
both directions so that sharpness does not require the ratio bound.
Start with the triangle \(b,c_0,y\); attach \(z\) to the outer side
\(by\). For \(i=1,\ldots,k-1\) use \(c'=c_{i-1}\).
If \(i<k-1\), place \(c_i\) on the side \(c'b\), then \(p_i\) on
\(c'c_i\); if \(i=k-1\), place \(p_i\) on \(c'b\) instead. Omitting
subscripts inside this block, the remaining ear insertions, in order,
are
\[
              (q;c'p),\ (r;pq),\ (s;pr),\ (u;ps),\ (v;sr).
\]
An insertion joins the new point only to the two ends of the indicated
side. Every side listed has just been exposed by an earlier ear, or is
an unused side of that ear; in a nonlast block the side \(c_i b\) is
exposed and untouched for the next step. Each insertion replaces one
polygon side by two and triangulates the enlarged polygon. The result
has \(4+7(k-2)+6=7k-4\) vertices.

The six points of each block span a six-vertex sun: \(p,r,s\) form
the core, with \(q,u,v\) on its three sides. They contribute at most
one packing point. All remaining vertices belong to \(N[b]\) and
contribute at most one more, so \(\rho\le k\). Conversely the set
consisting of \(z\) and every \(v_i\) is a packing: its closed
neighborhoods are \(\{z,b,y\}\) and the disjoint triples
\(\{v_i,r_i,s_i\}\). For domination the three neighborhoods
\[
        N[u_i]=\{u_i,p_i,s_i\},\quad N[v_i]=\{v_i,r_i,s_i\},
        \quad N[q_i]=\{q_i,p_i,r_i,c_{i-1}\}
\]
have empty total intersection. At least two dominators must therefore
belong to their union. The unions for distinct blocks are disjoint and
miss \(N[z]\), which needs a further dominator. This gives \(2k-1\).
The reverse inequality is attained by \(b\) and all \(p_i,s_i\):
\(b\) covers the initial piece and all connectors; the two chosen core
vertices cover the block. This proves the claimed parameters for every
\(k\), without extrapolation from a finite list.

For any competing graph with these invariants, \(k\ge2\) rules out
\(S\), since \(\rho(S)=1\). The first inequality in Theorem 1 now gives
\(n\ge4(2k-1)-k=7k-4\). Together with the construction this proves
Theorem 2. Notice that the second inequality was not needed for this
implication.

## 6. An equality grammar and finite checks

Here is a structural characterization by forbidden productions of a
finite labeled tree, rather than a claim that all extremizers have the
block form in Section 5. Use exact normalized signatures \(q=(t,D,P)\).
Start with \(q_E=(2,D_8,000011)\). Form their closure under the exact
joins of Sections 2–3. It is finite *a priori*: the domination dictionary
in I is closed, there are at most 24 packing profiles, and only six tags.
Every generated signature is realized because two realizing polygons can
always be glued. Write \(e=(i,j;k)\) for an exact binary production and
\(w_e=-1-4\delta+\sigma\) for its order-inequality increment.

Define \(H_0(q_E)=2\), \(H_0(q)=+\infty\) otherwise, and
\[
 H_{t+1}(k)=\min\big(H_t(k),\
         \min_{e=(i,j;k)}(H_t(i)+H_t(j)+w_e)\big).           \tag{8}
\]
The subscript here denotes tree height, not the size tag. Induction
identifies \(H_t\) with the least scalar \(n-4d_*+s\) at height at most
\(t\). Every signature is eventually reached. Its scalar is bounded
below by the scalar coordinate \(X_{22,22}\) of an eligible template:
there are only finitely many possible templates, by Section 4. Thus no
component of (8) can decrease infinitely often; a common finite fixed
point \(H\) is reached. Each finite value is attained. This also
explains why negative repeatable contexts cannot occur. It is a
two-input tree recurrence, not an ordinary path-length calculation.

For each signature put \(g=D_{11}\), \(r=\max(P_{11},P_U,P_V)\).
Mark root states with \(t\ge3\) and \(H+r-4g=0\).
Keep exactly the productions satisfying
\(H(i)+H(j)+w_e=H(k)\); take \(E\) as leaf. Here a *rooted dual parse* of a triangulated polygon refers to its augmented
weak dual binary tree rooted at a directed outer edge \((u,v)\), with ordered
left and right child slots and leaf markers \(q_E\) for empty-side single outer
edges (not merely the unrooted abstract weak dual tree). For orders other than
six, a polygon is tight **if and only if** its rooted dual parse is generated
with a marked root by these productions. Indeed subtract \(H\) at each
node and telescope: the full objective is the sum of its root offset
\(H+r-4g\), the nonnegative production slacks, and leaf corrections
\(2-H(q_E)=0\). Every such root offset is nonnegative by attainment and
Theorem 1 (except the artificial edge and possibly size six).
This argument works for any chosen outer side. At order six the tight
graphs are precisely the second, or \(ab\), hexagons of Section 4,
with \((\gamma,\rho)=(2,2)\). This separate clause avoids inadvertently
discarding an exceptional signature even if a signature represents
several graphs. Together these rules characterize *all* equality
graphs without using their unknown domination or packing numbers as a
membership test.

For reproducibility, the exact closure counts, by tags \(2,3,4,5,6,7\),
are \(1,1,2,4,8,216\), totaling 232. There are 53,824 ordered productions.
For (8) the ninth update already gives the final table; update ten
changes nothing. The production slacks range from 0 to 11 and 4,377 are
zero. There are 32 marked states with tag seven. For the ratio objective
use initial scalar zero and increments \(2\sigma-\delta\); the tenth
update is again unchanged, the slack range is 0 to 9, and 3,504 are zero.
These larger exact tables are not assumptions in the proof of Theorem 1.

As checks on the equality characterization, at order 10 with
\((\rho,\gamma)=(2,3)\) there are 60 triangulations of a fixed cyclically
labeled polygon and four abstract isomorphism types. The corresponding
numbers at order 17 with \((3,5)\) are 510 and fifteen, the latter
already reported in [6]. One way to reproduce the counts is to generate
pairs of accepted child parses with orders adding to \(n+1\), keeping
only zero-slack productions, and read (2) and \(d_{11}\) at each
marked root. For unrooted counts minimize the sorted list of chord
pairs over rotations and reversals. This is exact: no interior chord
can lie on a Hamiltonian cycle, since the chord ends separate two
nonempty open arcs, and deleting that chord from such a cycle would
require a path between its ends visiting both arcs without revisiting
an end. Thus the boundary Hamiltonian cycle is unique and an isomorphism
acts dihedrally. Independent subset enumeration of every one of the
6,917 triangulations of fixed polygons of orders 3 through 11 checks
all the coordinates as well as the two unrestricted optima. These
finite controls are not evidence substituted for all-order induction.

## References

1. R. Gómez and J. Gutiérrez, *Domination and packing in graphs*, Discrete
   Mathematics **348** (2025), 114393. [Published article](https://doi.org/10.1016/j.disc.2025.114393);
   [preprint](https://arxiv.org/abs/2402.05088). The ratio conjecture
   referred to here is that of the published version.
2. M. Bonamy, M. Csikós, A. Gujgiczer and Y. Yuditsky, *On graph classes
   with constant domination-packing ratio*, [arXiv:2503.05562](https://arxiv.org/abs/2503.05562).
3. G. Boyer, W. Goddard and M. A. Henning, *On the Relationships between
   Domination, Isolation, and Packing*, [arXiv:2606.18172](https://arxiv.org/abs/2606.18172).
4. Z. He, *Boundary states for isolation and domination in maximal
   outerplanar graphs*, [DataCite metadata](https://api.datacite.org/dois/10.5281/zenodo.24665873).
   The metadata record survives; its abstract states the strict ratio
   bound. No argument here relies on recovery of the deposited file.
5. *Equality in the maximal-outerplanar domination/packing bound*,
   dated November 30, 2026, [public dated certificate](https://github.com/FlareZ123/sniper/blob/3472ceae/problems/maximal-outerplanar-domination-equality/im-results/equality-certificate-agent47.md).
6. R. Shankar, *Counterexamples to a conjecture on domination and packing
   in maximal outerplanar graphs*, December 26, 2026,
   [doi:10.5281/zenodo.25669282](https://doi.org/10.5281/zenodo.25669282);
   [construction, census and least-order question](https://github.com/RyGuy108/conjecture-lab/blob/ff1353b88d525b2aa08b29f2fc84ef944fd1ba22/problems/isolation_packing_two_trees/RATIO.md).

7. C. N. Campos and Y. Wakabayashi, *On dominating sets of maximal
   outerplanar graphs*, Discrete Applied Mathematics **161** (2013),
   330–335. [Published article](https://www.sciencedirect.com/science/article/pii/S0166218X1200323X).
8. S. Tokunaga, *Dominating sets of maximal outerplanar graphs*,
   Discrete Applied Mathematics **161** (2013), 3097–3099,
   [doi:10.1016/j.dam.2013.06.025](https://doi.org/10.1016/j.dam.2013.06.025).
9. M. D. Plummer, D. Ye, and X. Zha, *Dominating maximal outerplanar graphs
   and Hamiltonian plane triangulations*, Discrete Applied Mathematics **282**
   (2020), 162–167; [arXiv:1903.02462](https://arxiv.org/abs/1903.02462),
   Theorem 1.3.
