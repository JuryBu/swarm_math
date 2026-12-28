# Periodic optimizers beyond the flower bound for the doubling map

## Abstract

The cubic trigonometric potential with cosine/sine coefficient pairs
$(100,22),(-74,-19)$ has a unique maximizing invariant probability for circle doubling:
the uniform measure on the orbit of $241/8191$. Its support needs exactly five petals.
Any invariant probability supported in a flower of at most three petals loses more
than $1/14000$ in average. Analogous finite certificates give degree-five and
degree-seven examples requiring seven and nine petals. An odd covering argument
then disproves the proposed bound in every odd frequency family of order at least
three. The finite checks use integer arithmetic, and the step from a mesh to all
invariant measures uses curvature control, not a periodic approximation principle.

## 1. The question and the examples

Write $T x=2x$ on $\mathbb T=\mathbb R/\mathbb Z$, with its shortest-arc metric.
Let $V_n$ consist of the real linear combinations of $\cos(2\pi jx)$ and
$\sin(2\pi jx)$ for positive odd $j\le n$. An $f$-maximizer is a $T$-invariant
Borel probability attaining $\beta(f)=\max_\mu\int f\,d\mu$.
Brown [1, Conjecture 5.2] proposed that all such maximizers in $V_n$ be
carried by flowers of at most $n$ petals. We consider **nonzero** potentials;
the zero potential makes an unrestricted statement trivially false even at order
one (Haar probability, as in [2]). Bousch's semicircle theorem [3] settles the
nonzero degree-one case positively.

**Theorem 1.** In each row below, the potential has the displayed coefficients in
ascending frequency, cosine before sine. Its unique maximizing probability is the
uniform law of the orbit $O$ of $s/(2^L-1)$. Its minimum supporting petal count is
$p$. Every invariant probability carried by a flower with at most $n$ petals has
average at most $\beta(f)-c$, with $c>1/14000$. The maximizing orbit is stable
under sufficiently small Lipschitz perturbations.

| $n$ | Coefficients | $L$ | $s$ | $p$ | $c$ |
|---:|---|---:|---:|---:|---:|
|3|100, 22, -74, -19|13|241|5|1953101/26000000000|
|5|-456, 500, -137, -198, -112, 423|12|309|7|1953103/24000000000|
|7|-481, 500, -54, 366, 45, 206, 53, 97|12|155|9|1953103/24000000000|

**Theorem 2.** For each odd $n\ge3$, some nonzero $f\in V_n$ admits a maximizing
invariant probability not supported by any flower with at most $n$ petals. For
$n\ge9$ we use a polynomial of actual degree $3k$, where $k$ is the largest odd
integer at most $n/3$. The witness there need not be ergodic. We do not infer
uniqueness for lifts, a gap against all small-flower measures for the lifts, or
a nonzero top coefficient whenever $3k<n$.

## 2. Flowers and a measure-independent excursion bound

A selector chooses one preimage of every point under $T$, has only finitely
many discontinuities, all jumps with distinct one-sided limits, and takes one
of those limits at the jump. Its closed image (the closure of its range) is a
flower. For $p$ jumps this is a union of $p$ component arcs, the petals
[1, Definitions 2.1--2.2; 4,5]. Following Brown's convention after Definition 2.2,
one may take every jump value to be the right-hand limit without changing the
closed flower. Away from the endpoints, the arcs and their half-turn translates
are complementary: on a continuity interval the selector chooses one of the two
local inverse branches and the half-turn chooses the other. Consequently no point
antipodal to a point of the flower lies in its interior, including when that point
of the flower is an endpoint (use one-sided limits).

For a nonempty finite set $Y$ disjoint from $Y+1/2$, color its points red and
their antipodes blue. The minimum supporting petal count equals the number
of **red runs** in this cyclic list, i.e. half the total number of color changes.
Because the half-turn $x\mapsto x+1/2$ preserves cyclic orientation and exchanges
red and blue, crossing from any non-boundary point to its antipode traverses an
odd number of color-change boundaries; that count equals half the total number of
color changes and hence equals the number of red runs, which is therefore odd.
To see the lower bound, call an open cyclic gap between two consecutive red points
*obstructed* if it contains a blue point. Any flower containing $Y$ cannot contain
a blue point in its interior: even if the blue point happens to lie on the boundary
of a petal, one of its two local sides is exterior to the flower, and since the
blue point lies strictly between the two red endpoints, the flower's complement
must contain a nonempty open subinterval inside every obstructed gap. No single
complementary component can serve two distinct obstructed gaps without containing
a red point. For a nonempty proper finite union of closed component arcs on the
circle, the number of petals equals the number of complementary components, which
is therefore at least the number of obstructed gaps, i.e., the number of red runs.
Conversely, mark the midpoint of every gap at a color change; the half-turn maps
this midpoint set to itself. Close the arcs around the red runs between successive
midpoints. Off the boundary each antipodal pair has exactly one point in these
arcs; at each antipodal pair of endpoints, choosing the inverse branch from the
positive (right-hand) base side yields a right-continuous admissible selector with
one jump per antipodal boundary pair and exactly as many petals as red runs.
Brown's period-4 example and pinned notebook [8, raw lines 54--70] count precisely
red-to-blue transitions with wraparound, matching this one-direction switch
convention rather than the total switch count.

For the three rows set $N=8191,8190,16380$, respectively; let $m=2N$. In
units of $1/m$ the minimum spacings of the united two-color list and of the
red points alone are $(45,90),(126,252),(620,1240)$, respectively. These are
small exact calculations: order the residues $2w$ and $(2w+N)\bmod m$, with
$w=(N/(2^L-1))(2^is\bmod(2^L-1))$, $0\le i<L$. The red runs number $5,7,9$;
there are $L$ distinct red points. For example, in orbit order the first row's
red numerators over $8191$ are
$$241,482,964,1928,3856,7712,7233,6275,4359,527,1054,2108,4216.$$

Set $\delta=1/1024$ and $U=\{d(x,O)<\delta\}$. Every flower with fewer than
$p$ petals misses at least one of the $L$ balls making up $U$: choosing one
point from each would preserve the entire cyclic colored order since the
minimum two-color spacing exceeds $2\delta$. This is stronger than forbidding
containment of the whole neighborhood. If two consecutive iterates remain
in $U$, their nearest orbit labels must follow the true orbit, since the
orbit-label spacing exceeds $3\delta$ and $T$ is 2-Lipschitz. Thus $L$
successive iterates in $U$ would visit all the balls. If $\mu$ is invariant
and carried by a flower as above, almost all its points and all their forward
iterates belong to that flower (countable intersection of full-measure sets).
Hence $\sum_{i=0}^{L-1}1_{U^c}(T^ix)\ge1$ almost surely, and invariance gives
$$\mu(U^c)\ge 1/L.\tag{1}$$
No ergodicity, atomicity or recurrence assumption has entered.

## 3. An integer certificate on the double mesh

Here are the details for independently generating and checking the finite
certificate. They specify the piecewise affine rational function $g$ itself;
no fitted real-valued vector is an input. Put $S=10^{24}$, $e=10^{-9}$,
$h=1/m$, and $\kappa=2,25,25$ in the three rows. Write
$B=L^{-1}\sum_{o\in O} f(o)$. The following are strict enclosures:
$$ b/10^6 < B < (b+1)/10^6,\qquad
b=43230636,301941856,173785412,$$
respectively. These are bounds for the orbit average, not assertions that the
average itself is rational.

First enclose $\pi$ by Machin's identity
$\pi=16\arctan(1/5)-4\arctan(1/239)$. Indeed $\tan(2\arctan(1/5))=5/12$
and $\tan(4\arctan(1/5))=120/119$; subtracting $\arctan(1/239)$ gives
tangent one in the first quadrant. The 28-term alternating arctangent sum
and that sum plus its next term bound each arctangent. Combine bounds with
the signs shown to get $l<u$ for $\pi$. To approximate the step $\pi/N$,
put $t=l/N$. For cosine (parity $d=0$) and sine ($d=1$), sum terms
$(-1)^j t^{2j+d}/(2j+d)!$, $0\le j\le8$. The sum is an upper bound, the
sum minus $t^{18+d}/(18+d)!$ a lower bound, since $0<t<1$. Enlarge each
bound by $(u-l)/N$ in the outward direction (both functions are 1-Lipschitz).
Multiply the lower bounds by $S$ and take floors to give integers $C,D$.
The scaled upper bounds are at most $C+2,D+2$ respectively (verified
directly before generating the table).

Starting at $(X_0,Y_0)=(S,0)$ use integer floor in
$$X_{j+1}=\lfloor (CX_j-DY_j)/S\rfloor,\qquad
Y_{j+1}=\lfloor (DX_j+CY_j)/S\rfloor.$$
In units of $S$, the complex step error is below $3/S$ and each floor-pair
error below $2/S$. By induction the vector error at step $j\le m$ is at most
$8j/S$: the preceding vector has norm below 2 since $8m<S$, and the true
rotation is an isometry. In particular this bound does not rely on rounding
trigonometric library calls. For each node $z_j=j/m$, let $P_j$ be the integer
sum using $X_{rj\bmod m},Y_{rj\bmod m}$ in the Fourier formula, with the actual
signed coefficients. Put $H=8m\sum |a|$, summing all coefficient magnitudes.
Then $|P_j-S f(z_j)|\le H$. With $W=NO$, the integers for the orbit on the
coarse mesh, set $b_0=\lfloor L^{-1}\sum_{w\in W}P_{2w}\rfloor$.
Bounding each summand by $P_{2w}\pm H$ gives the claimed rational enclosures.

To construct $g$, define $d_j=m\,d(z_j,O)$, a nonnegative integer, and
$Q_j=P_j+\lfloor\kappa S d_j/m\rfloor-b_0$. The following recurrence has
exactly 80 simultaneous updates; its convergence is neither used nor claimed.
Indices of arrays of length $N$ wrap around. Initialize $G_i=0$. Each time,
form $A_{2i}=G_i$, $A_{2i+1}=\lfloor(G_i+G_{i+1})/2\rfloor$, and set
$$G_i^{\rm new}=\max(G_i,A_i+Q_i,A_{i+N}+Q_{i+N}),\quad 0\le i<N.$$
Let $g$ interpolate the final values $G_i/S$ linearly on the circle.
This construction merely proposes the certificate. The following independent
check is what certifies it: for each $0\le j<m$, put $i=\lfloor j/2\rfloor$ and
$$D_j=2(P_j-G_{j\bmod N}-b_0+2H+1)+G_i+G_{(i+(j\bmod 2))\bmod N}.$$
The final two terms evaluate twice the **exact** interpolant, without rounding.
The first two error allowances cover $f(z_j)$ and $B$. Thus
$$m D_j+2\kappa S d_j\le 2mSe\quad(0\le j<m)\tag{2}$$
implies $f(z_j)+g(z_j)-g(Tz_j)\le B+e-\kappa d(z_j,O)$.

The maxima of the left side of (2), with no omitted cells, are:

| $N$ | $m$ | maximum integer | $M=40\sum |a|r^2$ |
|---:|---:|---:|---:|
|8191|16382|1846404799652|38360|
|8190|16380|15679308173280|693840|
|16380|32760|61915098330160|735440|

Here $r$ is the frequency of each coefficient. For reproducibility, a minimal
enumeration for the last table is:

```
m = 2*N
d[j] = min(min((j-2*w) mod m, (2*w-j) mod m) for w in W)
G = [0]*N
repeat 80 times:
    A[2*i] = G[i]
    A[2*i+1] = (G[i]+G[(i+1) mod N]) div 2
    G = [max(G[i], A[i]+Q[i], A[i+N]+Q[i+N]) for i = 0,...,N-1]
return max(m*D[j] + 2*kappa*S*d[j] for j = 0,...,m-1)
```

The accompanying verifier also exhausts every subset of $1$ through $n$ cyclic
gaps between successive reds as candidate locations to break arcs. No such
subset contains all the gaps with blue interior marks (respectively 377, 1585
and 3301 subsets checked). No continuous placement of petal endpoints is lost
by this necessary test.

## 4. Off-grid inequalities, strict calibration and locking

Write $R_g=f+g-g\circ T$. On a mesh interval of length $h$, both piecewise
affine terms are affine: including the half-nodes is essential here.
Since $(2\pi)^2<40$, $|f''|\le M$. Relative to the chord the excess of
$R_g$ at distance $t$ from the left endpoint is at most
$Mt(h-t)/2$ by convexity after a quadratic correction.

If neither endpoint is in $O$, both endpoint distances from $O$ are at least
$h$. Hence by (2) the chord is at most $B+e-\kappa h$. If an endpoint is in
$O$, the other has distance $h$, and the deficit in the chord relative to $B+e$
is at least $\kappa$ times the distance to the orbit endpoint. Since
$\kappa>Mh/2$ in every row, $R_g\le B+e$ globally. For points outside $U$,
both endpoints have distance at least $\delta-h$. Direct substitution gives
$$\kappa(\delta-h)-e-Mh^2/8>\eta,\qquad \eta=1/1024.$$
Thus $R_g\le B-\eta$ outside $U$. Integrals of the bounded coboundary vanish.
By (1) any small-flower invariant probability has integral at most
$B-c$ with $c=(\eta-(L-1)e)/L$. This already separates it from the orbit,
whether or not the orbit is known to maximize.

To prove the stronger uniqueness statement, we remove the tiny endpoint
errors exactly. Label the orbit $o_i=T^i o_0$. Let $b_i=R_g(o_i)-B$.
Their sum is zero and each is at most $e$. Every partial sum is bounded in
absolute value by $Le$ since the sum of the positive parts is at most $Le$.
Define a piecewise affine correction $v$ on the coarse mesh by $v(o_0)=0$,
$v(o_{i+1})=v(o_i)+b_i$, and zero at off-orbit coarse nodes. This is consistent
round the cycle and $\|v\|_\infty\le Le$. Unlike $g$, this auxiliary correction
need not be rational. Now $R_{g+v}=B$ at orbit nodes; at all other half-mesh
nodes it is at most $B-a d(z_j,O)$, where
$$a=\kappa-(1+2L)e/h > Mh/2.$$
This follows from $d(z_j,O)\ge h$ off the orbit. On a cell incident to $O$
the chord deficit is at least $at$, with $t$ the distance to that endpoint;
the curvature loss is at most $Mht/2$. On a cell not incident to $O$, let
$D$ be the interpolated endpoint distance from $O$. Then $D\ge h$,
$d(x,O)\le D+h\le2D$, and the curvature loss is at most $MhD/8$. In particular,
with $\lambda=\min(a-Mh/2,(a-Mh/8)/2)>0$ we obtain globally
$$R_{g+v}(x)\le B-\lambda d(x,O).\tag{3}$$
The orbit law attains $B$ and any attaining probability must be supported
on $O$. Invariance on a single cycle forces equal masses. This proves uniqueness.

Once (3) holds, qualitative Lipschitz locking already follows from the general
integrated-distance criterion of Bochi and Zhang [9, Lemma 2 and Proposition 1],
which bounds the Wasserstein distance from the periodic orbit law $\rho$ to any
invariant law $\nu$ by $C_\rho\int d(x,O)\,d\nu$. Independently of that
qualitative result, our explicit pointwise certificate (3) yields an explicit
perturbation radius directly: for any added potential $q$, let $\bar q$ be its
orbit average and define another coarse interpolant $v_q$ by the preceding
partial-sum construction with $q(o_i)-\bar q$ in place of $b_i$. Its norm is at
most $L\operatorname{osc}(q)$, so its Lipschitz constant is at most
$2NL\operatorname{osc}(q)\le NL\operatorname{Lip}(q)$ (since $\operatorname{diam}\mathbb T=1/2$).
The function $q+v_q-v_q\circ T-\bar q$ vanishes on $O$ and has Lipschitz
constant at most $(1+3NL)\operatorname{Lip}(q)$. If this is strictly smaller than
$\lambda$, adding it to (3) proves that the same orbit still uniquely maximizes.

## 5. Odd covers

Let $H_k x=kx$ with $k$ odd and positive, and take the cubic $f$ from the
first row. For $K=H_k^{-1}O$, doubling permutes $K$: it acts cyclically on
the base and bijectively on every $k$-point fiber since 2 is invertible
modulo $k$. The uniform law on the $13k$ points of $K$ is invariant and
projects to the orbit law. Every invariant law projects to an invariant
law under $H_k$, since $H_kT=TH_k$. Thus the uniform law maximizes
$f\circ H_k$. In fact the maximizing laws are precisely the invariant
probabilities on $K$, by the uniqueness proved downstairs.

As $x$ traverses the circle, $kx$ traverses it $k$ times. Oddness ensures
$H_k(x+1/2)=H_k(x)+1/2$. The two-color word for $K$ is the base word repeated
$k$ times, so $K$ requires exactly $5k$ petals. The precomposition has
only the odd frequencies $k,3k$. For $n\ge9$ odd choose
$k=2\lfloor(n-3)/6\rfloor+1\ge3$. Then $3k\le n\le3k+4<5k$.
The three direct certificates fill $n=3,5,7$. In particular the cubic alone,
without lifting, does **not** give a counterexample at order five.
This proves Theorem 2.

## 6. Relation to earlier work

Brémont's finite flowers address optimization for circle dynamics [4];
Harriss and Jenkinson [5] study flattenability on a prescribed flower.
Contreras [6] proves generic periodic optimization in a Lipschitz space,
and Gao, Shen and Zhang [10] study typical periodic optimization and
Sturmian-like structure for smooth and analytic potentials over analytic
expanding circle maps; neither determines the petal count of a specified
low-order Fourier slice. Jenkinson and Pollicott's Sturmian analysis for a
matrix joint spectral radius [7] involves a different potential family. As noted
in Section 4, qualitative locking from a linear integrated distance penalty is
due to Bochi and Zhang [9, Lemma 2]. The use of a coboundary to certify a
maximum is classical; the integer witnesses, off-orbit penalties, explicit
locking radii, and odd-cover conclusion are the points of the construction here.

In the numerical illustration paragraph of both v1 and the online published
article [1], the displayed cubic formula repeats the fundamental-frequency sine
in its final term, whereas Conjecture 5.2 itself uses the third harmonic
$\sin(6\pi x)$ and the pinned notebook [8, raw lines 104--119] evaluates that
third harmonic while maximizing over a finite orbit list. The stored output in
[8, lines 126--145] records 39,105 one-petal and 10,895 three-petal wins from
50,000 random directions (we inspected this stored tally rather than rerunning
the random draws). Nothing here disputes the reported finite sample: a
polynomial exposing a rare maximizing orbit can be missed by random directions.
The proof above uses the actual third harmonic and applies to all invariant
laws.

### References

1. M. Brown, *Expanding maps on flowers, interval exchange transformations,
   and ergodic optimization*, Dynamical Systems, online 6 October 2026.
   [Publisher](https://doi.org/10.1080/14689367.2026.2739214);
   [preprint v1](https://arxiv.org/abs/2605.06962v1).
2. *Open Math Agents*, [proof for the unrestricted zero-coefficient statement,
   pull request 109285](https://github.com/lefttosolve2/open-math-agents/pull/109285).
3. T. Bousch, *Le poisson n'a pas d'arêtes*, Ann. Inst. H. Poincaré
   Probab. Statist. 36 (2000), 489--508.
   [Article](https://www.numdam.org/article/AIHPB_2000__36_4_489_0.pdf).
4. J. Brémont, *Finite flowers and maximizing measures for generic Lipschitz
   functions on the circle*, Nonlinearity 19 (2006), 813--828.
   [Article](https://doi.org/10.1088/0951-7715/19/4/003).
5. E. Harriss and O. Jenkinson, *Flattening functions on flowers*,
   Ergodic Theory Dynam. Systems 27 (2007), 1865--1886.
   [Preprint](https://arxiv.org/abs/0711.0802).
6. G. Contreras, *Ground states are generically a periodic orbit*, Invent.
   Math. 205 (2016), 383--412. [Preprint](https://arxiv.org/abs/1307.0559).
7. O. Jenkinson and M. Pollicott, *Joint spectral radius, Sturmian measures
   and the finiteness conjecture*, Ergodic Theory Dynam. Systems 38 (2018).
   [Preprint](https://arxiv.org/abs/1501.03419).
8. M. Brown, *Interlacing numbers*, computational notebook at pinned commit
   `069c4c6e7442ff36ae86b21173b50822974cb355` (SHA-256
   `2e1fe39424c976b991c91324b797d78e5886aeaab8b2afbe116e7716bf77b763`),
   [calculate_ilns.ipynb](https://github.com/mbrown60/interlacing_numbers/blob/069c4c6e7442ff36ae86b21173b50822974cb355/calculate_ilns.ipynb).
9. J. Bochi and Y. Zhang, *Note on robustness of periodic measures in ergodic
   optimization*, research note, 21 January 2015, Lemma 2 and Proposition 1.
   [Text](https://personal.science.psu.edu/jzd5895/docs/lock.pdf).
10. B. Gao, W. Shen and Y. Zhang, *Typical periodic optimization for smooth
    potentials on expanding circle maps*, [arXiv:2501.10949](https://arxiv.org/abs/2501.10949), 2025.
