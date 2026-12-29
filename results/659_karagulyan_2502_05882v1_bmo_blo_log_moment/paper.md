# A logarithmic radial moment at the endpoint for maximal averages

## Statements

Let $A_B g=|B|^{-1}\int_Bg$. Write $\|g\|_* =\sup_B A_B|g-A_Bg|$ and $\|g\|_L=\sup_B(A_Bg-\mathop{\rm ess\,inf}_B g)$, with ordinary, ordered essential infimum. Note that in the abstract setting of Karagulyan [1] the lower oscillation is printed with the essential infimum of $|f|$ rather than $f$ (although its stated identity between the two oscillation definitions is not valid for general sign-changing data); the two conventions coincide on all nonnegative maximal outputs, as well as on our nonnegative inputs $f_D$ and $F$, whereas our signed diagonal $\mathrm{BLO}\to\mathrm{BLO}$ theorem in Section 2 uses ordinary ordered $\mathrm{BLO}$ on the input. Balls are Euclidean unless a different basis is specified. Logarithms below have base two. Statements of boundedness for maximal functions are contingent on the function not being identically infinite.

1. Let $0\ne\phi\ge0$ be a bounded integrable radial nonincreasing density on $\mathbb R^d$. Then
$$
   M_\phi f(x)=\sup_{r>0}\int |f(x+rz)|\phi(z)\,dz
$$
   is bounded from BMO to BLO **if and only if** $\int\phi(z)\log(2+|z|)\,dz<\infty$. The same criterion holds for the nontangential supremum, with centers displaced by less than $r$, when $\phi$ is constant on the unit ball. For a class of centered kernels the bare numerical value of this one-sided moment is not by itself a dimension-only bound for the norm.
2. By contrast, the centered operator is bounded from BMO to BMO, and from ordinary real-valued BLO to BLO, for every such integrable density, with bounds $C_d\|\phi\|_1$. These two assertions also hold for the nontangential variant with the flat core.
3. In the class of doubling ball bases and kernel–basis couples of Karagulyan [1], the logarithm is necessary for a guarantee over **all** couples controlled by the specified nonincreasing envelope. For each integrable envelope with infinite logarithmic moment, a fixed couple on a fixed probability space violates both the local lower-oscillation inequality and the global norm inequality. Its inputs may even have uniformly bounded BLO; both the BMO and BLO norms of their images are unbounded. One integrable BLO input on the same space also gives a finite maximal function outside BMO.

Failures of the estimates are witnessed by bounded test functions; gluing also gives individual inputs whose outputs are finite (indeed, satisfying even the stronger condition that the ordinary Hardy–Littlewood maximal function is everywhere finite, matching both the unsubscripted $M$ printed in arXiv:2502.05882v1 and $M_\phi$ in the published journal edition [1]) yet lie outside the target space. No everywhere-infinite output is used. For a single abstract couple a loose upper envelope is not a necessary condition on its actual kernels.

## 1. A dilation cannot remove dispersion in log radius

Normalize $\int\phi=1$; general mass acts by scalar multiplication. Put
$$
 F_N(x)=(N-|\log |x||)_+,\qquad F_N(0)=0,\qquad N=1,2,\dots .
$$
These are nonnegative continuous compactly supported functions. Write $v_d=|B(0,1)|$. If $B=B(c,R)$ and $|c|\ge2R$, the range of $\log|x|$ on $B$ has length at most $\log 3$. Otherwise compare with $\log(3R)$: integration on the larger ball $B(0,3R)$ bounds the mean absolute error by $3^d/(d\ln2)$. The tent is 1-Lipschitz on log radius, and the mean deviation from the mean is at most twice that from any constant. Thus $\sup_N\|F_N\|_*\le 2\max(\log 3,3^d/(d\ln2))$. In dimension one the rational bound 12 applies to **all** intervals, not just dyadic ones. On the unit ball the mean of $N-F_N$ is at most $1/(d\ln 2)$.

Let $Z,Z'$ be independent with density $\phi$, $Y=\log|Z|$, $Y'=\log|Z'|$. The translation-invariant truncated distance $\rho_N(u,v)=\min(N,|u-v|)$ is a metric. For every real $s$,
$$
 \mathbb E\rho_N(Y,-s)\ \ge\ \tfrac12\mathbb E\rho_N(Y,Y')=:D_N .
$$
Indeed use the triangle inequality through $-s$, then independence and identical distributions. At the origin a dilation by $r$ gives exactly $N-\mathbb E\rho_N(Y,-\log r)$; hence $M_\phi F_N(0)\le N-D_N$, simultaneously for every dilation. If the positive logarithmic moment is infinite, pick $C$ with $\Pr(|Y'|\le C)>0$: the contribution of $Y>C+1$ proves $\mathbb E|Y-Y'|=\infty$. Monotone convergence gives $D_N\to\infty$.

Each translated average has modulus of continuity bounded by that of $F_N$, uniformly in radius. So does its supremum; in particular the origin gives a valid **upper** bound for the essential infimum on the unit ball. Dominated convergence as $r\downarrow0$ gives $M_\phi F_N\ge F_N$. Consequently
$$
 \|M_\phi F_N\|_L\ge D_N-1/(d\ln2).
$$
This is a genuine lower oscillation, not just a large value of an integral. For the nontangential operator replace $Y$ by $\log|Z+v|$, $|v|<1$. Uniformly in $v$, restrict one independent sample to $|Z'|\le R$ of positive probability and the other to $|Z|>2(R+2)$. Their log-distance is at least $\log((|Z|-1)/(R+1))$ there. The same truncated-distance argument therefore gives divergence uniformly in the displacement.

**A single Euclidean input outside the target.** This is not only a failure of uniform estimates. Place $x_j=10j e_1$ and $G_j(x)=F_j(2^j(x-x_j))$, $j\ge1$. Each bump is supported on the unit ball about $x_j$ and there is dominated by $\log(1/|x-x_j|)$, so its integral is bounded independently of $j$. The sum $G=\sum_j G_j$ is locally bounded and belongs to BMO: balls of radius at most two meet at most one support, while larger balls meet at most $C(1+R)$ supports and have volume $v_d R^d$, so have uniformly bounded mean. All maximal outputs are finite since local ball averages are finite near each point and large ball averages are uniformly bounded. Here use the radial layer-cake representation described below (cf. Grafakos [4, Theorem 2.1.10] for pointwise radial domination, though pointwise upper domination alone cannot yield lower-oscillation counterexamples): each component ball contains the evaluation point, also for nontangential flat-core kernels, so a supremum is bounded by the uncentered ball maximal function.

On the unit ball about $x_j$, that same representation gives $M_\phi(G-G_j)\le C_d$: a small ball containing the evaluation point cannot see other supports, and on large ones their means are bounded as above. On $B(x_j,2^{-j})$ the mean of $M_\phi G$ is at least $j-1/(d\ln2)$, whereas its essential infimum is at most $j-D_j+C_d$ by subadditivity, dilation invariance, and continuity of the single-bump output. Use the corresponding uniform displacement deficit for the nontangential case. These differences tend to infinity, proving $M_\phi G\notin\mathrm{BLO}$ with a single everywhere-finite maximal function.

For sufficiency one may compare to an ordinary ball maximal function. The layer-cake representation of a radial decreasing density gives a probability measure $\nu$ on $(0,\infty)$ such that $Z=TU$ in law, where $T\sim\nu$ and $U$ is independent uniform on the unit ball. Explicitly, take its superlevel balls of radii $t(s)$, weighting each radius by $v_dt(s)^d\,ds$. Since the density is bounded, the negative log-radius moment at zero is finite; the positive part is the assumed moment. Also $\mathbb E|\log|U||=1/(d\ln2)$; thus $\mathbb E|\log T|<\infty$. For any $a>0$, concentric-ball telescoping gives
$$
 |A_{B(x,rt)}g-A_{B(x,ra)}g|
 \le C_d(1+|\log(t/a)|)\|g\|_* .
$$
This follows by doubling the smaller radius until the larger radius is reached, using the volume ratio bound on each step. Apply with $g=|f|$, for which $\|g\|_*\le2\|f\|_*$, and integrate before taking the supremum. The difference from the centered ball maximal function is bounded uniformly by $C_d(1+\mathbb E|\log(T/a)|)\|f\|_*$ whenever the maxima are finite; the two inequalities persist in the extended sense. To avoid relying on the disputed uniform coefficient in (1.5) of [1], invoke Bennett [2] for the uncentered ball maximal $\mathrm{BMO}\to\mathrm{BLO}$ estimate. The centered ball version follows immediately because for any $x\in\mathbb R^d$ and $r>0$, any two balls of radius $r$—one centered at $x$ and one merely containing $x$—both lie inside $B(x,3r)$, so their averages of $|f|$ differ by at most a dimensional multiple of $\|f\|_*$; taking suprema and using bounded perturbation yields the centered ball estimate (and equivalent cube versions follow by the same bounded-volume-ratio comparison in both directions). For the nontangential variant keep the same displaced center and take $a=1$; the comparison operator is the uncentered ball maximal function. A bounded perturbation changes the BLO seminorm by at most twice its uniform bound.

**An explicit kernel.** In dimension one put mass $1/2$ uniformly on $[-1,1]$; on $2^{k-1}<|z|\le2^k$, $k\ge1$, put mass $p_k=1/(2k(k+1))$ uniformly. Shell length is $2^k$; the density is even, bounded, flat on the core and nonincreasing. Its total mass is one, but its positive logarithmic moment is infinite. Pairing the core and the exterior in either order yields
$$
 D_N\ge\tfrac12\sum_{k\ge1}p_k\min(N,k-1)
 =\tfrac14\sum_{j=2}^{N+1}\tfrac1j.
$$
Thus for $N=2^m$ the output BLO norm is at least $m/8-2$. The unweighted hypothesis holds for this **one fixed translation-invariant kernel**. To realize it literally as an interval KB-couple, use centered intervals with $B=B(c,r)$, $\phi_B(x)=r^{-1}\phi((x-c)/r)$. The distance ratio outside is $(1+|x-c|/r)/2$, and is one inside. One can use $\omega(t)=\phi(2t-1)/\phi(0)$ for $t\ge1$, taking endpoint values consistently. It is nonincreasing with $\omega(1)=1$, and therefore automatically satisfies the source doubling inequality $\omega(2t)\le c_0\omega(t)$ with $c_0=1$ by monotonicity (no reverse inequality or continuity at jumps is imposed in [1]); change of variable gives finite mass and divergent log moment. The intervals centered at $x$ have the covering property with factor two; the lower and upper kernel bounds both hold with constant $2\phi(0)$.

**The numerical constant depends on scale dispersion.** The centered operator is unchanged by renormalized dilation of its kernel, unlike its one-sided log moment. In fact let $\phi^{(N)}$ be the equal mixture of uniform densities on $[-1,1]$ and $[-2^{-N},2^{-N}]$. The printed moment is at most $\log3$ for every $N$. An independent pair landing respectively in the narrow component and the outer half of the wide component has probability $1/8$ in a prescribed order. Its log-separation is at least $N-1$. Thus $D_N\ge(N-1)/8$. This contradicts a dimension-only coefficient times that moment **uniformly over centered kernels as literally stated** in (1.5) of the v1 PDF and the published journal edition of [1] (labeled (1.6) in the arXiv HTML rendering); it does not contradict fixed-kernel sufficiency. A valid scale-invariant upper estimate uses $1+\inf_a\mathbb E|\log(T/a)|$ as above, times the kernel mass. No uniform height bound is imposed in Theorem 1.1 of [1].

## 2. The two diagonal Euclidean bounds

Retain the unit mass normalization. Write $g=|f|$. Fix $D=B(c,R)$ and $h=A_{4D}g$. In the representation by ball averages, replace a component of radius $s=rt\le R$ by the number $h$, and a component of radius $s>R$ by $A_{B(c,s)}g$ (a small-versus-large localization antecedent for ordinary maximal averages appears in Bennett–DeVore–Sharpley [3, §4, Theorem 4.2], though it does not give lower-oscillation counterexamples). After integration and supremum over $r$, this defines a single extended-real number $b_D\in[0,\infty]$, independent of $x\in D$. For measurability of $M_\phi f$, approximate $g$ monotonically from below by bounded compactly supported truncations: convolution with a translated/dilated $L^1$ kernel is continuous in $x$ for each truncation and each fixed parameter, so the resulting supremum is lower semicontinuous.

For the centered version the component centers are $x$. In the nontangential version they are $x+u$, $|u|<r$, and $t\ge1$ almost surely because the density has a flat core. Thus each component ball contains $x$. Small components lie inside $4D$, where the error is bounded by the uncentered ball maximal function $H((g-h)1_{4D})(x)$. Large components and their replacement lie inside $B(c,4s)$ with volume ratio at most $4^d$, so their difference of means is at most $2\cdot4^d\|g\|_*$. Therefore, before taking any difference of possibly infinite quantities, the two one-sided extended-real inequalities hold for every $x\in D$:
$$
 M_\phi f(x)\le b_D + H((g-h)1_{4D})(x) + 2\cdot4^d\|g\|_*,\qquad
 b_D \le h + M_\phi f(x) + 2\cdot4^d\|g\|_*.
$$
Indeed, for the second inequality at any point $y\in D$, compare only the large replacement components with the zero-displacement components centered at $y$ (the remaining nonnegative terms only increase $M_\phi f(y)$), while the small replacements contribute at most $h$. On any ball $D$ containing a point $y$ where $M_\phi f(y)<\infty$, this immediately yields $b_D\le h + M_\phi f(y) + 2\cdot4^d\|g\|_* < \infty$. Since $H((g-h)1_{4D})$ is finite a.e. on $D$ (its mean on $D$ is $O_d(\|g\|_*)$ by the strong $L^2$ maximal theorem and the $L^2$ John–Nirenberg estimate on $4D$), the first one-sided inequality gives $M_\phi f(x)<\infty$ a.e. on $D$. Exhausting $\mathbb R^d$ by balls containing the initial finite point shows $M_\phi f<\infty$ a.e. on $\mathbb R^d$, so every ball $D$ contains a finite point and hence has $b_D<\infty$. Once both $b_D$ and $M_\phi f(x)$ are finite a.e. on $D$, subtracting yields
$$
 |M_\phi f(x)-b_D|\le H((g-h)1_{4D})(x)+2\cdot4^d\|g\|_*\qquad\text{a.e. }x\in D.
$$
There is no log moment in this estimate. Doubling the mean error on $D$ proves BMO-to-BMO boundedness without assuming everywhere finiteness for arbitrary BMO inputs.

For ordinary real-valued BLO input put $K=\|f\|_L$ and $S=\mathop{\rm ess\,sup} f^-$. If $S>0$, for every $0<H<S$, sufficiently large balls centered at a given $x$ contain a positive-measure subset where $f<-H$. On such balls $A_B|f|\ge-A_B f\ge H-K$. Fatou’s lemma on the radius mixture as $r\to\infty$ gives $M_\phi f(x)\ge H-K$; thus non-identical infinity forces $S<\infty$. For $S=0$ the same lower bound $S-K$ is automatic. Let $L(x)=\max(S,f(x))$, which is nonnegative. At almost every $x$, for every ball $B\ni x$, $f(x)\ge\mathop{\rm ess\,inf}_B f$ (use a countable base or Lebesgue differentiation). Then
$$
 A_B(|f|-L(x))_+\le A_B(f-f(x))_+\le K .
$$
All component balls contain $x$; hence $M_\phi f(x)\le L(x)+K$. Shrinking the centered components and applying Fatou at Lebesgue points gives $M_\phi f(x)\ge |f(x)|$ a.e. Together $L-K\le M_\phi f\le L+K$. Since truncation from below does not increase the ordinary BLO seminorm, $\|M_\phi f\|_L\le3K$. This proof explicitly handles the absolute value in the operator for signed input.

## 3. Two terminal atoms on one fixed probability space

Fix a nonincreasing envelope $\omega:[1,\infty)\to[0,1]$, $\omega(1)=1$, with $\int_1^\infty\omega<\infty$ but $\int_1^\infty\omega(t)\log(1+t)\,dt=\infty$. Note that $\omega(2t)\le c_0\omega(t)$ holds automatically with $c_0=1$ by monotonicity. Comparison on intervals $[2^j,2^{j+1})$, in both directions with a one-index shift, gives
$$
 \sum_{j\ge1}2^j\omega(2^j)<\infty,\qquad
 \sum_{j\ge1}j2^j\omega(2^j)=\infty.
$$
Choose $c>0$ so that $p_j=c2^j\omega(2^j)$ have total at most $1/2$.

Form a binary tree of cells rooted at mass one. At every node on a single infinite spine, one child continues the spine; the other child splits once more into two terminal atoms, one designated good and the other bad. All splits halve mass. The space consists of all terminal atoms, with these masses, and has total mass one (the limiting spine has mass zero and is omitted). Its balls are all the tree cells, with all containing balls admissible at each point. They are nested or disjoint; every measurable set is a countable union of atomic balls. For the ball-basis constants of [1, Definitions 1.1–1.3]: the parent (or the root itself when $B$ is the root) is a hull with constant $K=2$, the doubling condition holds with upper parameter $\eta=3>2$ (every proper cell $B$ has parent of mass $2\mu(B)\in[2\mu(B),3\mu(B)]$), and regularity holds with $\theta=1/2$ (any cell $A$ meeting $B$ with $\mu(A)\ge\mu(B)$ contains $B$, so $\mu(A\cap B^*)\ge\mu(B)\ge\frac12\mu(B^*)$). Both basis-structure axioms G1 and G2 hold with all containing cells admissible and inflation factor $1$.

For a depth-$h$ cell $B$ other than a good singleton, put probability $p_j$ uniformly, relative to the space measure, on the $j$-th ancestral shell $B^{(j)}\setminus B^{(j-1)}$, $1\le j\le h$, and the remaining $q_h=1-\sum_{j=1}^hp_j\ge1/2$ uniformly on $B$. On good singletons put all mass on the singleton. The kernels integrate to one and belong individually to $L^1\cap L^\infty$. On shell $j$, $d(x,B)/\mu(B)=2^j$ and the kernel density is $2c\,\omega(2^j)/\mu(B)$; on $B$ the density lies between $1/(2\mu(B))$ and $1/\mu(B)$. Thus the exact kernel axioms of [1, Definition 1.4] hold uniformly across all depths with the explicit constants $c_1=1/2$ and $c_2=\max(1,2c)$ (there is no additional operative constraint involving the named $c_3$).

Choose a bad atom of depth $D\to\infty$. Let $A_i$ be its depth-$i$ ancestor, and $f_D=\sum_{i=1}^D1_{A_i}$. On any cell disjoint from the path, $f_D$ is constant; on $A_h$, $h<D$, its infimum is $h$ and its mean is $h+1-2^{-(D-h)}$. Hence $\|f_D\|_L\le1$, $\|f_D\|_*\le2$. At the good sibling, the compact singleton gives maximal value at least $D-1$. At the bad atom the only competitors are the $A_h$, $0\le h\le D$. Their averages are exactly
$$
 V_h=q_h(h+1-2^{-(D-h)})+\sum_{j=1}^h p_j(h-j).
$$
For $s=\lfloor D/2\rfloor$, if $h<s$ then $V_h\le h+1$. If $h\ge s$, the core average never exceeds $D$, and the first $s$ shells cost at least $\sum_{j=1}^s j p_j$ relative to $D$. Therefore
$$
 M f_D(\mathrm{bad})\le D-L_D,\qquad
 L_D=\min\{D-s-1,\ \sum_{j=1}^s j p_j\}\ \longrightarrow\ \infty .
$$
The two siblings have equal mass and form a ball. There the output's mean oscillation and its lower mean oscillation (under both the ordered and absolute-value $\mathrm{INF}$ conventions, since $Mf_D\ge0$) both equal one half of the absolute jump, at least $(L_D-1)/2$. For $\alpha=3/4$, every admissible subset with measure strictly greater than $\alpha$ of this ball contains both atoms: its lower quantile oscillation is the entire jump. The local sharp quantity on the right-hand side is at most two. This disproves the proposed replacements on a probability space with one fixed couple, for both global norms and the precise local inequality.

**One input can fail membership on the probability space.** Write $S_i$ for the depth-$i$ spine cell and set $F=\sum_{i\ge1}1_{S_i}$. This is finite on every atom and has integral one. On $S_h$ its infimum is $h$ and its mean is $h+1$; elsewhere it is constant. Thus $\|F\|_L=1$ (under both ordered and absolute-value conventions since $F\ge0$). A sibling pair of depth $D=k+2$ branches off the spine at $S_k$ and has value $k$ on both atoms. Along the bad atom’s path, a depth-$h$ core has mean at most $h+1$. Shell $j$ has mean at most $h-j+2$: at the ancestor of depth $h-j$ the other child is usually a constant side cell, and even if that other child continues the spine its mean is the ancestor depth plus two. Thus every competitor is at most $h+2$; with $s=\lfloor D/2\rfloor$, those with $h\ge s$ cost at least $\sum_{j=1}^s jp_j$ below $D+2$. The good atom can recover $k=D-2$ exactly from its singleton. The resulting absolute jump is at least $\min(D-s,\sum_{j=1}^s jp_j)-4$ for large $D$. All outputs are finite: any atom has only finitely many candidate cells, each with bounded kernel and integrable input (and the ordinary averaging maximal function is likewise finite at every atom). Therefore $M F$ belongs to neither BLO nor BMO. The bounded family above gives quantitative tests as well.

For an example independent of the abstract construction, the Euclidean fixed kernel in Section 1 already defeats the local conclusion: on $[-1,1]$, half the interval has $|x|\in[1/2,1]$, so the maximal output is at least $N-1$ there; its essential infimum is at most $N-D_N$. Any subset of relative measure greater than $3/4$ with the same infimum must have oscillation at least $D_N-1$. Conversely, for an integrable envelope with finite logarithmic moment, the abstract estimates are precisely Theorem 1.2 and Corollary 1.1 of Karagulyan [1]. Thus necessity here has the quantifiers “for every bad envelope there exists a bad couple,” not “every couple dominated by a bad envelope fails.”

## References

1. G. A. Karagulyan, *Maximal operators on spaces BMO and BLO*, Journal of Geometric Analysis **36**(1) (2026), Art. 26, [DOI](https://doi.org/10.1007/s12220-025-02275-y); preprint [arXiv:2502.05882v1](https://arxiv.org/abs/2502.05882v1) (in both the v1 PDF and the published journal edition, the Euclidean norm bound is numbered (1.5), whereas the arXiv HTML rendering numbers it (1.6)). Especially Theorems 1.1–1.2, Corollary 1.1, and Remark 1.2.
2. C. Bennett, *Another characterization of BLO*, Proceedings of the American Mathematical Society **85**(4) (1982), 552–556, [DOI](https://doi.org/10.1090/S0002-9939-1982-0660603-5).
3. C. Bennett, R. A. DeVore, and R. Sharpley, *Weak-$L^\infty$ and BMO*, Annals of Mathematics (2) **113**(3) (1981), 601–611, [DOI](https://doi.org/10.2307/2006999). Especially §4, Theorem 4.2.
4. L. Grafakos, *Classical Fourier Analysis*, 3rd ed., Graduate Texts in Mathematics **249**, Springer, 2014, [DOI](https://doi.org/10.1007/978-1-4939-1194-3). Especially §2.1, Theorem 2.1.10.
