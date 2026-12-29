# Periodic shadowing for bilateral weighted shifts is independent of the sequence norm

**Abstract.** An invertible bilateral weighted shift has periodic shadowing on one of the spaces
\(c_0(\mathbb Z),\ell_p(\mathbb Z)\), \(1\le p<\infty\), if and only if it does on all of them.
For the branch with no nonzero periodic points, the criterion is a uniform bound on the smaller
of two cumulative masses divided by the mass at their common cut. The bound forces a single
spatial partition and exponential decay on its two outward rays. This is what permits passage
from scalar excursions to vector errors; merely bounding each coordinate would not suffice.
We also refine the finite weight inequality in the preprint [1, v2] posing the question (making
no claim about the unseen journal text): the as-printed inequality remains necessary in the
zero-periodic-point branch but fails sufficiency even on \(c_0\), while after normalizing to
positive weights and fixing the summation index, restoring outer absolute values alters
individual-window tests without changing the universally quantified criterion.

## 1. Statement and conventions

Let \((Bx)_j=w_{j+1}x_{j+1}\), over the reals or complexes, with
\(0<\inf_j|w_j|\le\sup_j|w_j|<\infty\). A periodic \(\delta\)-pseudotrajectory is a periodic
sequence \((x_t)_{t\in\mathbb Z}\) with \(\|x_t-Bx_{t-1}\|<\delta\). Periodic shadowing (PSP)
means that for each \(\varepsilon>0\) some \(\delta>0\) guarantees an actual periodic orbit
within \(\varepsilon\) at every time. We may replace the weights by their moduli:
choose unimodular \(d_0=1,\ d_{j+1}=d_j |w_{j+1}|/w_{j+1}\); conjugation by
\(D(x)_j=d_j x_j\) gives \(D^{-1}BD=B_{|w|}\). Write
\[
 v_j=|w_j|,\qquad q_0=1,\qquad q_j=v_j q_{j-1}\quad(j\in\mathbb Z).
\]
Thus \((B^h x)_j=(q_{j+h}/q_j)x_{j+h}\) for every integer \(h\) in the positive model.
Define
\[
 L_j=\sum_{s<j}q_s,\qquad R_j=\sum_{s\ge j}q_s,\qquad
 H=\sup_{j\in\mathbb Z}\frac{\min(L_j,R_j)}{q_j},
 \tag{1}
\]
allowing infinity. We also use the following independent weight condition: there are
\(C\ge1,\ 0<r<1\) such that for every \(h\ge0\),
\[
 \sup_{j\le0}q_j/q_{j-h}\le Cr^h,\qquad
 \sup_{j>0}q_j/q_{j+h}\le Cr^h. \tag{2}
\]

**Theorem.** On each of the stated spaces PSP is equivalent to the disjunction
\(H<\infty\) or (2). In the former case every bounded pseudotrajectory with uniformly
small errors is uniformly close to zero, and there is no nonzero bounded full orbit
(hence no nonzero periodic point) in any of the stated spaces. In the latter case
evaluating (2) at \(j=0\) and \(j=1\) gives \(q_{-h}^{-1}\le Cr^h/q_0\) and
\(q_{1+h}^{-1}\le Cr^h/q_1\), so \((1/q_j)\in\ell_1(\mathbb Z)\) and hence every stated
space shares the same nonzero fixed-point ray (giving generalized hyperbolicity rather
than ordinary hyperbolicity, as \(1\) is an eigenvalue); even arbitrary two-sided
pseudotrajectories can be shadowed, and the shadow can be taken of the same period when
the pseudotrajectory is periodic. In particular, if a weight sequence has nonzero periodic
points on one stated space and only the zero periodic point on another, then it fails PSP
on all of them. The criteria depend on neither the space nor the exponent. For a forward
shift \(F_w e_j=w_j e_{j+1}\), reflection \(e_j\mapsto e_{-j}\) gives the same conclusion,
with weights \(w_{-j}\) in the backward convention.

This answers Question 4.13 of Hevessy and Raunig [1, v2] on the stated classical sequence
spaces, not on all Banach sequence spaces. The background for the known pieces is as follows.
Grosse-Erdmann [2, Theorem 9] established that the presence of a nonzero periodic point forces
density of periodic points (recalled in [1, Lemma 4.2 and Corollary 4.4] to reduce PSP in that
branch to ordinary shadowing). Bernardes, Cirilo, Darji, Messaoudi, and Pujals [3, Theorem 33
and Theorem D] gave one-sided invariant two-half contracting decompositions sufficient for
ordinary shadowing together with invertible nonhyperbolic examples. Bernardes and Messaoudi
[4, Theorem 18; preprint Theorem 17] classified ordinary shadowing on these classical spaces,
and Bernardes and Peris [5, Corollary 19, Theorem 22, and Corollary 23] showed that
generalized hyperbolicity implies PSP and already exhibited the sufficiency of the opposite,
outward-expanding half-line arrangement for PSP without ordinary shadowing. Our contribution is
the necessity-to-sufficiency arrow in the zero-periodic-point branch—from PSP to the finite
capacity (1), from (1) to a single time-independent spatial partition and uniform vector norm
bounds across all stated spaces—together with the finite-index correction for [1, v2]. For
completeness both branches are proved below without invoking an external criterion.

## 2. The exact scalar excursion

Errors travel on characteristics: at successive times the active coordinate moves from
\(j+1\) to \(j\). If its value there is \(u_j\), the normalized variable \(s_j=q_j u_j\)
satisfies \(s_j-s_{j+1}=q_j e_j\), where \(e_j\) is the arriving error. Start at zero at
site \(m+1\), finish at zero at site \(k-1\), and mark site \(l\), where \(k\le l\le m\).
With errors of modulus at most one, the largest attainable absolute value at the mark is
\[
 M(k,l,m)=\frac{1}{q_l}\min\left(\sum_{j=l}^m q_j,\sum_{j=k-1}^{l-1}q_j\right). \tag{3}
\]
Indeed the two sums bound \(|s_l|\) by telescoping from either zero boundary. Conversely
let \(a,b\) denote the respective sums and \(u=\min(a,b)\). Use errors \(u/a\) on the first
segment (arrival sites \(m,\ldots,l\)) and \(-u/b\) on the second (sites \(l-1,\ldots,k-1\)).
Then \(s_l=u,\ s_{k-1}=0\), and all error constraints hold, including the final step.
Multiplication by a unit vector at each active site embeds this scalar loop isometrically
in every space under consideration. Repeating the loop yields a periodic pseudotrajectory;
the zero endpoints coincide as vectors, not as site labels. Increasing its two lengths
independently shows \(\sup_{k,l,m}M(k,l,m)=H\) by monotone limits, even when a tail is infinite.

Suppose PSP holds on one space and zero is its only periodic point. Take
\(\varepsilon=1\) and its shadowing tolerance \(\delta>0\). Use \(\delta/2\) times the extremizer
in (3). Its only possible shadow is zero, so \(M(k,l,m)<2/\delta\) for every window.
Consequently \(H<\infty\). In \(c_0\) the gain \(H\) is actually sharp for
finite zero-to-zero loops measured by peak norm over maximum single-step defect:
the converse bound follows by looking at each coordinate at each interior time and
telescoping its characteristic to the two zero endpoints as above. Taking the supremum
over coordinates and times costs no factor in the supremum norm. This direction uses just one coordinate per time and does not
use chain recurrence as a substitute for shadowing.

## 3. From bounded capacities to uniform vector estimates

Suppose \(H<\infty\), and partition the sites as
\[
 I=\{j:L_j\le R_j\},\qquad J=\mathbb Z\setminus I.
\]
Both tails cannot be infinite at a single site. Since \(L_j\) increases and \(R_j\)
decreases, \(I\) is an initial interval and \(J\) a final interval; either interval may be
empty. This order, not a choice different for each time lag, is essential. On \(I\),
\(S_j=\sum_{s\le j}q_s\le(H+1)q_j\); on \(J\), \(R_j\le Hq_j\).
Put \(C=H+2\) and \(r=1-C^{-1}\). For \(j\in I\),
\(S_{j-1}=S_j-q_j\le r S_j\), and the iteration stays in \(I\); on \(J\),
\(R_{j+1}=R_j-q_j\le r R_j\). Thus
\[
 \sup_{j\in I}q_{j-h}/q_j\le Cr^h,\qquad
 \sup_{j\in J}q_{j+h}/q_j\le Cr^h\quad(h\ge0), \tag{4}
\]
where an estimate over an empty set is vacuous.

Write \(P_A\) for coordinate restriction (with zeros elsewhere). A shifted diagonal
\(x\mapsto (\mathbf1_A(j)c_j x_{j+d})_j\) has operator norm \(\sup_{j\in A}|c_j|\)
on every one of the spaces, by the norm formula and the unit vector tests. Hence (4)
bounds \(\|P_I B^{-h}\|\) and \(\|P_J B^h\|\). If \(x_t\) is bounded in time and
\(e_t=x_t-Bx_{t-1}\) has \(\sup_t\|e_t\|=d\), forward and backward telescoping give
\[
 \begin{split}
 P_J x_t&=P_J B^h x_{t-h}+\sum_{i=0}^{h-1}P_J B^i e_{t-i},\\
 P_I x_t&=P_I B^{-h}x_{t+h}-\sum_{i=1}^h P_I B^{-i}e_{t+i}.
 \end{split}
\]
The boundary terms vanish in norm. The summands have a summable geometric norm
majorant, so \(\sup_t\|x_t\|\le C(1+r)d/(1-r)\). Choose the tolerance strictly
below \(\varepsilon(1-r)/(C(1+r))\). This proves PSP with zero shadow in all spaces
simultaneously; setting \(d=0\) excludes every nonzero bounded full orbit. Nor can
sparse packets of simultaneous errors in distinct coordinates defeat this estimate:
the sequence norm is taken *before* summing the time lags.

Condition (ii) of [1, Theorem 4.11] has the same forcing interpretation. Writing
\(x_0=0\) and \(x_k=\sum_{i=0}^{k-1}B^i y_{k-i}\) gives
\(x_k-Bx_{k-1}=y_k\); its endpoint hypothesis is precisely \(\|Bx_n\|<\delta\),
the error of the last step back to zero. The loops in (3) therefore test (ii)
directly (the last step is the return to zero). Conversely the vector estimate bounds
all such loops and indeed all periodic pseudotrajectories. No unproved equality of
the optimal scalar and vector gains is needed.

## 4. The established nonzero-periodic-point branch

Here is a direct verification of the facts used in this branch. Suppose the shift
has a nonzero \(d\)-periodic point in one of the spaces. Then \(q_j x_j\) is constant
on each residue class modulo \(d\), not identically zero on some class. It follows
that \((1/q_j)\) on this class belongs to the given space (zero off the class).
The bounds above and below on the weights extend this membership to all classes
by finitely many translations and bounded factors. In particular \(q_j\to\infty\)
at both ends. Periodic points are dense: for a vector of finite support, extend
its normalized values \(q_j x_j\) periodically, setting the other residues to
zero, and divide by \(q_j\). Taking the period large preserves any fixed window
around the support. The error outside that window is controlled by
\(\max_j|q_j x_j|\) times the tail norm of \((1/q_j)\).

If PSP holds here, arbitrary finite \(\delta\)-chains can be closed at the same tolerance.
In detail, from the last vector \(z\) jump to a periodic point near \(Bz\);
choose a second periodic point within \(\delta\) of the first vector of the chain.
Let \(d\) now be a common period of the two points. Interpolate between them by a finite
sequence of points on the straight segment with consecutive distances below \(\delta\).
All are fixed by \(B^d\). Follow each one's exact orbit for \(d-1\) steps and on
the last step jump to the next interpolant; in the last block jump to the original first
vector. The repeated chain is periodic. Thus for \(\varepsilon=1\) the PSP tolerance
gives a true orbit within distance one of every vector of any such finite chain.

Fix integers \(a<b\). Starting at zero at site \(b\), introduce error \(\delta/2\)
at each successive site \(b-1,\ldots,a\) on one characteristic. Along a tracing orbit
the normalized coordinate is constant; for our chain it changed by
\((\delta/2)\sum_{a\le j<b}q_j\). The endpoint errors in normalized coordinates are
less than \(q_a\) and \(q_b\), respectively. Consequently
\[
 \sum_{a\le j<b}q_j\le (2/\delta)(q_a+q_b). \tag{5}
\]
Since \(q_j\to\infty\) at both ends, \(\inf_j q_j>0\). Put \(a=0\) on the right and
\(b=0\) on the left in (5), adding the omitted endpoint where necessary. There
is \(K>1\) with
\(\sum_{0\le s\le j}q_s\le Kq_j\) for \(j\ge0\) and
\(\sum_{j\le s\le0}q_s\le Kq_j\) for \(j\le0\). Removing the outermost term
from either sum decreases it by at least the fraction \(1/K\). Iterating inwards
from \(j+h\) on the right or \(j-h\) on the left gives (2).

Conversely assume (2), set \(P=P_{(-\infty,0]},\ Q=1-P\). Now the projections
are on the *input* side: \(\|B^iP\|,\|B^{-i}Q\|\le Cr^i\) for \(i\ge0\).
For any bounded error sequence put
\[
 u_t=\sum_{i\ge0} B^iP e_{t-i}-\sum_{i\ge1}B^{-i}Q e_{t+i}.
\]
Both series converge absolutely in norm and give a uniform bound
\(\|u_t\|\le C(1+r)\sup_s\|e_s\|/(1-r)\). Shifting the summation indices yields
\(u_t-Bu_{t-1}=e_t\). For a pseudotrajectory with these errors,
\(x_t-u_t\) is therefore an actual orbit. If \(x_t\) is periodic, the formula makes
\(u_t\), and hence the orbit, periodic with the same period as a period (not necessarily
its least one). This completes the proof.

Notice that the two branches cannot mix across spaces whenever PSP holds on even one space:
by (2) evaluated at \(j=0\) and \(j=1\), \(q_{-h}^{-1}\le Cr^h/q_0\) and
\(q_{1+h}^{-1}\le Cr^h/q_1\), forcing \((1/q_j)\in\ell_1(\mathbb Z)\) and hence nonzero
fixed points in every stated space; conversely, \(H<\infty\) excludes every nonzero bounded
full orbit in every stated space by Section 3. Thus periodic-point existence itself need not
be space-independent, but any weight sequence for which it differs across spaces fails PSP on
all of them. For instance, \(q_j=(1+|j|)^\alpha\) (\(\alpha>0\)) yields nonzero periodic
points on \(\ell_p(\mathbb Z)\) precisely when \(\alpha p>1\) (and always on \(c_0(\mathbb Z)\)):
at \(\alpha=1\), \(q_j=1+|j|\) gives a fixed point on \(c_0\) and \(\ell_2\) but no nonzero
periodic point of any period on \(\ell_1\), and fails both \(H<\infty\) and (2) across all
spaces.

## 5. Finite-sum correction and controls for `arXiv:2509.11852v2`

The textual and index corrections in this section apply specifically to the preprint
[1, v2] (`arXiv:2509.11852v2`, Theorems 4.11–4.12); we make no assertion about the unseen
later journal text. In summary: as printed in [1, v2], the finite disjunction remains
necessary in the zero-periodic-point branch, fails sufficiency even on \(c_0\), and once
weights are normalized to moduli and the index in (b) is corrected, outer absolute values
change individual-window tests without altering the universally quantified criterion.

Replace the weights by their moduli as above, take empty products to be one and empty sums
zero, and fix \(k\le l\le m\). The alternatives equivalent to \(\delta M(k,l,m)\le\varepsilon\)
are
\[
 \begin{split}
 &\frac{\varepsilon}{v_{l+1}\cdots v_m}
   -\delta\sum_{s=l}^{m-1}(v_{s+1}\cdots v_m)^{-1}\ge\delta,\quad\text{or}\\
 &(v_k\cdots v_l)\varepsilon
   -\delta\sum_{s=k}^{l-1}v_k\cdots v_s\ge\delta. \tag{6}
 \end{split}
\]
Indeed multiply the first line by \(q_m\), or the second by \(q_{k-1}\). The two
right sides after rearrangement are exactly \(\delta\sum_{j=l}^m q_j\) and
\(\delta\sum_{j=k-1}^{l-1}q_j\), with common left side \(\varepsilon q_l\).
Taking the disjunction for every window and then requiring that every positive
\(\varepsilon\) admit a single positive \(\delta\) is exactly \(H<\infty\) by (3).
The raw TeX of [1, v2] places an absolute value around the *whole difference* in each line.
The interior of (a), after normalization and reindexing, is the first expression in (6).
In (b) the correct sum in the index
\(i\) is \(\sum_{i=0}^{l-k-1}v_k\cdots v_{k+i}\), not a sum through
\(k-(l-1)\) with products running towards \(k-i\). This convention puts the
terminal zero at site \(k-1\), after the step from \(k\); it allows \(k=l=m\).
The endpoint in time is \(m-k+2\) when the initial zero at \(m+1\) has time zero.
The preprint's displayed endpoint \(m-k+1\) does not give this step. Its untruncated
radial subtraction can also overshoot zero: if a residual has magnitude below
the next subtraction, the next subtraction reverses its sign instead of stopping at zero.
Thus the absolute value of a fixed-budget residual is not the minimum attainable residual.
There is a further misprint at the end of the proof of Theorem 4.12 in [1, v2]: the sum
through \(1-p\) uses a free \(j\) in its summand. No such induction is needed for (3).

Two distinctions about the preprint formula in [1, v2] matter.
First, **after** normalizing to positive weights and correcting the indices, restoring the
outer absolute values does not change the criterion quantified over *all* windows, though
it can change the test on a *specified* window. Indeed, if for some mark both tail masses
exceed \(E=\varepsilon q_l/\delta\), take the first extension on each side at which the
running sum strictly exceeds \(E\). The preceding sum is at most \(E\); the missing mass
is nonnegative and strictly less than the last added mass. Multiplication by
\(\delta/q_m\) or \(\delta/q_{k-1}\) gives a modulus strictly below \(\delta\) on both
sides of the same window, as required. For arbitrary complex or signed weights one
must first remove phases: even with corrected indices, \(w_j=-1\) has cancellations
in both sums and falsely passes the raw complex tests for small \(\delta\).

Second, the *uncorrected*, as-printed disjunction in [1, v2] is still a necessary condition
in the zero-periodic branch. To see this put \(W=\sup_j |w_j|\) and let \(H<\infty\).
If \(R_l\le Hq_l\), the one-sided first line of (6) works for
\(\delta H\le\varepsilon\), hence the printed (a) also works by the reverse triangle
inequality. Otherwise \(L_l\le Hq_l\), so
\(|w_k\cdots w_l|=q_l/q_{k-1}\ge1/H\). The printed sum in (b) has at most two terms,
of combined absolute value at most \(W+W^2\). Thus (b) holds as printed if
\(\delta(1+W+W^2)H\le\varepsilon\). The problem is sufficiency, even for positive weights.

For \(v_j\equiv1\), the printed (b) has at most two unit summands and always passes with
\(\delta=\varepsilon/3\), yet \(M=\min(m-l+1,l-k+1)\) is unbounded. This shift has
no nonzero periodic point on any of our spaces. Even the zero-chain-recurrence
example of [1, Example 4.8], with \(v_j=1\) for \(j<0\) and \(1/2\) otherwise,
exhibits this failure: there are arbitrarily long unweighted windows on the left.
For \(l<0\) the printed (b) passes as before; for \(l\ge0\), \(R_l/q_l=2\)
so (a) passes. Thus dropping the ill-indexed sum is not harmless.

Constant weights \(1/2\) and \(2\) exemplify the global one-sided cuts. The example
\(q_j=2^{-|j|}\) gives outward expansion in the sense of [5, Corollary 23]:
\(H\le2\) and PSP holds without ordinary shadowing. Its reciprocal satisfies (2).
Multiplying either profile by any positive sequence between two fixed positive constants
(with normalization at zero if necessary) preserves the respective bounds, allowing
arbitrary bounded oscillations. In contrast, on \(q_j=(1+|j|)^{-2}\) neither (2)
nor (1) holds: for large positive \(j\), \(R_j\) is the smaller tail and
\(\sum_{s=j}^{2j}q_s/q_j\ge (j+1)(1+j)^2/(1+2j)^2\).
These tests illustrate why mere tail summability is too weak.

## References

1. M. Hevessy and T. Raunig, *Dynamical properties of weighted shifts on sequence spaces*,
   [arXiv:2509.11852v2](https://arxiv.org/abs/2509.11852v2), §4 (2025). A [journal record](https://doi.org/10.1016/j.jmaa.2026.131341) (*J. Math. Anal. Appl.* **568**(2), 131341) is also available; numbering and textual corrections here refer only to the cited preprint.
2. K.-G. Grosse-Erdmann, *Hypercyclic and chaotic weighted shifts*,
   Studia Math. **139**(1) (2000), 47–68, Theorem 9;
   [doi:10.4064/sm-139-1-47-68](https://doi.org/10.4064/sm-139-1-47-68).
3. N. C. Bernardes Jr., P. R. Cirilo, U. B. Darji, A. Messaoudi, and E. R. Pujals,
   *Expansivity and shadowing in linear dynamics*,
   J. Math. Anal. Appl. **459**(2) (2018), 797–821, Theorem 33 and Theorem D;
   [doi:10.1016/j.jmaa.2017.11.059](https://doi.org/10.1016/j.jmaa.2017.11.059).
4. N. C. Bernardes Jr. and A. Messaoudi, *Shadowing and structural stability for operators*,
   Ergodic Theory Dynam. Systems **41**(4) (2021), 961–980 (published online 2020), Theorem 18;
   [doi:10.1017/etds.2019.107](https://doi.org/10.1017/etds.2019.107); Theorem 17 in the [preprint](https://arxiv.org/abs/1902.04386).
5. N. C. Bernardes Jr. and A. Peris, *On shadowing and chain recurrence in linear dynamics*,
   Adv. Math. **441** (2024), 109539, Theorems 14, 22, Corollaries 19, 23, and Problem C;
   [doi:10.1016/j.aim.2024.109539](https://doi.org/10.1016/j.aim.2024.109539).
