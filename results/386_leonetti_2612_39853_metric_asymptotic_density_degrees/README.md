# Complete ZFC Characterization of Joint Upper and Lower Asymptotic Density Degrees in All Metric Spaces (Leonetti, arXiv:2612.39853v1, §1.4)

## Problem Resolved

In P. Leonetti, *Representation of Degrees of Convergence by Nonadditive Measures* ([arXiv:2612.39853v1](https://arxiv.org/abs/2612.39853v1); also deposited as [hexagonmath.org/2611.00573v1](https://hexagonmath.org/2611.00573v1)), Definition 1.1 defines for a sequence $a = (a_n)_{n \ge 0}$ in a metric space $X$ with $|X| \ge 2$ its local upper and lower asymptotic density degrees
$$U_a(x) = \inf_{V \ni x} \limsup_{N \to \infty} e_N(V), \qquad L_a(x) = \inf_{V \ni x} \liminf_{N \to \infty} e_N(V), \qquad e_N = \frac{1}{N} \sum_{n < N} \delta_{a_n}.$$
While the abstract of v1 announces a qualitative split between countable compact spaces and the remaining metric spaces, the body proves only the uncountable compact case (Theorem 1.8) and explicitly leaves the joint representation problem for all other metric spaces open at the end of §1.4 (p. 10).

## Main Result

We establish in ZFC alone (requiring neither CH/MA nor separability, completeness, local compactness, or bounded Cantor–Bendixson rank of $X$) the complete necessary and sufficient characterization for all metric spaces $X$ with $|X| \ge 2$. Given $f, g : X \to [0, 1]$, put $P_f = \{x \in X : f(x) > 0\}$, $u = f - g$, $s = \sum_{x \in X} g(x)$, and $r = 1 - s$. There exists a sequence $a$ in $X$ with $(U_a, L_a) = (f, g)$ if and only if:

1. $P_f$ is separable in its subspace topology and $u = f - g$ is upper semicontinuous on $X$;
2. $s \le 1$ and $0 \le u(x) \le r$ for every $x \in X$;
3. **Only when $X$ is both countable and compact** (finite spaces included), the pointwise deletion bound holds:
   $$\sum_{y \ne x} u(y) \ge r \qquad \text{for every } x \in X. \tag{D}$$

### Key Proof Mechanisms
- **Countable compact sufficiency (§4)**: splits into finite-total caps ($\sum h < \infty$, weakly closed measure-dominated polytope $E = \{\nu \le M\}$) and infinite-total caps ($\sum h = \infty$, two disjoint finite reservoirs $A_1, A_2$ separated by $\delta > 0$ on compact guarded parameter domains $d(x, A_i) \ge \delta / 2$ preventing weak-limit atom fusion/overshoot).
- **General noncompact sufficiency (§5)**: adjoins an escaping discrete range to $P_f$ to form a closed separable noncompact carrier $S$, embeds $S$ densely into a metrizable compactification $Y$ with a remainder point $b \in Y \setminus S$, closes the hypograph of $h = u/r$ over $S$ in $Y \times [0,1]$, and realizes $Q + rE$ densely inside $S$.
- **Attribution boundaries**: clearly distinguishes Leonetti's prior ingredients (compact atom-envelope identities (13), compact-convex realization Lemma 2.2, common-floor subtraction on weak cluster measures, uncountable compact Theorem 1.8, and basic escape constructions) and the classical finite probability-interval conditions (De Campos–Huete–Moral 1994; Benítez–Mantas–Abellán 2026) from the full countable-compact deletion-bound proof and general noncompact closed-carrier realization proved here.

## Files & Verification

- [proof_leonetti_2612_39853_sec14_open_problem.md](proof_leonetti_2612_39853_sec14_open_problem.md): Complete self-contained ZFC proof, examples (convergent sequence, punctured sequence, higher Cantor–Bendixson ranks, finite discrete boxes with reversed-interval counterexamples), scope, and references.
- [verify_leonetti_2612_39853_sec14.py](verify_leonetti_2612_39853_sec14.py): Pure Python 3.9 stdlib zero-float exact rational regression witness suite (`-B -S` and `-B -S -O` byte-identical, covering exhaustive finite simplex box-oracle checks, Boolean envelopes, metric/ultrametric checks, Cantor–Bendixson product quotients, guarded vs. unguarded reservoir overshoot witnesses, infinite boundary tails, reversed-interval mixed-inequality counterexamples, and 19 physical source mutations killed in both modes).

Run verification:
```bash
python3 -B -S verify_leonetti_2612_39853_sec14.py --mutate
python3 -B -S -O verify_leonetti_2612_39853_sec14.py --mutate
```
