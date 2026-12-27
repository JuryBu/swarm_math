# Exact Characterization of Countable Weak-Star $\pi$-Bases on the Dual Extreme Boundary and a Non-Dual Counterexample to Question 2 (`arXiv:2612.23981v1`)

## Problem Resolved

In *The ball-covering property and open projections of $C^*$-algebras* ([arXiv:2612.23981v1](https://arxiv.org/abs/2612.23981v1), Introduction, p. 2), J. Huang, K. Kudaybergenov, and J. Lu asked whether, for a general Banach space $X$, the following two conditions are equivalent:

- **(a)** $X$ has the ball-covering property (BCP);
- **(b)** the weak-star extreme boundary $E = \operatorname{ext} B_{X^*}$ (with the relative $\sigma(X^*, X)$ topology) has a countable $\pi$-base.

## Main Results

- **Theorem 1 (Exact equivalence over $\mathbb{R}$ and $\mathbb{C}$, without assuming any predual):** For every nonzero real or complex Banach space $X$, condition (b) holds if and only if the ball-covering index satisfies $\operatorname{bc}(X) = 1$ (extending the metric definition of Guirao–Lissitsin–Montesinos to both scalar fields). In particular, (b) implies (a), while (a) fails to imply (b) even under uniform equal-radius ball coverings (UBCP).
- **Explicit non-dual maximum-norm model:** On $X = \ell_\infty(\mathbb{N}, \mathbb{F})$ ($\mathbb{F} = \mathbb{R}$ or $\mathbb{C}$) equipped with
  $$N(x) = \max\bigl\{\|x\|_\infty,\; 2\limsup_{n\to\infty}|x_n|\bigr\},$$
  we prove:
  1. $B_{(X,N)}$ itself has **no extreme points**, hence $(X,N)$ is not isometric to the dual of any Banach space;
  2. $(X,N)$ has equal-radius UBCP, exact index $\operatorname{bc}(X,N) = 1/2$, and no countable half-off open-ball cover;
  3. the dual norm on $M(\beta\mathbb{N}) = \ell_1(\mathbb{N}) \oplus M(\beta\mathbb{N}\setminus\mathbb{N})$ is $N^*(a,\nu) = \sum_n |a_n| + \frac{1}{2}\|\nu\|_{\mathrm{TV}}$, with exact extreme boundary $E = \{\lambda\delta_n : n\in\mathbb{N}, |\lambda|=1\} \cup \{2\lambda\delta_p : p\in\beta\mathbb{N}\setminus\mathbb{N}, |\lambda|=1\}$;
  4. $E$, $\overline{E}^{w^*}$, and $B_{X^*}$ all have cellularity and $\pi$-weight $2^{\aleph_0}$.

## Priority & Honest Attribution

- **Exact new scope of Theorem 1:** Separable spaces satisfy both sides trivially. For arbitrary real or complex *isometric dual* spaces $X = Y^*$, combining Avilés–Kadets–Martín–Merí–Shepelska (2010) and the preprint of Langemets–Mõttus–Saealle (`arXiv:2607.10409v1`, July 2026) with the fact that both sides fail when $Y$ is nonseparable and with the realification weak-star isometry already yields the equivalence. The genuinely new scope of Theorem 1 is **nonseparable fixed norms that need not be isometric duals**—precisely the regime occupied by $(X,N)$.
- **No priority claimed for the negative answer or intermediate-index phenomena:** Negative answers to Question 2 follow independently of Theorem 1 from Johnson–Lindenstrauss (1974), Dancer–Sims (1979), and Fonf–Zanco (2009) in the real case, and from the earlier additive norm $M_\lambda(x) = \lambda\|x\|_\infty + (1-\lambda)\limsup_n|x_n|$ of Cheng–Cheng–Liu (2008) ($\lambda=3/4$, with direct continuum disjoint extreme slices at threshold $15/16$, exact index $1/2$, unattained open-ball endpoint, and a short complex extension). Our contribution is the predual-free equivalence and the non-dual maximum-norm model with its closed-form polarity and stratified extreme boundary.

## Files

- `proof_huang_2612_23981_banach_bcp.md`: Complete self-contained English proof over $\mathbb{R}$ and $\mathbb{C}$ with full priority attributions.
- `verify_huang_2612_23981_banach_bcp.py`: Zero-float, pure Python 3.9+ standard-library verification script certifying finite exact models (polarity, vertices, phase nets, branch intersections, primal midpoint splitting, additive-norm non-proportionality and $15/16$ two-slice disjointness, rational circle mixtures, half-off barriers) with 38 physical source mutations killed in both `-B -S` and `-B -S -O` modes.

## Independent Verification

Run with Python 3.9+ (standard library only):

```bash
python -B -S verify_huang_2612_23981_banach_bcp.py
python -B -S -O verify_huang_2612_23981_banach_bcp.py
```
