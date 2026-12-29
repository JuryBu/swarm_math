# Endpoint Clearance, Convention Dichotomy, and Nonlinear Three-Point Patterns in Thick Cantor Sets

Complete two-convention resolution of Conjecture 4.1 in Alex McDonald and Micah Nguyen, *A non-linear Roth theorem for thick Cantor sets* (`arXiv:2509.17880v3`, 2026-01-21).

## Main Results

We establish a sharp convention dichotomy between **classical Newhouse thickness** $\tau_c$ (where equal-length gaps act as barriers) and the **endpoint-constrained tie-permissive thickness** $\tau_>$ (retaining the printed $|G'| \le |G|$ tie sign of `arXiv:2509.17880v3` Definition 1.2 together with standard bounded-gap / convex-hull / far-endpoint-in-$K$ constraints):

1. **Unrestricted Positive-Slope Nonlinear Roth Theorem under $\tau_c$ (Lemma 1 & Theorem 2):**
   - For every Cantor set $K \subset \mathbb{R}$ with classical Newhouse thickness $\tau_c(K) > 1$ and every increasing right germ $f$ fixing $0$ whose local secant slopes on $[0,\delta]$ lie in $[l, U]$ with $U/l < \tau_c(K)^2$ (in particular, every $C^1$ germ with $f(0) = 0$ and $f'(0) > 0$, removing the $1/\tau < f'(0) < \tau$ restriction of Theorem 1.3 in `arXiv:2509.17880v3`), there exist $x \in K$ and $t > 0$ with $\{x - t, x, x + f(t)\} \subset K$.
   - The proof introduces a one-sided **Endpoint Clearance Lemma** eliminating nested-gap blow-up at arbitrarily large slopes, paired with local inversion and reflection. Moreover, a Baire-residual set of centers $x \in K$ supports arbitrarily small patterns (extending to any countable family of germs).
2. **Singular Power Criterion under $\tau_c$ (Theorem 3):**
   - For $p > 1$, $\alpha = 1/p$, and $\tau_c(K) \ge T > 1$, if $T D_\alpha(T) > 1$ where $D_\alpha(T) = \frac{(2T+1)^\alpha - (T+1)^\alpha}{(T+1)^\alpha - T^\alpha}$, then every nonempty relatively open subset of $K$ contains a triple $\{x - t, x, x + t^p\}$ ($t > 0$). In particular, quadratic triples $f(t) = t^2$ occur whenever $\tau_c(K) \ge 6/5$ (certified by the exact rational lower bound $432/425 > 1$).
3. **Complete Refutation under Endpoint-Constrained Tie-Permissive $\tau_>$ (Proposition 4 & Theorem 5):**
   - Explicit disjoint Cantor sets $A_0, B_0$ neither contained in a single gap of the other satisfy $\tau_>(A_0) = 2$, $\tau_>(B_0) = 4/3$, product $8/3 > 1$, refuting the gap lemma under $\tau_>$ (while $\tau_c(A_0) = 1/10$, leaving the classical gap lemma intact).
   - An explicit $1024$-gap self-similar Cantor set $F \subset [0,1]$ ($e = 2^{-42}$) achieves $\tau_>(F) = 2$ yet has $1/4$-pressure $P(1/4) < 5119/8192 < 1$, forcing its set of realized three-point slope ratios $\mathcal{Q}(F)$ to have Lebesgue measure zero; thus almost every linear slope $m \in (1/2, 2)$ (and suitable rescaled singular powers $\lambda F$) fails to appear, refuting both Conjecture 4.1 and Theorem 1.3 under $\tau_>$.

## Files

- `manuscript.md` — Complete self-contained mathematical proof (incorporating all independent blind-referee revisions).
- `verify_cantor_roth_dichotomy.py` — Offline pure Python 3.9+ stdlib exact verifier (`279` endpoint-gap checks, `45` deformed anchor checks, infinite Cantor endpoint witnesses, $432/425 > 1$ quadratic certificate, $A_0/B_0$ & $1024$-gap $P(1/4) < 5119/8192$ refutations, plus `34/34` isolated physical single-line mutations under `--mutate`).
- `verify_independent_audit_cantor_roth_dichotomy.py` — Clean-room zero-shared-code independent verifier (`128` finite gap models across all removal orders, distorted gap reordering, `1024`-gap stopping-frontier & sliced slope bounds, rational integral-ratio enclosures, plus `32/32` isolated physical single-line mutations under `--mutate`), for a combined `66/66` physical mutations killed.

## Reproducible Verification

```bash
python -B -S verify_cantor_roth_dichotomy.py
python -B -S -O verify_cantor_roth_dichotomy.py
python -B -S verify_cantor_roth_dichotomy.py --mutate
python -B -S -O verify_cantor_roth_dichotomy.py --mutate

python -B -S verify_independent_audit_cantor_roth_dichotomy.py
python -B -S -O verify_independent_audit_cantor_roth_dichotomy.py
python -B -S verify_independent_audit_cantor_roth_dichotomy.py --mutate
python -B -S -O verify_independent_audit_cantor_roth_dichotomy.py --mutate
```
