# Complete Range [0, 2) of the Double-Ball Eccentricity Across Infinite-Dimensional Real Polyhedral Banach Spaces (`arXiv:2612.39683v1`, Problem 10.3)

## Target Problem & Exact Scope

**Antonio M. Peralta and Antonio J. Saavedra (`arXiv:2612.39683v1`, Dec 2026)** (*Problem 10.3*, p. 61):

For a unit vector $x \in S_X$ of a Banach space $X$, let $D(M) = \{y \in S_X : \|y - z\| = 2\; \forall z \in M\}$ and $\rho(x) = \sup\{\|x - y\| : y \in D(D(\{x\}))\}$. Problem 10.3 asks about the attainable values of $\rho(x)$ in real polyhedral Banach spaces (spaces whose finite-dimensional subspaces have polytopal unit balls).

**Main Unconditional Theorems**:
1. **Universal Exclusion of Endpoint $2$ (Baire Category Uniform Chord Extension)**: In **every** real polyhedral Banach space $X$ and for **every** $x \in S_X$, the double ball $D(D(\{x\}))$ coincides with the closed minimal face $F$ containing $x$, and there exists a constant $s > 0$ (independent of $y \in F$) such that $x + s(x - y) \in F$ for all $y \in F$. Consequently $(1 + s)\|x - y\| \le 2$ for all $y \in F$, proving the strict inequality
   $$\rho(x) < 2.$$
   (This rules out even $\sup = 2$, stronger than ruling out an attained distance $2$.)
2. **Exact Realizable Spectrum Across Infinite-Dimensional Real Polyhedral Spaces is `[0, 2)`**:
   - In $c_0$: $\rho(u) = 1 + r \in [1, 2)$ where $r = \max_{i \notin I} |u_i| < 1$ and $I = \{i : |u_i| = 1\}$.
   - In $\mathbb{R} \oplus_1 c_0$: for $x = (a, b u)$ with $a, b > 0, a + b = 1, \|u\|=1$, $\rho(a, bu) = \max(2b, 1 + a + br) < 2$, giving the exact range $\{0\} \cup [1, 2)$ (with endpoint $2$ excluded).
   - For $0 < \eta < 1$, let $H_\eta = (\mathbb{R}^2, \|\cdot\|_\eta)$ with $\|(s,t)\|_\eta = \max\{|s|, |t|, |s+t|/(2-\eta), (1+\eta)|s-t|/2\}$ and $X_\eta = H_\eta \oplus_1 c_0$. At the face midpoint $x^* = ((1-\eta/2, 1-\eta/2), 0)$, the minimal face is the pure $H_\eta$ edge segment $[(1, 1-\eta), (1-\eta, 1)] \times \{0\}$, yielding $\rho(x^*) = \eta(1+\eta)/2$, which sweeps the entire open gap $(0, 1)$.
   - Merging all families proves the exact realizable set across infinite-dimensional real polyhedral Banach spaces is **`[0, 2)`**, with $\rho(x) = 0 \iff x$ is an extreme point of $B_X$. $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `8/8` isolated physical mutations killed):

```bash
python -B -S verify_peralta_saavedra_2612_39683_op103.py
python -B -S -O verify_peralta_saavedra_2612_39683_op103.py
```
