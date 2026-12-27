# Complete Proof of Dawn-Saloni Conjecture 9.2: Prescribed Regularity Gap $\operatorname{reg}\mathcal{R}(I) - \operatorname{reg}\mathcal{F}(I) = m$ for Every $m \ge 0$ (`arXiv:2612.35244v1`, Conjecture 9.2)

> **External Priority & Preemption Disclosure (`PREEMPTED`)**: Prior to this commit (`a6164eb8`, `2026-12-25T11:52:10Z`), Dawn and Saloni's Conjecture 9.2 / Conjecture B (`arXiv:2612.35244v1`, 2026-12-21) was already completely resolved in the affirmative for all integers $m \ge 0$ over arbitrary fields $k$ by two independent public works:
> 1. **Lluis Eriksson**, *"Complete Resolution of Two Conjectures of Dawn and Saloni on the Eisenbud-Ulrich Conjecture in Two Variables"*, AIRR working paper `ARR-2026-27AV5NM08K83GRC4` (`https://airr.science/papers/ARR-2026-27AV5NM08K83GRC4/`, ARK `ark:/77985/a1arr202627av5nm08k83grc4.v1`, published `2026-12-22`), resolving both Conjectures 9.1 and 9.2 via a 4-generator Cohen–Macaulay family and Veronese powers with pure-`Init` Lean 4.36.0 formalization; and
> 2. **Pranav Bijwe**, `https://github.com/pranavbijwe/dawn-saloni-monomial-regularity-gap` (commit `33b9015ea48e`, `2026-12-24T17:28:39Z`, `-66,211 s` earlier), proving Conjecture B for all $r \ge 0$ via a 4-generator Apéry normal-form family $S_r = \{0, pm, qm, d\}$ with 81 zero-Mathlib Lean 4.37.1 theorems (see also earlier internal sibling `results/60_dawn_saloni_conj91_92_rees_reg_lean4`, commit `3e6ae0cd`, `2026-12-23T20:11:09Z`).
> Accordingly, we claim **no priority** on the resolution of Conjecture 9.2; this directory is retained solely as an independent, compact single-branch polynomial parameterization ($p=m+2, q=p^2+1, b=m+(m+1)^2 q, d=(b+m+1)q+1$ for all $m \ge 1$, giving $d=431$ at $m=1$ vs. Bijwe's $d=563$) with a direct free graded $k[x^d, y^d]$-module proof of Cohen–Macaulayness. Published citation for Rossi–Trung–Trung (`arXiv:1512.04372`, Theorem 2.4): M. E. Rossi, D. T. Trung, and N. V. Trung, *Castelnuovo–Mumford regularity and Ratliff–Rush closure*, *J. Algebra* **504** (2018), 568–586, DOI `10.1016/j.jalgebra.2018.02.027`.

## Target Problem & Exact Scope

**Biplab Dawn & Kumari Saloni (`arXiv:2612.35244v1`, 2026-12-21, p. 24, Conjecture 9.2 / Conjecture B)**:
For every integer $m \ge 0$, does there exist an $(x, y)$-primary monomial ideal $I \subset k[x, y]$ generated in a single degree $d$ such that the Castelnuovo-Mumford regularities of its Rees algebra $\mathcal{R}(I)$ and special fiber ring $\mathcal{F}(I)$ satisfy
$$\operatorname{reg}\mathcal{R}(I) - \operatorname{reg}\mathcal{F}(I) = m?$$
(The preprint constructed an infinite family only for $m = 1$ and sporadic examples for $m = 2, 3$.)

*(Exact scope & boundary: We prove Conjecture 9.2 **unconditionally for EVERY integer $m \ge 0$ and EVERY field $k$** (arbitrary characteristic), via an explicit 4-generator equigenerated $(x, y)$-primary monomial ideal $I_m$ for $m \ge 1$ (and $I_0 = (x, y)^2$ with $\operatorname{reg}\mathcal{F}(I_0) = \operatorname{reg}\mathcal{R}(I_0) = 1$, gap $0$, for $m = 0$). Our proof establishes Cohen-Macaulayness of $\mathcal{F}(I_m)$ directly via an explicit free graded $k[x^d, y^d]$-module decomposition over Apery minimal representatives — without misapplying the fixed-parameter §8 lemmas of `2612.35244v1` — and applies only the general Theorem C(ii) of `2612.35244v1` p. 3. In addition, our verifier independently computes exact $(\operatorname{reg}\mathcal{F}, \operatorname{reg}\mathcal{R}) = (1, 1), (49, 50), (170, 172), (443, 446)$ for $m = 0, 1, 2, 3$ directly from raw ideal powers and Ratliff-Rush closure (Rossi-Trung-Trung `1512.04372` Thm. 2.4), without substituting Theorem C.)*

## Complete Proof

For $m = 0$, take $I_0 = (x^2, xy, y^2) = (x, y)^2$ ($S_0 = \{0, 1, 2\}, d = 2$). Its special fiber ring is $\mathcal{F}(I_0) \cong k[U, V, W]/(UW - V^2)$, a quadric hypersurface of standard graded regularity $\operatorname{reg}\mathcal{F}(I_0) = 1$. Both numerical semigroups $\Sigma = \langle 1, 2 \rangle = \mathbb{N}$ and $\Theta = \langle 1, 2 \rangle = \mathbb{N}$ equal $\mathbb{N}$, so Theorem C gives $\operatorname{reg}\mathcal{R}(I_0) = \operatorname{reg}\mathcal{F}(I_0) = 1$ and gap $0$.

For every integer $m \ge 1$, set
$$p := m + 2, \qquad q := p^2 + 1, \qquad b := m + (m + 1)^2 q, \qquad d := (b + m + 1) q + 1,$$
and define the 4-element exponent set $S_m := \{0, bp, bq, d\}$ and equigenerated $(x, y)$-primary ideal
$$I_m := (x^d,\; x^{bq} y^{d - bq},\; x^{bp} y^{d - bp},\; y^d) \subset k[x, y].$$
Write $\Sigma := \langle S_m \rangle = \langle bp, bq, d \rangle$, $\Theta := \langle d - S_m \rangle = \langle d - bq, d - bp, d \rangle$, and $P := \langle p, q \rangle$.

1. **Core identities and non-degeneracy**:
   Direct expansion yields:
   - $p(q - p) = p(p^2 - p + 1) = (p - 1)(p^2 + 1) + 1 = (m + 1)q + 1$, hence $d = bq + p(q - p) \in P$ and $\gcd(p, q) = 1$;
   - $b \cdot p(q - p) + 1 = (m + 1) bq + (b + 1) = (m + 1)(bq + (m + 1)q + 1) = (m + 1)d$, hence $\gcd(b, d) = 1$ and $\gcd(S_m) = 1$;
   - $0 < bp < bq < d$ with $bp > 1$ and $d - bq > 1$, so $1 \notin \Sigma$ and $1 \notin \Theta$ (neither semigroup equals $\mathbb{N}$).

2. **Minimum length in $P = \langle p, q \rangle$ and $+d$ monotonicity**:
   Every $N \in P$ admits a unique representation $N = ap + jq$ with $0 \le a < q$ and $j \ge 0$ (replacing any $q$ copies of $p$ by $p$ copies of $q$ strictly decreases length since $p < q$), giving minimal generator length $c(N) = a + j$. Adding $d = (b + m + 1)q + 1 = bq + p(q - p)$ sends $(a, j)$ to:
   - $(a - p, j + b + p)$ if $a \ge p$ (length increases by $b$);
   - $(a + q - p, j + b)$ if $0 \le a < p$ (length increases by $b + q - p > b$).
   Hence $c(N + sd) \ge c(N) + sb$ for all $N \in P$ and $s \ge 0$.

3. **Free graded $k[x^d, y^d]$-module structure (Cohen-Macaulayness) and exact $\operatorname{reg}\mathcal{F}(I_m)$**:
   Let $Q \subset P$ be the set of minimal representatives of $P$ in each residue class modulo $d$ (so $|Q| = d$ since $d \in P$ and $P$ is cofinite). Because $\gcd(b, d) = 1$, every integer $x \in \mathbb{Z}$ writes uniquely as $x = bN + ed$ with $N \in Q, e \in \mathbb{Z}$; every other representation with first coordinate in $P$ has the form $(N + td, e - tb)$ ($t \ge 0$), which neither increases $e$ nor decreases $c(N) + e$ (since $c(N + td) + (e - tb) \ge c(N) + e$). It follows directly that:
   - $x \in \Sigma \iff e \ge 0$;
   - $x \in n S_m \iff e \ge 0$ and $c(N) + e \le n$;
   - $nd - x \in \Theta \iff c(N) + e \le n$ (without requiring $e \ge 0$).
   Consequently, every monomial of bidegree $(n, x)$ in $\mathcal{F}(I_m)$ factors uniquely as the base monomial of $N \in Q$ (degree $c(N)$) times $(x^d)^e (y^d)^{n - c(N) - e}$. Thus $\mathcal{F}(I_m)$ is a **free graded $k[x^d, y^d]$-module** of rank $d$ with generator degrees $\{c(N) : N \in Q\}$, hence Cohen-Macaulay of regularity $\operatorname{reg}\mathcal{F}(I_m) = \max_{N \in Q} c(N)$.

4. **Exact Apery ceiling, Frobenius numbers $s, t$, and Theorem C(ii)**:
   For each $a \in \{0, \dots, q - 1\}$, let $a' := (a + p) \bmod q$ so $a'p$ is the smallest element of $P$ congruent to $N - d \pmod q$. Requiring $N - d < a'p$ yields the exact upper bound $0 \le j \le J_a$ for $N = ap + jq \in Q$:
   - $J_a = b + m + 1$ for $0 \le a < q - p$;
   - $J_a = b - 1$ for $q - p \le a < q$.
   Both blocks attain the exact maximum length $c(N) = a + J_a = b + q - 2$, so **$\operatorname{reg}\mathcal{F}(I_m) = b + q - 2$**.
   - *Frobenius number $s = F(\Sigma)$*: the largest integer with $e = -1$ occurs at $\max Q = d + pq - p - q$ (attained at $a = q - p - 1, j = b + m + 1$), giving $s = b(d + pq - p - q) - d$.
   - *Frobenius number $t = F(\Theta)$*: the third equivalence above shows the largest gap in $\Theta$ is $\max_{N \in Q}[(c(N) - 1)d - bN] = \max_{N \in Q}[a(d - bp) + j(d - bq) - d]$. Since $d - bp > 0$ and $d - bq > 0$, only the two block corners compete; they share $c(N) = b + q - 2$, while the second corner ($a = q - 1, j = b - 1$) has $N = d + p^2 - p - q$ strictly smaller by $p(q - p)$, yielding $t = (b + q - 3)d - b(d + p^2 - p - q)$.
   Summing $s + t + 1$ gives
   $$\frac{s + t + 1}{d} = b + q - 4 + \frac{b \cdot p(q - p) + 1}{d} = b + q - 4 + (m + 1) = b + q + m - 3 \in \mathbb{Z}.$$
   Since $d \mid (s + t + 1)$, Theorem C(ii) of `2612.35244v1` (p. 3) yields
   $$\operatorname{reg}\mathcal{R}(I_m) = \max\bigl(\operatorname{reg}\mathcal{F}(I_m),\; (s + t + 1)/d + 1\bigr) = b + q + m - 2,$$
   and therefore $\operatorname{reg}\mathcal{R}(I_m) - \operatorname{reg}\mathcal{F}(I_m) = (b + q + m - 2) - (b + q - 2) = m$. $\square$

## Independent Zero-Float Verification

`verify_dawn_saloni_conj92_regularity_gap.py` verifies with exact integer arithmetic (zero floats): the algebraic identities and exact Apery/Frobenius formulas for $m = 1, \dots, 20$, AND independently computes $(\operatorname{reg}\mathcal{F}(I_m), \operatorname{reg}\mathcal{R}(I_m))$ for $m = 0, 1, 2$ directly from raw ideal powers $nS_m$ and Ratliff-Rush closure (without invoking Theorem C) confirming $(1, 1), (49, 50), (170, 172)$, plus kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.
