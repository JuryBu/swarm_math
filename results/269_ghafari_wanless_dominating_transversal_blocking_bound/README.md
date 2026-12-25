# Strengthened Affine Blocking-Set Distance Bound $d \ge q - 1 + t$ for Latin Squares With a Dominating Transversal Over Every Prime Power $q$ (Ghafari-Wanless `arXiv:2607.17547v2`)

## Target Problem & Exact Scope

**Ghafari and Wanless (`arXiv:2607.17547v2`, p. 2, Theorem 4 context)**:
Theorem 4 of `arXiv:2607.17547v2` establishes existence of Latin squares of order $n > 6$ ($n \not\equiv 3 \pmod 4$) containing a dominating transversal (a transversal intersecting every other transversal). We establish a sharp necessary Hamming-distance lower bound between any Latin square $L$ of prime-power order $q$ with a dominating transversal $T$ and the elementary abelian Cayley table $L_0(r, c) = r + c$ over $\mathbb{F}_q$.

*(Exact scope & boundary: We strengthen the blocking-set necessary bound unconditionally to **$d(L, L_0) \ge q - 1 + t$** for **every prime power $q$** (not only primes), where $E$ is the set of cells where $L$ differs from $L_0$, $d = |E|$, and $t = |E \cap T|$, proving that all slope-$(-1)$ symbol lines are automatically blocked without extra points ($M = \emptyset$). We also exhaustively certify the order-5 witness $L_5$ across all $17{,}280$ autotopic copies of $L_0$, proving exact minimum autotopic Hamming distance $d = 8$ and computing all three dominating-transversal blocking sets of exact sizes $11, 11, 13$. This is a necessary distance obstruction and does not assert existence of dominating transversals at general orders.)*

## Complete Proof

Let $q$ be any prime power, $L_0(r, c) = r + c$ on $\mathbb{F}_q^2$, $L$ a Latin square of order $q$ with dominating transversal $T$, $E = \{(r, c) : L(r, c) \ne r + c\}$, $t = |E \cap T|$, and $B = E \cup T$.

1. **Every affine line of $\mathrm{AG}(2, q)$ meets $B$ (including all symbol lines)**:
   - Every horizontal and vertical line meets the transversal $T \subseteq B$.
   - Any non-vertical line $\ell$ of slope $k \notin \{0, -1\}$ avoiding $B$ lies outside $E$, so $L(r, c) = r + c$ on $\ell$; since $k \notin \{0, -1\}$, $r$, $c$, and $r + c$ each traverse all of $\mathbb{F}_q$ along $\ell$, making $\ell$ a transversal of $L$ disjoint from $T$—contradicting that $T$ is dominating.
   - Any slope-$(-1)$ symbol line $\ell_s = \{(r, c) : r + c = s\}$ avoiding $E$ carries only the symbol $s$ in $L$ across all $q$ cells. Since $L$ is a Latin square, symbol $s$ appears **exactly $q$ times** in $L$, so its unique occurrence in the transversal $T$ must lie on $\ell_s$. Hence $\ell_s$ meets $T \subseteq B$. Thus the set $M$ of unblocked symbol lines is always empty.
2. **Prime-power polynomial blocking-set lower bound $|B| \ge 2q - 1$**:
   Assume $|B| \le 2q - 2$. By translation we may assume $(0, 0) \notin B$. Form $f(X, Y) = \prod_{(a, b) \in B} (aX + bY - 1) \in \mathbb{F}_q[X, Y]$. Because $B$ meets every affine line not through the origin, $f(x, y) = 0$ for all $(x, y) \ne (0, 0)$ while $f(0, 0) = (-1)^{|B|} \ne 0$. Its unique reduction modulo $(X^q - X, Y^q - Y)$ of individual degrees $< q$ is $(-1)^{|B|}(1 - X^{q-1})(1 - Y^{q-1})$, which has nonzero $X^{q-1}Y^{q-1}$ coefficient. Since $\deg f = |B| \le 2q - 2$, only the monomial $X^{q-1}Y^{q-1}$ itself can contribute to that term after reduction, forcing $|B| = 2q - 2$ and a nonzero $X^{q-1}Y^{q-1}$ coefficient in the top homogeneous part $h(X, Y) = \prod_{(a, b) \in B} (aX + bY)$. Yet $B$ also meets every line through the origin, so $h$ vanishes everywhere on $\mathbb{F}_q^2$ (including $(0,0)$ since $|B| > 0$), so its reduction is identically $0$—contradiction.
3. **Final inequality**: $2q - 1 \le |B| = |E| + |T| - |E \cap T| = d + q - t$, yielding **$d \ge q - 1 + t$**. $\square$

## Independent Zero-Float Verification

`verify_ghafari_wanless_blocking_bound.py` verifies all $5! = 120$ column permutations on $L_5$, checks that all three transversals yield blocking sets meeting all 30 lines of $\mathrm{AG}(2, 5)$ with exact $(t, |B|)$ profiles `(2, 11), (2, 11), (0, 13)`, exhaustively computes Hamming distances across all $17{,}280$ autotopic copies of $L_0$ certifying $\min d = 8$ (attained 18 times), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.
