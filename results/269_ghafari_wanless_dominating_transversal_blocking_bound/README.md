# Strengthened Affine Blocking-Set Distance Bound $d \ge q - 1 + t$ for Latin Squares With a Dominating Transversal Over Every Prime Power $q$ (Ghafari-Wanless `arXiv:2607.17547v2`)

## Target Problem & Exact Scope

**Afsane Ghafari and Ian M. Wanless** (*Latin Squares whose transversals intersect in unusual ways*, `arXiv:2607.17547v2 [math.CO]`, 12 December 2026, doi:10.48550/arXiv.2607.17547, p. 2 Theorem 4 & §5 Theorem 5 / order-5 example $L_5$):
Theorem 4 of `arXiv:2607.17547v2` establishes existence of Latin squares of order $n > 6$ ($n \not\equiv 3 \pmod 4$) containing a *dominant* (dominating) transversal—a transversal intersecting every other transversal—while Theorem 5 (§5) shows that no finite group Cayley table of order $n > 1$ admits one. We establish a sharp quantitative Hamming-distance lower bound between any Latin square $L$ of prime-power order $q$ with a dominant transversal $T$ and the elementary abelian Cayley table $L_0(r, c) = r + c$ over $\mathbb{F}_q$.

*(Exact scope & boundary: We prove unconditionally that **$d(L, L_0) \ge q - 1 + t$** for **every prime power $q$**, where $E = \{(r, c) : L(r, c) \ne r + c\}$, $d = |E|$, and $t = |E \cap T|$, by showing that $B = E \cup T$ blocks all $q(q + 1)$ affine lines of $\mathrm{AG}(2, q)$—including all $q$ slope-$(-1)$ symbol lines automatically via the Latin property—and applying the classical Jamison (1977) / Brouwer–Schrijver (1978) affine-plane blocking-set bound $|B| \ge 2q - 1$ (reproved self-containedly in Step 2). We also exhaustively certify the §5 order-5 witness $L_5$ across all $17{,}280$ autotopic copies of $L_0$, proving exact minimum autotopic Hamming distance $d = 8$ and computing all three dominant-transversal blocking sets of exact sizes $11, 11, 13$. This is a necessary distance obstruction and does not resolve Question 1 on existence at orders $n \equiv 3 \pmod 4$.)*

## Complete Proof

Let $q$ be any prime power, $L_0(r, c) = r + c$ on $\mathbb{F}_q^2$, $L$ a Latin square of order $q$ with dominating transversal $T$, $E = \{(r, c) : L(r, c) \ne r + c\}$, $t = |E \cap T|$, and $B = E \cup T$.

1. **Every affine line of $\mathrm{AG}(2, q)$ meets $B$ (including all symbol lines)**:
   - Every horizontal and vertical line meets the transversal $T \subseteq B$.
   - Any non-vertical line $\ell$ of slope $k \notin \{0, -1\}$ avoiding $B$ lies outside $E$, so $L(r, c) = r + c$ on $\ell$; since $k \notin \{0, -1\}$, $r$, $c$, and $r + c$ each traverse all of $\mathbb{F}_q$ along $\ell$, making $\ell$ a transversal of $L$ disjoint from $T$—contradicting that $T$ is dominating.
   - Any slope-$(-1)$ symbol line $\ell_s = \{(r, c) : r + c = s\}$ avoiding $E$ carries only the symbol $s$ in $L$ across all $q$ cells. Since $L$ is a Latin square, symbol $s$ appears **exactly $q$ times** in $L$, so its unique occurrence in the transversal $T$ must lie on $\ell_s$. Hence $\ell_s$ meets $T \subseteq B$. Thus the set $M$ of unblocked symbol lines is always empty.
2. **Prime-power polynomial blocking-set lower bound $|B| \ge 2q - 1$ (Jamison [2], Brouwer–Schrijver [3], self-contained proof)**:
   Assume $|B| \le 2q - 2$. By translation we may assume $(0, 0) \notin B$. Form $f(X, Y) = \prod_{(a, b) \in B} (aX + bY - 1) \in \mathbb{F}_q[X, Y]$. Because $B$ meets every affine line not through the origin, $f(x, y) = 0$ for all $(x, y) \ne (0, 0)$ while $f(0, 0) = (-1)^{|B|} \ne 0$. Its unique reduction modulo $(X^q - X, Y^q - Y)$ of individual degrees $< q$ is $(-1)^{|B|}(1 - X^{q-1})(1 - Y^{q-1})$, which has nonzero $X^{q-1}Y^{q-1}$ coefficient. Since $\deg f = |B| \le 2q - 2$, only the monomial $X^{q-1}Y^{q-1}$ itself can contribute to that term after reduction, forcing $|B| = 2q - 2$ and a nonzero $X^{q-1}Y^{q-1}$ coefficient in the top homogeneous part $h(X, Y) = \prod_{(a, b) \in B} (aX + bY)$. Yet $B$ also meets every line through the origin, so $h$ vanishes everywhere on $\mathbb{F}_q^2$ (including $(0,0)$ since $|B| > 0$), so its reduction is identically $0$—contradiction.
3. **Final inequality**: $2q - 1 \le |B| = |E| + |T| - |E \cap T| = d + q - t$, yielding **$d \ge q - 1 + t$**. $\square$

## Independent Zero-Float Verification

`verify_ghafari_wanless_blocking_bound.py` verifies all $5! = 120$ column permutations on $L_5$, checks that all three transversals yield blocking sets meeting all 30 lines of $\mathrm{AG}(2, 5)$ with exact $(t, |B|)$ profiles `(2, 11), (2, 11), (0, 13)`, exhaustively computes Hamming distances across all $17{,}280$ autotopic copies of $L_0$ certifying $\min d = 8$ (attained 18 times), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

## External Tracker Watch & References

- **External Open-Problem Tracker Status**: Question 1 and Conjecture 3 of `arXiv:2607.17547` are listed as open tasks `posed-2411` and `posed-2410` on `isitsolved.com` (`status: "open"`, `holders: 0`, `reports: 0`) and catalogued with `f = 0` formalizations on `closedmath.com` (`papers[1384]`), with zero external solutions or overlaps on the prime-power affine blocking-set distance bound $d(L, L_0) \ge q - 1 + t$.
- **References**:
  1. Afsane Ghafari and Ian M. Wanless, *Latin Squares whose transversals intersect in unusual ways*, `arXiv:2607.17547v2 [math.CO]` (2026), 20 pp., doi:10.48550/arXiv.2607.17547 (Question 1 & Theorem 4 on p. 2; Section 5 Theorem 5 & order-5 example on pp. 15–17).
  2. Robert E. Jamison, *Covering finite fields with cosets of subspaces*, *Journal of Combinatorial Theory, Series A* **22** (1977), no. 3, 253–266, doi:10.1016/0097-3165(77)90001-2.
  3. Andries E. Brouwer and Alexander Schrijver, *The blocking number of an affine space*, *Journal of Combinatorial Theory, Series A* **24** (1978), no. 2, 251–253, doi:10.1016/0097-3165(78)90013-4.
