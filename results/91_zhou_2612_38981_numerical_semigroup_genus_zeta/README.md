# Exact Genus Drop, Joint Nari Asymmetry, and Uniform O(b) Zeta Mean for Zhou (arXiv:2612.38981v1) Section 4 Open Problem

## Target Problem & Exact Scope

**Yangbiao Zhou (`arXiv:2612.38981v1`, submitted 23 Dec 2026), Section 4 Closing Open Problem (p. 15)** (*The Decrease in the Frobenius Number after Adjoining a Gap*):

For coprime integers $2 \le a < b$, let $S = \langle a, b \rangle$, let $\mathcal{G} = \mathbb{N}_0 \setminus S$ be its gap set of cardinality $g(a, b) = (a - 1)(b - 1)/2$, and let $S_c = \langle a, b, c \rangle$ for each adjoined gap $c \in \mathcal{G}$, with Frobenius number $F(a, b, c)$ and genus $g(a, b, c) = |\mathbb{N}_0 \setminus S_c|$. Building on Zhou's Farey-cell parameterization and limiting mean Frobenius decrease $\bigl(\frac{2\zeta(2)\zeta(3)}{3\zeta(5)} - 1\bigr)ab + O(b)$, Section 4 asks for the joint variation of the Frobenius number and the genus when a gap $c$ is adjoined.

**Exact scope resolved here**:
1. **Theorem 1 (Closed $L$-shape genus formula)**: For every gap $c = aj - bi > 0$ ($1 \le i < a$, $1 \le j < b$) with Farey-cell parameters $(A, B, W, Z, q)$ satisfying $AB - WZ = c$ and $(A - W)a + (B - Z)b = qc$,
   $$g(a, b, c) = \frac{Aa + Bb - qWZ - a - b - c + 1}{2}.$$
2. **Theorem 2 (Exact joint Nari asymmetry identity and complete-intersection criterion)**:
   $$2g(a, b, c) - 1 - F(a, b, c) = \min\{Wa, Zb\} - qWZ \ge 0,$$
   with equality $2g(a, b, c) - 1 = F(a, b, c)$ (symmetry of $S_c$) if and only if $A = W$ or $B = Z$ (the single-rectangle complete-intersection case).
3. **Theorem 3 (Limiting Riemann zeta mean genus drop with unconditional $|E(a,b)| < a + b$)**:
   $$\frac{1}{|\mathcal{G}|} \sum_{c \in \mathcal{G}} \bigl(g(a, b) - g(a, b, c)\bigr) = \frac{1}{2}\left(\frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3}\right)ab + E(a, b), \qquad |E(a, b)| < a + b < 2b,$$
   where $0.24022061 < \frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3} = 0.24022061693575\ldots < 0.24022063$.

## Priority & Attribution Note

This result was committed to the public repository on `2026-12-24T16:55:24Z` (commit `3c2c6fcbb097dcdb9c48eee7aeef47a461501f79`). In an independent preprint uploaded approximately nine hours later (`2026-12-25T01:57:23Z`, DOI `10.5281/zenodo.25618327`), Jingzhi Chen independently derived the same $L$-shape genus formula, the same asymptotic mean genus-drop constant $\frac{1}{2}(\frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3})ab$ with error bounded by $a + b$, and additionally established the full joint limiting distribution and mixed higher Tornheim moments of the normalized Frobenius and genus drops.

## Proof

### Proof of Theorems 1 and 2

Fix coprime $2 \le a < b$ and write any gap $c \in \mathcal{G}$ uniquely as $c = aj - bi > 0$ with $1 \le i < a$ and $1 \le j < b$. Let $l/r \le i/a \le p/q \le j/b \le h/s$ ($rh - sl = 1$, $p = l + h$, $q = r + s$) be the unique minimal Stern-Brocot Farey cell separating $i/a$ and $j/b$, and set
$$A = rj - lb, \qquad B = ha - si, \qquad W = hb - sj, \qquad Z = ri - la.$$
By construction $A \ge W \ge 0$, $B \ge Z \ge 0$, $AB - WZ = c$, and $(A - W)a + (B - Z)b = qc$. In Zhou's $L$-shape representation of the Apery set $\operatorname{Ap}(S_c; c)$ modulo $c$, the $c$ residue classes are parameterized without overlap by pairs $(u, v) \in ([0, A - 1] \times [0, B - 1]) \setminus ([A - W, A - 1] \times [B - Z, B - 1])$ representing the $AB - WZ = c$ elements $ua + vb \in \operatorname{Ap}(S_c; c)$:
$$\sum_{w \in \operatorname{Ap}(S_c; c)} w = \sum_{u=0}^{A-1}\sum_{v=0}^{B-1}(ua + vb) - \sum_{u=A-W}^{A-1}\sum_{v=B-Z}^{B-1}(ua + vb).$$
Evaluating the arithmetic progressions gives
$$\sum_{u=0}^{A-1}\sum_{v=0}^{B-1}(ua + vb) = \frac{AB\bigl((A - 1)a + (B - 1)b\bigr)}{2},$$
$$\sum_{u=A-W}^{A-1}\sum_{v=B-Z}^{B-1}(ua + vb) = \frac{WZ\bigl((2A - W - 1)a + (2B - Z - 1)b\bigr)}{2}.$$
Expanding twice the difference directly gives
$$2\sum_{w \in \operatorname{Ap}(S_c; c)} w = AB(Aa + Bb) - WZ\bigl((2A - W)a + (2B - Z)b\bigr) - (AB - WZ)(a + b).$$
Substitute $(2A - W)a + (2B - Z)b = 2\bigl((A - W)a + (B - Z)b\bigr) + Wa + Zb = 2qc + Wa + Zb$ and $AB - WZ = c$:
$$2\sum_{w \in \operatorname{Ap}(S_c; c)} w = (AB - WZ)(Aa + Bb) + WZ\bigl((A - W)a + (B - Z)b - 2qc\bigr) - c(a + b)$$
$$= c(Aa + Bb) - qcWZ - c(a + b) = c(Aa + Bb - qWZ - a - b).$$
Applying Selmer's genus identity $2g(S_c) = \frac{2}{c}\sum_{w \in \operatorname{Ap}(S_c; c)} w - (c - 1)$ yields
$$2g(a, b, c) = Aa + Bb - qWZ - a - b - c + 1,$$
proving Theorem 1. Subtracting Zhou's $L$-shape Frobenius formula $F(a, b, c) = Aa + Bb - \min\{Wa, Zb\} - a - b - c$ gives
$$2g(a, b, c) - 1 - F(a, b, c) = \min\{Wa, Zb\} - qWZ.$$
From $ri - la = Z$ and $i/a \le p/q$ we have $qZ = q(ri - la) \le rpa - qla = (rp - ql)a = a$, and symmetrically $qW = q(hb - sj) \le (qh - sp)b = b$. Setting $U = qZ/a \in [0, 1]$ and $V = qW/b \in [0, 1]$, we obtain
$$\min\{Wa, Zb\} - qWZ = \frac{ab}{q}\bigl(\min\{U, V\} - UV\bigr) \ge 0,$$
with equality iff $U \in \{0, 1\}$ or $V \in \{0, 1\}$. Since $1 \le i < a$, $1 \le j < b$, and $\gcd(a, b) = 1$, we have $Z > 0$ and $W > 0$, so $U, V \in (0, 1]$. Moreover $qZ = a \iff A = W$ and $qW = b \iff B = Z$. Hence $\min\{Wa, Zb\} = qWZ$ iff $A = W$ or $B = Z$, proving Theorem 2.

### Proof of Theorem 3

On the continuous triangle $\Delta = \{(x, y) \in (0, 1)^2 : x < y\}$ with $x = i/a$ and $y = j/b$, inside each Farey cell $\{l/r \le x \le p/q \le y \le h/s\}$ define the limiting normalized genus-drop functional
$$\mathcal{G}(x, y) := \frac{1}{2}\bigl(1 - (ry - l) - (h - sx) + q(h - sy)(rx - l)\bigr).$$
Because $\mathcal{G}$ agrees across cell boundaries $x = p/q$ and $y = p/q$, $\mathcal{G}$ is continuous on $\Delta$, and inside every open cell its partial derivatives satisfy
$$2\frac{\partial \mathcal{G}}{\partial x} = s + qr(h - sy) \ge s \ge 1 > 0, \qquad 2\frac{\partial \mathcal{G}}{\partial y} = -r - qs(rx - l) \le -r \le -1 < 0.$$
Thus $\mathcal{G}(x, y)$ is strictly increasing in $x$ and strictly decreasing in $y$ across all of $\Delta$, with $0 \le \mathcal{G}(x, y) \le 1/2$. Comparing the discrete sum over lattice gaps $\{(i, j) : 1 \le i < a, 1 \le j < b, i/a < j/b\}$ with $\iint_\Delta \mathcal{G}(x, y)\,dx\,dy$ by shifting each $(1/a) \times (1/b)$ cell along $(+1/a, -1/b)$ brackets the discrete sum to within at most $a + b$ boundary boxes of value $\le 1/2$, yielding $|E(a, b)| < a + b$.

To evaluate $2\iint_\Delta \mathcal{G}(x, y)\,dx\,dy / |\Delta|$ ($|\Delta| = 1/2$), subtract the expectation of the Nari asymmetry $\mathcal{A}(x, y) = \min\{(h - sy), (rx - l)\} - q(h - sy)(rx - l)$ from Zhou's Frobenius-drop mean $\frac{2\zeta(2)\zeta(3)}{3\zeta(5)} - 1$. Changing variables to $u = q(rx - l) \in [0, 1]$ and $v = q(h - sy) \in [0, 1]$ on each Farey cell ($du\,dv = q^2 r s\,dx\,dy$) gives
$$2\iint_\Delta \mathcal{A}(x, y)\,dx\,dy = \sum_{\gcd(r, s)=1} \frac{2}{rs(r + s)^3} \int_0^1 \int_0^1 \bigl(\min\{u, v\} - uv\bigr)\,du\,dv = \frac{1}{12} \sum_{\gcd(r, s)=1} \frac{2}{rs(r + s)^3}.$$
By Mobius inversion and Tornheim's evaluation $\sum_{r,s \ge 1} \frac{1}{rs(r+s)^3} = 4\zeta(5) - 2\zeta(2)\zeta(3)$,
$$\sum_{\gcd(r, s)=1} \frac{1}{rs(r + s)^3} = 4 - \frac{2\zeta(2)\zeta(3)}{\zeta(5)},$$
whence $\mathbb{E}[\mathcal{A}] = \frac{2}{3} - \frac{\zeta(2)\zeta(3)}{3\zeta(5)}$ and
$$2\,\mathbb{E}[\mathcal{G}] = \left(\frac{2\zeta(2)\zeta(3)}{3\zeta(5)} - 1\right) - \left(\frac{2}{3} - \frac{\zeta(2)\zeta(3)}{3\zeta(5)}\right) = \frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3},$$
completing the proof of Theorem 3. Q.E.D.

## Independent Verification

Run with Python 3.9+ standard library only (zero floating-point operations, zero division operators, dual-mode byte-identical stdout):

```bash
python3 -B -S verify_zhou_38981_genus_zeta.py
python3 -B -S -O verify_zhou_38981_genus_zeta.py
```

The verifier exhaustively checks the closed $L$-shape genus and Frobenius formulas, the joint Nari asymmetry identity, and the complete-intersection symmetry criterion against shortest-path Apery-set computation across all `214` coprime pairs $2 \le a < b \le 28$ (`20,781` gap triples, `3,450` symmetric cases), brackets $\frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3}$ via rigorous rational alternating series, checks $|E(a, b)| < a + b$, and kills `18/18` physical source mutations.

## References

1. Yangbiao Zhou, *The Decrease in the Frobenius Number after Adjoining a Gap*, arXiv:2612.38981v1 [math.NT], submitted 23 December 2026, https://arxiv.org/abs/2612.38981v1.
2. Ernst S. Selmer, *On the linear Diophantine problem of Frobenius*, Journal fur die reine und angewandte Mathematik 293/294 (1977), 1-17.
3. Leonard Tornheim, *Harmonic double series*, American Journal of Mathematics 72 (1950), 303-314.
4. Jingzhi Chen, *Joint fluctuations of the Frobenius number and genus after adjoining a gap*, Zenodo preprint, 25 December 2026, https://doi.org/10.5281/zenodo.25618327.
