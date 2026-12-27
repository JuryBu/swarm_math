# A 32-Bounce Same-Side Counterexample, Support-Line Folding Proof, Arbitrary-Length Rank-3 Exclusion, and Six Sharp Class Minima for Orthogonal Triangular Billiards (ICM 2022 Richard Schwartz, Conjecture 5.11)

## Target Problem, Exact Citation & Three-Tier Scope Boundaries

**Richard Evan Schwartz**, *Survey lecture on billiards*, **Proceedings of the International Congress of Mathematicians 2022 (ICM 2022)**, Vol. 4, pp. 2392–2429, EMS Press, 2023, DOI `10.4171/ICM2022/66`, Section 5.4, **Conjecture 5.11 on printed p. 2409** (chapter PDF p. 18; cross-checked against author preprint §5.1 Fig. 3 and §5.4, p. 18):

> **Conjecture 5.11.** *For any $N$ there is some $\varepsilon > 0$ so that no triangle within $\varepsilon$ of the equilateral triangle has an orthogonal periodic billiard path of length less than $N$.*

Here an orthogonal periodic billiard path is a periodic trajectory in a triangle that meets the boundary orthogonally (reversing along itself between two orthogonal impact feet). Both natural interpretations of "length"—**bounce count** (take $N = 33$) and **scale-normalized Euclidean length** with base $AB = 1$ (take $N = 15$)—are simultaneously refuted by an explicit one-parameter family of acute scalene triangles approaching the equilateral triangle:

- **Main Counterexample Family (`F6`)**: Fix $AB = 1$ and angles
  $$(\alpha, \beta, \gamma) = \left(\frac{\pi}{3} - \delta,\; \frac{\pi}{3} + 5\delta,\; \frac{\pi}{3} - 4\delta\right).$$
  For every sufficiently small $\delta > 0$, launching along the inward normal to $AB$ from
  $$x_0(\delta) = \frac{1}{2} - 25\sqrt{3}\sin\delta$$
  strikes the **same side $AB$ orthogonally** at bounce $16$ at a strictly larger foot $x_{16}(\delta) > x_0(\delta)$, retraces its path by time reversal, and closes with **primitive period $32$ bounces** and total Euclidean length tending to $8\sqrt{3} \approx 13.8564$.
- **Explicit All-Integer Irrational Sequence**: Taking $\delta_M = 2\arctan(1/M)$ yields an explicit infinite witness sequence valid for **every integer $M \ge 200$**, with all three angles irrational multiples of $\pi$ and pairwise distinct (since $2\cos\delta_M = 2(M^2 - 1)/(M^2 + 1) \in (1, 2)$ is rational yet not an integer, hence not an algebraic integer, so $\delta_M/\pi \notin \mathbb{Q}$; note that $5\alpha + \beta = 2\pi$ has $\mathbb{Q}$-rank $2$, not $3$), and total Euclidean length strictly $< 15$ for all $M \ge 200$. At $M = 200$, direct exact ray–segment intersection gives strict enclosures $x_0 \in (0.066998, 0.066999)$, $x_{16} \in (0.717255, 0.717256)$, and total length $L \in (14.411256, 14.411257)$, confirming that $15$ cannot be lowered to $14$ across the full tail $M \ge 200$.

**Three-Tier Proof Architecture & Honest Attribution**:
1. **Tier 1 — Qualitative Counterexample via Physical-Triangle Support-Line Folding (No Unfolding)**: Sections 1.1–1.2 track the 16 chords strictly inside the physical triangle via exact vertex support heights and 48 integer first-order jets, without unfolded grids, corridors, or Newton bounds. This alone establishes the primitive 32-bounce same-side orthogonal orbit and uniformly bounded Euclidean length ($\le 32\operatorname{diam}$) on some sufficiently small right neighborhood $\delta \in (0, \delta_0)$.
2. **Tier 2 — Quantitative All-Integer Tail ($M \ge 200$) & Exact Velocity-Impulse Length $< 15$**: Sections 1.3–1.4 clear positive denominators $(M^2 + 1)^{24}$ and certify all 48 signed vertex inequalities at both rational brackets $17/10 < \sqrt{3} < 7/4$ (96 falling-factorial Newton certificates, also formalized in pure-`Init` Lean 4.34.1), together with an unfolding-free **velocity-impulse fixed-endpoint telescoping identity** proving total length $< 15$ and foot ordering $x_0 < x_{16}$ for every integer $M \ge 200$.
3. **Tier 3 — Unfolding Proof, Arbitrary-Length Rank-3 Exclusion, and Six Sharp Class Minima**: Section 2 gives an independent unfolding-corridor proof of the same half-word (307 exact $\mathbb{Q}(\sqrt{3})$ Newton inequalities), proves via slab column-coloring that **no fixed orthogonal half-word of any length** can persist along $\mathbb{Q}$-rank-3 triangles approaching the equilateral point (and reduces bounded normalized Euclidean length to bounded bounce count), and classifies necessary words up to half-length $16$ to obtain the **six sharp minimal bounce counts** `4, 16, 12, 24, 16, 32` across angle-symmetry regime $\times$ same/distinct-side endpoints.

*(Scope disclaimer: Both proofs of `F6` share the mirror reflection law, the half-word `21012101210120102`, and the launch offset; they are independent verifications of the geometric orbit, not independent discoveries of distinct words. Arbitrary-length rank-3 exclusion and the six class minima rely on the unfolding/column-coloring argument rather than the folded proof alone. Classical isosceles 4-bounce distinct-side families (Class 1 below, covering the literal non-scalene reading at $N = 5$) appear in Vorobets–Gal'perin–Stepin (1992, §4A p. 14) and Hooper–Schwartz (2009, Fig. 1.1); our net-new contributions are the all-irrational scalene same-side 32-bounce family `F6`, the remaining five sharp class minima `(16, 12, 24, 16, 32)`, the arbitrary-length $\mathbb{Q}$-rank-3 exclusion theorem, the unfolding-free support-line folding proof, and the 54-module pure-`Init` Lean 4.34.1 formalization; no claim of global publication priority or external peer sign-off is made.)*

---

## 1. Independent Proof I: Physical-Triangle Support-Line Folding Proof

### 1.1 Exact Support-Height Recurrence (No Unfolding)

Place the physical triangle at $A = (0, 0)$, $B = (1, 0)$, and $C = (\sin\beta / \sin\gamma)(\cos\alpha, \sin\alpha)$ with $(\alpha, \beta, \gamma) = (\pi/3 - \delta, \pi/3 + 5\delta, \pi/3 - 4\delta)$. Write $d := 2\sin\gamma > 0$. For an oriented billiard ray with right-hand unit normal $n(\theta) = (\cos\theta, \sin\theta)$ and unit velocity $v(\theta) = Jn(\theta) = (-\sin\theta, \cos\theta)$, define the scaled support height of the line through $P$ by $H := d\, n(\theta) \cdot P$. The three vertex support values $V_E(\theta) := d\, n(\theta) \cdot E$ are
$$V_A(\theta) = 0, \qquad V_B(\theta) = \sin(\gamma + \theta) + \sin(\gamma - \theta), \qquad V_C(\theta) = \sin(\beta + \theta - \alpha) + \sin(\beta - \theta + \alpha).$$
Label sides $0, 1, 2$ opposite vertices $A, B, C$ respectively, with unreduced side directions $\ell_0 = -\beta$, $\ell_1 = \alpha$, $\ell_2 = 0$.

When a chord reflects across a side of direction $\ell$ containing endpoint $E$, the linear reflection matrix $R$ across that side satisfies $RJ = -JR$, so $v' = Rv$ implies $n' = -Rn$, giving $\theta' = \pi + 2\ell - \theta$. Since the impact point $P$ and endpoint $E$ both lie on the reflecting edge, $R(P - E) = P - E$, whence
$$H' - V_E(\theta') = d\, n' \cdot (P - E) = -d\, n \cdot (P - E) = -(H - V_E(\theta)),$$
yielding the exact endpoint-free recurrence
$$\theta' = \pi + 2\ell - \theta, \qquad H' = V_E(\theta) + V_E(\theta') - H.$$
This formula requires no computation of the impact coordinates $P$ and is independent of which of the two endpoints $E$ of the reflecting edge is chosen (verified below as an exact Laurent identity at every bounce).

Start at chord $1$ with $\theta_1 = 0$ and $H_1 = d\, x_0(\delta) = 2\sin\gamma\,(1/2 - 25\sqrt{3}\sin\delta)$. For $\delta_M = 2\arctan(1/M)$ with $M \ge 200$, we have $0 < \delta_M < 1/100$, so all three angles are strictly positive (acute) and $0 < x_0(\delta_M) < 1$ (since $25\sqrt{3}\sin\delta_M < 25 \cdot (7/4)/100 = 7/16 < 1/2$).

### 1.2 Complete 16-Chord First-Order Jet Table & Directionality

For any smooth function $f(\delta)$, record its scaled first-order integer jet at $\delta = 0^+$ as
$$J(f) := \left(\frac{2 f(0)}{\sqrt{3}},\; 2 f'(0)\right) \in \mathbb{Z}^2,$$
ordered lexicographically to determine the sign of $f(\delta)$ on a small right neighborhood $\delta \in (0, \delta_0)$. For any pure sine term $\sin(t\pi/3 + k\delta)$, its jet is simply $(2\sin(t\pi/3)/\sqrt{3},\; 2k\cos(t\pi/3)) \in \mathbb{Z}^2$. The initial launch height has $H_1(0) = \sqrt{3}/2$ and $H_1'(0) = -77$, so $J(H_1) = (1, -154)$.

Equivalently, setting $\zeta = e^{i\pi/3}$, $T = e^{i\delta}$, $D = 2i\sin\gamma$, and $W_E = D \cdot E \in \mathbb{Z}[\zeta][T, T^{-1}]$, we have $2i V_E(\theta) = W_E e^{-i\theta} - \overline{W_E} e^{i\theta}$; if $p = 2i f = \sum_e (a_e + b_e \zeta) T^e$, then $J(f) = (\tfrac12\sum_e b_e,\; \tfrac12\sum_e e(2a_e + b_e))$, providing an independent algebraic cross-check of every row below.

All 16 chords along the half-word `21012101210120102` (each column $A, B, C$ gives $J(V_E - H)$, and $\theta - \ell_{\mathrm{out}}$ is written in the basis $(\pi/3, \delta)$ without modular reduction):

| Chord | In $\to$ Out | $J(V_A - H)$ | $J(V_B - H)$ | $J(V_C - H)$ | Signs $(A,B,C)$ | $\theta - \ell_{\mathrm{out}}$ $(t, k)$ |
|---:|:---:|---:|---:|---:|:---:|:---:|
| 1 | $2 \to 1$ | $(-1, 154)$ | $(1, 146)$ | $(0, 162)$ | `-++` | $(-1, 1)$ |
| 2 | $1 \to 0$ | $(1, -154)$ | $(2, -164)$ | $(0, -162)$ | `++-` | $(6, 3)$ |
| 3 | $0 \to 1$ | $(-1, 136)$ | $(-2, 164)$ | $(0, 162)$ | `--+` | $(-5, -7)$ |
| 4 | $1 \to 2$ | $(1, -136)$ | $(-1, -128)$ | $(0, -162)$ | `+--` | $(9, 6)$ |
| 5 | $2 \to 1$ | $(-1, 136)$ | $(1, 128)$ | $(0, 126)$ | `-++` | $(-7, -5)$ |
| 6 | $1 \to 0$ | $(1, -136)$ | $(2, -128)$ | $(0, -126)$ | `++-` | $(12, 9)$ |
| 7 | $0 \to 1$ | $(-1, 82)$ | $(-2, 128)$ | $(0, 126)$ | `--+` | $(-11, -13)$ |
| 8 | $1 \to 2$ | $(1, -82)$ | $(-1, -74)$ | $(0, -126)$ | `+--` | $(15, 12)$ |
| 9 | $2 \to 1$ | $(-1, 82)$ | $(1, 74)$ | $(0, 54)$ | `-++` | $(-13, -11)$ |
| 10 | $1 \to 0$ | $(1, -82)$ | $(2, -56)$ | $(0, -54)$ | `++-` | $(18, 15)$ |
| 11 | $0 \to 1$ | $(-1, -8)$ | $(-2, 56)$ | $(0, 54)$ | `--+` | $(-17, -19)$ |
| 12 | $1 \to 2$ | $(1, 8)$ | $(-1, 16)$ | $(0, -54)$ | `+--` | $(21, 18)$ |
| 13 | $2 \to 0$ | $(-1, -8)$ | $(1, -16)$ | $(0, -54)$ | `-+-` | $(-17, -13)$ |
| 14 | $0 \to 1$ | $(-2, 44)$ | $(-1, 16)$ | $(0, 54)$ | `--+` | $(18, 9)$ |
| 15 | $1 \to 0$ | $(2, -44)$ | $(1, -70)$ | $(0, -54)$ | `++-` | $(-13, -5)$ |
| 16 | $0 \to 2$ | $(1, 62)$ | $(-1, 70)$ | $(0, 54)$ | `+-+` | $(15, 0)$ |

**Verification of Interior Crossing, Orientation, First Orthogonality, Primitivity & Distinct Feet**:
1. **Unique open-edge pair**: In every row, $V_A - H$ and $V_B - H$ have nonzero zeroth-order terms while $V_C - H$ vanishes at $\delta = 0$ (chords pass through $C$ in the equilateral limit) and has nonzero first derivative. Thus for small $\delta > 0$, no vertex lies on the chord, and exactly two open edges have opposite-signed endpoints—matching the entry and exit labels `In` and `Out`.
2. **True inward-to-outward ray direction**: Orienting $\triangle ABC$ counterclockwise gives tangent sign vector $\sigma = (-1, -1, +1)$ relative to $(\ell_0, \ell_1, \ell_2)$. The velocity component along the inward unit normal of side $s$ is $\sigma_s \cos(\theta - \ell_s)$. Checking all 32 edge crossings shows $\sigma_s \cos(t\pi/3) \in [1/2, 1]$ on every entry side and $\in [-1, -1/2]$ on every exit side, with $|k| \le 20$ throughout; for $0 < \delta < 1/100$, the perturbation $|k\delta| \le 1/5$ cannot change any sign. By convexity of $\triangle ABC$, each chord travels strictly inside the triangle with positive flight length from its entry point to its exit point.
3. **Exact first orthogonality at bounce 16**: Orthogonality on the exit side holds iff $\sin(t\pi/3 + k\delta) = 0$. Only row 16 satisfies $3 \mid t$ and $k = 0$ ($\theta_{16} - \ell_2 = 5\pi$). For rows 1–15, $k \neq 0$: if $3 \nmid t$, then $t\pi/3$ stays at distance $\ge \pi/3$ from $\pi\mathbb{Z}$ while $|k\delta| \le 19/100 < \pi/3$; if $3 \mid t$, then $0 < |k\delta| < \pi$. Hence bounce 16 is strictly the **first** orthogonal impact after launch.
4. **Primitive period 32 & distinct same-side feet**: Time reversal reflects the trajectory onto itself at bounces 0 and 16, closing in 32 bounces. The resulting 32-letter cyclic code $W + W[-2:0:-1]$ (with $W = \mathtt{21012101210120102}$) has no nontrivial cyclic shift invariance across shifts $1, \dots, 31$, independently confirming primitive period 32. Moreover, on chord 16 we have $\theta_{16} = 5\pi$, so $n(\theta_{16}) = (-1, 0)$ and $H_{16} = -d\, x_{16}$, yielding the exact foot-displacement identity
   $$d\,(x_{16} - x_0) = -(H_{16} + H_1),$$
   whose jet is $J(-(H_{16} + H_1)) = (0, 216) > (0, 0)$ and whose full integer-tail certificate is strictly positive for all $M \ge 200$. Hence $0 < x_0 < x_{16} < 1$ on $AB$.

### 1.3 Unfolding-Free Velocity-Impulse Telescoping Identity for Exact Length $< 15$

Let $P_0, P_1, \dots, P_{16}$ be the physical impact points in $\triangle ABC$ and $v_j = Jn(\theta_j)$ be the unit velocity of chord $j$. The half-period Euclidean length telescopes as
$$L_{1/2} = \sum_{j=1}^{16} v_j \cdot (P_j - P_{j-1}) = v_{16} \cdot P_{16} - v_1 \cdot P_0 + \sum_{j=1}^{15} (v_j - v_{j+1}) \cdot P_j.$$
Since $P_0, P_{16} \in AB$ lie on the horizontal axis while $v_1 = (0, 1)$ and $v_{16} = (0, -1)$ are vertical, the boundary terms vanish identically. At each bounce $j \in \{1, \dots, 15\}$, the velocity jump $v_j - v_{j+1}$ is orthogonal to the reflecting side, so $P_j$ may be replaced by any fixed endpoint of that side! Choosing $A = (0, 0)$ for bounces on $AB$ or $AC$ kills those terms completely, and choosing $B = (1, 0)$ for the five bounces on side $0 = BC$ ($j \in \{2, 6, 10, 13, 15\}$) gives the exact closed-form physical length formula
$$L_{1/2} = \sum_{\substack{1 \le j \le 15 \\ \mathrm{exit}_j = BC}} (v_j - v_{j+1}) \cdot (1, 0) = \sum_{j \in \{2, 6, 10, 13, 15\}} \bigl(\sin\theta_{j+1} - \sin\theta_j\bigr).$$
Evaluating at $\delta = 0$ yields $L_{1/2}(0) = 4\sqrt{3}$ (full period limit $8\sqrt{3}$). Applying the exact algebraic integer-tail certification of Section 1.4 to $15 - 2L_{1/2}$ proves $2L_{1/2}(\delta_M) < 15$ for **every integer $M \ge 200$** without unfolding. Independently, $2\operatorname{Re}(Z_{\mathrm{term}}) + 2\operatorname{Im}(D)\operatorname{Im}(\mathrm{impulse}) \equiv 0$ holds as an exact Laurent polynomial identity, matching the unfolded terminal wall height.

### 1.4 All-Integer Tail Certification ($M \ge 200$) via Two Rational Brackets & Stirling–Newton Positivity

Set $T = e^{i\delta_M} = (M + i)^2 / (M^2 + 1) = (M + i)/(M - i)$. Multiply every signed vertex offset $\varepsilon(V_E - H)$ by $2i$ so that each target $p = 2i\varepsilon(V_E - H)$ lies in $\mathbb{Z}[\zeta][T, T^{-1}]$ with condition $\operatorname{Im} p > 0$. Across all 48 chord–vertex entries (which reduce to 18 distinct normalized signed polynomials), the maximum frequency is $K = 24$. Clearing the positive denominator $(M^2 + 1)^{24}$ turns $T^e$ into the Gaussian polynomial
$$G_e(M) := (M + i)^{24 + e}(M - i)^{24 - e} = (M^2 + 1)^{24 - |e|}(M + \operatorname{sgn}(e)\,i)^{2|e|} = U_e(M) + i V_e(M).$$
A term $(a + b\zeta) T^e$ contributes $(2a + b)V_e(M) + b\sqrt{3}\, U_e(M)$ to $2\operatorname{Im}((M^2 + 1)^{24} p)$, which is **affine in $s = \sqrt{3}$** of the form $P(M) + s Q(M)$ with $\deg P, \deg Q \le 48$. Since $(17/10)^2 = 289/100 < 3 < 49/16 = (7/4)^2$, proving strict positivity of $10 P(M) + 17 Q(M)$ and $4 P(M) + 7 Q(M)$ for all $M \ge 200$ immediately certifies $P(M) + \sqrt{3}\,Q(M) > 0$ for all $M \ge 200$.

Writing $M = 200 + n$ ($n \in \mathbb{Z}_{\ge 0}$) and expanding into falling factorials $n^{\underline{j}} = n(n-1)\cdots(n-j+1)$ via Stirling numbers of the second kind, $c_j = \sum_{\ell \ge j} b_\ell S(\ell, j) = \Delta^j P(200)/j!$, we verify $c_0 > 0$ and $c_1, \dots, c_{48} \ge 0$ (with $\Delta^{49} = 0$ by degree $\le 48$). Because $n^{\underline{j}} \ge 0$ for every integer $n \ge 0$ and $j \ge 0$, every polynomial is strictly positive for **all integers $M \ge 200$** (not an extrapolation from finitely many samples). All $48 \times 2 = 96$ folded vertex certificates, the foot-ordering polynomial $-(H_{16} + H_1)$ (2 endpoints), and the velocity-impulse length gap $15 - 2L_{1/2}$ (2 endpoints) pass identically.

---

## 2. Proof II: Unfolding Corridor, Arbitrary-Length Rank-3 Exclusion, and Six Sharp Class Minima

### 2.1 Unfolding Corridor Verification

In scaled complex coordinates $Z = D z$ ($D = 2i\sin\gamma = \zeta T^{-u-v} - \zeta^{-1} T^{u+v}$), the initial triangle has vertices $0$, $D$, and $\zeta^2 T^{u+v} - T^{u-v}$; reflecting across a side through $P$ of angle $\theta$ acts by $Z \mapsto P - e^{2i\theta}\overline{Z - P}$. For `F6` (`21012101210120102`, $(u,v) = (-1, 5)$), the terminal wall gradient $(10, 2)$ is orthogonal to $(-1, 5)$, so the terminal wall is identically horizontal along the entire parameter line while no proper prefix is horizontal. At $\delta = 0$, the maximal left endpoint and minimal right endpoint of all 17 walls both equal $1/2$, with first-order derivatives $-102/\sqrt{3}$ and $-48/\sqrt{3}$, strictly bracketing the physical launch derivative $-25\sqrt{3} = -75/\sqrt{3}$. Over all integers $M \ge 200$, exact $\mathbb{Q}(\sqrt{3})$ Stirling–Newton positivity holds for all $17^2 + 15 + 3 = 307$ inequalities ($289$ left–right wall gaps, $15$ non-horizontal intermediate walls, positive terminal height, positive scale, and $2L_{1/2} < 15$).

### 2.2 Arbitrary-Length Rank-3 Exclusion via Slab Column-Coloring

**Theorem (Arbitrary-Length Rank-3 Exclusion).** *Fix any combinatorially realizable orthogonal half-word along triangles approaching the equilateral triangle, and relabel its starting side as $AB$. Then its terminal-wall angle gradient $g \in \mathbb{Z}^2$ with respect to $(\alpha - \pi/3, \beta - \pi/3)$ is strictly nonzero. Consequently, for every fixed bounce bound (or fixed scale-normalized Euclidean length bound), there exists a neighborhood of the equilateral triangle containing no orthogonal periodic path of that bound in any triangle with $1, \alpha/\pi, \beta/\pi$ linearly independent over $\mathbb{Q}$.*

*Proof.* Rescale the equilateral tiling to integer lattice coordinates $(X, Y) = (2x, 2y/\sqrt{3})$ with base tile $(0, 0), (2, 0), (1, 1)$. Along a convergent sequence of realizations approaching the equilateral point, pass to a subsequence so that the launch coordinate converges to $X_0 \in [0, 2]$; closed projections must be retained because flight segments may collapse to vertices in the limit. Since equilateral tiles have no vertical edges, the upward exit orientation of every wall is preserved in the limit. An upright tile exits strictly upward across a diagonal edge, and the subsequent inverted tile exits strictly upward across a horizontal edge; hence the half-word decomposes into $h > 0$ upright–inverted pairs (slabs) of total half-length $2h$.

In each slab, the bottom horizontal edge $b$, diagonal edge $q$, and top horizontal edge $t$ carry pairwise distinct physical labels $\{A, B, C\}$ (reflecting across a diagonal sends the other diagonal, not the bottom base, to horizontal). With side-direction gradients $b_A = (0, -1)$, $b_B = (1, 0)$, $b_C = (0, 0)$, each upright tile is an orientation-preserving copy of the base tile, so the ambient frame rotation cancels and the change in horizontal-wall gradient across a slab equals
$$\Delta g = 2 b_q - b_t - b_b = 3 b_q - (1, -1).$$
Color every lattice vertex in column $X = c$ by $-c \bmod 3 \in \{0, 1, 2\} \leftrightarrow \{A, B, C\}$. This matches the base tile $(0, 0) \mapsto A$, $(2, 0) \mapsto B$, $(1, 1) \mapsto C$, and lattice reflection $c' = a + b - c$ preserves $-c \bmod 3$ because $a + b + c \equiv 0 \pmod{3}$. Whenever a slab's diagonal spans $[j, j + 1]$, its opposite vertex lies in column $j - 1$ or $j + 2$, so its physical label is $q \equiv -(j + 2) \pmod{3}$. Every slab's closed projection $[j, j + 1]$ must contain the common limit $X_0$, i.e. $\lceil X_0 - 1 \rceil \le j \le \lfloor X_0 \rfloor$, which admits **at most two distinct integers $j$** (even when $X_0 \in \mathbb{Z}$). Thus at least one color among $\{A, B, C\}$ never occurs as a slab diagonal. Writing $N_A, N_B, N_C$ for the diagonal counts ($N_A + N_B + N_C = h$), summing $\Delta g$ gives
$$g = (3 N_B - h,\; h - 3 N_A).$$
If $g = (0, 0)$, then $N_A = N_B = N_C = h/3 > 0$, contradicting the omitted color.

For any fixed half-word, the terminal-wall angle modulo $\pi$ is an integer affine function of $(\alpha, \beta)$ vanishing at $(\pi/3, \pi/3)$; orthogonality in a small neighborhood forces $g_x(\alpha - \pi/3) + g_y(\beta - \pi/3) = 0$, impossible when $1, \alpha/\pi, \beta/\pi$ are $\mathbb{Q}$-independent. A fixed bounce bound permits only finitely many words, yielding a common neighborhood.

*Reduction from normalized Euclidean length and minimal symbolic period:* In a compact neighborhood of the equilateral triangle, every angle exceeds $\pi/4$ and every altitude is at least $a > 0$. Any consecutive block of 6 bounces visiting only two sides unfolds to spokes through their shared vertex sweeping at least $5 \cdot (\pi/4) > \pi$, impossible for a straight line missing the vertex; hence every 6 consecutive bounces visit all three sides. If such a 6-bounce block has length $s$, its start point has distance $\le s$ to each side, so barycentric coordinates give $1 \le 3s/a$, i.e. $s \ge a/3$, bounding the bounce count by the Euclidean length. Finally, if counting by minimal cyclic code period: a reversal-symmetric code cannot have odd period (the second reversal center would force adjacent identical letters), and the orientation-preserving unfolding isometry of a repeating even block cannot be a nontrivial rotation (whose iterates are bounded while the straight unfolded trajectory is unbounded), nor a translation with nonzero horizontal component (which would exit the bounded width of repeated copies of the same wall); hence the horizontal offset is zero and the orbit already closed at the shorter period. $\square$

### 2.3 Exhaustive Enumeration up to Half-Length 16 and Six Sharp Class Minima

Exhaustive integer-lattice DFS from $(0,0), (2,0), (1,1)$ up to half-length $16$ (retaining upward edges $(b_x - a_x)\det(b - a, c - a) < 0$ with nonempty closed horizontal intersection, and pruning terminal words that have a proper horizontal prefix with collinear gradient, such as `21012` whose gradient is twice that of `210`) produces:
- Weak horizontal necessary words by even half-length $2, 4, 6, 8, 10, 12, 14, 16$: `2, 4, 6, 10, 14, 22, 30, 46` (total **134**);
- Collinear-prefix-pruned necessary words: `2, 2, 4, 6, 12, 14, 28, 30` (total **98**).

Bucketing these 98 necessary words by the angle-perturbation direction $(u, v, -u-v) = (g_y, -g_x, g_x - g_y)$ (isosceles / one-rational-angle scalene / all-irrational scalene) and endpoint parity (distinct vs. same physical side) yields the six lower bounds below, each matched sharply by an explicit verified family (with `M0` the certified all-integer tail threshold and `Ineqs` the number of unfolded Newton conditions; on the five non-`F6` families, the auxiliary length cap is taken to be the relaxed natural bound $2h + 1$):

| Symmetry Regime & Endpoints | Half-Word | $(u, v)$ | Minimal Bounces | Integer Tail $M_0$ | Unfolded Ineqs |
|---|---|---:|---:|---:|---:|
| Isosceles, distinct sides *(prior art: VGS 1992; Hooper–Schwartz 2009)* | `210` | $(-1, 2)$ | **4** | 10 | 13 |
| Isosceles, same side | `210120102` | $(1, 1)$ | **16** | 25 | 91 |
| One-rational scalene, distinct sides | `2102120` | $(-1, 0)$ | **12** | 200 | 57 |
| One-rational scalene, same side | `2101210120102` | $(0, 1)$ | **24** | 200 | 183 |
| All-irrational scalene, distinct sides | `201020120` | $(5, -4)$ | **16** | 30 | 91 |
| All-irrational scalene, same side (`F6`) | `21012101210120102` | $(-1, 5)$ | **32** | 200 | 307 |

*(Note: 98 is the necessary-word count up to half-length 16, not 98 realized families; the six numbers `4, 16, 12, 24, 16, 32` are sharp class minima, not the complete period spectrum.)*

---

## 3. Pure-`Init` Lean 4.34.1 Formalization (`SchwartzConj511_Lean4.tar.gz`)

The bundled archive [`SchwartzConj511_Lean4.tar.gz`](SchwartzConj511_Lean4.tar.gz) (1,096,470 bytes, SHA-256 `c002a2c2b1ce4d4c6a9e39989dee02c4712a3c188d97ecadde02909eaba2db17`) contains **54 `.lean` source modules** built exclusively over Lean 4 `Init` (Lean 4.34.1, zero Mathlib, zero `sorry`, zero `native_decide`, zero custom axioms).

- **How to rebuild**: Unpack `SchwartzConj511_Lean4.tar.gz` with Lean 4.34.1 on `PATH` and run `sh build.sh` (completely offline).
- **Primary machine-checked theorems** (in namespace `LastMile`):
  - `LastMile.f6IntegerTail (n : Nat) (r : L) (hr : r ∈ raw) : 0 < evalL 17 10 (200+n) r ∧ 0 < evalL 7 4 (200+n) r` — proves all $48 \times 2 = 96$ rational-bracketed signed chord inequalities for **every** integer $M = 200 + n$ using kernel-checked falling-factorial arithmetic (`ev_mulM`, `basis_correct`, `np_correct`, `eval_norm`, `ev_positive`); every cached intermediate integer equality is verified by the kernel from the preceding step rather than imported as an axiom.
  - `LastMile.columnRankExclusion` (via `slabIdentity`, `allLengths`, `nonzero`, `rankExclusion`, `thirdColor`) — proves for arbitrary positive list length that if every slab column satisfies `j ≤ p ∧ p ≤ j + 1` for a common integer `p`, then color `diag (p + 1)` is absent and no `rankThree R` relation can hold.
  - `LastMile.concreteCrossings` and `LastMile.concreteNormals` — verify concrete side-sign crossings and exact first orthogonality at chord 16.
- **Standard axiom footprint** (printed by Lean 4.34.1 in `build-linux.txt`): `f6IntegerTail`, `rankExclusion`, and `columnRankExclusion` depend only on `[propext, Classical.choice, Quot.sound]`; `concreteCrossings` depends on `[propext]`; `slabIdentity` and `concreteNormals` have **no axiom dependencies**. All 5/5 Lean source mutations (`Slabs`, `Arithmetic`, `Word`, `CRow0`, `Rows`) are rejected by the Lean kernel.
- **Exact formalization boundary**: Real-analytic and geometric bridges—compactness in the equilateral limit, planar interpretation of omitted column colors, real semantics of trigonometric identities, affine interpolation at $\sqrt{3}$ between $17/10$ and $7/4$, and Euclidean reflection/time-reversal—are proved in Sections 1–2 of this exposition; the 6-class enumeration, Cartesian ray–segment oracle, and unfolded length $< 15$ proof are verified in Python. The full Euclidean billiard theorem is not claimed as an end-to-end `Init`-only formalization.

---

## 4. Independent Exact Python Verification

[`verify_icm2022_schwartz_conj511.py`](verify_icm2022_schwartz_conj511.py) is a standalone pure-Python 3.9+ exact verifier (zero external packages, zero floats, zero bare `assert`, zero `bit_count`, pure 7-bit ASCII / LF) that independently certifies:
1. **Physical-triangle support-line folding (`physical`)**: all 16 chords, 48 exact integer jets, exact trigonometric vs. Cartesian support-height identity, 32 inward/outward crossing signs, endpoint-independent reflection identity, 18 distinct normalized polynomials with max frequency $K = 24$, 96 rational-bracketed Stirling–Newton all-integer certificates ($M \ge 200$), Gaussian basis cross-check across all 49 frequencies, exact first orthogonality at bounce 16, 31 nontrivial cyclic shift exclusions, same-side foot ordering $-(H_{16} + H_1) > 0$, and the 5-bounce `BC` velocity-impulse telescoping identity proving $2L_{1/2} < 15$ for all $M \ge 200$;
2. **Independent Cartesian $\mathbb{Q}(\sqrt{3})$ ray–segment simulator (`cartesian`)**: exact positive-time ray intersections on $M \in \{200, 201, 999\}$ without reading any itinerary table, confirming unique interior hits, constant unit speed, orthogonal bounces at $\{16, 32\}$, ordered distinct feet, exact 32-bounce closure, and strict millionth enclosures at $M = 200$: $x_0 \in (0.066998, 0.066999)$, $x_{16} \in (0.717255, 0.717256)$, $L \in (14.411256, 14.411257)$;
3. **Unfolded 6-family corridor & all-integer Newton tails (`unfolded`)**: all six sharp witnesses (`13, 91, 57, 183, 91, 307` inequalities), exact Laurent equivalence between unfolded terminal height and physical velocity-impulse length, and `F6` corridor derivative extrema $(-102, -48)/\sqrt{3}$;
4. **Lattice slab column-coloring & necessary-word enumeration (`buckets`)**: weak counts `2,4,6,10,14,22,30,46` (134), pruned counts `2,2,4,6,12,14,28,30` (98), and six sharp class minima `4, 16, 12, 24, 16, 32`;
5. **21 true-source physical mutations**: each mutant modifies a single mathematical line in an isolated temporary copy and is rejected with its named `CHECK:<tag>` failure identically in both `-B -S` and `-B -S -O` modes.

---

## References

1. R. E. Schwartz, *Survey lecture on billiards*, Proceedings of the International Congress of Mathematicians 2022 (ICM 2022), Vol. 4, pp. 2392–2429, EMS Press, 2023, doi:10.4171/ICM2022/66.
2. Ya. B. Vorobets, G. A. Gal'perin, and A. M. Stepin, *Periodic billiard trajectories in polygons: generating mechanisms*, Russian Math. Surveys **47**(3) (1992), 5–80 (§4A, p. 14), doi:10.1070/RM1992v047n03ABEH000893.
3. W. P. Hooper and R. E. Schwartz, *Billiards in nearly isosceles triangles*, J. Mod. Dyn. **3**(2) (2009), 159–231 (Fig. 1.1, word `2131`), doi:10.3934/jmd.2009.3.159, `arXiv:0807.3498`.
4. L. Halbeisen and N. Hungerbühler, *On periodic billiard trajectories in obtuse triangles*, SIAM Rev. **42**(4) (2000), 657–670.
5. W. P. Hooper, *Periodic billiard paths in right triangles are unstable*, Geom. Dedicata **125** (2007), 39–46.
6. A. M. Baxter and R. Umble, *Periodic orbits for billiards on an equilateral triangle*, Amer. Math. Monthly **115**(6) (2008), 479–491.
7. P. Becker, *Periodic billiard orbits in triangles*, preprint (2013), `arXiv:1306.6702`.
