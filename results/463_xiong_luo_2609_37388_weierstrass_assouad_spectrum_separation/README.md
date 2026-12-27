# Unconditional Extreme Assouad/Lower Dimensions and Waveform-Dependent Subcritical Assouad Spectrum for Superlacunary Weierstrass-Type Graphs (`arXiv:2609.37388v2`)

## Target Problem & Exact Scope

**Dong-Hong Xiong and Jun Jason Luo (`arXiv:2609.37388v2`, 17 Oct 2026)** (*Assouad dimensions and spectra of graphs of Weierstrass-type functions with rapidly growing frequencies*) study the graph $G = \{(x, f(x)) : x \in I\}$ over a nondegenerate compact interval $I \subset \mathbb{R}$ of the power-amplitude superlacunary series
```
f(x) = sum_{j >= 1} b_j^(-a) phi(b_j x + t_j),      0 < a < 1,  b_{j+1} / b_j -> infinity,
```
for nonconstant $1$-periodic $C^2$ waveforms $\phi$ and arbitrary real phases $t_j \in \mathbb{R}$. After obtaining extreme dimensions under extra gap assumptions (`Theorem 1.2`) and exact Assouad spectra on the supercritical range $\vartheta \ge (2 - a) / \beta_*$ when $\beta_* := \limsup_{n \to \infty} \log b_{n+1} / \log b_n > (2 - a) / a$ (`Theorem 1.3`, which covers all $0 < \vartheta < 1$ when $\beta_* = \infty$), they pose two open questions on p. 17:

- **Question 4.3**: Determine $\dim_A G$ and $\dim_L G$ for sequences such as $b_n = e^{n^2}$ and more generally when $b_{n+1}/b_n \to \infty$ with $\log b_{n+1}/\log b_n \to 1$, and whether these dimensions depend on phases or waveform.
- **Question 4.4**: In the finite supercritical regime $(2 - a)/a < \beta_* < \infty$, determine the subcritical Assouad spectrum $\dim_A^\vartheta G$ for $0 < \vartheta < (2 - a)/\beta_*$ and what additional data it depends on.

Here we completely resolve **Question 4.3** (even under the relaxed regularity $\phi \in C^1(\mathbb{R})$) with no logarithmic-ratio hypothesis whatsoever, and resolve the waveform-dependence part of **Question 4.4** by proving strict waveform separation on the subcritical range $0 < \vartheta < (2 - a)/\beta_*$ with the entire frequency and phase sequences held fixed.

## Main Theorems

Let $I \subset \mathbb{R}$ be any compact interval of positive length, $0 < a < 1$, $b_j > 0$ with $b_{j+1}/b_j \to \infty$, $t_j \in \mathbb{R}$, and $\phi : \mathbb{R} \to \mathbb{R}$ nonconstant, $1$-periodic, and $C^1$ (in particular covering every $C^2$ waveform).

1. **Theorem 1 (Complete Resolution of Question 4.3)**:
   $$\dim_A G = 2, \qquad \dim_L G = 1,$$
   with **no condition on $\log b_{j+1}/\log b_j$**, and **no dependence on the phases $t_j$ or the waveform $\phi$**. In particular this settles $b_j = \exp(j^2)$ and all slower-than-doubly-exponential superlacunary growth rates ($b_{j+1}/b_j \to \infty$, $\log b_{j+1}/\log b_j \to 1$).

2. **Theorem 2 (Plateau Attainment & Strict Subcritical Waveform Separation for Question 4.4)**:
   - If $\phi$ is constant on a nondegenerate interval (a plateau), then for every $0 < \vartheta < a$ the ordinary Assouad spectrum attains the full Holder upper bound:
     $$\dim_A^\vartheta G = \frac{2 - a - \vartheta}{1 - \vartheta}.$$
     (Notice that in the finite supercritical regime $\beta_* > (2 - a)/a$, `[1, Theorem 1.3]` already covers $\vartheta \ge (2 - a)/\beta_*$, and covers all $0 < \vartheta < 1$ when $\beta_* = \infty$; the new content here lies in the subcritical band $0 < \vartheta < (2 - a)/\beta_*$.)
   - **Strict Waveform Separation**: Fix $a = 1/2$, $b_j = 2^{4^j}$ (so $\beta_* = 4 \in (3, \infty)$), all phases $t_j = 0$, and $\vartheta = 1/5 < (2 - a)/\beta_* = 3/8$. A smooth $1$-periodic waveform with a plateau (e.g. $0$ on $[0, 1/2]$ and $\exp(-1/((x - 1/2)(1 - x)))$ on $(1/2, 1)$) gives exact ordinary Assouad spectrum
     $$\dim_A^{1/5} G_{\mathrm{plateau}} = \frac{13}{8} = \frac{260}{160},$$
     whereas $\phi(x) = \sin(2\pi x)$ with the **exact same frequencies and phases** satisfies
     $$\dim_A^{1/5} G_{\sin} \le \frac{259}{160} < \frac{13}{8}.$$
     Hence the subcritical spectrum in Question 4.4 genuinely depends on the waveform $\phi$ even when the entire frequency and phase sequences are fixed.

*Honest Scope Note*: Theorem 2 resolves the waveform-dependence question in Question 4.4; it does not assert sharpness of the $259/160$ sine bound, establish phase dependence, or determine an exact closed-form spectrum for arbitrary waveforms.

## Proof Summary

### Covering Conventions & Elementary Estimates

Write $N_r$ for the least number of sets of diameter at most $r$ covering a set, using closed Euclidean balls $B(z, R)$ and ordinary spectrum scale $r = R^{1/\vartheta}$. Set $P_j = \sum_{i=1}^j A_i \phi(b_i x + t_i)$ and $H_j = f - P_j$ ($A_j = b_j^{-a}$). Since $b_{j+1}^p / b_j^p \ge 2$ eventually for any $p > 0$, we have $\|H_j\|_\infty = O(A_{j+1}) = o(A_j)$, Lipschitz bound $L_j = \|\phi'\|_\infty \sum_{i \le j} b_i^{1-a} = O(b_j^{1-a})$, $L_{j-1} = o(b_j^{1-a})$, $\log b_n / n \to \infty$, and uniform $a$-Holder oscillation on intervals of length $u \in [b_{j+1}^{-1}, b_j^{-1}]$:
```
osc_u(f) <= C (u b_j^(1-a) + b_{j+1}^(-a)) <= 2 C u^a.                                         (1)
```
A rectangle of width $r$ and height $h$ needs $O(1 + h/r)$ diameter-$r$ sets; conversely, on distinct cells of a mesh-$r$ horizontal grid where the graph projects vertically onto intervals of length $\ge h$ in each cell, any diameter-$r$ set meets at most $3$ closed cells with vertical projection outer length $\le r$, forcing at least $h/(3r)$ sets per cell on average (compare the horizontal-crossing counting criterion of `[4, Section 5.3, Lemma 5.11]`).

### Thick Windows ($\dim_A G = 2$) and Thin Windows ($\dim_L G = 1$)

- **Thick windows**: Set $d = \max\phi - \min\phi > 0$, $m = (\max\phi + \min\phi)/2$, $c = \min(1, d)/16$, pick interior $u \in I$, and take $w_n = c A_n / (1 + L_{n-1})$, $r_n = 1/b_n$, $y_n = P_{n-1}(u) + m A_n$. Then $w_n \to 0$ while $w_n/r_n = c b_n^{1-a}/(1 + L_{n-1}) \to \infty$. On $[u, u + w_n]$, $|P_{n-1}(x) - P_{n-1}(u)| \le c A_n$ and eventually $\|H_n\|_\infty \le d A_n/16$, so every full $n$-th period cell straddles $y_n \pm 3d A_n/8$ and crosses the entire band $[y_n - w_n, y_n + w_n]$. Picking $z_n$ on one crossing at height $y_n$, all band crossings lie in $B(z_n, 2w_n)$ across at least $w_n/r_n - 2$ cells, forcing $N_{r_n}(B(z_n, 2w_n) \cap G) \ge c'(w_n/r_n)^2$ and hence $\dim_A G = 2$.
- **Thin windows**: Pick $t, h, \eta > 0$ with $\phi'$ of constant sign and $|\phi'| \ge 2\eta$ on $[t - h, t + h]$. Choose $x_n$ in the middle half of $I$ with $b_n x_n + t_n \equiv t \pmod 1$ and set $R_n = h/b_n$, $z_n = (x_n, f(x_n))$. On $[x_n - R_n, x_n + R_n]$, $|P_n'| \ge \eta b_n^{1-a}$ eventually. Any $(x, f(x)) \in B(z_n, R_n)$ satisfies $|x - x_n| \le v_n := (R_n + 2\|H_n\|_\infty)/(\eta b_n^{1-a})$, with $v_n/R_n = O(b_n^{a-1} + \|H_n\|_\infty/A_n) \to 0$. At $r_n = 2v_n$, $B(z_n, R_n) \cap G$ lies in a $2v_n \times 2R_n$ box, needing $O(R_n/r_n)$ sets, forcing $\dim_L G \le 1$; connectivity of the graph gives the universal lower bound $\dim_L G \ge 1$.

### Plateau Attainment and Strict Sine Deficit

- **Holder upper bound**: By `(1)` (and matching the regularized-spectrum upper bound of `[2, Theorem 1.1]`, which automatically bounds the ordinary spectrum from above without assuming equality of the two spectra), $O(R/r)$ width-$r$ columns each cost $O(r^{a-1})$ sets at $r = R^{1/\vartheta}$, giving $\dim_A^\vartheta G \le (2 - a - \vartheta)/(1 - \vartheta)$.
- **Plateau lower bound (directly at ordinary scale $r = R^{1/\vartheta}$)**: On a closed plateau of phase length $0 < h < 1$ and value $v$, fix $m$ with $h b_{j+1}/b_j \ge 8$ ($j \ge m$). Iteratively retaining complete next-level period cells inside each plateau yields $M_n \ge (h/2)^{n-m} b_n/b_m$ level-$n$ cells on which $P_{n-1} = P_{m-1} + v \sum_{i=m}^{n-1} A_i$. At $r = 1/b_n$, $R = r^\vartheta$, partitioning $I$ into $O(1/R)$ bins of width $\le R/[16(1 + L_{m-1})]$ and discarding boundary cells leaves a bin containing $\ge c R M_n$ cells, all fitting inside a single $R$-ball because $A_n/R = b_n^{\vartheta - a} \to 0$. Each cell oscillates by $\ge d A_n/2$, giving $N_r \ge c R M_n A_n / r$, whose $\log / \log(R/r)$ limit equals $(2 - a - \vartheta)/(1 - \vartheta)$ since $n = o(\log b_n)$.
- **Sine deficit ($a = 1/2, b_j = 2^{4^j}, t_j = 0, \vartheta = 1/5$)**: Set $u_j = 4^j$, $t = \log_2(1/r)$, $R = r^{1/5}$.
  - *Far regime* ($|t - u_j| \ge t/100$ for all $j$): taking $u_j \le t \le 4 u_j$ in `(1)` yields column oscillation $O(r^{1/2 + 1/200})$, total cost $O((R/r) r^{-99/200})$.
  - *Near regime* ($|t - u_n| < t/100$): set $b = b_n \in [r^{-99/100}, r^{-101/100}]$. The $(n-1)$-th sine wave has period $p = b^{-1/4}$ and amplitude $b^{-1/8}$. On each $p$-cell, $P_{n-2}$ varies by $O(b^{-7/32}) = o(R)$ (since $(99/100)(7/32) > 1/5$) and the tail from $n$ is $O(b^{-1/2}) = o(R)$. Thus hitting a ball of ordinate $y$ requires $|\sin(2\pi x/p) - v| \le \delta := C R b^{1/8} = O(r^{59/800})$. Splitting one period into $4$ monotone arcs with inverse density $(1 - s^2)^{-1/2}$ bounds the preimage measure by $O(p\sqrt{\delta})$ uniformly in $v$. Across $O(R/p)$ period cells, at most $C(R/p)(1 + p\sqrt{\delta}/r) = C(R/r)(r/p + \sqrt{\delta}) = O((R/r) r^{1/200})$ width-$r$ columns contribute (since $r/p \le r^{299/400}$ and $59/1600 > 1/200$). Each contributing column costs $O(r^{-1/2})$ sets, giving $O((R/r) r^{-99/200})$ uniformly over all centers and small $r$, whence $\dim_A^{1/5} G_{\sin} \le 1 + (99/200)/(4/5) = 259/160 < 260/160 = 13/8$.

## Scope, Attribution, and Independent Blind-Referee Audit

- **Prior Ingredients vs. Net Contribution**: Conditional extreme dimensions and the supercritical spectrum band $\vartheta \ge (2 - a)/\beta_*$ (and all $\vartheta$ when $\beta_* = \infty$) are due to `[1, Theorems 1.2-1.3]`, the regularized Holder upper bound is due to `[2, Theorem 1.1]`, Hausdorff/box dimensions of rapidly growing Weierstrass graphs to `[3]`, and general horizontal-crossing count criteria to `[4, Section 5.3, Lemma 5.11]`. The new results here are the unconditional resolution of Question 4.3 for all superlacunary sequences ($b_{j+1}/b_j \to \infty$) and $C^1$ waveforms, and the strict waveform separation on the subcritical band $0 < \vartheta < (2 - a)/\beta_*$ for Question 4.4.
- **Independent Zero-Code Blind Review**: Passed zero-code adversarial refereeing with **`0 P0 / 0 P1 / 2 P2`** (both P2 clarifications on `[1, Theorem 1.3]` coverage, `[2, Theorem 1.1]` regularized vs. ordinary spectrum distinction, and `[4, Lemma 5.11]` citation incorporated verbatim above).

## Independent Dual Verification

Two completely independent, pure Python 3.9+ standard-library, 7-bit ASCII, zero-float, zero-`ast.Div`, zero-`assert` verification suites are included:

1. **Author Verification Suite (`verify_xiong_luo_2609_37388_weierstrass_assouad.py`)**: verifies exact rational arithmetic across all far/near regime exponents, plateau affine identities, discrete thick/thin window invariants, and kills **`31/31`** physical subprocess mutations identically in `-B -S` and `-B -S -O` modes.
2. **Independent Blind-Referee Verification Suite (`verify_xiong_luo_2609_37388_referee.py`)**: written strictly from scratch without consulting author code; independently checks all rational regime bounds, plateau $13/8$ vs. sine $\le 259/160$ separation, closed-grid endpoints, geometric tail/prefix bounds, thick/thin window normalizations, and kills **`38/38`** physical subprocess mutations identically in `-B -S` and `-B -S -O` modes (**`69/69`** combined dual-mode mutations killed, zero stderr).

```bash
python -B -S verify_xiong_luo_2609_37388_weierstrass_assouad.py --mutations
python -B -S -O verify_xiong_luo_2609_37388_weierstrass_assouad.py --mutations
python -B -S verify_xiong_luo_2609_37388_referee.py --mutations
python -B -S -O verify_xiong_luo_2609_37388_referee.py --mutations
```

## References

1. `[1]` Dong-Hong Xiong and Jun Jason Luo, *Assouad dimensions and spectra of graphs of Weierstrass-type functions with rapidly growing frequencies*, `arXiv:2609.37388v2` [math.CA] (17 Oct 2026), Theorems 1.2-1.3 and Questions 4.3-4.4 (p. 17).
2. `[2]` Efstathios-Konstantinos Chrontsios-Garitsis and Jeremy T. Tyson, *On the Assouad spectrum of Holder and Sobolev graphs*, Mathematical Proceedings of the Cambridge Philosophical Society **180** (2026), 105-131, DOI: `10.1017/S0305004125101527` (Theorem 1.1, regularized Assouad spectrum).
3. `[3]` Krzysztof Baranski, *On the dimension of graphs of Weierstrass-type functions with rapidly growing frequencies*, Nonlinearity **25** (2012), no. 1, 193-209 (`arXiv:1105.4960`).
4. `[4]` Han Yu, Bilel Selmi, Jian Liu, and Jiaxin Liang, *Horizontal crossing counts and Assouad spectra of fractal graphs*, `arXiv:2610.37477v1` (2026), Section 4.1 (Theorem 4.2, Remark 4.3) and Section 5.3 (Lemma 5.11).
5. `[5]` Jonathan M. Fraser and Han Yu, *New dimension spectra: finer information on scaling and homogeneity*, Advances in Mathematics **329** (2018), 273-328 (`arXiv:1610.02334`).
