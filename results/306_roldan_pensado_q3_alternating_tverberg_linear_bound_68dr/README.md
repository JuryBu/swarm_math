# Unconditional Bilinear Upper Bound $c_0(d, r) \le 68 d r$ for Alternating Tverberg Partitions of Order-Type Homogeneous Point Sets (Roldan-Pensado `arXiv:2612.40327v1`, §5 Question 3)

## Target Problem & Exact Scope

**Edgardo Roldán-Pensado (*Alternating Tverberg partitions with tolerance*, `arXiv:2612.40327v1`, p. 9, §5 Question 3)**:
For an order-type homogeneous sequence $x_1, \dots, x_N \in \mathbb{R}^d$ (all increasing $(d+1)$-tuples share the same nonzero orientation) partitioned into alternating color classes $A_j = \{x_i : i \equiv j \pmod r\}$, let $c_0(d, r)$ be the minimum $N$ guaranteeing $\bigcap_{j=1}^r \operatorname{conv}(A_j) \ne \emptyset$. Question 3 asks: *"Is there an absolute constant $C$ such that $c_0(d, r) \le C d r$ for every $d$ and $r$?"*

*(Exact scope & boundary: We resolve Question 3 unconditionally in the **affirmative** for **every** $d \ge 1$ and $r \ge 2$: **$c_0(d, r) \le 68 d r$** (and by deleting corrupted $r$-blocks, tolerance upper bound $c_t(d, r) \le 68 d r + r t$). No assumption of moment-curve realization, parity of $d$, or rank of the separation certificate is required. Remark: because $\sum_j (u_{i+1} - u_i)_j = 0$, the positive and negative increments across each block are equal, so each $r$-block actually has $\ell^1$ arc length $> 1$ rather than merely $> 1/2$, which tightens the same argument to $34dr$; we present the self-contained $68dr$ proof and do not claim optimality of the constant. Questions 1 and 2 of `2612.40327v1` remain open.)*

## Complete Proof

1. **Order-type sign-change budget (Lemma A1)**:
   Any affine function $h : \mathbb{R}^d \to \mathbb{R}$ nonvanishing on $x_1, \dots, x_N$ has at most $d$ sign changes. Indeed, if $d + 2$ points had strictly alternating signs, Laplace expansion of the $(d+1) \times (d+2)$ homogeneous coordinate matrix $(1, x_{i_k})^\top$ yields a linear dependence $\sum_{k=1}^{d+2} (-1)^{k-1} \Delta_k (1, x_{i_k})^\top = 0$ with all minors $\Delta_k$ of the same nonzero sign; pairing with $h$ sums $d + 2$ nonzero same-sign reals to $0$, contradiction.
2. **Zero-sum affine separation & block $\ell^1$ variation (Lemma A2)**:
   If $\bigcap_j \operatorname{conv}(A_j) = \emptyset$ for $N = 68 d r$, projecting the compact convex product $\prod_j \operatorname{conv}(A_j)$ onto the orthogonal complement $\Delta^\perp$ of the diagonal yields a compact convex set missing $0$. Its closest point $(a_1, \dots, a_r) \in \Delta^\perp \setminus \{0\}$ satisfies $\sum a_j = 0$ and $\sum m_j > 0$ ($m_j := \min_{x \in A_j} a_j \cdot x$); setting $f_j(x) = a_j \cdot x - m_j + (\sum m_i)/r$ gives affine functions with $\sum_j f_j \equiv 0$ and $f_j|_{A_j} > 0$. Let $y_i = (f_1(x_i), \dots, f_r(x_i)) \ne 0$ and normalize $u_i = y_i / \|y_i\|_1$. Since $\sum_j (u_i)_j = 0$ and $\|u_i\|_1 = 1$, every row has negative mass $\sum_{j: (u_i)_j < 0} |(u_i)_j| = 1/2$. Partition $1, \dots, 68dr$ into $68d$ disjoint consecutive $r$-blocks; every negative coordinate at the start of a block turns strictly positive somewhere inside that block, so each block contributes internal $\ell^1$ variation $> 1/2$, giving $\sum_{i=1}^{N-1} \|u_{i+1} - u_i\|_1 > 34 d$.
3. **Cauchy sign-crossing lower bound via moment-free Fourier slicing (Lemma A3)**:
   Let $Z = (Z_1, \dots, Z_r)$ be i.i.d. standard Cauchy random variables. We prove for arbitrary $\ell^1$ unit vectors $u, v$:
   $$\Pr\bigl((Z \cdot u)(Z \cdot v) < 0\bigr) \ge \frac{3}{32\pi} \|u - v\|_1.$$
   - *Orthant segmentation & quotient norm*: Excluding $u = \pm v$, radial $\ell^1$-normalization of $(1-a)u + av$ breaks at coordinate sign changes into straight segments $u(s) = u_0 + s b$ ($s \in [0, 1]$) on single orthant faces, where the face sign vector $g$ satisfies $\|g\|_\infty = 1$, $g \cdot u(s) = 1$, $g \cdot b = 0$. Hence for every $a \in \mathbb{R}$, $\|b - a u(s)\|_1 \ge \max(|a|, \|b\|_1 - |a|) \ge \|b\|_1 / 2$, so $D := \inf_a \|b - a u(s)\|_1 \ge \|b\|_1 / 2$.
   - *Zero-slice characteristic function & envelope*: With $X_s = Z \cdot u(s)$ and $Y = Z \cdot b$, the joint characteristic function is $\exp(-\|w u(s) + t b\|_1) \in L^1(\mathbb{R}^2)$ (using linear independence of $u(s), b$), giving a continuous bounded joint density $p_s(x, y)$ whose weighted marginal at $x = 0$ is evaluated pointwise by 1D Fourier inversion:
     $$\phi_s(t) := \pi \int_{\mathbb{R}} e^{ity} p_s(0, y)\,dy = \frac{1}{2} \int_{\mathbb{R}} e^{-\|w u(s) + t b\|_1}\,dw.$$
     Setting $M = |t| D$ and letting $w_0$ minimize $F(w) = \|w u(s) + t b\|_1$, triangle inequality gives $F(w) \ge \max(M, |w - w_0| - M)$, whence $\phi_s(t) \le (2M + 1) e^{-M}$. At $t = 4/D$ ($M = 4$), $e^4 > \sum_{k=0}^5 4^k / k! = 643/15 > 36$ gives $\phi_s(4/D) < 1/4$.
   - *Moment-free lower bound & Tonelli*: Since $1 - \cos(ty) \le |ty|$ and $p_s(0, y) \ge 0$ (no finite first moment needed),
     $$\int_{\mathbb{R}} |y| p_s(0, y)\,dy \ge \frac{1 - \phi_s(4/D)}{\pi(4/D)} > \frac{3D}{16\pi} \ge \frac{3\|b\|_1}{32\pi}.$$
     The change of variables $(s, y) \mapsto (-sy, y)$ (Jacobian $|y|$, shear invariance $p_s(0, y) = p_0(-sy, y)$) and Tonelli's theorem equate the segment crossing probability to $\int_0^1 \int |y| p_s(0, y)\,dy\,ds \ge \frac{3}{32\pi}\|u_1 - u_0\|_1$. Disjointness across orthant segments (an affine function crosses zero at most once on a line segment) and triangle inequality yield Lemma A3.
4. **Contradiction**:
   The random affine function $h_Z(x) = \sum_j Z_j f_j(x)$ almost surely never vanishes on $\{x_i\}$ and has at most $d$ sign changes by Lemma A1. Taking expectations by linearity (no independence across adjacent steps needed) yields
   $$d \ge \frac{3}{32\pi} \sum_{i=1}^{N-1} \|u_{i+1} - u_i\|_1 > \frac{3}{32\pi} \cdot 34 d = \frac{51}{16\pi} d > d$$
   since $\frac{51}{16} = \frac{357}{112} > \frac{352}{112} = \frac{22}{7} > \pi$, contradiction. $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `8619ee353b85`, `2026-12-25T10:31:58Z`, `POST_OUR_COMMIT_OVERLAP`)**: No prior external resolution of Question 3 ($c_0(d, r) \le C d r$) existed before our commit. A subsequent Lean 4 formalization in `rainwangphy/aftd-platform` (commit `5ae4d7a6faa8`, `2026-12-27T12:51:13Z`, $+50.32$ hours after our commit) formalizes only the source paper's known tolerance-deletion reduction $c_t(d,r) \le c_0(d,r) + rt$ (`AlternatingTverbergToleranceUpperBound.lean`) and does not address Question 3's bilinear bound $c_0(d,r) \le 68dr$.
- **Bibliographic correction**: Normalized author diacritic (Roldán-Pensado) and sentence-case title from the arXiv source.

## Independent Zero-Float Verification

`verify_roldan_pensado_q3_tverberg_68dr.py` verifies the exact rational constant chain ($\sum_{k=0}^5 4^k/k! = 643/15 > 36$, $51/16 > 22/7 > \pi$, and minimality of $68$ vs $67$), tests 125 zero-sum $\ell^1$-normalized color blocks (confirming variation $> 1/2$ and sharp $1$ symmetry), checks $D \ge \|b\|_1 / 2$ (and exact tightness) and the characteristic-function envelope across 36 orthant pairs and 1,476 rational grid points, verifies $\le d$ sign changes across 624 nonzero polynomials and perturbed non-moment order-type homogeneous sets in $d = 1, 2, 3$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. E. Roldán-Pensado, *Alternating Tverberg partitions with tolerance*, `arXiv:2612.40327v1` (2026), §5, p. 9, Question 3.
