# Sharp Dimension Scale $\Theta(n^{-1/2})$ of the Ball Schwarzian Univalence Radius and Convex Product Counterexamples to Strip Extremality (`arXiv:2610.09133v1`)

## Target Problems
- **Source**: Rodrigo Hernández, *The Schwarzian derivative in several complex variables univalence and geometry*, `arXiv:2610.09133v1 [math.CV; math.DG]` (6 October 2026, survey; Open Problems section, `Survey_Sf_SCV.tex` lines 1306–1308 and 1318–1320).
- **Problem 1 (`Survey_Sf_SCV.tex` lines 1306–1308)**: *Determine the largest universal closed univalence threshold $\alpha_n$ (even its exact asymptotic order in the dimension $n \ge 2$) such that every locally biholomorphic mapping $F: B^n \to \mathbb{C}^n$ satisfying $\|S_F\| \le \alpha_n$ in the Bergman-metric diagonal operator norm is globally injective.*
- **Problem 2 (`Survey_Sf_SCV.tex` lines 1318–1320)**: *For normalized biholomorphic mappings $F \in K(B^n)$ with convex image, determine whether the Roper–Suffridge strip mapping (which attains $\|S\| = 1/\sqrt{n+1}$) is extremal for $M_n := \sup_{F \in K(B^n)} \|S_F\|$.*

## Main Results
**Theorem 1 (Exact Dimension Scale of the Ball Schwarzian Univalence Radius).**
*For every $n \ge 2$ and $N = n+1$, the largest constant $\alpha_n$ such that $\|S_F\| \le \alpha_n$ implies global univalence on $B^n$ satisfies*
$$\frac{1}{10\sqrt{n+1}} \le \alpha_n \le \frac{1}{\sqrt{n+1}},$$
*so $\alpha_n = \Theta(n^{-1/2})$ (strictly improving the prior sufficient $n^{-3/2}$ scale of Chuaqui–Hernández 2015). Using the sharper rational Cauchy bound $2(4/3)^{3/2} < 25/8$ yields the same proof with lower bound $1/(8\sqrt{n+1})$. A separate non-Roper–Suffridge triangular family $G_t(z,z') = (f_t(z), (1-z^2)^{-1/2} z')$ independently approaches the upper scale $1/\sqrt{n+1}$. The sharp numerical multiplier in $[1/8, 1]$ remains open.*

**Theorem 2 (Refutation of Roper–Suffridge Strip Extremality for All $n \ge 4$).**
*For every $n \ge 2$, the convex supremum $M_n = \sup_{F \in K(B^n)} \|S_F\|$ satisfies*
$$\max\left\{1, \frac{16(n-1)}{9(n+1)}\right\} \le \sqrt{n+1}\, M_n \le 2 + \frac{4n}{n+1}.$$
*Explicitly, the bounded real-convex product mapping $F(z_1, z') = \big((1 - \tfrac{3}{5}z_1)^{-5/3} - 1,\; z'\big)$ belongs to $K(B^n)$ and strictly exceeds the Roper–Suffridge strip norm $1/\sqrt{n+1}$ for every $n \ge 4$ (starting at $16/(15\sqrt{5}) > 1/\sqrt{5}$ for $n = 4$). The status of the strip in dimensions $n = 2, 3$ and the exact value of $M_n$ remain open.*

### Scope, Prior-Art Boundaries & Net-New Contribution
- **Prior art explicitly credited**: In `arXiv:2610.09133v1` and earlier papers [3–6, 8, 9, 20], the trace contraction identity (with the divergence sign noted in `Survey_Sf_SCV.tex` lines 371–374), the Jacobian-root derivative equation (lines 748–752 and 944–952; Chuaqui–Hernández 2013 eq. (3.6)), the general product-extension Schwarzian jet formulas (lines 410–415; Graham–Hamada–Kohr–Suffridge 2002), the exact Roper–Suffridge strip norm $1/\sqrt{n+1}$ (lines 1245–1257), and convex norm-order upper bounds (lines 688–696, yielding $< 2.52$ in $n=2$; compare the printed $\sqrt{2}$ term in Hernández 2006 Cor. 3.12) are already established.
- **Net-new mathematical increments**: (1) Bounding the full matrices $L^2$ and $DH(0)$ by operator norm before dividing by $n-1$ removes the dimension-loss factor and gives the uniform bound $|S^0(0)(v,v)| \le 2a^2 + 8a$ for $a = \sqrt{N}\|S\|$; (2) retaining the $1/N$ factor in the Jacobian root $J^{-1/N}$ at every recentered chart yields a dimension-free smallness threshold and proves global injectivity for $\|S\| \le 1/(10\sqrt{N})$ (and $1/(8\sqrt{N})$); (3) proving full real concavity of the fiber radius $R(w) = \sqrt{1 - |f^{-1}(w)|^2}$ for $b=3/5, c=8/5$ yields a bounded convex ball image whose Bergman–Schwarzian norm strictly beats the Roper–Suffridge strip for every $n \ge 4$.

## Files
- [`proof.md`](proof.md): Complete self-contained English proof incorporating all revisions from independent zero-code blind referee audit (in-place citations to `arXiv:2610.09133v1` lines 371–374, 410–415, 688–696, 748–752, 944–952 and [3,5,6,20], explicit $n \ge 2$ and $A > 0$ witness, distinction between positive semidefiniteness and strict concavity with explicit two-factor endpoint factorization, and complete verified 20-item journal/DOI bibliography).
- [`verify_hernandez_2610_09133_ball_schwarzian.py`](verify_hernandez_2610_09133_ball_schwarzian.py): Standalone pure Python 3.9+ standard-library exact rational verifier (zero floats, zero `ast.Div`, zero bare `assert`, pure 7-bit ASCII / LF). Independently checks polynomial third-order jets, trace contraction and divergence signs, Cauchy/root/Hessian budgets, Bergman dilation ratios, triangular non-RS jets, convex fiber Hessian and rational polynomial bounds, and `32/32` true-source physical semantic mutants (`survivors=0`), cross-validated against a second independent blind referee verifier (`35/35` physical mutants killed across dense jets up to dimension 9 and Hermitian/product metrics up to dimension 513).

## Verification
```sh
python -B -S verify_hernandez_2610_09133_ball_schwarzian.py
python -B -S -O verify_hernandez_2610_09133_ball_schwarzian.py
python -B -S verify_hernandez_2610_09133_ball_schwarzian.py --mutate
```
