# Chen-Zhang-Zhang (arXiv:2611.29878v1) Problem 6.1: Exact Range of Quadratic Density Response on Expanding Circle Maps

## Source Problem

J. Chen, N. Zhang, and Y. Zhang, *Explicit Response Formulae and Request Problem for Smooth Expanding Endomorphisms*, [arXiv:2611.29878v1](https://arxiv.org/abs/2611.29878v1) (23 November 2026), Problem 2.3, Theorem 2.5, Problem 6.1, Condition (6.1), Proposition 6.2, and Remark 6.5:

- Given an expanding circle endomorphism $f \in \mathrm{EEnd}^n(\mathbb{T})$ ($d = |\deg f| \ge 2$) and prescribed first- and second-order ACIP density Taylor coefficients $(h, k)$ for $C^2$ perturbations $f_t = f + t u + t^2 v + o(t^2)$ with $u, v \in C^n(\mathbb{T})$, determine the exact attainable range of $(h, k)$ and the sharp regularity threshold on $(f, h, k)$.
- Condition (6.1) and Proposition 6.2 of [1] gave a sufficient family under $(f, h, k) \in C^7 \times C^5_0 \times C^4_0$ at $n = 5$, while Galatolo-Pollicott (Nonlinearity 30, 2017, Thm. 4.1) established smooth-base first-order sufficiency for orientation-preserving maps.

## Main Results

- **Theorem 1 (All-base first-order dichotomy, $n \ge 3$)**: For every $C^n$ expanding circle map $f$ (orientation-preserving or reversing), the exact linear response range is $\{h \in C^{n-2}_0 : W_1 + c \in \mathcal{I}_f^n \text{ for some } c \in \mathbb{R}\}$ where $\mathcal{I}_f^n = \sum_i a_i C^n$ is the local branch-weight module, which is always a proper subset of $C^{n-2}_0$ (by compactness and the open mapping theorem). Moreover, every $C^n$ velocity produces a $C^{n-1}$ response if and only if the range equals $C^{n-1}_0$, if and only if $f \in C^{n+1}$. Smooth targets alone do not cure rough maps: an explicit Takagi-conjugate $C^n$ expanding map admits no nonzero smooth first-order response.
- **Theorem 2 (Exact quadratic range and covering-degree dichotomy at $f \in C^{n+1}$, $n \ge 5$)**:
  - For **$d \ge 3$ sheets**: the exact attainable range of $(h, k)$ is the entire natural product $C^{n-1}_0 \times C^{n-2}_0$ (proved via a global nowhere-degenerate centered direction from $\cos(2\pi F(y)/d)$ and an elementary positive-interval ODE steering lemma).
  - For **$d = 2$ sheets (both $d = +2$ and $d = -2$)**: monodromy exchanges sheets ($E_1(x+1) = -E_2(x)$), forcing the kernel coordinate $s$ to be antiperiodic and vanish at some point $x_0$. Consequently $(h, k) \in C^{n-1}_0 \times C^{n-2}_0$ is attainable **if and only if** there exist $c \in \mathbb{R}$ and $x_0 \in \mathbb{T}$ such that $B_c^{(n-1)}$ has a finite ordinary two-sided derivative at $x_0$, where $B_c = W_2 - mh - \tfrac12 \rho' m^2$ and $m = (W_1 + c)/\rho$ (proved via $H/x \in C^{n-1}$ pointwise extension, a regular-singular contraction mapping $w = T_\lambda N_\delta(w)$ in $C^{n-1}[-1,1]$, and antiperiodic gluing).
  - **Sharp universal integer threshold**: At $n = 5$, $(f, h, k) \in C^6 \times C^4_0 \times C^4_0$ suffices universally (including $d = 2$), improving Condition (6.1)'s $(C^7, C^5, C^4)$, and none of the three integer exponents $(6, 4, 4)$ can be lowered independently (verified by explicit Takagi and $|x|^{n+1/2}$ endpoint counterexamples).
- **Theorem 3 (Data-only finite jet feasibility hierarchy)**: At arbitrary base regularity $f \in C^n$, attainability of $(h, k)$ is equivalent to uniform bounded-modulus feasibility of a nested hierarchy of finite real polynomial systems of degree at most $2$ in source jets.

## Files and Verification

- `paper_chen_2611_29878_quadratic_response.md`: Complete self-contained English proof incorporating all independent blind-referee clarifications (exact Galatolo-Pollicott Thm. 4.1 & Baladi citations, explicit branch-relabeling monodromy $E_1(x+1)=-E_2(x)$, and disambiguated $R[(L(u^2))'']$).
- `verify_chen_2611_29878_quadratic_response.py`: Zero-float, stdlib-only Python 3.9 exact rational verification script checking `2,870` Fourier duality modes across both orientations ($d = \pm 2, \pm 3, \pm 4$), `510` dyadic Takagi parents, `120` lacunary endpoints, and `49` weighted fibers, passing both `python -B -S` and `python -B -S -O` with byte-identical stdout and `27/27` physical source mutants killed.
