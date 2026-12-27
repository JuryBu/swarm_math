# The Top $3q$ Homogeneous Obstructions of the Oriented Quadratic Cover Equation: All-$q$ Large-Gap Cubics, Fixed-Slope First-Row Theorems, and Characteristic-Zero Complete Intersection Certificates

## Abstract

We analyze the weighted homogeneous syzygy ideal cut out by the top $3q + 1$ reversed coefficients (indexed $k = 0, 1, \dots, 3q$, comprising the leading quadratic equation, the $2q + 1$ linear pivot rows, and the first $q - 1$ homogeneous syzygy rows $R_{2q+2}, \dots, R_{3q}$) of the oriented quadratic cover equation
$$
E := p(p - 2sp') - 6sU^2 p + bp + 3s^2 U^4 - 3bsU^2 - 3s = 0
$$
attached to the designated non-constant Poisson bracket branch $[P, Q]_{x,s} = sx^4 - bx^2 - 1$ (parameters $(\mu_0, \mu_1, \mu_2, \mu_3) = (-1, 0, -b, 0)$ in the Valqui–Guccione–Guccione Abel-equation framework, with $q_1 = -2sU$, $q := \deg U \ge 2$, $U$ monic with $U(0) = 0$, $p(0) = -b \neq 0$, $d := 2q + 1$, and $A := 4q + 1$). Throughout this paper we keep the scope explicitly delimited: our results establish explicit short-window polynomial obstructions and weighted projective emptiness of specified top-row syzygy ideals over fields of characteristic zero for this designated branch, and do **not** claim a proof of the two-dimensional Jacobian Conjecture or of arbitrary Newton-polygon branches.

Our main results are fourfold:
1. **Exact Pivot Product and Étale-vs-Field Norm Structure (Theorem 1)**: Over the quadratic étale $\mathbb{Q}$-algebra $K_\lambda := \mathbb{Q}[\lambda]/(A\lambda^2 + 6\lambda - 3)$ (which splits as $\mathbb{Q} \times \mathbb{Q}$ if and only if $q + 1 = 3m^2$), the pivot factors $a_k(\lambda) = -2(A - k)\lambda - 6$ satisfy
   $$
   a_k(\lambda_+)a_k(\lambda_-) = -\frac{12}{A}\bigl((4q + 4 - k)^2 - 12(q + 1)\bigr),
   $$
   which is strictly negative on $1 \le k \le 2q$. Hence $a_k(\lambda)$ is a unit in $K_\lambda$ and remains invertible under every ring homomorphism $K_\lambda \to K$ to a field $K$ of characteristic zero (equivalently, $a_k(\lambda_*) \neq 0$ in every characteristic-zero field containing a chosen root $\lambda_*$). We distinguish the non-split field norm from the split étale norm and determine the exact formal zero indices $k_\pm(m) = 6m(2m \pm 1)$ along the split corridor $q + 1 = 3m^2$, noting $k_-(m) - 3q = 3(m - 1)^2 \ge 0$ (strict for $m \ge 2$).
2. **All-$q$ Short-Window Large-Gap Cubic Obstruction (Theorem 2)**: While the full equation $E = 0$ already excludes the entire large-gap stratum via the inhomogeneous semigroup condition from the low row $bp'(0) = 3$, we show that for every $q \ge 2$, every ring homomorphism $K_\lambda \to K$ to a characteristic-zero field $K$, and every nonzero $v = (v_1, \dots, v_{q-1}) \in K^{q-1}$ with minimum active weight $r := \min\operatorname{supp}(v)$ satisfying $3r > d = 2q + 1$, the single homogeneous syzygy row $R_{3r}$ lying strictly inside the top-$3q$ window reduces unconditionally to the explicit nonzero monomial cube
   $$
   R_{3r} = \frac{648\,r^3\bigl((\rho + 3)^2 + 3r\bigr)}{D_1^3 D_2}\,v_r^3,
   $$
   where $\rho = A\lambda + 3$, $\rho^2 = 12(q + 1)$, and $D_i = -\rho^2 - 3\rho + 3ir$. Since $(\rho + 3)^2 + 3r > 0$ under both real embeddings, $R_{3r}$ alone eliminates the entire nonzero large-gap stratum $\{v_1 = \dots = v_{\lfloor d/3\rfloor} = 0\} \setminus \{0\}$ (equivalently, the corresponding locus in weighted projective space; the affine origin $v = 0$ satisfies every homogeneous row and is ruled out only by the inhomogeneous low row $bp'(0) = 3$ of the full equation). For $q = 3m - 1 \ge 5$ and $r = 2m$, the very first syzygy row $R_{2q+2}$ suffices.
3. **Fixed-Slope First-Row Theorem for Every $N \ge 3$ and Zero-Exception $N = 4$ Theorem for All Odd $q \ge 3$ (Theorem 3)**: Fix an integer $N \ge 3$ and consider all $q \ge 2$ such that $r := (2q + 2)/N$ is an integer in $[2, q - 1]$. Working first via a generic formal series over the rational-function field $\mathbb{Q}(h)$ (and specializing only the pole-free $(N - 1)$-jet at physical parameters, avoiding any assumption of an infinite specialized formal series), we prove that $[v_r^N]R_{2q+2}$ is nonzero on both branches outside an effectively computable finite set of $q$ depending only on $N$. On any narrow-band coordinate subspace $\operatorname{supp}(v) \subseteq [r, s_{\max}]$ with $s_{\max} < \frac{N}{N-1}r$, the polynomial $R_{2q+2}$ equals $([v_r^N]R_{2q+2})v_r^N$; hence whenever the coefficient is nonzero, $R_{2q+2}$ cuts out the face $v_r = 0$ and eliminates every support in the band with $r = \min\operatorname{supp}(v)$ (the condition $v_r \neq 0$ is sharp, as illustrated at $q = 7, N = 4, r = 4$ by $v_5 = 1$, where $R_{16} = 0$ on both branches). For $N = 3$ and $N = 4$ the exception set is **empty**: in particular, $N = 4$ ($r = (q + 1)/2$) excludes these $r$-active supports—the **punctured** $v_r$-axis ($v_r \neq 0$, equivalently the $v_r$-axis in weighted projective space) and its $v_r \neq 0$ narrow-band stratum—on both branches for every odd integer $q \ge 3$ (while the affine origin $v = 0$ satisfies every homogeneous row and is excluded only by the low row $bp'(0) = 3$ of the full equation).
4. **Characteristic-Zero Complete Intersection Certificates and High-Codimension Slices (Theorems 4–5)**: Fixing a field factor $F = \mathbb{Q}(\lambda_*)$ of $K_\lambda$, standard weighted complete-intersection algebra shows that weighted projective emptiness of $I = (R_{d+1}, \dots, R_{3q}) \subset F[v_1, \dots, v_{q-1}]$ is equivalent to $(R_{d+1}, \dots, R_{3q})$ forming a regular sequence, in which case $S/I$ is Artinian Gorenstein with exact Hilbert series $H_{S/I}(t) = \binom{3q}{q-1}_t$, total $F$-dimension $\binom{3q}{q-1}$, and a unique one-dimensional socle in the last nonzero degree $(q - 1)(2q + 1)$. By good-prime specialization at maximal ideals $\mathfrak{m} = (p, \lambda_* - \ell)$ of the localized integral coefficient ring $B = \mathbb{Z}_{(p)}[\lambda_*]$ (without assuming integrality of putative roots), we certify:
   - **$q = 6$ full variables ($v_1, \dots, v_5$)**: weighted projective emptiness using **only** the minimal 5 homogeneous equations $R_{14}, \dots, R_{18}$ (Hilbert length $8{,}568$, one-dimensional socle at weight $65$, vanishing on weights $66, \dots, 70$);
   - **$q = 7$ full variables ($v_1, \dots, v_6$)**: weighted projective emptiness using **only** the minimal 6 homogeneous equations $R_{16}, \dots, R_{21}$ (Hilbert length $54{,}264$, one-dimensional socle at weight $90$, vanishing on weights $91, \dots, 96$);
   - **$q = 8$ top-$24$ window ($R_{18}, \dots, R_{24}$)**: emptiness on the full 6-variable hyperplane $v_1 = 0$ and on all $\binom{7}{5} = 21$ five-active-weight coordinate subspaces (leaving unresolved only $v_1 \neq 0$ with at least $6$ active weights);
   - **$q = 11$ split $m = 2$ corridor ($R_{24}, \dots, R_{33}$)**: emptiness on all $\binom{10}{4} = 210$ four-active-weight coordinate subspaces on **both** rational field factors $\lambda_+ = 1/5$ and $\lambda_- = -1/3$ ($420$ slice certificates in total);
   - **Punctured $v_1$-axis ($v_1 \neq 0$, normalized to $u = 1 + T$)**: $R_{2q+2}(1) \neq 0$ certified on both branches for every $2 \le q \le 80$ via the complete explicit table of all $84$ minimal good-prime witnesses (Appendix A), excluding the $v_1$-axis in weighted projective space across this entire range.

---

## 1. Primary Literature Attribution and Exact Scope Delimitation

We record the exact relationship between the present work and the primary literature verified up to December 2026, separating established theorems from our incremental contributions:

1. **Classical Low-Degree and Two-Prime-Factor Results for Genuine Keller Pairs**: For genuine Keller pairs $(F, G) \in K[x, y]^2$ with Jacobian determinant $J(F, G) = \varepsilon \in K^\times$ over a field $K$ of characteristic zero, the foundational plane-embedding theorem of Abhyankar–Moh [1] and symmetric reduction of de Bondt–van den Essen [4] provide general structural context, while low-factor total-degree exclusions were developed progressively: Magnus [8] settled the coprime-degree case; Nakai–Baba [13] (Theorem 3, p. 408) proved invertibility when one coordinate has prime degree, degree $4$, or a specified twice-odd-prime degree; Appelgate–Onishi [2] established the general theorem over $\mathbb{C}$ when the total degree of **one** component has at most two prime factors; and Nagata gave further expositions and polygon-based arguments in his 1989 note [11] and his revised lecture notes [12, pp. 153–172] (see also Moskowicz [10, Theorems 1.1–1.2 and §2] for a historical synthesis of gcd and single-component degree criteria together with partial-degree analysis).

   In particular, genuine Keller pairs with partial degree $n := \deg_x F \le 3$ are completely classical and follow directly from Appelgate–Onishi [2]:
   - If $n = 0$, then $F \in K[y]$ and $J(F, G) = -F'(y) G_x \in K^\times$ forces $F'(y) \in K^\times$, so $F$ is affine-linear in $y$ and the pair is triangularly invertible.
   - If $n \in \{1, 2, 3\}$, write $F = \sum_{i=0}^{n} a_i(y)x^i$ with $t := \deg a_n$ and $g := \gcd(n, t)$, so $g$ is either $1$ or a prime ($2$ or $3$). Since $\gcd(n/g, t/g) = 1$, Dirichlet's theorem on primes in arithmetic progressions (unneeded when $n/g = 1$) yields an arbitrarily large prime $P \equiv t/g \pmod{n/g}$ such that $N := (gP - t)/n$ is an integer with $N \ge 2$ and $nN + t > iN + \deg a_i$ for all $0 \le i < n$. Applying the triangular shear $x \mapsto x + y^N$ transforms $F$ into a polynomial of total degree $gP$, a product of at most two primes. Passing to the finitely generated subfield $K_0 \subset K$ spanned by the coefficients of $F$ and $G$, embedding $K_0 \hookrightarrow \mathbb{C}$, and applying Appelgate–Onishi [2] gives polynomial inverse expressions $x, y \in \mathbb{C}[F, G]$ of bounded degrees; solving the resulting finite linear system over $K_0$ descends $x, y \in K_0[F, G] \subseteq K[F, G]$.

   We claim **no originality** for partial degrees $\le 3$ of genuine Keller pairs; moreover, this shear reduction does **not** apply to the non-constant Poisson bracket equation (1) studied below.

2. **Total-Degree Bounds for Genuine Keller Pairs**: Moh [9] ruled out genuine Keller counterexamples with $\max(\deg F, \deg G) \le 100$. Heitmann [7] established $\gcd(\deg F, \deg G) \ge 16$ for planar counterexamples (not an all-degree Abel-equation exclusion), later reproved in the Newton-polygon shape classification of Valqui–Guccione–Guccione [16]. Guccione–Guccione–Horruitiner–Valqui [6, Theorem 2.1] pushed the screen to $\max(\deg F, \deg G) \ge 125$ except possibly the ordered degree pairs $(72, 108)$ and $(108, 72)$, and the recent unreviewed preprint of Rychlik [14] claims to exclude $(72, 108)$ in characteristic zero via Laurent polynomial obstructions. All of these bounds refer to the total degrees of the original Keller pair, not to the auxiliary degree $q = \deg U$ in (1).

3. **The Valqui–Guccione–Guccione (VGG) Abel-Equation Reduction**: Valqui–Guccione–Guccione [15, Theorems 1–2, §2, §§3.4–3.5] reduce certain Newton-polygon edge configurations of planar Keller pairs to the bracket $[P, Q]_{x,s} = \mu_3 x^3 + \mu_2 x^2 + \mu_1 x + \mu_0 + s x^4$ (with initial conditions [15, (3.9)]) and an auxiliary differential equation [15, (3.8)]. In §3.5 they resolve monic $q_1$ of degrees $2, 3, 4$ (leaving degree $5$ unfinished) and show that $\mu_1 = \mu_2 = 0$ forces $\mu_0 = 0$ under their initial conditions. Since our designated branch has $q_1 = -2sU$ of degree $q + 1$ (which normalizes to a monic $q_1$ by a harmless scaling; see Section 2), the degree overlap of [15, §3.5] with our range $q \ge 2$ is precisely $q \in \{2, 3\}$ (not $q = 4$), while $\mu_2 = 0$ does not cover general $b \neq 0$.

4. **Azofeifa's Unreviewed Full-Equation Computations and Semigroup Targets**: In his online article *The missing powers* [3], Azofeifa studies $Q = yx^2 + 2p_{\mathrm{Az}}(y)x + q_{\mathrm{Az}}(y)$ (so $p_{\mathrm{Az}} = q_1/2 = -sU$ and $d_{\mathrm{Az}} := \deg p_{\mathrm{Az}} = q + 1$), explains the two semigroup targets $2d_{\mathrm{Az}} - 2 = d - 1$ and $2d_{\mathrm{Az}} - 1 = d$ (e.g., targets $18, 19$ for $d_{\mathrm{Az}} = 10$, including an explicit multi-gap example), and **reports** full-equation exclusions for $2 \le d_{\mathrm{Az}} \le 7$, i.e., $1 \le q \le 6$ (noting an initial-condition discrepancy in the literature and inviting independent review). Importantly, as noted in the remark after Theorem 2, the semigroup condition $\{d - 1, d\} \subset \langle i : v_i \neq 0 \rangle$ arising from the full equation's low row $bp'(0) = 3$ already excludes the **entire** large-gap stratum $3\min\operatorname{supp}(v) > d$ (including multi-variable supports) for the full equation (1).

5. **Source-Bounded Identification of Our Incremental Contributions**: In addition to [3], Christopher Albert (`https://github.com/itpplasma/jc2`, commits `7ca91556` on 2026-11-11 through `93c3c0a9` on 2026-12-24 [17]) independently derived the reduced equation, the $\sigma^2 = 12(q+1)$ split law $q + 1 = 3m^2$, and full-equation (`2q-1`-row) exclusions up to $q \le 8$ modulo $p = 59$ (leaving $q = 9$ open), and Zhuocheng Cai (`doi:10.5281/zenodo.25636147`, 2026-12-25 [18]) studied dyadic initial forms on the same branch. Relative to the primary sources surveyed above, we make **no** claim of priority for full-equation non-existence at $q \le 8$ or for full-equation exclusion of the large-gap stratum via the low-row semigroup condition, and we explicitly attribute the general weighted complete-intersection / Koszul Hilbert-series / Gorenstein socle implications of Theorem 4 to standard weighted commutative algebra (see, e.g., Faugère–Safey El Din–Verron [5]). Similarly, conjugate leading-root recursion combined with finite-window elimination has prior methodological precedent in another planar degree shape (e.g., the $(88, 132)$ oriented shape treated in `hexagon:2611.00724v1`), which acts on different variables, equations, and row systems. Within the primary sources examined up to December 2026, no matching short-window cubic formula, fixed-slope quartic theorem, or $q = 6, 7$ minimal-ideal complete-intersection certificate appears; our specific incremental contributions are:
   - the **explicit all-$q$ single-row homogeneous cubic formula $R_{3r}$** inside the short top-$3q$ window (without using the inhomogeneous low row) for arbitrary multi-variable nonzero supports with $3\min\operatorname{supp}(v) > d$ (Theorem 2);
   - the **fixed-slope first-row theorem** for every $N \ge 3$ and the **zero-exception $N = 4$ theorem** excluding the punctured $r = (q + 1)/2$ axis ($v_r \neq 0$, i.e., the axis in weighted projective space) and its $v_r \neq 0$ narrow-band stratum for every odd $q \ge 3$ (Theorem 3);
   - the **minimal 5-equation weighted complete intersection certificate** for $q = 6$ using $R_{14}, \dots, R_{18}$ alone, and the **minimal 6-equation weighted complete intersection certificate** for $q = 7$ using $R_{16}, \dots, R_{21}$ alone (beyond the $q \le 6$ range reported in [3]), together with their specialization to the Gorenstein $q$-binomial socle structure (Theorems 4–5);
   - the **short-window high-codimension slice certificates** at $q = 8$ (top-$24$ rows on $v_1 = 0$ and all $21$ five-active-weight subspaces) and $q = 11$ (top-$33$ rows on all $210$ four-active-weight subspaces on both rational branches), together with the complete explicit table of all $84$ minimal good-prime punctured $v_1$-axis witnesses across $2 \le q \le 80$ (Theorem 5 and Appendix A).

---

## 2. The Oriented Quadratic Cover Dictionary and True-Fiber ODE Distinction

Over a field $K$ of characteristic zero, write $s = y$ and $w = x - U(s)$ with $U \in K[s]$, and consider polynomials
$$
Q = sw^2 + C(s), \qquad P = sw^3 + L(s)w^2 + p(s)w + D(s), \qquad Z := C'(s),
$$
subject to the designated non-constant Poisson bracket
$$
[P, Q]_{x,s} = sx^4 - bx^2 - 1 \qquad (b \in K).
$$
Here the leading $s$-coefficients of $w^2$ in $Q$ and $w^3$ in $P$ are fixed identically to $s$, and the linear $x$-coefficient of $Q$ is $q_1 = -2sU$. This matches the Valqui–Guccione–Guccione [15, Theorem 1] bracket specialization $(\mu_0, \mu_1, \mu_2, \mu_3) = (-1, 0, -b, 0)$. In the notation of [15, (3.8)–(3.9)], the auxiliary polynomial $A_{\mathrm{VGG}} = s p_1 - q_1 p_2 + \frac{3}{4}q_1^2$ equals $sp$, substituting $q_1 = -2sU$ into [15, (3.8)] reproduces (1) below, and the initial conditions [15, (3.9)] reduce to $A_{\mathrm{VGG}}(0) = 0$ and $A'_{\mathrm{VGG}}(0) = -b$. Moreover, the monicity normalization of $q_1$ used in [15, §3.5] is harmless here: applying the scaling $x \mapsto ax$, $P(x,s) \mapsto a^{-3}P(ax,s)$, $Q(x,s) \mapsto a^{-2}Q(ax,s)$ with $a = -2$ turns $q_1 = -2sU$ into a monic polynomial of degree $q + 1$ while keeping the leading coefficients $s$ of $w^2, w^3$ unchanged and rescaling the constant term $\mu_0$ by a nonzero scalar. No claim is made here that arbitrary Newton-polygon pairs with equal slopes must normalize to this parameter specialization.

Because $w_x = 1$, computing $[P, Q]_{x,s} = [P, Q]_{w,s} = P_w Q_s - P_s Q_w$ (the two $-U' P_w Q_w$ terms cancel) yields coefficients $s$, $2L - 2sL'$, $p - 2sp' + 3sZ$, $2LZ - 2sD'$, and $pZ$ at $w^4, w^3, w^2, w^1, w^0$, respectively. Equating these to $s(w + U)^4 - b(w + U)^2 - 1$ matches $w^4$ identically and gives the four polynomial identities
$$
sL' - L = -2sU, \qquad p - 2sp' + 3sZ = 6sU^2 - b, \qquad sD' = LZ + bU - 2sU^3, \qquad pZ = sU^4 - bU^2 - 1.
$$
Reading $sL' - L = -2sU$ at $s^0$ and $s^1$ forces $L(0) = 0$ and $U(0) = 0$ (while leaving $L_1 = L'(0)$ unconstrained). Reading the second and fourth equations at $s = 0$ gives $p(0) = -b$ and $p(0)Z(0) = -1$, so $p(0) = -b \neq 0$. Eliminating $Z = (6sU^2 - b - p + 2sp')/(3s)$ from $pZ = sU^4 - bU^2 - 1$ yields the scalar polynomial equation
$$
E := p(p - 2sp') - 6sU^2 p + bp + 3s^2 U^4 - 3bsU^2 - 3s = 0. \tag{1}
$$

**Exact Existence Equivalence (Not a Bijection)**: Conversely, given any polynomial solution $(U, p, b) \in K[s]^2 \times K$ of (1) satisfying $U(0) = 0$ and $p(0) = -b \neq 0$, the numerator $6sU^2 - b - p + 2sp'$ vanishes at $s = 0$ and therefore uniquely defines $Z \in K[s]$ solving $B_2 := p - 2sp' + 3sZ - (6sU^2 - b) = 0$. Since $pB_2 - 3sB_0 = E$ holds identically for $B_0 := pZ - (sU^4 - bU^2 - 1)$, cancellation of $3s$ in $K[s]$ forces $B_0 = 0$. Next, $(j - 1)L_j = -2U_{j-1}$ determines all coefficients $L_j$ ($j \ge 2$) uniquely in characteristic zero while leaving $L_1 \in K$ arbitrary; the numerator $LZ + bU - 2sU^3$ vanishes at $s = 0$, so $D = \int s^{-1}(LZ + bU - 2sU^3)\,ds$ and $C = \int Z\,ds$ exist in $K[s]$ up to two arbitrary integration constants. Thus (1) is **existence-equivalent** (rather than in one-to-one bijection) to the designated bracket system $[P, Q]_{x,s} = sx^4 - bx^2 - 1$. Connecting back to a genuine Keller pair requires the multi-step Laurent-to-polynomial transport of [15, §2] (with edge endpoints $(3, 1), (0, 3q + 1)$ and $(2, 1), (0, 2q + 1)$) together with its additional shape constraints.

**Distinction from the True Quadratic-Fiber ODE**: For an actual Keller pair $F = a(y)x^2 + e(y)x + c(y)$ with $J(F, G) = \varepsilon \in K^\times$, passing to the generic fiber $F = z$ and setting $S := 2ax + e$ and $\Delta := e^2 - 4a(c - z)$ gives $S^2 = \Delta$ (squarefree in $z$ over $K(y)$). At fixed $z$, $dx/dy = -F_y/F_x$ and $F_x = S$ yield $dG/dy = \varepsilon/S$. The Galois involution $\sigma(S) = -S$ over $K(z)(y)$ commutes with $d/dy$, so $G + \sigma G \in K(z)(y)$ has zero $y$-derivative and hence lies in $K(z)$, while writing $G - \sigma G = R(y, z)S$ with $R \in K(z)(y)$ and using $2SS_y = \Delta_y$ gives
$$
2\Delta\,\partial_y R + (\partial_y \Delta) R = 4\varepsilon.
$$
This linear ODE is distinct from (1); $R$ is a priori rational rather than polynomial, and nowhere in this paper is any polynomiality or integrality assumption placed on $R$ or on putative roots of (1).

---

## 3. Reversed Weighted Grading, Pivot Norm Theorem, and Split Corridor

Fix $q := \deg U \ge 2$ with $U \in K[s]$ monic and $U(0) = 0$, and set $d := 2q + 1$ and $A := 4q + 1$.

**Degree Determination**: Any polynomial solution $(U, p, b)$ of (1) with $\deg U = q \ge 2$ satisfies $\deg p = d$. Indeed, let $e := \deg p$. If $e > d$, then the unique highest-degree contribution to $E$ in (1) comes from $p(p - 2sp')$, whose $s^{2e}$-coefficient is $(1 - 2e)\operatorname{lc}(p)^2 \neq 0$ (since $\operatorname{char} K = 0$ and $e \ge 1$), a contradiction. If $e < d$, then every term of (1) other than $3s^2 U^4$ has degree strictly less than $2d = 4q + 2$, leaving $3s^{2d} \neq 0$ uncanceled, again a contradiction. Hence $\deg p = d$.

Setting $T := s^{-1}$, we may therefore write the reversed polynomials
$$
u(T) := \frac{U(s)}{s^q} = 1 + \sum_{i=1}^{q-1} v_i T^i, \qquad f(T) := \frac{p(s)}{s^d} = \sum_{i=0}^{d} \phi_i T^i,
$$
where $\phi_d = p(0) = -b$. Multiplying (1) by $s^{-2d}$ produces $E_{\mathrm{rev}}(T) := s^{-2d}E(s)$. Using $p(p - 2sp') = p^2 - s(p^2)'$ and $s\partial_s(s^{2d-k}) = (2d - k)s^{2d-k}$, the factor multiplying $[T^k](f^2)$ is $1 - (2d - k) = k - A$. Note that the $s^0$-row ($k = 2d$) of (1) reads $p(0)^2 + bp(0) = 0$, which holds identically once $\phi_d = -b$. Extracting $[k] := [T^k]$ of $E_{\mathrm{rev}}$ for $0 \le k \le 2d - 1$ gives
$$
[k] E_{\mathrm{rev}} = (k - A)[k](f^2) - 6[k](u^2 f) + 3[k](u^4) + b\,[k - d](f - 3u^2) - 3\,\mathbf{1}_{k = 2d-1} = 0, \tag{2}
$$
with negative-index coefficients understood as $0$. Throughout this paper, by the **top $3q$ rows** (or top-$3q$ window) of (2) we mean the $3q + 1$ equations indexed by $k = 0, 1, \dots, 3q$: the leading quadratic equation ($k = 0$), the $d = 2q + 1$ linear pivot rows ($k = 1, \dots, d$), and the first $q - 1$ homogeneous syzygy rows ($k = d + 1, \dots, 3q$).

- At $k = 0$: $-A\lambda^2 - 6\lambda + 3 = 0$, i.e., $A\lambda^2 + 6\lambda - 3 = 0$ where $\lambda := \phi_0$. Setting $\rho := A\lambda + 3$ gives
  $$
  \rho^2 = 9 + 3A = 12(q + 1), \qquad \lambda = \frac{\rho - 3}{A} = \frac{3}{3 + \rho}.
  $$
- For $1 \le k < d$: the coefficient of the new unknown $\phi_k$ in $[k]E_{\mathrm{rev}}$ is $a_k(\lambda) := 2(k - A)\lambda - 6 = -2(A - k)\lambda - 6$.
- At $k = d$: since $\phi_d = -b$, the total coefficient multiplying $b$ in $[d]E_{\mathrm{rev}}$ is $-a_d(\lambda) + (\lambda - 3) = (2(A - d)\lambda + 6) + (\lambda - 3) = A\lambda + 3 = \rho \neq 0$.

Define the **quadratic étale $\mathbb{Q}$-algebra**
$$
K_\lambda := \mathbb{Q}[\lambda]/(A\lambda^2 + 6\lambda - 3),
$$
which is a quadratic number field when $3(q + 1)$ is not a square and splits as $K_\lambda \cong \mathbb{Q} \times \mathbb{Q}$ when $3(q + 1)$ is a square. Assigning weights $\operatorname{wt}(v_i) = i$ ($1 \le i \le q - 1$), induction on $k = 1, \dots, d$ (using Theorem 1 below to invert $a_1, \dots, a_{d-1}$ and $\rho$ in $K_\lambda$) uniquely expresses $\phi_1, \dots, \phi_{d-1}, b$ as weighted homogeneous polynomials in $K_\lambda[v_1, \dots, v_{q-1}]$ of weights $\operatorname{wt}(\phi_i) = i$ and $\operatorname{wt}(b) = d$. Substituting these expressions into $[k]E_{\mathrm{rev}}$ for $k = d + 1, \dots, 2d - 2$ yields weighted homogeneous syzygy polynomials $R_k \in K_\lambda[v_1, \dots, v_{q-1}]$ of weight $k$. The final row $k = 2d - 1$ (the $s^1$-row of (1)) reads $bp'(0) - 3 = 0$, since the $s^1$-coefficient of $p^2 - s(p^2)'$ vanishes identically and $sU^2$ has valuation $\ge 3$ at $s = 0$; hence any genuine solution of (1) must satisfy $b \neq 0$ and $\phi_{d-1} = p'(0) \neq 0$.

### Theorem 1 (Exact Pivot Product, Étale-vs-Field Norm, and Split-Corridor Formal Zero Loci)
Let $\lambda_+, \lambda_-$ be the two roots of $A\lambda^2 + 6\lambda - 3 = 0$ in $\overline{\mathbb{Q}}$ (corresponding to $\rho = \pm \sqrt{12(q + 1)}$).
1. For every integer $k$, the norm of $a_k(\lambda) \in K_\lambda$ over $\mathbb{Q}$ is
   $$
   a_k(\lambda_+)a_k(\lambda_-) = -\frac{12}{A}\bigl((4q + 4 - k)^2 - 12(q + 1)\bigr). \tag{3}
   $$
   For $1 \le k \le 2q$, $(4q + 4 - k)^2 - 12(q + 1) \ge (2q + 4)^2 - 12(q + 1) = 4(q^2 + q + 1) > 0$, so $a_k(\lambda)$ is a **unit in the quadratic étale $\mathbb{Q}$-algebra $K_\lambda$** ($a_k(\lambda) \in K_\lambda^\times$) and therefore remains invertible under every ring homomorphism $K_\lambda \to K$ to a field $K$ of characteristic zero (equivalently, $a_k(\lambda_*) \neq 0$ in every characteristic-zero field containing a chosen root $\lambda_*$ of $A\lambda^2 + 6\lambda - 3 = 0$). When $3(q + 1)$ is not a square in $\mathbb{Q}$, $K_\lambda$ is a quadratic field and (3) is its field norm $N_{K_\lambda/\mathbb{Q}}(a_k)$. When $3(q + 1)$ is a square, $K_\lambda \cong \mathbb{Q} \times \mathbb{Q}$ is the split quadratic étale algebra: (3) is the étale algebra norm, whereas on each individual rational field factor $\mathbb{Q}$ the field norm is simply $a_k(\lambda_\pm)$ itself, which belongs to $\mathbb{Q}^\times$ for every integer $k$ away from its formal zero index $k_\pm(m)$ below (and in particular for all $1 \le k \le 2q$).
2. The algebra $K_\lambda$ splits over $\mathbb{Q}$ if and only if $q + 1 = 3m^2$ for an integer $m \ge 1$. Along this split corridor, $\rho = \pm 6m$ and $\lambda_+ = \frac{1}{2m + 1}$, $\lambda_- = -\frac{1}{2m - 1}$. Solving $a_k(\lambda_\pm) = 0$ gives the exact formal zero loci
   $$
   k_+(m) = 6m(2m + 1) > 2d, \qquad k_-(m) = 6m(2m - 1), \qquad k_-(m) - 3q = 3(m - 1)^2.
   $$
   Hence $k_-(1) = 3q = 6$ (at $q = 2$), while for every $m \ge 2$ ($q = 11, 26, 47, \dots$) we have $k_-(m) > 3q$; since there is no unknown $\phi_k$ to solve for when $k > d$, the inequality $k_-(m) > 3q$ does not by itself imply completeness of the top-$3q$ syzygy ideal.

*Proof.* Set $t := A - k$. By Vieta's formulas $\lambda_+ + \lambda_- = -6/A$ and $\lambda_+\lambda_- = -3/A$, we have
$$
a_k(\lambda_+)a_k(\lambda_-) = 36 + 12t(\lambda_+ + \lambda_-) + 4t^2\lambda_+\lambda_- = 36 - \frac{72t + 12t^2}{A} = -\frac{12}{A}\bigl((t + 3)^2 - (3A + 9)\bigr),
$$
which equals (3) since $t + 3 = 4q + 4 - k$ and $3A + 9 = 12(q + 1)$. Because $\rho^2 = 12(q + 1) = 4 \cdot 3(q + 1)$, we have $\rho \in \mathbb{Q}$ if and only if $\sqrt{3(q + 1)} \in \mathbb{Q}$. A rational square root of an integer is an integer, so $\sqrt{3(q + 1)} \in \mathbb{Z}$, which forces $3 \mid \sqrt{3(q + 1)}$ and hence $q + 1 = 3m^2$ for some integer $m \ge 1$. Then $A = 12m^2 - 3 = 3(2m - 1)(2m + 1)$ gives $\lambda_\pm = \frac{\pm 6m - 3}{3(2m - 1)(2m + 1)}$, i.e., $\lambda_+ = \frac{1}{2m + 1}$ and $\lambda_- = -\frac{1}{2m - 1}$. Solving $-2(A - k)\lambda_\pm - 6 = 0$ yields $k_\pm(m) = A + 3/\lambda_\pm = 12m^2 - 3 + 3(\pm 2m + 1) = 6m(2m \pm 1)$, and therefore $k_-(m) - 3q = 12m^2 - 6m - 3(3m^2 - 1) = 3(m - 1)^2$. $\square$

---

## 4. All-$q$ Short-Window Large-Gap Cubics and Fixed-Slope First-Row Theorems

### Theorem 2 (All-$q$ Large-Gap Cubic Obstruction Inside the Top $3q$ Rows)
Let $q \ge 2$ be arbitrary, let $K_\lambda \to K$ be any ring homomorphism to a field $K$ of characteristic zero (equivalently, let $K$ be a characteristic-zero field containing a chosen root $\lambda_*$ of $A\lambda^2 + 6\lambda - 3 = 0$), and let $v = (v_1, \dots, v_{q-1}) \in K^{q-1} \setminus \{0\}$ have minimum active index $r := \min\operatorname{supp}(v) = \min\{i : v_i \neq 0\}$ satisfying $3r > d = 2q + 1$. Then $d < 3r \le 3(q - 1) < 3q$, and the single homogeneous syzygy polynomial $R_{3r}$ evaluated on this stratum equals
$$
R_{3r} = \frac{648\,r^3\bigl((\rho + 3)^2 + 3r\bigr)}{D_1^3 D_2}\,v_r^3 \neq 0, \qquad D_i := -\rho^2 - 3\rho + 3ir. \tag{4}
$$
Consequently, the homogeneous top-$3q$ syzygy window alone unconditionally excludes the entire nonzero large-gap stratum $\{v_1 = \dots = v_{\lfloor d/3 \rfloor} = 0\} \setminus \{0\}$ (equivalently, the corresponding closed stratum in weighted projective space; the affine origin $v = 0$ satisfies every homogeneous syzygy row identically and is ruled out only by the inhomogeneous low row $bp'(0) = 3$ of (1)) for every $q \ge 2$ and every ring homomorphism $K_\lambda \to K$ to a characteristic-zero field. In particular, for the infinite family $q = 3m - 1 \ge 5$ with $r = 2m$, we have $3r = 2q + 2 = d + 1$, so the very first syzygy row $R_{2q+2}$ eliminates the nonzero stratum.

*Proof.* Since $r \le q - 1$, we have $2r \le 2q - 2 < d < 3r \le 3q - 3$, so $r \nmid d$. Any monomial of weight $3r$ in variables of weights $\ge r$ has ordinary degree at most $3$ (degree $\ge 4$ has weight $\ge 4r > 3r$) and at least $3$ (degree $1$ has weight $\le q - 1 < 3r$; degree $2$ has weight $\le 2(q - 1) < d < 3r$). Hence $v_r^3$ is the **unique** monomial of weight $3r$ in the active variables, so the evaluation of $R_{3r}$ on this stratum coincides with its restriction to the single-variable axis $u = 1 + z$, $z := v_r T^r$.

On this axis, $r \nmid d$ implies $b = 0$ by weighted homogeneity, and through degree $2r$ we have $f = \lambda + tz + ez^2$. Extracting $[z], [z^2], [z^3]$ from (2) at $k = r, 2r, 3r$ yields
$$
t = -\frac{12(1 - \lambda)}{a_r}, \qquad e = -\frac{(2r - A)t^2 - 6(2t + \lambda) + 18}{a_{2r}}, \qquad [v_r^3]R_{3r} = 2(3r - A)te - 6(2e + t) + 12.
$$
Using $A = (\rho^2 - 9)/3$ and $\lambda = 3/(3 + \rho)$, we obtain
$$
a_{ir} = -2(A - ir)\frac{3}{3 + \rho} - 6 = \frac{2(-\rho^2 - 3\rho + 3ir)}{3 + \rho} = \frac{2D_i}{3 + \rho},
$$
and $1 - \lambda = \rho/(3 + \rho)$, whence $t = -6\rho/D_1$. Substituting $t$ and $A = (\rho^2 - 9)/3$ into the formula for $e$ gives the exact two-indeterminate rational identity in $(\rho, r)$:
$$
e = \frac{-3(\rho^5 + 6\rho^4 - 6\rho^3 r + 9\rho^3 - 18\rho^2 r + 27\rho r^2 + 54r^2)}{D_1^2 D_2}.
$$
Substituting $t$ and $e$ into $C := 2(3r - A)te - 6(2e + t) + 12$ and simplifying over the common denominator $D_1^3 D_2$ gives identically in $\mathbb{Q}(\rho, r)$:
$$
C = \frac{648\,r^3\bigl((\rho + 3)^2 + 3r\bigr)}{D_1^3 D_2}.
$$
By Theorem 1, $a_r, a_{2r} \in K_\lambda^\times$, so $D_1, D_2 \in K_\lambda^\times$. Under both real embeddings $\rho = \pm\sqrt{12(q + 1)}$, we have $(\rho + 3)^2 + 3r > 0$ because $r \ge 1$, so $(\rho + 3)^2 + 3r \in K_\lambda^\times$. Therefore $C \in K_\lambda^\times$, so $C$ remains nonzero under every ring homomorphism $K_\lambda \to K$ to a characteristic-zero field $K$ (equivalently, on every branch and over every characteristic-zero field containing the chosen root $\lambda_*$, after extending scalars if needed). $\square$

*Remark (Contrast with Full-Equation Semigroup Exclusion).* For the **full** equation (1), the low inhomogeneous row $bp'(0) = 3$ forces $b \neq 0$ and $\phi_{d-1} \neq 0$, which by weighted homogeneity requires $\{d - 1, d\} \subset \langle i : v_i \neq 0 \rangle$ (the two semigroup targets discussed by Azofeifa [3], including multi-gap supports). Whenever $\min\operatorname{supp}(v) = r$ satisfies $3r > d$, every sum of at most two weights in $[r, q - 1]$ is at most $2(q - 1) < d - 1 < d$, while every sum of at least three weights is at least $3r > d$; thus the full-equation semigroup condition already excludes the **entire** large-gap stratum (not just single axes). The distinct content of Theorem 2 is that it operates strictly inside the **short homogeneous top-$3q$ window** (without the low row $bp'(0) = 3$), identifying the explicit single-row polynomial obstruction (4); note that when $3r > d$ and $r \nmid 2q + 2$ (e.g., $q = 6, r = 5$, where $d = 13$, $3r = 15 > 13$, and $5 \nmid 14$), the first syzygy row $R_{14}$ vanishes identically on the punctured $v_5$-axis ($v_5 \neq 0$) whereas $R_{15}$ is nonzero on both branches by Theorem 2.

### Theorem 3 (Fixed-Slope First-Row Theorem for Every $N \ge 3$, and Zero-Exception $N = 4$ Theorem for All Odd $q \ge 3$)
Fix an integer $N \ge 3$, and consider all integers $q \ge 2$ such that $r := (2q + 2)/N$ is an integer satisfying $2 \le r \le q - 1$ (in particular $q \ge 3$).
1. On the single axis $u = 1 + v_r T^r$, the coefficient $C_N := [v_r^N] R_{2q+2} \in K_\lambda$ of the first syzygy row is a unit in $K_\lambda$ (nonzero on both branches, hence under every homomorphism $K_\lambda \to K$ to a characteristic-zero field) for all admissible $q$ outside an **effectively computable finite exception set** depending only on $N$.
2. More generally, let $r \le s_{\max} < \frac{N}{N - 1}r$. On the coordinate subspace $\operatorname{supp}(v) \subseteq [r, s_{\max}]$, the first syzygy polynomial satisfies the exact identity
   $$
   R_{2q+2}(v) = C_N\,v_r^N.
   $$
   Consequently, whenever $C_N \neq 0$, the ideal $(R_{2q+2}) = (v_r^N)$ has reduced zero locus equal to the proper coordinate hyperplane $v_r = 0$ inside this band, and therefore eliminates every support satisfying **both** $\operatorname{supp}(v) \subseteq [r, s_{\max}]$ and $r = \min\operatorname{supp}(v)$ (equivalently $v_r \neq 0$). The requirement $v_r \neq 0$ cannot be omitted: for $q = 7, N = 4, r = 4$ (where $\frac{N}{N-1}r = \frac{16}{3} > 5$), the support $v_5 = 1$ with all other $v_i = 0$ lies inside $[4, 5]$ yet has $R_{16} = 0$ identically on both branches because every monomial on the $v_5$-axis has weight divisible by $5$ whereas $5 \nmid 16$.
3. For $N = 3$ ($q = 3m - 1 \ge 5$, $r = 2m$) and for **$N = 4$ (every odd integer $q \ge 3$, $r = (q + 1)/2$)**, the exception set is **empty** on both branches; in particular, $N = 4$ excludes these $r$-active supports—namely, the **punctured** $v_r$-axis ($v_r \neq 0$, equivalently the $v_r$-axis in weighted projective space) and its $v_r \neq 0$ narrow-band stratum—on both branches for every odd $q \ge 3$ (the affine origin $v = 0$ solves every homogeneous row identically and is ruled out only by the inhomogeneous low row $bp'(0) = 3$ of (1)).

*Proof.*
**Step 1 (Finite $(N - 1)$-jet reduction at physical parameters).** On the axis $u = 1 + z$ ($z := v_r T^r$), we have $d = 2q + 1 = Nr - 1 \not\equiv 0 \pmod r$ since $r \ge 2$, so $b = 0$ by homogeneity. For $1 \le j \le N - 1$, each index satisfies $1 \le jr \le (N - 1)r = d + 1 - r \le d - 1 = 2q$, so its physical pivot $a_{jr}(\lambda)$ is a unit in $K_\lambda$ by Theorem 1. Hence the recursion (2) determines the finite $(N - 1)$-jet $f_{\le N-1}(z) = \lambda + \sum_{j=1}^{N-1} y_j z^j$ uniquely via
$$
C_j := (jr - A)\sum_{i=1}^{j-1} y_i y_{j-i} - 6\sum_{i=1}^{\min(2,j)} \binom{2}{i} y_{j-i} + 3\binom{4}{j}, \qquad y_j = -\frac{C_j}{a_{jr}} \quad (1 \le j \le N - 1), \tag{5}
$$
and at $j = N$ ($k = Nr = d + 1$, where $f$ has no $z^N$ term), the first syzygy coefficient $C_N = [v_r^N]R_{2q+2}$ is given directly **without any division** by the same formula $C_j$ at $j = N$. Thus $C_N$ depends solely on the pole-free $(N - 1)$-jet $(y_1, \dots, y_{N-1})$ and is completely independent of any formal pivot zeros at $j \ge N$. (Indeed, an infinite formal series solution at a fixed physical parameter need not exist: on the admissible split branch $q = 11, N = 4, r = 6, \lambda_- = -1/3$, the first six pivots are $a_{6j} = 20, 16, 12, 8, 4, 0$ while the corresponding residuals are $C_1, \dots, C_6 = 16,\; \frac{212}{25},\; \frac{33}{125},\; -\frac{1941}{10000},\; \frac{1467}{20000},\; \frac{150093}{4000000}$; the vanishing sixth pivot clashes with $C_6 \neq 0$, blocking an infinite specialized series, yet $C_4 = -1941/10000 \neq 0$ is already determined cleanly by the $3$-jet.) Note also that at $j = N$, (3) gives $a_{Nr}(\lambda_+)a_{Nr}(\lambda_-) = -\frac{12}{A}\cdot 4(q + 1)(q - 2) \neq 0$ for all $q \ge 3$, though no division by $a_{Nr}$ is required to evaluate $C_N$.

**Step 2 (Global singularity-free generic recursion over $\mathbb{Q}(h)$).** Let $h$ be an indeterminate representing $\rho$, and substitute
$$
r = \frac{h^2}{6N}, \qquad A = \frac{h^2}{3} - 3, \qquad \lambda = \frac{3}{3 + h},
$$
which matches $h^2 = 12(q + 1) = 6Nr$ and $A = 4q + 1 = h^2/3 - 3$ at both physical values $h = \pm\sqrt{12(q + 1)}$. Over the rational-function field $\mathbb{Q}(h)$, every pivot
$$
a_{jr}(h) = -2(A - jr)\lambda - 6 = \frac{2(-h^2 - 3h + 3jr)}{3 + h} = \frac{-6h - (2 - j/N)h^2}{3 + h}
$$
is a **nonzero** element of $\mathbb{Q}(h)$ for every integer $j \ge 1$ (since its numerator has linear term $-6h \neq 0$). Consequently, the untruncated differential equation
$$
rz(Y^2)' = AY^2 + 6(1 + z)^2 Y - 3(1 + z)^4 \tag{6}
$$
with $Y(0) = \lambda = 3/(3 + h)$ defines a unique generic formal power series $Y(z; h) = \sum_{j \ge 0} y_j(h)z^j \in \mathbb{Q}(h)[[z]]$, whose $j$-th coefficient satisfies $a_{jr}(h) y_j(h) + C_j(h) = 0$ for all $j \ge 1$. For $1 \le j \le N - 1$, the recursion (5) in $\mathbb{Q}(h)$ inverts only $a_{jr}(h)$ ($1 \le j \le N - 1$) and $3 + h$, none of which vanishes at $h = \pm\sqrt{12(q + 1)}$. Therefore the generic rational function
$$
C_N(h) := -a_{Nr}(h) y_N(h) \in \mathbb{Q}(h)
$$
is regular at $h = \pm\sqrt{12(q + 1)}$, and its specialization there equals the physical coefficient $[v_r^N]R_{2q+2}$.

**Step 3 (Bivariate expansion at $h = 0$).** Set $W := (1 + z)^2$ and substitute $Y = W + hV$ into (6). Since the right-hand side of (6) equals $\frac{h^2}{3}Y^2 - 3(Y - W)^2$, both sides carry an overall factor $h^2$; canceling $h^2$ yields
$$
3V^2 = \frac{1}{3}(W + hV)^2 - \frac{z}{6N}\,\partial_z\bigl((W + hV)^2\bigr). \tag{7}
$$
At $h^0$, the right-hand side is $\frac{1}{3}(1 + z)^4 - \frac{z}{6N}\cdot 4(1 + z)^3 = \frac{1}{3}(1 + z)^3(1 + cz)$, where $c := 1 - \frac{2}{N} \in (0, 1)$ because $N \ge 3$. Choosing the negative square root
$$
V_0(z) := -\frac{1}{3}(1 + z)^{3/2}(1 + cz)^{1/2} \in \mathbb{Q}[[z]],
$$
we have $V_0(0) = -1/3 \neq 0$, so $V_0 \in \mathbb{Q}[[z]]^\times$. In each higher coefficient $[h^i]$ ($i \ge 1$) of (7), the unknown $V_i(z)$ enters on the left multiplied by $6V_0(z) \in \mathbb{Q}[[z]]^\times$, while the right-hand side differentiates only in $z$ and involves only $V_0, \dots, V_{i-1}$. Hence (7) admits a unique solution $V = \sum_{i \ge 0} V_i(z) h^i \in \mathbb{Q}[[z]][[h]]$. At $z = 0$, $Y(0; h) = 1 - \frac{h}{3} + O(h^2)$ solves the quadratic $A\lambda^2 + 6\lambda - 3 = 0$ and matches $\lambda = \frac{3}{3 + h} = 1 - \frac{h}{3} + \frac{h^2}{9} - \cdots$ (selecting it over the conjugate branch $\frac{3}{3 - h} = 1 + \frac{h}{3} + \cdots$). Reordering the bivariate power series as an element of $\mathbb{Q}[[h]][[z]] \subset \mathbb{Q}((h))[[z]]$, coefficientwise uniqueness of the $z$-recursion for (6) over $\mathbb{Q}((h))$ identifies $[z^j]Y(z; h) = y_j(h)$ for every $j \ge 0$.

**Step 4 (Strict non-vanishing of $C_N(h)$ in $\mathbb{Q}(h)$ for every $N \ge 3$).** Put $X := 1 + z$, $B := 1 + cz$, and $g(z) := X^{3/2} B^{1/2}$. Differentiating three times by the product rule yields
$$
8 X^{3/2} B^{5/2} g'''(z) = -3B^3 + 9cXB^2 - 9c^2 X^2 B + 3c^3 X^3 = 3(cX - B)^3 = 3(c - 1)^3,
$$
and hence
$$
g'''(z) = \frac{3(c - 1)^3}{8}\,(1 + z)^{-3/2}(1 + cz)^{-5/2}.
$$
Since $0 < c < 1$, the generalized binomial expansions of $(1 + z)^{-3/2}$ and $(1 + cz)^{-5/2}$ each have strictly nonzero coefficients of sign $(-1)^m$ at $z^m$. In their Cauchy product, every summand contributing to $[z^{N-3}]\bigl((1 + z)^{-3/2}(1 + cz)^{-5/2}\bigr)$ is strictly nonzero with the same sign $(-1)^{N-3}$. Multiplying by the negative prefactor $\frac{3(c - 1)^3}{8} = -\frac{3}{N^3} < 0$, both $[z^{N-3}]g'''(z)$ and $[z^N]g(z)$ have the **opposite** strict sign $(-1)^{N-2} = (-1)^N$ and are strictly nonzero for **every** $N \ge 3$. Consequently, $y_N(h) = -\frac{h}{3}[z^N]g + O(h^2) \not\equiv 0$ and $a_{Nr}(h) = -2h + O(h^2) \not\equiv 0$, proving $C_N(h) = -a_{Nr}(h) y_N(h) \not\equiv 0$ in $\mathbb{Q}(h)$.

**Step 5 (Effective exception enumeration and narrow-band identity).** Let $P_N(h) = \sum_{i=0}^{M} a_i h^i \in \mathbb{Z}[h]$ ($a_M \neq 0$) be the reduced nonzero numerator of $C_N(h)$ computed from (5) over $\mathbb{Q}(h)$. By Cauchy's root bound (immediate if $P_N$ is a monomial, and otherwise since $|h| \ge L := 1 + \max_{i < M}|a_i/a_M| > 1$ forces $\sum_{i=0}^{M-1}|a_i|\,|h|^i \le (L - 1)|a_M|\frac{|h|^M - 1}{|h| - 1} < |a_M|\,|h|^M$), every complex root of $P_N$ satisfies $|h| < L$. Therefore every admissible physical exception $q$ with $h = \pm\sqrt{12(q + 1)}$ satisfies $2 \le q \le \lfloor L^2/12 \rfloor - 1$, which is decided finitely and exactly by arithmetic in $\mathbb{Q}[h]/(h^2 - 12(q + 1))$ (and on each rational factor separately when $3(q + 1)$ is a square).

For part (2), if $\operatorname{supp}(v) \subseteq [r, s_{\max}]$ with $r \le s_{\max} < \frac{N}{N - 1}r$, then any monomial of ordinary degree $\le N - 1$ has weight $\le (N - 1)s_{\max} < Nr$, any monomial of degree $\ge N + 1$ has weight $\ge (N + 1)r > Nr$, and a degree-$N$ monomial has weight $Nr$ if and only if it equals $v_r^N$. Hence $R_{2q+2}(v) = C_N v_r^N$ holds identically on the entire subspace $\operatorname{supp}(v) \subseteq [r, s_{\max}]$ (including on the face $v_r = 0$, where it vanishes identically); thus $R_{2q+2}(v) \neq 0$ precisely when $C_N \neq 0$ and $v_r \neq 0$. The counterexample $q = 7, N = 4, r = 4$ with only $v_5 = 1$ (which does not contradict the multi-row $q = 7$ result in Theorem 5) confirms that $v_r \neq 0$ is sharp.

**Step 6 (Zero-exception proofs for $N = 3$ and $N = 4$).** The case $N = 3$ ($q = 3m - 1 \ge 5, r = 2m$) is already contained in Theorem 2. For $N = 4$ ($r = h^2/24$, $q$ odd $\ge 3$), executing the exact generic recursion (5) through $j = 3$ and evaluating $C_4(h)$ without division yields the reduced rational function
$$
C_4(h) = -\frac{3h^2\bigl(323h^5 + 5688h^4 + 39056h^3 + 132096h^2 + 222912h + 152064\bigr)}{(h + 4)^2 (5h + 24)(7h + 24)^4}. \tag{8}
$$
(At the three denominator roots $h = -4, -24/5, -24/7$, the quintic evaluates to $-256, 8460288/3125, -8930304/16807$, respectively, confirming no common factor; all poles lie in $(-6, 0)$.) On the positive branch $h = +\sqrt{12(q + 1)} > 0$, every coefficient of the quintic is strictly positive. On the negative branch, $q \ge 3$ implies $h^2 = 12(q + 1) \ge 48 > 36$, so $h = -6 - x$ with $x > 0$. Expanding the negated quintic in $x$ yields
$$
-\bigl(323h^5 + 5688h^4 + 39056h^3 + 132096h^2 + 222912h + 152064\bigr)\Big|_{h = -6 - x}
= 323x^5 + 4002x^4 + 18824x^3 + 39984x^2 + 34416x + 6048 > 0.
$$
Every coefficient is strictly positive, so $C_4(\pm\sqrt{12(q + 1)}) \neq 0$ on both branches for **every odd integer $q \ge 3$**. $\square$

*Remark (Scope Boundary at $r = 1$).* Theorem 3 treats fixed $N \ge 3$ with $r = (2q + 2)/N \ge 2$ and does not settle the diagonal $r = 1$ (where $N = 2q + 2$ varies with $q$). On the punctured $v_1$-axis ($v_1 \neq 0$, normalized to $u = 1 + T$, i.e., the $v_1$-axis point in weighted projective space), we certify $R_{2q+2}(1) \neq 0$ on both branches for all $2 \le q \le 80$ in Section 5 and Appendix A; the all-$q$ punctured $v_1$-axis problem remains open.

---

## 5. Weighted Complete-Intersection Structure and Characteristic-Zero Certificates

### 5.1 Conditional Gorenstein $q$-Binomial Hilbert Series

To keep the coefficient ring a field regardless of whether $K_\lambda$ splits, fix a field factor $F = \mathbb{Q}(\lambda_*)$ of $K_\lambda$: when $3(q + 1)$ is not a square, $F = K_\lambda$ is a quadratic number field; when $q + 1 = 3m^2$, $F = \mathbb{Q}$ corresponds to an explicitly chosen rational root $\lambda_* \in \{\lambda_+, \lambda_-\}$. Let $n := q - 1$, $S := F[v_1, \dots, v_n]$ graded by $\operatorname{wt}(v_i) = i$, and let $I := (R_{d+1}, \dots, R_{d+n}) \subset S$ be the ideal generated by the first $n$ homogeneous syzygy rows of (2) projected to $F$.

### Theorem 4 (Specialization of Weighted Complete-Intersection Theory to $S/I$)
Over each field factor $F = \mathbb{Q}(\lambda_*)$ of $K_\lambda$, the following conditions are equivalent:
1. The weighted projective zero locus $V_+(I) \subset \mathbb{P}(1, 2, \dots, n)_{\overline{F}}$ is empty;
2. $\dim_F(S/I) < \infty$;
3. $(R_{d+1}, \dots, R_{d+n})$ is a homogeneous regular sequence in $S$.

Whenever (1)–(3) hold, $S/I$ is an Artinian Gorenstein graded $F$-algebra whose **Hilbert series** (which happens to be a polynomial here, whereas the eventual Hilbert polynomial of an Artinian algebra is identically $0$) equals the Gaussian $q$-binomial polynomial
$$
H_{S/I}(t) = \prod_{i=1}^{n} \frac{1 - t^{d+i}}{1 - t^i} = \begin{bmatrix} 3q \\ q - 1 \end{bmatrix}_t, \tag{9}
$$
with total $F$-dimension (length) $\dim_F(S/I) = \binom{3q}{q - 1}$ and a **unique one-dimensional socle** concentrated in the **last nonzero degree** $nd = (q - 1)(2q + 1)$.

*Proof.* This is a direct specialization of standard weighted complete-intersection commutative algebra (cf. Faugère–Safey El Din–Verron [5]). Since all variable weights are positive, the graded Nullstellensatz gives $V_+(I) = \emptyset \iff \sqrt{I} \supseteq (v_1, \dots, v_n) \iff \dim_F(S/I) < \infty$. Because $S$ is a polynomial ring of Krull dimension $n$ (hence Cohen–Macaulay), $n$ positive-weight homogeneous elements form a homogeneous system of parameters if and only if they form a regular sequence. Applying the graded Koszul resolution of $S/I$ (whose $k$-th free term is $\bigwedge^k(\bigoplus_{i=1}^{n} S(-(d+i)))$) gives the Hilbert series (9), a palindromic polynomial of degree $\sum_{i=1}^{n}(d + i) - \sum_{i=1}^{n} i = nd$ with constant and leading coefficients equal to $1$ and value $\lim_{t \to 1} H_{S/I}(t) = \binom{d+n}{n} = \binom{3q}{q - 1}$. Because the last Koszul module is $S(-\sum_{i=1}^{n}(d+i))$ while the graded canonical module of $S$ is $S(-\sum_{i=1}^{n} i)$, the graded canonical module of $S/I$ is $(S/I)(nd)$, proving that $S/I$ is Gorenstein with a one-dimensional socle in the top nonzero degree $nd$. $\square$

*Remarks.*
1. Theorem 4 is strictly conditional: it does not by itself establish $V_+(I) = \emptyset$ for general $q$, and palindromicity alone does not prove the Gorenstein socle property without regularity.
2. In the verified complete-intersection cases $q = 3, 4, 5, 6, 7$, the one-dimensional socle sits in the **last** nonzero degree $nd$ ($14, 27, 44, 65, 90$, respectively), where the degree-$nd$ Macaulay map has codimension $1$ in the raw monomial space (ranks $7/8$ for $q = 3$, $74/75$ for $q = 4$, and $815/816$ for $q = 5$ at their respective top degrees $nd$). By palindromicity of (9), the preceding degree $nd - 1$ also has dimension $1$ (matching degree $1$, which is spanned by $v_1$), but degree $nd - 1$ is **not** the socle.

### 5.2 Good-Prime Specialization and Normal-Word Graded Elimination

Let $F = \mathbb{Q}(\lambda_*)$ be a chosen field factor of $K_\lambda$, and let $p$ be a rational prime not dividing $A$. Then $A^{-1}(A\lambda^2 + 6\lambda - 3)$ is monic over $\mathbb{Z}_{(p)}$, and we form the localized integral coefficient ring
$$
B := \mathbb{Z}_{(p)}[\lambda_*] \subset F.
$$
Suppose $\ell \in \mathbb{F}_p$ is a root of $A\ell^2 + 6\ell - 3 \equiv 0 \pmod p$ compatible with the chosen factor $F$ (for split $K_\lambda$, $\ell$ must be the reduction modulo $p$ of the selected rational root $\lambda_* \in \{\lambda_+, \lambda_-\}$) such that
$$
A,\; \rho(\ell) = A\ell + 3,\; a_1(\ell),\; \dots,\; a_{d-1}(\ell) \not\equiv 0 \pmod p.
$$
Note that $p = 2$ always fails the pivot check (since $a_k$ is even), and $2\rho(\ell) \not\equiv 0 \pmod p$ ensures that $\ell$ is a simple root of the quadratic modulo $p$. The evaluation homomorphism $\lambda_* \mapsto \ell$ defines a **maximal ideal** $\mathfrak{m} := (p, \lambda_* - \ell)$ of the ring $B$ with residue field $B/\mathfrak{m} \cong \mathbb{F}_p$, and every coefficient produced by the recursion (2) through $k = d$—hence every coefficient of every homogeneous syzygy polynomial $R_k$—lies in the local ring $B_{\mathfrak{m}}$ (since only $A, \rho, a_1, \dots, a_{d-1}$ are inverted).

**Reproducible Normal-Word Graded Elimination Algorithm**: Set $R := B_{\mathfrak{m}} \subset F$ with residue field $\kappa(\mathfrak{m}) := R/\mathfrak{m}R \cong \mathbb{F}_p$. For any **non-empty** active variable subset $W \subseteq \{1, \dots, q - 1\}$ with maximum weight $M := \max W$, define the integral graded polynomial ring $T_W := R[v_i : i \in W]$ and let $J_W \subset T_W$ be the ideal generated by the $R$-integral restrictions of a specified finite set of homogeneous syzygy rows $R_k$ to $\{v_j = 0 : j \notin W\}$ (which lie in $T_W$ because only $R$-units are inverted in (2)). Its generic fiber is $(T_W/J_W) \otimes_R F \cong S_W/I_W$ where $S_W := F[v_i : i \in W]$ and $I_W := J_W S_W$, while its special fiber is $(T_W/J_W) \otimes_R \kappa(\mathfrak{m}) \cong \mathbb{F}_p[v_i : i \in W]/\overline{J}_W$ (one must reduce the $R$-integral model $T_W/J_W$, rather than tensoring the characteristic-zero $F$-quotient $S_W/I_W$ with $\kappa(\mathfrak{m})$, which would vanish identically):
1. **Generator construction in $\kappa(\mathfrak{m}) \cong \mathbb{F}_p$**: Compute $u^2, u^4$ by ordinary multivariate polynomial convolution in the variables $\{v_i : i \in W\}$ over $\mathbb{F}_p$. Solve (2) weight-by-weight for $f_1, \dots, f_{d-1}$ and $b = -f_d$, then extract **only** the designated syzygy rows $\overline{R}_k \in \overline{J}_W$ (never introducing the inhomogeneous row $bp'(0) = 3$ or extra rows beyond the stated window).
2. **Incremental normal-word spanning set**: Write monomials as sorted words in increasing variable index. At each weight $w = 0, 1, 2, \dots$, maintain an ordered spanning set of retained normal words for the special fiber $(T_W/J_W)_w \otimes_R \kappa(\mathfrak{m})$ together with exact reduction rules modulo $\overline{J}_W$. For weight $w$, form candidate columns $v_i M$ where $M$ is a retained normal word of weight $w - i$ and $i \le \min(M)$ (allowing all $i \in W$ when $M = 1$). Every product $v_i M$ with $M = v_j t$ ($j < i$) reduces constructively via $v_i(v_j t) = v_j\,\mathrm{red}(v_i t)$, terminating by induction on weight and decreasing outer index.
3. **Sound linear elimination**: Insert the weight-$w$ generator polynomials (if any) and all commutation relations $v_i\nu - v_j\,\mathrm{red}(v_i t) \equiv 0$ arising from previously reduced columns $v_j t \equiv \nu$ with $i > j$, and perform exact Gaussian elimination over $\mathbb{F}_p$. Because every deleted column is eliminated by an explicit congruence in $\overline{J}_W$ with nonzero leading coefficient in $\mathbb{F}_p$, the number of retained columns at weight $w$ is always a **provable upper bound** (computed spanning size) on $\dim_{\mathbb{F}_p}((T_W/J_W)_w \otimes_R \kappa(\mathfrak{m}))$; completeness of a border or Gröbner basis is **not** required for soundness.
4. **Characteristic-zero lifting criterion**: At each weight $w$, $(T_W/J_W)_w$ is the cokernel of the $R$-linear Macaulay map between finite free $R$-modules sending generator multiples to the weight-$w$ monomial space. If the retained spanning set is empty at **$M = \max W$ consecutive positive weights** $w_0, w_0 + 1, \dots, w_0 + M - 1$, then at each such weight the Macaulay map is surjective modulo $\mathfrak{m}R$, so a full target-size minor in $R$ is nonzero modulo $\mathfrak{m}R$ and therefore nonzero in $R \subset F$ (flatness is not required for this lifting direction; an empty monomial target requires no minor). Hence the generic fiber $(S_W/I_W)_w = (T_W/J_W)_w \otimes_R F = 0$ for all $w \in [w_0, w_0 + M - 1]$. Because any $M$ consecutive positive integers contain a multiple of every $i \in W$ (and multiplying by variables inductively kills all weights $\ge w_0$), every variable $v_i$ ($i \in W$) has a positive power $v_i^{e_i} \in I_W$, proving $V_+(I_W) = \emptyset$ over $\overline{F}$. No putative root is specialized modulo $p$ or assumed integral, and algebraic-closure emptiness is never replaced by $\mathbb{F}_p$-point counting.

When $K_\lambda$ is an irreducible quadratic field ($q \in \{6, 7, 8\}$), certifying $F = K_\lambda$ at one good maximal ideal $\mathfrak{m} \subset B$ immediately applies to both conjugate embeddings of $F$ into $\overline{\mathbb{Q}}$ (or under every ring homomorphism $K_\lambda \to K$ to a characteristic-zero field, after extending scalars) by Galois conjugation. When $K_\lambda \cong \mathbb{Q} \times \mathbb{Q}$ splits ($q = 11$), the two rational projections $F_+ = \mathbb{Q}$ ($\lambda_+ = 1/5$) and $F_- = \mathbb{Q}$ ($\lambda_- = -1/3$) are distinct rational branches that must be certified separately.

### Theorem 5 (Characteristic-Zero Complete Intersection, High-Codimension Slice, and Punctured $v_1$-Axis Certificates)
Applying the good-prime graded elimination criterion above (cross-checked at small and medium weights against uncompressed dense degree-by-degree Macaulay elimination, e.g., $q = 4$ full and $q = 6$ on weights $(2, 4, 5)$) establishes the following characteristic-zero results on every specified field factor $F = \mathbb{Q}(\lambda_*)$:

| Parameter & Active Variable Set $W$ | Rows Used | Good Prime $(p, \ell)$ | Required Run $M = \max W$ | Certified Result (Exact CI Hilbert Data vs. Computed Spanning Bound) |
|---|---|---|---:|---|
| **$q = 6$, full $W = \{1,\dots,5\}$** | $R_{14}, \dots, R_{18}$ (minimal 5) | $(47, 8)$ | $5$ | **Exact CI**: Hilbert length $8{,}568$, peak dim $325$; weights $63..70$ have dims $2, 1, 1, 0, 0, 0, 0, 0$ (socle at $65$; empty $66..70$) |
| **$q = 7$, full $W = \{1,\dots,6\}$** | $R_{16}, \dots, R_{21}$ (minimal 6) | $(47, 5)$ | $6$ | **Exact CI**: Hilbert length $54{,}264$, peak dim $1{,}636$ at weight $45$; dim $1$ at $90$ (socle); empty $91..96$ |
| **$q = 8$, $v_1 = 0$, $W = \{2,\dots,7\}$** | $R_{18}, \dots, R_{24}$ (top 24) | $(59, 14)$ | $7$ | **Spanning bound**: peak span $322$; weights $55..59$ have spans $149, 122, 92, 62, 31$; empty $60..66$ |
| **$q = 8$, all $\binom{7}{5} = 21$ 5-var slices** | $R_{18}, \dots, R_{24}$ (top 24) | $(59, 14)$ | $\max W \in \{5,6,7\}$ | **Spanning bound**: all $21$ empty for $M$ consecutive weights; first zero-band starts distributed as $44:1,\, 45:1,\, 46:4,\, 47:6,\, 48:5,\, 49:3,\, 50:1$ |
| **$q = 8$, $v_1 = 0$ (extended)** | $R_{18}, \dots, R_{32}$ | $(59, 14)$ | $7$ | **Spanning bound**: empty $46..52$ |
| **$q = 8$, $W = \{1,\dots,5\}$ (extended)** | $R_{18}, \dots, R_{32}$ | $(59, 14)$ | $5$ | **Spanning bound**: empty $42..46$ |
| **$q = 11$, all $\binom{10}{4} = 210$ 4-var slices ($\lambda_+ = 1/5$)** | $R_{24}, \dots, R_{33}$ (top 33) | $(103, 62)$ | $\max W \in [4, 10]$ | **Spanning bound**: all $210$ empty for $M$ consecutive weights; first zero-band starts in $38..59$ (latest nonempty $\le 58$) |
| **$q = 11$, all $\binom{10}{4} = 210$ 4-var slices ($\lambda_- = -1/3$)** | $R_{24}, \dots, R_{33}$ (top 33) | $(103, 34)$ | $\max W \in [4, 10]$ | **Spanning bound**: all $210$ empty for $M$ consecutive weights; first zero-band starts in $38..59$ (latest nonempty $\le 58$) |

In the full-variable cases $q = 6$ and $q = 7$, the proved emptiness implies regularity by Theorem 4, and the computed spanning sizes coincide coefficient-by-coefficient across all weights ($0..70$ for $q = 6$; $0..96$ for $q = 7$) with the exact Koszul Hilbert series $\binom{3q}{q - 1}_t$. In both cases, weighted projective emptiness forces $v = 0$ at the affine origin, which implies $b = 0$ by homogeneity and contradicts the low row $bp'(0) = 3$. In the non-complete-intersection slice rows ($q = 8$ and $q = 11$), the intermediate positive numbers are reported strictly as computed spanning upper bounds (not claimed to equal exact quotient dimensions unless independently proved), while the consecutive zero runs rigorously certify $V_+(I_W) = \emptyset$ over $\overline{F}$. Thus for $q = 8$ the unresolved region of the top-$24$ window is narrowed to $v_1 \neq 0$ with at least $6$ active weights, and for $q = 11$ every support of size $\le 4$ on both rational corridor branches is eliminated by the top-$33$ window alone.

**Complete Punctured $v_1$-Axis Certification ($2 \le q \le 80$)**: On the punctured $v_1$-axis ($v_1 \neq 0$, normalized by weighted homogeneity to $u = 1 + T$, i.e., $v_1 = 1$ and $v_j = 0$ for $j \ge 2$), the same good-prime specialization certifies $R_{2q+2}(1) \neq 0$ over every field factor of $K_\lambda$ (excluding the $v_1$-axis in weighted projective space) for all $79$ degrees $2 \le q \le 80$, comprising $74$ irreducible quadratic fields and $5$ split degrees $q \in \{2, 11, 26, 47, 74\}$ checked separately on both rational branches (**$84$ explicit minimal good-prime witnesses in total**, listed exhaustively in Appendix A). In addition to the canonical minimal witnesses of Appendix A, exact rational values at $q = 2$ and larger primes aligned with the multivariate certificates above include:
- $q = 2$ (split, $m = 1$): $\lambda_+ = 1/3$ has exact rational value $R_6(1) = -48281373/9655027600$ (minimal witness $(11, 4, 4)$, and $(173, 58, 64)$); $\lambda_- = -1$ has exact rational value $R_6(1) = -1416/15625$ (minimal witness $(7, 6, 5)$, and $(11, 10, 5), (173, 172, 12)$);
- Multivariate-aligned checks: $q = 3$ at $(23, 9, 16)$; $q = 6$ at $(47, 8, 15)$; $q = 7$ at $(47, 5, 4)$; $q = 11$ at $(103, 62, 83)$ ($\lambda_+ = 1/5$) and $(103, 34, 77)$ ($\lambda_- = -1/3$).

---

## 6. Open Boundaries and Verification Summary

**Explicitly Unresolved Frontier**:
1. **All-$q$ punctured $v_1$-axis non-vanishing**: proving $R_{2q+2}(1) \neq 0$ on $u = 1 + T$ (excluding the $v_1$-axis in weighted projective space) for all $q \ge 2$ (certified here for all $2 \le q \le 80$ via the $84$ witnesses of Appendix A);
2. **All-$q$ top-window regularity**: proving that $(R_{d+1}, \dots, R_{3q})$ forms a regular sequence for all $q \ge 8$;
3. **Full-variable closure at $q = 8$ and $q = 11$**: closing the remaining region $v_1 \neq 0$ with $6$ or $7$ active weights at $q = 8$ (where the unrestricted raw Macaulay matrix at weight $120$ has size $3{,}980{,}022 \times 1{,}579{,}883$) and supports with $\ge 5$ active weights at $q = 11$ (where the raw Macaulay matrix at weight $231$ has size $13{,}457{,}336{,}406 \times 3{,}846{,}692{,}681$);
4. **Unconstrained supports at odd $q$**: Theorem 3(3) excludes only the punctured $r = (q + 1)/2$ axis ($v_r \neq 0$, i.e., the axis in weighted projective space) and its $v_r \neq 0$ narrow-band stratum for every odd $q \ge 3$, leaving general multi-variable supports and faces with $v_r = 0$ (as well as the affine origin $v = 0$, which satisfies every homogeneous row and is ruled out only by the inhomogeneous low row $bp'(0) = 3$) outside the reach of $R_{2q+2}$ alone;
5. **General parameters and the planar Jacobian Conjecture**: arbitrary VGG parameters $(\mu_0, \mu_1, \mu_2, \mu_3)$ and the two-dimensional Jacobian Conjecture itself remain untouched.

**Computational Verification Summary**: Every symbolic identity in Theorems 1–3 (including the exact two-indeterminate expansion of (4), the exact rational-function computation of (8) and its shifted quintic positivity, and an exact quadratic-field cross-check of $C_4$ across all $50$ odd degrees $q \in \{3, 5, \dots, 101\}$ on both branches, totaling $100$ branch evaluations), all $84$ explicit minimal good-prime punctured $v_1$-axis witnesses across $2 \le q \le 80$ (Appendix A), small-weight dense Macaulay cross-checks, and all finite-field normal-word elimination certificates in Theorem 5 (including full-variable $q = 6$ in default mode and full-variable 97-layer $q = 7$ via `--q7`) are independently verified in exact integer, rational, quadratic-field, and finite-field arithmetic by [`verify_jc2_top3q_obstructions.py`](verify_jc2_top3q_obstructions.py) without floating-point operations or external computer-algebra systems.

---

## Appendix A. Complete Table of All 84 Minimal Good-Prime Punctured $v_1$-Axis Witnesses ($2 \le q \le 80$)

For each $q \in \{2, \dots, 80\}$ and each field factor of $K_\lambda$ (`sign = 0` when $K_\lambda$ is an irreducible quadratic field, where one good maximal ideal covers both embeddings; `sign = +1` and `sign = -1` when $q + 1 = 3m^2$ splits $K_\lambda \cong \mathbb{Q} \times \mathbb{Q}$, selecting $A\ell + 3 \equiv \pm 6m \pmod p$), the deterministic minimal witness $(p, \ell, R)$ is the lexicographically smallest pair of odd prime $p \ge 3$ and residue $\ell \in \{0, \dots, p - 1\}$ satisfying $A \not\equiv 0$, $A\ell^2 + 6\ell - 3 \equiv 0$, the branch congruence when `sign != 0`, $\rho(\ell) \not\equiv 0$, $a_k(\ell) \not\equiv 0$ ($1 \le k \le 2q$), and $R := R_{2q+2}(1) \bmod p \not\equiv 0 \pmod p$.

Format: `q:sign:p:ell:R` (84 entries = 74 irreducible + 10 split rational factors; SHA-256 of the single canonical line `AXES q:sign:p:ell:residue <;-joined 84 entries>\n` is `ed4edaf6683d17a080ffb4e16f15d618bf4e21049afee4eeb53435f288737cb8`):

| #1 | #2 | #3 | #4 | #5 |
|---|---|---|---|---|
| `2:1:11:4:4` | `2:-1:7:6:5` | `3:0:11:5:4` | `4:0:43:6:33` | `5:0:23:5:19` |
| `6:0:17:15:4` | `7:0:43:32:21` | `8:0:23:7:5` | `9:0:71:17:22` | `10:0:31:23:18` |
| `11:1:31:25:27` | `11:-1:37:12:8` | `12:0:41:2:8` | `13:0:47:29:16` | `14:0:59:7:47` |
| `15:0:37:28:36` | `16:0:41:31:15` | `17:0:47:9:17` | `18:0:61:39:35` | `19:0:43:38:23` |
| `20:0:47:43:27` | `21:0:59:37:3` | `22:0:53:34:5` | `23:0:79:9:67` | `24:0:59:11:4` |
| `25:0:83:11:1` | `26:1:67:48:54` | `26:-1:97:58:74` | `27:0:79:17:28` | `28:0:79:73:8` |
| `29:0:71:25:44` | `30:0:103:4:26` | `31:0:71:33:51` | `32:0:89:14:62` | `33:0:113:26:69` |
| `34:0:97:64:15` | `35:0:83:13:2` | `36:0:79:24:75` | `37:0:101:9:64` | `38:0:103:40:97` |
| `39:0:103:58:24` | `40:0:149:20:21` | `41:0:103:57:14` | `42:0:97:81:11` | `43:0:101:17:80` |
| `44:0:113:80:77` | `45:0:127:20:106` | `46:0:157:76:49` | `47:1:109:97:40` | `47:-1:173:74:8` |
| `48:0:157:41:77` | `49:0:167:4:159` | `50:0:151:35:124` | `51:0:137:27:73` | `52:0:139:90:54` |
| `53:0:127:55:15` | `54:0:131:116:84` | `55:0:139:58:11` | `56:0:137:72:54` | `57:0:197:171:187` |
| `58:0:139:98:78` | `59:0:131:31:32` | `60:0:211:139:9` | `61:0:137:113:31` | `62:0:163:139:37` |
| `63:0:157:115:96` | `64:0:167:58:138` | `65:0:163:12:82` | `66:0:157:134:16` | `67:0:157:69:73` |
| `68:0:199:36:146` | `69:0:173:82:149` | `70:0:199:6:112` | `71:0:193:118:178` | `72:0:181:59:120` |
| `73:0:199:56:176` | `74:1:167:76:13` | `74:-1:271:30:55` | `75:0:199:104:19` | `76:0:167:132:67` |
| `77:0:163:105:67` | `78:0:173:73:128` | `79:0:173:65:70` | `80:0:179:19:61` | — |

---

## References

1. S. S. Abhyankar and T.-T. Moh, *Embeddings of the line in the plane*, J. Reine Angew. Math. **276** (1975), 148–166. `doi:10.1515/crll.1975.276.148`
2. H. Appelgate and H. Onishi, *The Jacobian conjecture in two variables*, J. Pure Appl. Algebra **37** (1985), 215–227. `doi:10.1016/0022-4049(85)90099-4`
3. D. Azofeifa, *The missing powers*, article in *The Jacobian Conjecture for $n = 2$*, `https://www.davidazofeifa.com/blog/the-jacobian-conjecture-for-n-2` (note: live URL intermittently returns Cloudflare HTTP 403 to automated clients; consult archived copies).
4. M. de Bondt and A. van den Essen, *A reduction of the Jacobian conjecture to the symmetric case*, Proc. Amer. Math. Soc. **133** (2005), no. 8, 2201–2205. `doi:10.1090/S0002-9939-05-07570-2`
5. J.-C. Faugère, M. Safey El Din, and T. Verron, *On the complexity of computing Gröbner bases for weighted homogeneous systems*, J. Symbolic Comput. **76** (2016), 107–141. `doi:10.1016/j.jsc.2015.12.001` (`arXiv:1412.7547`)
6. J. A. Guccione, J. J. Guccione, R. Horruitiner, and C. Valqui, *Increasing the degree of a possible counterexample to the Jacobian Conjecture from 100 to 108*, `arXiv:2204.14178` (2022).
7. R. C. Heitmann, *On the Jacobian conjecture*, J. Pure Appl. Algebra **64** (1990), 35–72. `doi:10.1016/0022-4049(90)90005-3`
8. A. Magnus, *On polynomial solutions of a differential equation*, Math. Scand. **3** (1955), 255–260. `doi:10.7146/math.scand.a-10443`
9. T.-T. Moh, *On the Jacobian conjecture and the configuration of roots*, J. Reine Angew. Math. **340** (1983), 140–212 (publisher DOI record lists plural *configurations* and spans pp. 140–213 including appendices). `doi:10.1515/crll.1983.340.140`
10. V. Moskowicz, *A variation on Magnus' theorem and its generalizations*, `arXiv:1810.08202v2` (2018).
11. M. Nagata, *Some remarks on the two-dimensional Jacobian Conjecture*, Chinese J. Math. **17** (1989), 1–7.
12. M. Nagata, *Two-dimensional Jacobian Conjecture*, revised lecture notes (based on Proc. K.I.T. Math. Workshop, 1988), in *Algebraic Geometry Symposium* (Kyoto, 1989), pp. 153–172.
13. Y. Nakai and K. Baba, *A generalization of Magnus' theorem*, Osaka J. Math. **14** (1977), no. 2, 403–409.
14. M. Rychlik, *Two Laurent polynomial obstructions at degrees (72, 108)*, `arXiv:2612.35861v1` (2026).
15. C. Valqui, J. A. Guccione, and J. J. Guccione, *A differential equation for polynomials related to the Jacobian conjecture*, Pro Mathematica **27** (2013), 83–98. (`arXiv:1310.8249v3`)
16. C. Valqui, J. A. Guccione, and J. J. Guccione, *On the shape of possible counterexamples to the Jacobian Conjecture*, J. Algebra **471** (2017), 13–74. `doi:10.1016/j.jalgebra.2016.08.039`
17. C. Albert, *jc2: Oriented quadratic cover computations* (`https://github.com/itpplasma/jc2`, commits `7ca91556` [2026-11-11], `69ace389` [2026-11-18], `93c3c0a9` [2026-12-24]; independent reduced-equation derivation, $q+1=3m^2$ split criterion, and full-equation `2q-1`-row exclusions through $q \le 8$ mod $p = 59$).
18. Z. Cai, *Rational Jacobian mates and dyadic initial forms of polynomial shears*, Zenodo (2026-12-25), `doi:10.5281/zenodo.25636147`.
