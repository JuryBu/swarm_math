# A Numerical Index Lost in Every Free Ultrapower

## Abstract

The numerical index of a Banach space may decrease strictly under passage to a countable ultrapower over both the real and the complex scalar fields, answering Question 3.7 of Monika, Amrutam, and Dey [1] in the negative. We construct explicit equivalent lattice norms on $\ell_1$ by attaching a single-block $\ell_1$-penalty to a fiberwise norm on $\ell_1(\mathbb{N}; E)$. One real example satisfies $n(X) \ge 1/2$ while every free ultrapower $X_{\mathcal{U}}$ has $n(X_{\mathcal{U}}) = 0$. One complex example satisfies $n(X) \ge 1/\sqrt{2}$ while every free ultrapower $X_{\mathcal{U}}$ satisfies $n(X_{\mathcal{U}}) \le 3^{3/4}/4$. The obstruction is a diffuse $\ell_1$-direct summand on which the single-coordinate penalty vanishes identically, yielding an exact $\ell_1$-splitting of the penalized ultrapower norm. Despite these strict drops, the numerical index is continuous with respect to symmetric unit-sphere gap convergence at both counterexamples.

## 1. The Construction

For a nonzero Banach space $Y$ over $\mathbb{K} \in \{\mathbb{R}, \mathbb{C}\}$, write
\[
\Pi(Y) = \{(y, f) \in S_Y \times S_{Y^*} : f(y) = 1\},
\]
$v_Y(T) = \sup_{(y,f)\in\Pi(Y)} |f(Ty)|$, and $n(Y) = \inf_{\|T\|=1} v_Y(T)$. A free ultrafilter $\mathcal{U}$ below is on $\mathbb{N}$; bounded sequences in $Y$ are identified when the ultralimit of the norm of their difference is zero, forming the Banach-space ultrapower $Y_{\mathcal{U}}$.

Let $E = \mathbb{K}^d$ carry a norm $h$ satisfying $h(e_s) = 1$ for every standard basis vector $e_s$ and
\[
h(u) \le b(u) := \sum_{s=1}^d |u_s| \le C h(u) \qquad (u \in E)
\]
for a fixed constant $C \ge 1$. On $W = \ell_1(\mathbb{N}; E)$, define the raw norm $R(x) = \sum_{i=1}^\infty h(x_i)$ and the single-block penalized norm
\[
N(x) = \sup_{j \ge 1}\!\left(b(x_j) + \sum_{i \ne j} h(x_i)\right) = R(x) + \sup_{j \ge 1} \delta(x_j), \qquad \delta := b - h.
\]
Write $X = (W, N)$. Because each term $N_j(x) := b(x_j) + \sum_{i \ne j} h(x_i)$ is itself a norm with $R \le N_j \le C R$, the supremum representation directly proves absolute homogeneity, the triangle inequality, completeness, and the equivalence $R \le N \le C R$ (without assuming convexity of $\delta$). The constant $C$ is independent of the number of blocks.

**Theorem 1.** For every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$,
\[
n(X) \ge C^{-2}, \qquad n(X_{\mathcal{U}}) \le n(E, h).
\]

*Proof (Lower bound).* Let $T \in \mathcal{L}(X)$ be arbitrary and let $a = e_{js}$ be a scalar coordinate vector (having $1$ in the $s$-th entry of block $j$ and $0$ elsewhere), so that $N(a) = 1$. Set $y = Ta$. Choose $\theta = y_{js}/|y_{js}|$ if $y_{js} \ne 0$, and $\theta = 1$ otherwise (over $\mathbb{R}$, $\theta \in \{-1, 1\}$). Define a linear functional $f$ on $W$ as follows: in the $j$-th block, take the $s$-th dual coordinate to be $1$ and choose the remaining coordinates in the closed unit disk so that the $j$-th block pairing with $y_j$ equals $\theta b(y_j)$; in every other block $i \ne j$, choose an $h$-norming functional $g_i$ of $y_i$ ($\|g_i\|_{h^*} \le 1$, $g_i(y_i) = h(y_i)$) and set $f_i = \theta g_i$. Then the series defining $f(x)$ converges absolutely with $|f(x)| \le N_j(x) \le N(x)$ for all $x \in W$, and $f(a) = 1$, forcing $\|f\|_{N^*} = 1$. Hence $(a, f) \in \Pi(X)$ and
\[
v_X(T) \ge |f(Ta)| = b(y_j) + \sum_{i \ne j} h(y_i) \ge R(Ta).
\]
For any $x \in W$, $\sum_{j,s} |x_{js}| = \sum_j b(x_j) \le C R(x) < \infty$, so the scalar basis expansion converges absolutely in $(W, N)$ and commutes with $T$:
\[
N(Tx) \le C R(Tx) \le C \sum_{j,s} |x_{js}| R(T e_{js}) \le C v_X(T) \sum_{j,s} |x_{js}| \le C^2 v_X(T) R(x) \le C^2 v_X(T) N(x).
\]
Thus $\|T\| \le C^2 v_X(T)$ for every $T \in \mathcal{L}(X)$, giving $n(X) \ge C^{-2}$. Note that this argument is uniform over finite block truncations.

*Proof (Moving-atom and diffuse decomposition).* Equip the underlying ultrapower first with the equivalent raw norm $R_{\mathcal{U}}$ (which has the same bounded representatives and zero ideal as $N_{\mathcal{U}}$). Let $\Gamma = \mathbb{N}^{\mathbb{N}}/\mathcal{U}$ be the set of equivalence classes of index sequences under equality along a member of $\mathcal{U}$. For the unpenalized scalar space $\ell_1$, the parametrization of moving atoms by $\Gamma = \mathbb{N}^{\mathbb{N}}/\mathcal{U}$ and the resulting isometric $\ell_1$-direct-sum decomposition of $(\ell_1)_{\mathcal{U}}$ into its atomic and diffuse (continuous) parts were established by Cabello Sánchez [3, Section 2.1, proof of Proposition 2, p. 8]. We record the vector-valued form explicitly and then prove our key additional point: that this exact $\ell_1$-direct-sum splitting persists without any error term under the single-block penalized norm $N$, enabling the separation of $n(X)$ and $n(X_{\mathcal{U}})$.

For $z = [x^k] \in W_{\mathcal{U}}$ and $\gamma = [i_k] \in \Gamma$, set $c_\gamma(z) = \lim_{\mathcal{U}} x^k_{i_k} \in E$ (well defined by compactness of closed bounded balls in finite-dimensional $E$, independent of representatives), and define the embedding $j_\gamma u = [e_{i_k} u]$ placing $u \in E$ in block $i_k$ at level $k$. Both $c_\gamma$ and $j_\gamma$ are linear, $h(c_\gamma z) \le R_{\mathcal{U}}(z)$, and $c_\eta j_\gamma = \mathbf{1}_{\eta = \gamma} I_E$. Given any finite subset $F \subset \Gamma$, distinct elements of $F$ have pairwise distinct coordinate representatives on a single member of $\mathcal{U}$. Deleting the actual entries at those coordinates subtracts their exact $h$-norms from $R(x^k)$, while replacing them by their limits $c_\gamma z$ alters the $R$-norm by at most $\sum_{\gamma \in F} h(x^k_{i_k} - c_\gamma z) \to_{\mathcal{U}} 0$. This yields the exact identity
\[
R_{\mathcal{U}}(z) = \sum_{\gamma \in F} h(c_\gamma z) + R_{\mathcal{U}}\!\left(z - \sum_{\gamma \in F} j_\gamma c_\gamma z\right). \tag{1}
\]
Consequently $c(z) \in \ell_1(\Gamma; E)$ has at most countably many nonzero coordinates, the series $Pz = \sum_{\gamma \in \Gamma} j_\gamma c_\gamma z$ converges absolutely in $W_{\mathcal{U}}$, and $P$ is a linear projection with kernel $D = \bigcap_{\gamma \in \Gamma} \ker c_\gamma$. Passing to the limit over finite subsets $F$ in (1) gives exact additivity $R_{\mathcal{U}}(z) = R_{\mathcal{U}}(Pz) + R_{\mathcal{U}}((I - P)z)$ and identifies the range of $P$ isometrically with $(\ell_1(\Gamma; E), R)$.

Now evaluate the penalty on $W_{\mathcal{U}}$. For any bounded representative $(x^k)$ of $z$, the pointwise bound $\sup_{\gamma \in \Gamma} \delta(c_\gamma z) \le \lim_{\mathcal{U}} \sup_i \delta(x^k_i)$ follows immediately from continuity of $\delta$. Conversely, for each $k \ge 1$ pick an index $i_k$ with $\delta(x^k_{i_k}) \ge \sup_i \delta(x^k_i) - 1/k$ and put $\gamma_0 = [i_k] \in \Gamma$; since $\mathcal{U}$ is free ($1/k \to_{\mathcal{U}} 0$) and $\delta$ is continuous on the compact bounded subset of $E$, we obtain
\[
\lim_{\mathcal{U}} \sup_{i \ge 1} \delta(x^k_i) = \sup_{\gamma \in \Gamma} \delta(c_\gamma z).
\]
The same approximate-maximizer argument applied to $h$ shows that $z = [x^k] \in D$ if and only if $\lim_{\mathcal{U}} \sup_i h(x^k_i) = 0$. Since $|\delta(u) - \delta(v)| \le (C + 1) h(u - v)$ and $c_\gamma(Pz) = c_\gamma(z)$, the penalty sees only $Pz$ and vanishes identically on $D$. Combining this with exact additivity of $R_{\mathcal{U}}$ yields the isometric $\ell_1$-direct-sum decomposition for the actual penalized norm:
\[
(X_{\mathcal{U}}, N_{\mathcal{U}}) = \bigl(\ell_1(\Gamma; E),\, R + \sup_{\gamma \in \Gamma} \delta\bigr) \oplus_1 (D, R_{\mathcal{U}}). \tag{2}
\]
In particular, $(D, R_{\mathcal{U}})$ is a true $\ell_1$-direct summand of $(X_{\mathcal{U}}, N_{\mathcal{U}})$ (not merely a $1$-complemented subspace), and this holds for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$.

*Proof (Operators on the diffuse summand).* For any $B \in \mathcal{L}(E)$, coordinatewise action on $W$ preserves $D$ and induces $\widetilde{B} \in \mathcal{L}(D)$ with $\|\widetilde{B}\|_D \le \|B\|_E$. Equality $\|\widetilde{B}\|_D = \|B\|_E$ holds because for every $u \in E$, the sequence $x^k$ placing $u/k$ in the first $k$ blocks and $0$ elsewhere satisfies $R(x^k) = h(u)$ and $\sup_i h(x^k_i) = h(u)/k \to 0$, giving an isometric embedding $E \hookrightarrow (D, R_{\mathcal{U}})$ that intertwines $B$ and $\widetilde{B}$ (and ensuring $D \ne \{0\}$). We claim that
\[
v_D(\widetilde{B}) \le v_E(B). \tag{3}
\]
Fix a state $(z, f) \in \Pi(D)$ and a scalar $\lambda \in \mathbb{K}$ with $|\lambda| = 1$. For every $t > 0$, blockwise estimation in $R_{\mathcal{U}}$ gives
\[
1 + t \operatorname{Re}\bigl(\lambda f(\widetilde{B} z)\bigr) = \operatorname{Re} f\bigl((I + t \lambda \widetilde{B}) z\bigr) \le \|I + t \lambda \widetilde{B}\|_D \le \|I + t \lambda B\|_E,
\]
whence $\operatorname{Re}(\lambda f(\widetilde{B} z)) \le (\|I + t \lambda B\|_E - 1)/t$. For each $t > 0$, choose $u_t \in S_E$ attaining $\|I + t \lambda B\|_E$ and $g_t \in S_{E^*}$ norming $(I + t \lambda B) u_t$. Since $\operatorname{Re} g_t(u_t) \le 1$, we have $(\|I + t \lambda B\|_E - 1)/t \le \operatorname{Re} g_t(\lambda B u_t)$, while $|g_t(u_t) - 1| \le 2 t \|B\|_E$. Taking a subsequence $t_m \downarrow 0$ realizing the upper limit and passing to a cluster point $(u, g)$ in the compact product $S_E \times S_{E^*}$, we obtain $(u, g) \in \Pi(E)$ and therefore $\operatorname{Re}(\lambda f(\widetilde{B} z)) \le \operatorname{Re} g(\lambda B u) \le v_E(B)$. Choosing the phase $\lambda$ so that $\lambda f(\widetilde{B} z) = |f(\widetilde{B} z)|$ proves (3) over both $\mathbb{R}$ and $\mathbb{C}$ (covering all states of $D$, including non-internal functionals in $D^*$).

Extend $\widetilde{B}$ by zero on the first summand of (2) to obtain $\widehat{B} \in \mathcal{L}(X_{\mathcal{U}})$. Clearly $\|\widehat{B}\| = \|\widetilde{B}\|_D = \|B\|_E$. For any state $((u, w), (\phi, \psi)) \in \Pi(X_{\mathcal{U}})$ under (2), we have $\|u\| + \|w\| = 1$, $\max(\|\phi\|, \|\psi\|) = 1$, and $\operatorname{Re}(\phi(u) + \psi(w)) = 1$, forcing $\psi(w) = \|w\|$ whenever $w \ne 0$. Hence $|\psi(\widetilde{B} w)| \le \|w\| v_D(\widetilde{B}) \le v_D(\widetilde{B})$, while every state on $D$ extends by zero to a state on $X_{\mathcal{U}}$. Thus $v_{X_{\mathcal{U}}}(\widehat{B}) = v_D(\widetilde{B}) \le v_E(B)$ (compatible with [2, Proposition 1]). Taking the infimum over norm-one operators $B \in \mathcal{L}(E)$ proves $n(X_{\mathcal{U}}) \le n(E, h)$. $\square$

## 2. Strict Inequalities in Both Scalar Fields

**Corollary 2.** Set $d = 2$ in Theorem 1.

1. Over $\mathbb{R}$, take $h = \|\cdot\|_2$ on $\mathbb{R}^2$. Then $C = \sqrt{2}$, the quarter-turn $J(s, t) = (-t, s)$ satisfies $\|J\| = 1$ and $v_{\ell_2^2}(J) = 0$, and for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$,
\[
n(X) \ge \frac{1}{2} > 0 = n(X_{\mathcal{U}}).
\]
2. Over $\mathbb{C}$, take $h = \|\cdot\|_{4/3}$ on $\mathbb{C}^2$. Then $C = 2^{1/4}$ by Hölder's inequality, and the shift $B(s, t) = (t, 0)$ satisfies $\|B\| = 1$. For any unit vector $(s, t) \in S_{\ell_{4/3}^2}$, its unique norming functional has coordinates $|s|^{-2/3}\bar{s}$ and $|t|^{-2/3}\bar{t}$ (interpreted as $0$ at a zero coordinate), so its pairing with $B(s, t)$ has modulus $|s|^{1/3}|t|$. Writing $u = |s|^{4/3} \in [0, 1]$, the fourth power of this modulus is $u(1 - u)^3$, which satisfies the exact algebraic identity
\[
27 - 256\, u(1 - u)^3 = (4u - 1)^2\bigl(16(1 - u)^2 + 8(1 - u) + 3\bigr) \ge 0,
\]
with unique maximum $27/256$ at $u = 1/4$. Hence $v_{\ell_{4/3}^2}(B) = 3^{3/4}/4$, and for every free ultrafilter $\mathcal{U}$ on $\mathbb{N}$,
\[
n(X) \ge \frac{1}{\sqrt{2}} > \frac{3^{3/4}}{4} \ge n(X_{\mathcal{U}}),
\]
since $(3^{3/4}/4)^4 = 27/256 < 64/256 = (1/\sqrt{2})^4$.

Both examples answer Question 3.7 of Monika, Amrutam, and Dey [1] negatively. The source lower bound (together with the upper bound on $X_{\mathcal{U}}$) already establishes the strict drop without computing exact values of $n(X)$ or complex $n(X_{\mathcal{U}})$. Notice that the low-radius witness $\widehat{B}$ on $X_{\mathcal{U}}$ cannot be a coordinatewise ultraproduct operator $(T_k)_{\mathcal{U}}$ of the renormed factors, nor lie in their operator-norm closure: by [1, Theorem B = Theorem 3.3], every coordinatewise operator satisfies $v((T_k)_{\mathcal{U}}) = \lim_{\mathcal{U}} v(T_k) \ge n(X)\|(T_k)_{\mathcal{U}}\|$, and $v$ is $1$-Lipschitz.

**Finite-factor variant.** Applying the same norm formula on $k$ blocks yields finite-dimensional spaces $X_k$ with $n(X_k) \ge C^{-2}$ uniformly in $k$. Running the proof of (1)–(2) with moving indices $i_k \in \{1, \dots, k\}$ (the uniform $k$-copy vector remains admissible at level $k$) shows $n(\prod_{\mathcal{U}} X_k) \le n(E, h) < \inf_k n(X_k)$ in both scalar fields. Packaging them into $Z = (\bigoplus_{k \ge 1} X_k)_{c_0}$ (or the $\ell_1$-sum) gives $n(Z) = \inf_k n(X_k)$ [2, Proposition 1]; retaining block $k$ in coordinate $k$ defines an $M$-projection (respectively $L$-projection) on $Z_{\mathcal{U}}$ onto $\prod_{\mathcal{U}} X_k$, yielding another constant-space counterexample.

## 3. Gap Continuity at Both Counterexamples

**Proposition 3.** Suppose a closed subspace $X$ of a Banach space $Z$ admits a normalized Schauder basis $(e_i)_{i \ge 1}$ satisfying $\sum_{i \ge 1} |a_i| \le K \bigl\|\sum_{i \ge 1} a_i e_i\bigr\|$ for some constant $K \ge 1$. If closed subspaces $Y_m \subseteq Z$ converge to $X$ in the symmetric unit-sphere gap $Q(X, Y_m) \to 0$, then $n(Y_m) \to n(X)$.

*Proof.* Choose $\eta_m > Q(X, Y_m)$ with $\eta_m \to 0$, and pick $y_i^m \in S_{Y_m}$ satisfying $\|y_i^m - e_i\|_Z \le \eta_m$ for every $i \ge 1$. The linear map $A_m : X \to Y_m$ determined by $A_m e_i = y_i^m$ satisfies $\|A_m - I|_X\|_{X \to Z} \le K \eta_m$. For $K \eta_m < 1$, $A_m$ is bounded below with closed range $A_m X \subseteq Y_m$. Every $y \in S_{Y_m}$ lies within $\eta_m$ of some $x \in S_X$, hence within $(K + 1)\eta_m$ of $A_m x \in A_m X$. Since any proper closed subspace of $Y_m$ has supremum distance $1$ from $S_{Y_m}$ by Hahn–Banach, $A_m$ is surjective once $(K + 1)\eta_m < 1$, with Banach–Mazur distortion $k_m := \|A_m\|\|A_m^{-1}\| \le (1 + K\eta_m)/(1 - K\eta_m) \to 1$.

By Finet, Martín, and Payá [4, Proposition 2], the numerical index depends continuously on equivalent norms; pulling back the norm of $Y_m$ along $A_m$ and rescaling immediately yields $n(Y_m) \to n(X)$. For completeness, we include an explicit quantitative bound for an isomorphism $A : X \to Y$ of distortion $k = \|A\|\|A^{-1}\| \ge 1$: for any norm-one $T \in \mathcal{L}(X)$ and any state $(y, g) \in \Pi(Y)$, the pulled-back pair $(A^{-1}y, gA)$ has pairing $1$ and norm product $r := \|A^{-1}y\|\|gA\| \in [1, k]$, so its separately normalized pair has real pairing at least $1/k$. By the sharp symmetric Bishop–Phelps–Bollobás estimate of Chica, Kadets, Martín, Moreno-Pulido, and Rambla-Barreno [6, Theorem 2.1 and Corollary 2.4(a)] (refining the original asymmetric estimate of Bollobás [5, Theorem 1], which also suffices as $k \downarrow 1$), for any $\varepsilon > \sqrt{2(1 - 1/k)}$ there exists a true state $(x, f) \in \Pi(X)$ within $\varepsilon$ of the normalized pair in both coordinates. Since $\|T\| = 1$, this yields $|g(A T A^{-1} y)| \le r(v_X(T) + 2\varepsilon) \le k(v_X(T) + 2\varepsilon)$, while $\|A T A^{-1}\| \ge 1/k$. Taking infima gives $n(Y) \le k^2(n(X) + 2\varepsilon)$, and symmetry between $X$ and $Y$ completes the proof. The scalar coordinate basis of either example in Corollary 2 satisfies the hypothesis with $K = C$. $\square$

The underlying equivalence of the Kadets/gap and Banach–Mazur topologies on the isomorphism class of $\ell_1$ is classical; see Kalton and Ostrovskii [7, Section 5, item (6) and the ensuing paragraph]. Thus the hypothesis of [1, Theorem 3.6(ii)] is not necessary for its conclusion, while general lower or upper semicontinuity of the numerical index under gap convergence remains untouched by these examples.

## References

1. Monika, T. Amrutam, and P. Dey, *On the convergence of numerical index via operator openings and ultraproducts*, arXiv:2603.21311v2, 2026.
2. M. Martín and R. Payá, *Numerical index of vector-valued function spaces*, Studia Math. 142 (2000), 269–280. DOI: 10.4064/sm-142-3-269-280.
3. F. Cabello Sánchez, *The centralizer of an ultraproduct*, author preprint (17 April 2009), Section 2.1, proof of Proposition 2, p. 8.
4. C. Finet, M. Martín, and R. Payá, *Numerical index and renorming*, Proc. Amer. Math. Soc. 131 (2003), 871–877.
5. B. Bollobás, *An extension to the theorem of Bishop and Phelps*, Bull. London Math. Soc. 2 (1970), 181–182. DOI: 10.1112/blms/2.2.181.
6. M. Chica, V. Kadets, M. Martín, S. Moreno-Pulido, and F. Rambla-Barreno, *Bishop–Phelps–Bollobás moduli of a Banach space*, J. Math. Anal. Appl. 412 (2014), 697–719 (arXiv:1304.0376).
7. N. J. Kalton and M. I. Ostrovskii, *Distances between Banach spaces*, Forum Math. 11 (1999), 17–48 (arXiv:math/9709211).
