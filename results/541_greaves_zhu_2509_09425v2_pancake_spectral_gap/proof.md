# The Limiting Spectral Gap of Coloured Prefix Reversals (Conjecture 1)

## Abstract

On permutations of $n \ge 2$ distinct letters with colours modulo $m \ge 2$, a move reverses a prefix and adds a common $+1$ or $-1$ modulo $m$ to its colours. For every fixed integer $m \ge 2$, we prove that the unnormalized adjacency spectral gap of the simple undirected coloured pancake graph tends to $1$ for $m = 2$ and to $2$ for every $m \ge 3$ as $n \to \infty$ (equivalently, the normalized Laplacian gap $g_{m,n}$ in the scaling below satisfies $g_{m,n} \to 1$). For $2 \le m \le 6$, the limit also follows by combining the finite-size equality classification and scalar bounds of Nistal [5, 6]; for every $m \ge 7$, however, equality with the one-letter quotient fails at every $n \ge 2$, leaving the fixed-$m$ limit unresolved by finite-size strict inequalities. Our proof handles all fixed $m \ge 2$ uniformly without assuming finite-size equality: for even $m$ we compress an adjacent bond using a colour-difference and parity-bit encoding to obtain an $n/(n-1)$ amplification outside sectors detected by at most two marked letters, and in the remaining opposite-charge sector we prove a localization lemma combining a crossing distance potential with fixed-distance dispersion under containing reversals. Odd moduli $m \ge 3$ follow by reducing colours from $2m$ to $m$.

## 1. Normalization, Scope, and Statement

Throughout this paper we fix integers $m \ge 2$ and $n \ge 2$. Let $R_k^\pm$ ($1 \le k \le n$) act on decks of $n$ distinctly labelled letters carrying colours in $\mathbb{Z}/m\mathbb{Z}$ by reversing the first $k$ places and adding $\pm 1 \pmod m$ to their colours. Working on counting measure with moves acting by pullback (the opposite pullback convention yields the same operator), define
\[
 L_{m,n} = \sum_{k=1}^n \left(I - \frac{1}{2}\bigl(R_k^+ + R_k^-\bigr)\right),
 \qquad
 g_{m,n} = \min_{f \perp \mathbf{1}} \frac{\langle f, L_{m,n} f\rangle}{\|f\|^2}.
\]
Because $(R_k^+)^{-1} = R_k^-$ and each summand equals $\frac{1}{4}$ times the sum of squared differences over the two moves, $L_{m,n}$ is positive semidefinite. For $m = 2$, $R_k^+ = R_k^-$ defines a single undirected edge per prefix length $k$; for $m \ge 3$, $R_k^+$ and $R_k^-$ shift colours by distinct residues $\pm 1 \pmod m$, while distinct lengths place different labels at position $1$. Thus the simple undirected Cayley graph $P_m(n)$ of degree $d = q_m n$ (where $q_2 = 1$ and $q_m = 2$ for $m \ge 3$) has adjacency matrix $A$ satisfying
\[
 d I - A = q_m L_{m,n},
\]
so its unnormalized adjacency spectral gap is $\psi_{m,n} = q_m g_{m,n}$, while Blanco's normalized Laplacian gap [4] is $\gamma_{m,n} = g_{m,n}/n$. The graph is connected for all $m, n \ge 2$: bring the desired bottom letter to the front, adjust its colour by length-$1$ moves to its target colour minus the shift of the full reversal, send it to the bottom by the full reversal, and proceed on the remaining $n-1$ places. Hence $g_{m,n} > 0$ for every $m, n \ge 2$.

**Theorem.** *For every fixed integer $m \ge 2$,*
\[
 \lim_{n \to \infty} g_{m,n} = 1.
\]
*Equivalently, the unnormalized adjacency spectral gap of the simple undirected generalised pancake graph $P_m(n)$ tends to $1$ for $m = 2$ and to $2$ for every fixed $m \ge 3$.*

*Scope and prior attribution.* This resolves the fixed-colour limit conjecture formulated in the undirected setting by Blanco and Buehrle ([1, Conjecture 9(ii)] for $m = 2$, and the undirected part of [2, Conjecture 6.2] for general $m$) and restated by Greaves and Zhu ([3, Section 2.3, Conjecture 1 and Footnote 3]; we do not address the directed-graph variants of [2]). Blanco [4, Theorem 1.1] proved constant-order bounds $\alpha_m \le g_{m,n} \le 1$ (with $\alpha_m < 1$), and recorded Gu's finite counterexample $(m, n) = (6, 2)$ ([4, Section 5]) disproving finite-size equality with the one-letter quotient ([3, Conjecture 2]). Nistal [5, 6] gives a finite-size equality classification ($2 \le m \le 5$, or $m = 6$ with $n \ge 7$) together with scalar block bounds that already imply the limit $\lim_{n \to \infty} g_{m,n} = 1$ for $2 \le m \le 6$. For every $m \ge 7$, however, equality with the one-letter quotient fails for all $n \ge 2$, and strict finite-size inequalities below a sequence tending to $1$ do not yield a lower bound on $\liminf_{n \to \infty} g_{m,n}$. Our proof yields the limit uniformly across all fixed $m \ge 2$ without relying on Nistal's equality classification or finite-size certificates, while crediting the signed-bond compression, signed intertwiners, polynomial filtration, and unordered-pair fibre comparison to [5, 6] as detailed below. We do not assert a convergence rate uniform in $m$.

## 2. One Marked Letter and the Uncoloured Base

Index positions by distance from the bottom plus one (the bottom slot has index $1$, the top slot has index $n \ge 2$). Set $W = \operatorname{diag}(1, \dots, n)$ and $H_{ij} = \mathbf{1}_{i+j \ge n+1}$. In a colour character with real multiplier $c = \cos(2\pi j / m)$, a single marked letter at bottom-indexed position $r$ is touched by $r$ prefix lengths, sending it once to each of $n + 1 - r, \dots, n$, while non-touching moves contribute zero; hence the one-letter Laplacian is $B_n(c) = W - c H$ (the Laplacian form of [3, Lemma 2.5]; compare [5, §1]).

**Lemma 1.** *For every fixed $-1 \le c < 1$, $b_n(c) := \lambda_{\min}(B_n(c)) = 1 + O_c(n^{-1})$ as $n \to \infty$.*

*Proof.* Following the polynomial filtration of Nistal [6, *Natural blocks*], the row-stochastic matrix $W^{-1} H$ sends a polynomial $P$ to $r^{-1} \sum_{j=n+1-r}^n P(j) = r^{-1} \sum_{s=0}^{r-1} P(n-s)$ at coordinate $r$. For each degree $k \in \{0, \dots, n-1\}$, this preserves the space of polynomials of degree $\le k$ and multiplies the leading coefficient by $(-1)^k / (k+1)$. Because polynomials of degrees $0, \dots, n-1$ span $\mathbb{R}^n$, the eigenvalues of $W^{-1} H$ (and hence of the similar symmetric matrix $W^{-1/2} H W^{-1/2}$) are precisely $\{(-1)^k / (k+1) : 0 \le k \le n-1\} \subseteq [-1/2, 1]$. Consequently $B_n(c) \ge \delta W$ for $\delta = \min(1/2, 1 - \max(c, 0)) > 0$ (valid across all $-1 \le c < 1$, including $c = -1$).

Choose a fixed integer $K > 2/\delta$ and let $n > 2K$. Partition coordinates into $r \le K$ (low) and $r > K$ (high). On the low block, $H_{\mathrm{lo,lo}} = 0$, so $B_{\mathrm{lo}} - I = W_{\mathrm{lo}} - I \ge 0$. On the high block, $B_{\mathrm{hi}} - I \ge (\delta/2) W_{\mathrm{hi}} > 0$ because $r > K > 2/\delta$ implies $\delta r - 1 \ge (\delta/2) r$. The off-diagonal block $C = -c H_{\mathrm{lo,hi}}$ is supported solely on the last $K$ columns (indices $n+1-K, \dots, n$) with entries of magnitude $|c| \le 1$, so its Hilbert–Schmidt norm gives
\[
 \|C W_{\mathrm{hi}}^{-1/2}\|_{\mathrm{op}}^2 \le \sum_{i=1}^K \sum_{j=n+1-K}^n \frac{1}{j} \le \frac{K^2}{n + 1 - K}.
\]
Eliminating the high variables by Schur complement (completing the square in $B_n(c) - I$) gives
\[
 B_n(c) - I \ge - C (B_{\mathrm{hi}} - I)^{-1} C^* \ge -\frac{2}{\delta}\, C W_{\mathrm{hi}}^{-1} C^* \ge -\frac{2 K^2}{\delta(n + 1 - K)}\, I,
\]
showing $b_n(c) \ge 1 - O_c(n^{-1})$. For the upper bound, since $n \ge 2$ has $H_{1,1} = 0$, the unit basis vector at $r = 1$ has Rayleigh quotient $\langle e_1, B_n(c) e_1\rangle = 1$. $\square$

For $c = 1$, the mean-zero subspace of $B_n(1)$ has gap at least $1$: since $H_{in} = 1$ for every $i$, the edge form contains the unit star centred at $n$, and $\sum_{i<n} |x_i - x_n|^2 = \|x\|^2 + n |x_n|^2 \ge \|x\|^2$ whenever $\sum_i x_i = 0$ (compare [5, §1]). Thus the full one-letter quotient has gap tending to $1$ for every fixed $m \ge 2$, and $g_{m,n} \le 1$. In fact, every $m \ge 2$ admits a nontrivial character with $c \ne 0$ ($c = -1$ for even $m$, $c = \cos(2\pi/m)$ for odd $m \ge 3$); restricting $B_n(c)$ to $\{1, n\}$ ($n \ge 2$) yields $\left(\begin{smallmatrix}1 & -c \\ -c & n - c\end{smallmatrix}\right)$, forcing $g_{m,n} < 1$ strictly for every $m, n \ge 2$.

We also record the elementary unit-gap bound for the uncoloured full prefix-reversal Laplacian (Cesi [7]; compare the fibre form in [5, §1]). If a mean-zero eigenvector had eigenvalue $< 1$, symmetry and the star bound above would make it orthogonal to every function of a single label's position, hence mean-zero on every fibre fixing the bottom label; dropping the full-length reversal leaves copies of the $(n-1)$-letter uncoloured problem on those fibres, closing the induction from the base $n = 2$ (where the length-$1$ identity move has zero energy and the transposition has spectral gap $2$).

## 3. Even-Modulus Bond Compression and Amplification

Assume $m \ge 2$ is even. Each $n$-deck carries $n - 1$ internal bonds and $1$ bottom bond. An internal bond records a pair of adjacent labels $A < B$ (in fixed alphabet order), their colour difference $\Delta = s_B - s_A \pmod m$, and the parity bit
\[
 \eta = \mathbf{1}_{\{B \text{ precedes } A\}} + (s_A \bmod 2) \pmod 2.
\]
The bottom bond records the label and colour of the last letter. A reversal wholly containing both bonded letters swaps their relative order and changes $s_A, s_B$ by the same $\pm 1 \pmod m$: since $m$ is even, $s_A \bmod 2$ flips and cancels the order flip, preserving $(\Delta, \eta)$. A disjoint reversal preserves the bond trivially. On a fixed internal-bond fibre, compress $(A, B)$ into one superletter of colour $s := s_A$: this is a bijection onto all $(n-1)$-decks on the compressed alphabet, because $s$ and $\Delta$ recover $s_B = s + \Delta \pmod m$, while $s \bmod 2$ and $\eta$ uniquely recover whether $A$ or $B$ comes first. Deleting the unique cut length $k$ between the pair and shortening larger lengths by $1$ matches every move of the compressed $(n-1)$-deck with identical direction $\pm 1$, intertwining the actions. On a bottom-bond fibre, erase the bottom letter and omit length $n$.

Every deck belongs to $n$ bonds (one per slot $1, \dots, n$), and every directed move $(x, k, \pm)$ is preserved by the exact $n - 1$ bonds not cut at position $k$. Counting only these specified incidences (without assuming any converse), if $f$ has zero mean on every bond fibre, summing the Poincaré inequalities across all bond fibres gives
\[
 (n - 1)\langle f, L_{m,n} f\rangle \ge n\, g_{m,n-1} \|f\|^2. \tag{1}
\]
Each vertex norm is counted $n$ times and each directed move difference $n - 1$ times (extending the signed-bond counting principle of [5, §2] to all even $m$ via the difference and parity bit).

We apply (1) through the following amplification lemma: if $h_n > 0$ for all $n \ge 2$ and $h_n \ge \min\bigl(a_n, \frac{n}{n-1} h_{n-1}\bigr)$ for all $n \ge 3$ with $\liminf_{n \to \infty} a_n \ge 1$, then $\liminf_{n \to \infty} h_n \ge 1$. Indeed, for any $0 < t < 1$, pick $N$ so that $a_n \ge t$ for all $n > N$; induction gives $h_n \ge \min(t, n h_N / N)$ for all $n \ge N$, which equals $t$ for all sufficiently large $n$.

Decompose functions into label-colour Fourier sectors
\[
 f(\pi, s) = u(\pi) \exp\!\left(\frac{2\pi i}{m} \sum_A r_A s_A\right), \qquad r_A \in \mathbb{Z}/m\mathbb{Z}.
\]
Since shifting each label's colour commutes with every prefix reversal, $L_{m,n}$ preserves each sector. Averaging the $\pm 1$ moves multiplies the amplitude transfer of length $k$ by $c_{\pi, k} = \cos\!\left(\frac{2\pi}{m} \sum_{j \le k} r_{\pi_j}\right)$, which is invariant under the permutation reversal $R_k$. Up to the common factor $m^n$, the sector quadratic form is
\[
 \sum_{\pi \in S_n} \sum_{k=1}^n \Bigl(|u(\pi)|^2 - c_{\pi, k} \operatorname{Re}\bigl(\overline{u(\pi)} u(R_k \pi)\bigr)\Bigr). \tag{2}
\]
Because every bond indicator depends on the colours of at most two labels, character orthogonality forces every sector with three or more nonzero charges $r_A$ to have zero mean on every bond fibre, hence to satisfy (1).

## 4. The Parity Sectors ($m = 2$ and $\{0, m/2\}$ Charges)

We first treat $m = 2$ (and simultaneously all sectors of an arbitrary even $m$ whose charges lie in $\{0, m/2\}$, whose matrices (2) coincide entrywise with those of $m = 2$), following the signed identities of [5, §2]. Put $b_n = b_n(-1)$.

- *One charged label $x$* (top-indexed position $p$): functions of $p$ alone form an invariant subspace with Laplacian $B_n(-1)$ (after reversing the index to bottom-indexed $n+1-p$). For any neutral label $y \ne x$ at top-indexed position $q$, set $l = \min(p, q)$, $d = |p - q|$, $e = \operatorname{sgn}(p - q)$, and define $(T_y z)(p, q) = -z_{n+1-l} + e z_d$. Let $S$ denote the signed adjacency operator on permutations in this sector and $J = n I - B_n(-1)$ on bottom-indexed vectors, so $(J z)_j = (n - j) z_j - \sum_{a=n+1-j}^n z_a$. Splitting prefix lengths into $k < l$, $l \le k < l + d$, and $k \ge l + d$ gives
  \[
   (S T_y z)(p, q) = (l - 1)(-z_{n+1-l} + e z_d) + \sum_{u=1}^d e(-z_{n+1-u} + e z_{l+d-u}) + \sum_{w=1}^{n+1-l-d} (z_{n+1-w} + e z_d) = (T_y J z)(p, q),
  \]
  since the unsigned partial sums combine to $\sum_{a=l}^n z_a$. Thus $L T_y = T_y B_n(-1)$, so $\operatorname{im}(T_y)$ is spanned by eigenvectors of $L$ with eigenvalues $\ge b_n$. Projecting any bottom-bond indicator onto this sector gives $0$ or a multiple of $\mathbf{1}_{p=n}$; projecting an internal-bond indicator gives $0$ unless $x$ is one of its two labels, in which case the parity bit assigns opposite signs to the two adjacent orders, yielding a scalar multiple of $e \mathbf{1}_{d=1} = T_y \mathbf{e}_1$ (as $l < n$).
- *Two charged labels*: a bottom bond projects to $0$, and an internal bond projects nonzero only when it binds the two charged labels, giving a multiple of $F = \mathbf{1}_{d=1}$ (the colour difference fixes the product of their signs). Set $G = \mathbf{1}_{l=1}$. Direct inspection of the $n - d$ noncrossing lengths (preserving $d$), the $d$ crossing lengths (mapping $(l, l+d) \mapsto (u, l+d)$ for $1 \le u \le d$ with minus sign, hitting distance $1$ once iff $l = 1$), and the unique crossing and containing lengths mapping first position to $1$ with opposite signs gives
  \[
   L F = F + G, \qquad L G = n G.
  \]
  Hence the invariant span $\operatorname{span}(F, G)$ has spectrum contained in $\{1, n\}$ (including $n = 2$, where $F = G = \mathbf{1}$ is one-dimensional with eigenvalue $2$).

Therefore, in $m = 2$, any mean-zero eigenvector in a fixed Fourier sector with eigenvalue $< \min(1, b_n)$ is orthogonal to every bond indicator (by the above spans for $1$ or $2$ charges, character orthogonality for $\ge 3$ charges, and the uncoloured bound for $0$ charges). Applying (1) yields $g_{2,n} \ge \min\bigl(1, b_n, \frac{n}{n-1} g_{2,n-1}\bigr)$ for all $n \ge 3$. Lemma 1 and the amplification lemma give $\lim_{n \to \infty} g_{2,n} = 1$. For any even $m > 2$, every sector supported on $\{0, m/2\}$ (with mean-zero restriction in the trivial sector) has the exact same matrix as in $m = 2$ and hence lower bound $g_{2,n}$.

## 5. Opposite-Pair Localization Lemma

For $n \ge 2$ and a fixed parameter $0 \le c < 1$, consider the symmetric operator on unordered pairs of distinct top-indexed positions $v = (a, a+d)$ ($1 \le d < n$, $1 \le a \le n - d$) given by summing $I - R_k$ over noncrossing lengths ($k < a$ or $k \ge a + d$) and $I - c R_k$ over crossing lengths ($a \le k < a + d$). Each crossing set is invariant under $R_k$. Denote its quadratic form by $E(x)$ and its least eigenvalue by $p_n(c)$.

**Lemma 2.** *For every fixed $0 \le c < 1$, $\liminf_{n \to \infty} p_n(c) \ge 1$.*

*Proof.* Write $X$ for the symmetric crossing adjacency matrix (counting loops/multiplicities, so row $v = (a, a+d)$ has total weight $d_v = d$). Decomposing each crossing term into $c$ times its squared-difference form plus the diagonal potential $1 - c$ gives
\[
 E(x) = E_{\mathrm{noncross}}(x) + \frac{c}{2} \sum_{v, w} X_{vw} |x_v - x_w|^2 + (1 - c) \sum_{a, d} d |x_{a, d}|^2 \ge (1 - c) \sum_{a, d} d |x_{a, d}|^2. \tag{3}
\]
To prove $\liminf_n p_n(c) \ge 1$, it suffices to consider a subsequence of unit-norm minimizers $x$ with $E(x) \le 1$; replacing entries by $|x_v|$ does not increase $E(x)$, so we assume $x \ge 0$.

Fix $v = (a, a+d)$. The containing reversals $k = a+d, \dots, n$ preserve the distance $d$ and map $v$ bijectively onto the $h = n + 1 - a - d \ge 1$ distinct vertices $(j, j+d)$ ($1 \le j \le h$). Since the noncrossing squared-difference form sums $\frac{1}{2}|x_u - x_w|^2$ over directed moves, the outgoing sum from row $v$ satisfies $\sum_{j=1}^h |x_{a,d} - x_{j,d}|^2 \le 2 E(x)$. Applying $x_{a,d}^2 \le 2(x_{a,d} - x_{j,d})^2 + 2 x_{j,d}^2$ and summing over $1 \le j \le h$ (using $\sum_{j=1}^h x_{j,d}^2 \le \|x\|^2 = 1$) yields
\[
 x_{a,d}^2 \le \frac{4 E(x) + 2}{n + 1 - a - d}. \tag{4}
\]
In particular, for any fixed $J, K$, the total mass on the finite rectangle $\{a \le J, d \le K\}$ tends to $0$ as $n \to \infty$.

Fix an integer $K \ge 1$ and put $U = \{d \le K\}$, $V = U^c = \{d > K\}$. Consider the row-restricted crossing matrix $M = X_{U, *}$. Each row $v = (a, a+d) \in U$ has $d \le K$ crossing moves $k = a, \dots, a+d-1$, sending $v$ to $(u, a+d)$ ($u = k + 1 - a \in \{1, \dots, d\}$) whose new distances $a + d - u$ are pairwise distinct and sweep $\{a, a+1, \dots, a+d-1\}$. Thus every row sum of $M$ is at most $K$. For any column index $w$, by symmetry of $X$ the column sum of $M$ at $w$ equals the number of crossing moves *from* $w$ whose destination has distance $d' \le K$; since the crossing moves from $w$ likewise produce pairwise distinct destination distances, at most $K$ of them can fall in $\{1, \dots, K\}$, so every column sum of $M$ is also at most $K$. By Cauchy–Schwarz (Schur test), $\|M\|_{\mathrm{op}} \le K$.

Let $S_U = \sum_{v \in U, w} X_{vw} x_v x_w$. Fix any integer $J > K$ and split $U = U_{\le J} \sqcup U_{> J}$ according to $a \le J$ vs. $a > J$. By (4), $\|x|_{U_{\le J}}\|_2 \to 0$ as $n \to \infty$, so its contribution to $S_U$ is at most $K \|x|_{U_{\le J}}\|_2 \|x\|_2 \to 0$. Every vertex in $U_{> J}$ has $a > J$, so all its crossing destinations have distance $d' \ge a > J$; by (3), the $\ell_2$-norm of $x$ on $\{d' > J\}$ is at most $1/\sqrt{(1-c)J}$. Hence
\[
 0 \le \limsup_{n \to \infty} S_U \le \frac{K}{\sqrt{(1-c) J}}.
\]
Letting $J \to \infty$ at fixed $K$ yields $S_U \to 0$ as $n \to \infty$.

Finally, discard $E_{\mathrm{noncross}}(x) \ge 0$ and write $T_{AB} = \sum_{v \in A, w \in B} X_{vw} x_v x_w$. Because $X$ is symmetric and $2 x_v x_w \le x_v^2 + x_w^2$, we have $\sum_{v \in V} d_v x_v^2 - c T_{VV} \ge (1 - c)\sum_{v \in V} d_v x_v^2 \ge 0$, while $T_{UU} + 2 T_{UV} \le 2(T_{UU} + T_{UV}) = 2 S_U$. Therefore
\[
 E(x) \ge \sum_{v \in U} d_v x_v^2 - c(T_{UU} + 2 T_{UV}) \ge \sum_{v \in U} x_v^2 - 2 c S_U = 1 - \sum_{v \in V} x_v^2 - 2 c S_U.
\]
By (3), $\sum_{v \in V} x_v^2 \le \frac{1}{(1-c)(K+1)}$ since $E(x) \le 1$ and $d_v \ge K+1$ on $V$. Taking $\liminf_{n \to \infty}$ gives $\liminf_n p_n(c) \ge 1 - \frac{1}{(1-c)(K+1)}$; letting $K \to \infty$ completes the proof. $\square$

## 6. Completion of the Proof

Fix an even integer $m > 2$. Call a residue $t \in \mathbb{Z}/m\mathbb{Z}$ *active* if $t \notin H_0 := \{0, m/2\}$, equivalently $|\cos(2\pi t/m)| < 1$, and set $\rho = \max_{t \text{ active}} |\cos(2\pi t/m)| < 1$. Consider any Fourier sector with at most two nonzero charges and at least one active charge (adapting the fibre-norm comparison of [5, §§3–5] to general $c \le \rho$, where our Lemma 2 replaces special small-modulus star estimates):

1. *Case 1 (single active charge, active plus $m/2$, or two active charges $r, s$ with $r + s \notin H_0$).* Pick an active mark $A$. Every prefix containing $A$ has charge sum outside $H_0$, hence $|c_{\pi, k}| \le \rho$, whereas prefixes avoiding $A$ satisfy $|c_{\pi, k}| \le 1$. Partition $S_n$ into position fibres $V_r$ according to the bottom-indexed position $r$ of $A$, and put $y_r = \|u|_{V_r}\|_2$. Since each $R_k$ maps $V_r$ bijectively onto its target fibre $V_{r'}$, Cauchy–Schwarz yields
   \[
    \sum_{\pi \in V_r} |c_{\pi, k}|\, |u(\pi)|\, |u(R_k \pi)| \le C_{r, k} y_r y_{r'}
   \]
   with $C_{r, k} = \rho$ when $k$ touches $A$ and $1$ otherwise, while diagonal norms are preserved. Thus the sector Rayleigh quotient is bounded below by $b_n(\rho)$.
2. *Case 2 (two active charges $r, s$ with $r + s \in H_0$, including $r = s$ when $2r \equiv m/2 \pmod m$).* Every prefix touching exactly one of the two distinct physical marks satisfies $|c_{\pi, k}| \le \rho$, while prefixes touching both (multiplier $\pm 1$) or neither (multiplier $+1$) satisfy $|c_{\pi, k}| \le 1$. Grouping permutations by the *unordered* pair of marked positions $(a, a+d)$ and applying the same fibre-bijection Cauchy–Schwarz inequality bounds the sector Rayleigh quotient below by $p_n(\rho)$ (note that absolute values require no label-swap symmetry between $r$ and $s$).

Combining Section 4 (parity sectors bounded by $g_{2,n}$), Cases 1–2 above, and Section 3 (sectors with $\ge 3$ nonzero charges satisfying (1)) proves that for every even $m > 2$ and every $n \ge 3$,
\[
 g_{m,n} \ge \min\!\left\{g_{2,n},\; b_n(\rho),\; p_n(\rho),\; \frac{n}{n - 1}\, g_{m,n-1}\right\}.
\]
Since $g_{2,n} \to 1$, $b_n(\rho) \to 1$ (Lemma 1), and $\liminf_n p_n(\rho) \ge 1$ (Lemma 2), the amplification lemma of Section 3 gives $\liminf_{n \to \infty} g_{m,n} \ge 1$. Together with the one-letter upper bound $g_{m,n} < 1$, this proves $\lim_{n \to \infty} g_{m,n} = 1$ for every even $m \ge 2$.

Finally, for any odd integer $m \ge 3$, reducing all $n$ letter colours modulo $m$ defines a $2^n$-to-$1$ covering map from $2m$-coloured decks to $m$-coloured decks that intertwines both $R_k^+$ and $R_k^-$ for every $1 \le k \le n$. Pulling back functions multiplies both $\langle f, L_{m,n} f\rangle$ and $\|f\|^2$ by $2^n$ and preserves orthogonality to constants, giving $g_{m,n} \ge g_{2m,n}$. Because $g_{2m,n} \to 1$ and $g_{m,n} < 1$, we conclude $\lim_{n \to \infty} g_{m,n} = 1$ for every odd $m \ge 3$ as well. $\square$

## References

1. S. A. Blanco and C. Buehrle, *Some integer values in the spectra of burnt pancake graphs*, Linear Algebra Appl. **703** (2024), 163–172 ([DOI: 10.1016/j.laa.2024.09.003](https://doi.org/10.1016/j.laa.2024.09.003); [arXiv:2408.05349v3](https://arxiv.org/abs/2408.05349v3)), Conjecture 9(i)–(ii).
2. S. A. Blanco and C. Buehrle, *On the spectra of prefix-reversal graphs*, Linear Algebra Appl. **726** (2025), 71–90 ([DOI: 10.1016/j.laa.2025.07.015](https://doi.org/10.1016/j.laa.2025.07.015); [arXiv:2506.08345v1](https://arxiv.org/abs/2506.08345v1)), Conjecture 6.2.
3. G. Greaves and H. Zhu, *A note on some spectral properties of generalised pancake graphs*, Discrete Math. **349** (2026), 115102 ([DOI: 10.1016/j.disc.2026.115102](https://doi.org/10.1016/j.disc.2026.115102); [arXiv:2509.09425v2](https://arxiv.org/abs/2509.09425v2)), Section 2.3, Conjectures 1–2, Lemma 2.5, and Footnote 3.
4. S. A. Blanco, *On the Laplacian spectral gap of generalized pancake graphs*, [arXiv:2608.15398v2](https://arxiv.org/abs/2608.15398v2) (2026), Theorem 1.1, Remark 4.4, and Section 5 (recording Qiyuan (Alex) Gu's counterexample $(m,n)=(6,2)$).
5. J. Nistal, *Exactly when the full generalized pancake gap equals the color-position gap* (2026), [PROOF.md at commit aa2f3fa](https://github.com/n1stal/conjecture-lab/blob/aa2f3fa455a9ba206861f2ddacb3fbac14c60e59/PalomarPackages/BlancoPancakeGap/PROOF.md) and [project summary](https://conjectures.nist.al/results/blanco-pancake-spectral-gap-classification/).
6. J. Nistal, *Scalar block and natural-block estimates* (2026), [SCALAR_PROOF.md at commit aa2f3fa](https://github.com/n1stal/conjecture-lab/blob/aa2f3fa455a9ba206861f2ddacb3fbac14c60e59/PalomarPackages/BlancoPancakeGap/SCALAR_PROOF.md).
7. F. Cesi, *Cayley graphs on the symmetric group generated by initial reversals have unit spectral gap*, Electron. J. Combin. **16** (2009), N29 ([DOI: 10.37236/267](https://doi.org/10.37236/267); [arXiv:0904.1800v2](https://arxiv.org/abs/0904.1800v2)).
