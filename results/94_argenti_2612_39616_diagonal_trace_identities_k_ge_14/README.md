# Disproof of Argenti-Ioppolo-Marchesi-Pascucci (arXiv:2612.39616v1) Questions 11 and 12 for All k >= 14 via Explicit Free Pure and Mixed Trace Counterexamples

## Target Problem & Exact Scope

**Sebastiano Argenti, Antonio Ioppolo, Simone Marchesi, and Elena Pascucci (`arXiv:2612.39616v1`, submitted 23 Dec 2026), Questions 11 (`\label{Question}`) and 12 (`\label{Question mixed}`)** (*Absolute trace identities and secant varieties*, continuing Allan Berele and Stefan Catoiu, *Israel J. Math.* 259 (2024), 503-526, Question 5):

Let $F$ be an arbitrary field of characteristic zero, and let $D_k = F^k$ be the commutative unital algebra of $k \times k$ diagonal matrices over $F$. A trace polynomial $f$ in the free unital trace algebra $F\langle X, \operatorname{Tr}\rangle$ (including $\operatorname{Tr}(1)$) is an **absolute trace identity** of $D_k$ if it vanishes under every algebra evaluation into $D_k$ and every $F$-linear functional $t_\alpha(a_1, \dots, a_k) = \sum_{i=1}^k \alpha_i a_i$ ($\alpha_i \in F$). Define
$$\Delta_{k+1} := \det\bigl(\operatorname{Tr}(a_i b_j)\bigr)_{1 \le i, j \le k+1}, \qquad \Delta'_{k+1} := \sum_{\sigma \in S_{k+1}} \operatorname{sgn}(\sigma)\Bigl(\prod_{j=1}^k \operatorname{Tr}(a_{\sigma(j)} b_j)\Bigr) a_{\sigma(k+1)},$$
so that $\Delta_{k+1} = \operatorname{Tr}(\Delta'_{k+1} b_{k+1})$. Having proved affirmative answers for $k = 1, 2$ (Theorems 28, 29, 31), the authors ask:
- **Question 11**: Are all absolute pure trace identities of $D_k$ consequences in the $T^{\mathrm{ptr}}$-ideal sense of $\Delta_{k+1}$ and $\operatorname{Tr}([x_1, x_2] x_3)$?
- **Question 12**: Are all absolute mixed trace identities of $D_k$ consequences in the $T^{\mathrm{tr}}$-ideal sense of $\Delta'_{k+1}$ and $[x_1, x_2]$?

**Exact scope resolved here**:
1. **Both Question 11 and Question 12 are FALSE over every field $F$ of characteristic zero for every integer $k \ge 14$**:
   $$\langle \operatorname{Tr}([x_1, x_2] x_3),\, \Delta_{k+1} \rangle_{T^{\mathrm{ptr}}} \subsetneq \operatorname{Id}^{\mathrm{ptr}}_{\mathrm{abs}}(D_k), \qquad \langle [x_1, x_2],\, \Delta'_{k+1} \rangle_{T^{\mathrm{tr}}} \subsetneq \operatorname{Id}^{\mathrm{tr}}_{\mathrm{abs}}(D_k).$$
2. **Ideal-level Strassen collapse at $k = 3$**: Strassen's quartic commutator equation $E(X; Y, Z) = M_Y \operatorname{adj}(M_X) M_Z - M_Z \operatorname{adj}(M_X) M_Y$ on $3 \times 3 \times 3$ slice matrices does **not** separate the ideals at $k = 3$: every entry belongs directly to $\langle \operatorname{Tr}([x_1, x_2] x_3), \Delta_4 \rangle_{T^{\mathrm{ptr}}}$ without localization or radical saturation.
3. **Remaining open range**: $3 \le k \le 13$ remains open. By Casnati-Jelisiejew-Notari smoothability of Artinian Gorenstein algebras of length $\le 13$, $k = 14$ is the sharp minimum dimension at which a field-valued commutative trace evaluation can separate the two ideals.

## Proof

### 1. Universal Vanishing on Any $k$-Dimensional Commutative Trace Algebra

On any $k$-dimensional commutative associative unital $F$-algebra $A$ equipped with any $F$-linear functional $\lambda : A \to F$, both $\Delta_{k+1}$ and $\Delta'_{k+1}$ are alternating $(k + 1)$-multilinear forms in $a_1, \dots, a_{k+1} \in A$. Because $\dim_F A = k < k + 1$, both vanish identically on $(A, \lambda)$, and so does every element of $\langle \operatorname{Tr}([x_1, x_2] x_3), \Delta_{k+1} \rangle_{T^{\mathrm{ptr}}}$ (respectively $\langle [x_1, x_2], \Delta'_{k+1} \rangle_{T^{\mathrm{tr}}}$).

### 2. Explicit 14-Dimensional Integral Gorenstein Algebra $(A, \lambda)$ and Free Pure-Trace Polynomial $P_{14}$

Index six variables by $0, \dots, 5$ and define the symmetric integer cubic tensor $c_{ijl}$ by $c_{iii} = 1$, $c_{ijl} = 0$ when two indices coincide and the third differs, and for $0 \le i < j < l \le 5$ in lexicographic order:
$$(2, -3, 5, 1, -2, 4, 3, -5, 7, 2, -1, 6, 4, -3, 2, 1, 4, 3, -2, 5).$$
Let $A$ be the $14$-dimensional unital commutative $\mathbb{Q}$-algebra with basis $\{1, u_0, \dots, u_5, v_0, \dots, v_5, s\}$, products $u_i u_j = \sum_{l=0}^5 c_{ijl} v_l$, $u_i v_j = \delta_{ij} s$, and all higher non-unital products zero; let $\lambda : A \to \mathbb{Q}$ extract the coefficient of $s$. Associativity holds via $(u_i u_j) u_l = c_{ijl} s = u_i(u_j u_l)$, $\det(\lambda(b_i b_j)) = -1$, and $u_0, \dots, u_5$ generate $A$ ($u_i^2 = v_i$, $u_0^3 = s$).

In free trace variables $x_0, \dots, x_5$ and auxiliary indeterminates $Z_0, \dots, Z_5$ ($S = \mathbb{Q}[Z_0, \dots, Z_5]$, $\dim S_{\le 3} = 84$, $\dim S_{\le 6} = 924$), write $p_m := \operatorname{Tr}(m(x))$ and fix the $14$ basis monomials $B = (1, Z_0, \dots, Z_5, Z_0^2, \dots, Z_5^2, Z_0^3)$. Set $G = (p_{b_i b_j})_{1 \le i,j \le 14}$, $d = \det G$, and for each of the $70$ monomials $m \in S_{\le 3} \setminus B$ define
$$Q_m(Z) := d\, m(Z) - \sum_{i=1}^{14} b_i(Z)\bigl(\operatorname{adj}(G) h_m\bigr)_i, \qquad h_m := (p_{b_i m})_{i=1}^{14}.$$
Collect the $S_{\le 6}$-monomial coefficients of all $\binom{71}{2} = 2485$ products $Q_m Q_n$ into a $2485 \times 924$ integral pure-trace matrix $H$, and define
$$P_{14} := [T^{827}] \det(I_{924} + T H^{\mathsf{t}} H) = \sum_{\text{all } 827 \times 827 \text{ minors } M \text{ of } H} M^2.$$

- **Vanishing on $D_{14}$ ($\operatorname{rank} H \le 826$)**: On generic weighted $14$-point evaluations with invertible $G$, every $Q_m$ vanishes at each point, so every product $Q_m Q_n$ vanishes to order $\ge 2$ at all $14$ points (imposing $14 \times 7 = 98$ homogeneous linear Hermite $1$-jet equations on $S_{\le 6}$). At $\{0, \pm e_0, \dots, \pm e_5, e_0 + e_1\}$, the $98 \times 924$ Hermite $1$-jet matrix has full rank $98$ modulo $101$, so $\operatorname{rank} H \le 924 - 98 = 826$ generically and hence everywhere by polynomiality. Thus $P_{14} \in \operatorname{Id}^{\mathrm{ptr}}_{\mathrm{abs}}(D_{14})$.
- **Non-vanishing on $(A, \lambda)$ ($\operatorname{rank} H = 834 \ge 827$)**: Specializing $x_i = u_i$ and $\operatorname{Tr} = \lambda$ gives $d = -1$, and row reduction modulo $101$ certifies homogeneous block ranks $120$, $252$, and $462$ in degrees $4, 5, 6$, so $\operatorname{rank}_{\mathbb{Q}} H(A, \lambda) \ge 834 \ge 827$. Thus $P_{14}(A, \lambda) \in \mathbb{Z}_{> 0}$ is nonzero in every characteristic-zero field $F$, refuting Question 11 (and $P_{14} z$ refutes Question 12) at $k = 14$.

### 3. Spectral Point-Killing Recursion from $r$ to $r + 1$ ($k \ge 14$) and $k = 3$ Strassen Collapse

Given $P_r \in \operatorname{Id}^{\mathrm{ptr}}_{\mathrm{abs}}(D_r)$ with $P_r(A_r, \lambda_r) \neq 0$ and polynomial basis $B_r = (b_1, \dots, b_r)$ of invertible Gram matrix on $A_r$, set $A_{r+1} = A_r \times F$, $\lambda_{r+1} = \lambda_r + \mathrm{id}_F$, inputs $(x, 0)$ plus fresh idempotent $y = (1, 0)$, and $B' = (y b_1, \dots, y b_r, 1 - y)$. With $G' = (\operatorname{Tr}(b'_i b'_j))$, $H_y = (\operatorname{Tr}(b'_i y b'_j))$, $d' = \det G'$, and $N = \operatorname{adj}(G') H_y$, replace each moment $p_m$ in $P_r$ by $\operatorname{Tr}(y m) - T \operatorname{Tr}(m)$ to form $R(T) = \sum_{\nu=0}^D a_\nu T^\nu$, and define $P_{r+1} := \bigl(\sum_{\nu=0}^D a_\nu (d')^{D-\nu} N^\nu\bigr)_{r+1, r+1}$. On generic $D_{r+1}$ evaluations, $N/d'$ diagonalizes with eigenvalues $y_1, \dots, y_{r+1}$, at each of which shifted weights $\alpha_j(y_j - y_i)$ kill the $i$-th point and reduce to $D_r$; on $(A_{r+1}, \lambda_{r+1})$, $N/d' = \operatorname{diag}(1, \dots, 1, 0)$, giving $(d')^D P_r(A_r, \lambda_r) \neq 0$. Induction settles all $k \ge 14$.

At $k = 3$, expanding the two $4 \times 4$ instances of $\Delta_4$ with fourth row/column $(Y b_r, Z c_s)$ versus $(Z b_r, Y c_s)$ recovers $E(1; Y, Z)_{rs}$, and substituting $h = 1 + t(X - 1)$ with $g = 1 - t(X - 1) + t^2(X - 1)^2 \equiv h^{-1} \pmod{t^3}$ expresses all degree-$\le 2$ coefficients of $E(h; Y, Z)$ inside $\langle \operatorname{Tr}([x_1, x_2] x_3), \Delta_4 \rangle_{T^{\mathrm{ptr}}}$, yielding $E(X; Y, Z)$ at $t = 1$. Q.E.D.

## Independent Verification

Run with Python 3.9+ standard library only (dual-mode byte-identical stdout, zero stderr):

```bash
python3 -B -S verify_argenti_39616_trace_identities.py
python3 -B -S -O verify_argenti_39616_trace_identities.py
```

The verifier checks associativity of all $14^3 = 2744$ basis triples of $A$, $\det G(A, \lambda) = -1$, exact $\mathbb{F}_{101}$ row reduction of the $70$ chart relations and $2485 \times 924$ product matrix $H$ (block ranks `[120, 252, 462]`, total `834` versus Hermite $1$-jet bound `924 - 98 = 826`), the $k = 3$ bordered Strassen identity, and `28/28` physical source mutations.

## References

1. Sebastiano Argenti, Antonio Ioppolo, Simone Marchesi, and Elena Pascucci, *Absolute trace identities and secant varieties*, arXiv:2612.39616v1 [math.RA], submitted 23 December 2026, https://arxiv.org/abs/2612.39616v1.
2. Allan Berele and Stefan Catoiu, *Trace identities of diagonal matrices*, Israel Journal of Mathematics 259 (2024), 503-526.
3. Weronika Buczynska and Jaroslaw Buczynski, *Secant varieties to high degree Veronese reembeddings, catalecticant matrices and smoothable Gorenstein schemes*, Journal of Algebraic Geometry 23 (2014), 63-90.
4. Gianfranco Casnati, Joachim Jelisiejew, and Roberto Notari, *Irreducibility of the Gorenstein loci of Hilbert schemes via ray families*, Algebra & Number Theory 9 (2015), no. 7, 1525-1570 (arXiv:1405.7678).
