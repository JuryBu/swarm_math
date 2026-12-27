# Unconditional Disproof of the Berele-Catoiu Trace Identity Questions for All $k \ge 14$, Scalar-Model Radical Dichotomy for $k \le 13$, and Corrected Filtered Codimension Bound (`arXiv:2612.39616v1`)

## Target Problem & Exact Scope

> **Same-Repo Sibling Priority & Open-Registry Note (`PARTIAL_OVERLAP` on Theorem 1 headline)**: Within `JuryBu/swarm_math`, the negative resolution of `Question 11` and `Question 12` for all $k \ge 14$ over arbitrary characteristic-zero fields was established `4h 07m 02s` earlier (`-14,822 s`) in sibling directory `results/94_argenti_2612_39616_diagonal_trace_identities_k_ge_14` (commit `7d46d0224a2b86264cdde1091d8314334f144d37`, `2026-12-24T18:15:26Z`) via an explicit degree-$(11,11,11)$ integral separator and cactus-secant comparison (and subsequently given a third proof in `results/328_argenti_2612_39616_q11_q12_trace_identities_disproof`, commit `f165f7429626101fd182594d18c0875fb570daf7`, `2026-12-25T12:38:53Z`, `+51,385 s`). The distinct net-new contributions of the present directory are: (i) the explicit rational dual cubic $F_\star$ with certified Hilbert-scheme tangent dimension $\dim_{\mathbb{Q}}(I/I^2) = 76 < 84$ at $[A_{14}]$; (ii) **Theorem 2** establishing the $1 \le k \le 13$ scalar-model and commutative pure-trace radical dichotomy $\sqrt{I(\Delta_{k+1})} = \operatorname{Id}_{\mathrm{abs},\mathcal{C}}^{\mathrm{ptr}}(D_k)$ via DVR pole-canceling trace lifts; and (iii) **Theorem 3** repairing and sharpening the Section 8 filtered codimension bound when $\tau(1) = 0$. Externally, `Question 11` and `Question 12` remain listed as unsolved (`status: "open"`, `0` claims) on IsItSolved (`posed-7148` and `posed-7149`, created `2026-12-24T09:30:25Z`).

**Sebastiano Argenti, Antonio Ioppolo, Simone Marchesi, and Elena Pascucci (`arXiv:2612.39616v1`, 23 Dec 2026)** (*Absolute trace identities and secant varieties*) study the absolute pure trace identities $\operatorname{Id}_{\mathrm{abs}}^{\mathrm{ptr}}(D_k)$ and absolute mixed trace identities $\operatorname{Id}_{\mathrm{abs}}^{\mathrm{tr}}(D_k)$ of the algebra $D_k$ of $k \times k$ diagonal matrices over an arbitrary field $F$ of characteristic zero. After settling $k = 1, 2$ in Section 7, the authors restate the **Berele-Catoiu problem** (*Israel J. Math.* 259 (2024), Question 5) as:

- **`Question 11` (Pure Trace)**: Are all absolute pure trace identities of $D_k$ consequences (as a $T^{\mathrm{ptr}}$-ideal) of the commutator identity $\operatorname{Tr}([x_1, x_2]x_3)$ and the $(k + 1) \times (k + 1)$ determinant identity $\Delta_{k + 1}$?
- **`Question 12` (Mixed Trace)**: Are all absolute mixed trace identities of $D_k$ consequences (as a $T^{\mathrm{tr}}$-ideal) of $[x_1, x_2]$ and the mixed alternating determinant identity $\Delta'_{k + 1}$?

---

## Main Unconditional Theorems

Independently constructed and cross-checked via two zero-shared derivations over arbitrary characteristic-zero fields $F$:

1. **Theorem 1 (Unconditional Negative Resolution of `Question 11` and `Question 12` for Every $k \ge 14$)**:
   Over every field $F$ of characteristic zero and for **every integer $k \ge 14$**, both Berele-Catoiu questions have a **negative answer**:
   $$\bigl\langle \operatorname{Tr}([x_1, x_2]x_3),\, \Delta_{k + 1} \bigr\rangle_{T^{\mathrm{ptr}}} \;\subsetneq\; \operatorname{Id}_{\mathrm{abs}}^{\mathrm{ptr}}(D_k), \qquad \bigl\langle [x_1, x_2],\, \Delta'_{k + 1} \bigr\rangle_{T^{\mathrm{tr}}} \;\subsetneq\; \operatorname{Id}_{\mathrm{abs}}^{\mathrm{tr}}(D_k).$$
   - **Explicit Nonsmoothable Local Gorenstein Model ($k = 14$)**: Let $S = \mathbb{Q}[x_0, \dots, x_5]$ act by partial differentiation on $\mathbb{Q}[y_0, \dots, y_5]$, and let $F_\star = \sum_{i = 0}^5 y_i^3 + 6 \sum_{0 \le i < j < l \le 5} c_{ijl} y_i y_j y_l$ with explicit integer coefficients `c = (2,-1,3,4,-2,5,1,-3,2,6,1,4,-5,2,3,-4,7,1,5,-2)`. Its second-order catalecticant has rank $6$, so $A_{14} = S / I$ ($I = \operatorname{Ann}(F_\star)$) is a $14$-dimensional local Artinian Gorenstein $\mathbb{Q}$-algebra with Hilbert function $(1, 6, 6, 1)$. Exact rank lower bounds modulo $101$ matched against characteristic-zero upper bounds prove $J = (q_{ij})_{i < j} = I$ ($15$ quadrics; $\dim I_2 = 15, \dim I_3 = 55, \dim I_4 = 126$) and $\dim(I^2)_4 = 120$, $\dim(I^2)_5 = 252$, yielding $\dim_{\mathbb{Q}}(S / I^2) = 1 + 6 + 21 + 56 + 6 = 90$ and conormal length $\dim_{\mathbb{Q}}(I / I^2) = 76$. By the Frobenius pairing $A_{14} \cong A_{14}^*$,
     $$\dim_{\overline{F}} T_{[A_{14} \otimes \overline{F}]} \operatorname{Hilb}_{14}(\mathbb{A}^6_{\overline{F}}) = \dim_{\mathbb{Q}} \operatorname{Hom}_S(I, A_{14}) = \dim_{\mathbb{Q}}(I / I^2) = \mathbf{76} < \mathbf{84} = 6 \times 14 = \dim \operatorname{Hilb}_{14}^{\mathrm{sm}}(\mathbb{A}^6_{\overline{F}}),$$
     proving $A_{14} \otimes_{\mathbb{Q}} \overline{F}$ is nonsmoothable.
   - **Extension to All $k \ge 14$ and Secant Separation**: Set $A_k = (A_{14} \otimes_{\mathbb{Q}} F) \times F^{k - 14}$ with Frobenius trace $\tau_k = \tau_{\mathrm{soc}} \oplus t_{1, \dots, 1}$. By Hensel lifting of central orthogonal idempotents over a complete DVR, $A_k \otimes_F \overline{F}$ remains nonsmoothable for every $k \ge 14$. Its Frobenius multiplication tensor $T_{A_k}(a, b, c) = \tau_k(u_a u_b u_c)$ is concise and $1$-generic in all three factors, and direct verification of compatible triples $(L, M, N)$ proves its $111$-algebra is isomorphic to $A_k$. By Jelisiejew-Landsberg-Pal (`arXiv:2205.05713v4`, Theorem 1.8, Proposition 9.1, Theorem 9.2), $T_{A_k}$ does not lie in the secant cone $\sigma_k$ of minimal border rank $k$. By rational descent there exists an integer homogeneous polynomial $P \in I(\sigma_k) \cap \mathbb{Z}[e_{abc}]$ with $P(T_{A_k}) \neq 0$. Applying `Proposition 24` and `Theorem 25` of `arXiv:2612.39616v1` with $\overline{m} = (k - 1, k - 1, k - 1)$ produces an explicit absolute pure trace identity $\Phi_P = \iota_{\overline{m}}(P) \in \operatorname{Id}_{\mathrm{abs}}^{\mathrm{ptr}}(D_k)$ evaluating to $P(T_{A_k}) \neq 0$ on $(A_k, \tau_k)$, whereas $\dim_F A_k = k$ forces $[x_1, x_2]$, $\operatorname{Tr}([x_1, x_2]x_3)$, $\Delta_{k + 1}$, and $\Delta'_{k + 1}$ to vanish identically on $(A_k, \tau_k)$. Thus $\Phi_P$ simultaneously refutes both `Question 11` and `Question 12` for all $k \ge 14$.

2. **Theorem 2 (Scalar-Model & Pure-Trace Radical Dichotomy for $1 \le k \le 13$, with Honest Scope Boundary)**:
   For every $1 \le k \le 13$ and any commutative unital $F$-algebra $A$ with an $F$-linear trace $\tau : A \to F$:
   - If $(A, \tau)$ satisfies $\Delta_{k + 1} = 0$, the radical $J_\tau = \{a \in A : \tau(aA) = 0\}$ yields a finite-dimensional commutative Artinian Gorenstein quotient $B = A / J_\tau$ of dimension $d \le k \le 13$. Applying Casnati-Jelisiejew-Notari (`arXiv:1405.7678`, Theorem A) smoothability of length $\le 13$ Gorenstein schemes, lifting $\tau$ along a free finite-rank DVR smoothing $E \to B$ (where generic fiber weights may carry $t^{-r}$ poles that cancel on every polynomial evaluation in $E$), and padding with $k - d$ zero-weight factors proves $(A, \tau)$ satisfies all identities in $\operatorname{Id}_{\mathrm{abs}}^{\mathrm{ptr}}(D_k)$.
   - For mixed identities, $\Delta'_{k + 1} = 0$ forces $J_\tau = 0$ when $d = k$, while $d < k$ reduces each pure-trace coefficient to $\operatorname{Id}_{\mathrm{abs}}^{\mathrm{ptr}}(D_{k - 1})$ via a zero-weight coordinate evaluation.
   - Passing to fraction fields of arbitrary prime quotients of the free commutative pure-trace algebra proves radical equality $\sqrt{I(\Delta_{k + 1})} = \operatorname{Id}_{\mathrm{abs}, \mathcal{C}}^{\mathrm{ptr}}(D_k)$ for all $1 \le k \le 13$.
   - *Honest Scope Boundary*: While $k = 1, 2$ give exact $T$-ideal generation by Section 7 of `arXiv:2612.39616v1`, for $3 \le k \le 13$ scalar-model / radical equality does **not** automatically imply exact (non-radical) $T$-ideal equality $I = \sqrt{I}$; exact $T$-ideal generation for $3 \le k \le 13$ remains open.

3. **Theorem 3 (Corrected Section 8 Filtered Codimension Bound when $\tau(1) = 0$)**:
   In Section 8 of `arXiv:2612.39616v1`, when an identity expresses a product of $r$ single traces in terms of lower trace-degree terms, every multilinear trace monomial reduces to at most $s = \min(n, r - 1)$ non-empty trace factors. When $\tau(1) = 0$ (e.g., $D_2$ with weights $(1, -1)$ at $n = r = 2$), padding via $\operatorname{Tr}(1)/\tau(1)$ into exact trace degree $s$ fails; nevertheless, forming the $(h + 1) \times (h + 1)$ multituple evaluation determinant for $h = c_{n, s}^{\mathrm{ptr}, \mathrm{abs}}(D_k)$ (which vanishes identically on all non-zero weight sums and hence on all weights by polynomial density) unconditionally yields the strengthened filtered codimension bound for $D_2$:
   $$c_n^{\mathrm{ptr}}(A, \tau) \le c_{n, r - 1}^{\mathrm{ptr}, \mathrm{abs}}(D_2) = (r - 2)2^{n - 1} + O(n^{r - 3}) \quad (r \ge 3), \qquad c_n^{\mathrm{ptr}}(A, \tau) \le 1 \quad (r = 2).$$

---

## Independent Verification

Run in standard-library Python 3.9+ (pure 7-bit ASCII, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `16/16` isolated physical subprocess mutations killed):

```bash
python -B -S verify_argenti_2612_39616_berele_catoiu.py
python -B -S -O verify_argenti_2612_39616_berele_catoiu.py
```

## References

1. Sebastiano Argenti, Antonio Ioppolo, Simone Marchesi, and Elena Pascucci, *Absolute trace identities and secant varieties*, `arXiv:2612.39616v1` [math.RA] (23 Dec 2026), Questions 11-12, Proposition 24, Theorem 25, Corollary 27, and Section 8.
2. Allan Berele and Stefan Catoiu, *Specialized symmetric functions and trace identities*, Israel Journal of Mathematics **259** (2024), no. 2, 503-526, DOI: `10.1007/s11856-023-2522-8` (Question 5).
3. Gianfranco Casnati, Joachim Jelisiejew, and Roberto Notari, *Irreducibility of the Gorenstein loci of Hilbert schemes via ray families*, Algebra & Number Theory **9** (2015), no. 7, 1525-1570, DOI: `10.2140/ant.2015.9.1525` (`arXiv:1405.7678v4`, Theorem A).
4. Joachim Jelisiejew, J. M. Landsberg, and Arpan Pal, *Concise tensors of minimal border rank*, `arXiv:2205.05713v4` [math.AG] (2022; v4 updated 27 Aug 2024), Theorem 1.8, Proposition 9.1, and Theorem 9.2.
5. Allan Berele, *Trace identities for diagonal and upper triangular matrices*, International Journal of Algebra and Computation **6** (1996), no. 6, 645-654, DOI: `10.1142/s0218196796000374`.
6. C. Procesi, *The invariant theory of $n \times n$ matrices*, Advances in Mathematics **19** (1976), no. 3, 306-381, DOI: `10.1016/0001-8708(76)90027-X`.
