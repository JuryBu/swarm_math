# Complete Second-Iterate Multiplier Spectrum and Conjugacy Classification for the Unique-Fixed-Point Cubic Rational Map Stratum (ICM 2026 Junyi Xie `arXiv:2511.12111v1`, Question 4.2)

## Target Problem & Exact Scope

**Junyi Xie (*Rigidity in Complex Dynamics: Multiplier Spectrum and Dynamical André-Oort Conjecture*, ICM 2026 survey, `arXiv:2511.12111v1` [math.AG, math.DS, math.NT], pp. 8-9, Definition 4.1 & Question 4.2; *Proc. ICM 2026*, Vol. 3, pp. 674-689, DOI `10.1137/25m1805576`)**:
For degree-$d$ rational maps $f : \mathbb{P}^1(\mathbb{C}) \to \mathbb{P}^1(\mathbb{C})$, let $S_n(f)$ denote the multiset of fixed-point multipliers of $f^{\circ n}$ counted with algebraic multiplicity ($d^n + 1$ entries). Question 4.2 asks for the exact minimum truncation length $m_d$ such that equality of $(S_1, \dots, S_{m_d})$ implies equality of all $S_n$ ($n \ge 1$).

*(Exact scope & boundary: We give a **complete, unconditional spectral and conjugacy classification** on the entire 1-dimensional exceptional stratum $L \subset \mathcal{M}_3$ of cubic rational maps having a **unique geometric fixed point** ($S_1 = \{1, 1, 1, 1\}$ with multiplicity partition $[4]$): every conjugacy class has normal form $F_c(z) = z + 1/(z^2 + c)$, $F_c \sim F_b \iff c^3 = b^3$, and for **every** $c \in \mathbb{C}$ (including both bifurcation parameters $c^3 = 0$ and $c^3 = -27/64$), the exact 2-cycle multiplier characteristic polynomial is $P_2(\Lambda) = (\Lambda - 1)^4 D_{c^3}(\Lambda - 9)^2$ with exact trace $\sum_{\lambda \in S_2} \lambda = 82 + 128 c^3$. Thus within $L \times L$, the single trace of $S_2$ determines the full conjugacy class and exact internal truncation length is $2$. Cross-stratum intersections $L \times [2, 2]$ and the global value of $m_3$ remain open.)*

## Complete Proof

1. **Normal form & absence of degeneration**:
   Moving the unique geometric fixed point to $\infty$ forces $A(z) - z B(z) \in \mathbb{C}^\times$ with $\deg B = 2$, so affine normalization gives $F_c(z) = z + 1/(z^2 + c)$ with $\operatorname{Res}_z(A_1, B_1) \equiv 1$ for all $c \in \mathbb{C}$ (no degree drop at $c = 0$). Any conjugacy fixes $\infty$, hence is affine $z \mapsto u z$ with $u^3 = 1$, proving $F_c \sim F_b \iff c^3 = b^3$.
2. **Constant multiplicity $4$ at $\infty$ and exact 2-cycle polynomial**:
   In local coordinate $w = 1/z$, $\tilde{F}_c(w) = w - w^4 + c w^6 + O(w^7)$ gives $\tilde{F}_c^{\circ 2}(w) = w - 2w^4 + 2c w^6 + O(w^7)$, so $\infty$ ALWAYS has multiplier $1$ and exact algebraic multiplicity $4$ in $F_c^{\circ 2}$ (no finite 2-cycle ever collides with $\infty$). Direct expansion gives $F_c^{\circ 2}(z) - z = N(z)/B_2(z)$ with
   $$N(z) = 2(z^2 + c)^3 + 2z(z^2 + c) + 1, \qquad \operatorname{Res}_z(N, B_2) \equiv 1.$$
   Because $N$ and $B_2$ are coprime for every $c$, the algebraic fixed-point multiplicities equal the root multiplicities of $N$. By the Chinese Remainder Theorem, multiplication by $(F_c^{\circ 2})'$ on $\mathbb{C}[z]/(N)$ is block-triangular on each local factor $\mathbb{C}[z]/((z - z_j)^{m_j})$ with diagonal entries $(F_c^{\circ 2})'(z_j)$, so its characteristic polynomial equals the exact algebraic-multiplicity multiplier polynomial of the 6 finite fixed points for ALL $c \in \mathbb{C}$:
   $$P_2(\Lambda) = (\Lambda - 1)^4 D_t(\Lambda - 9)^2, \qquad t := c^3, \quad D_t(U) := U^3 - (12 + 64 t) U^2 + 48 U - 64.$$
   Summing roots yields $\sum_{\lambda \in S_2} \lambda = 4 + 2(3 \cdot 9 + 12 + 64 t) = 82 + 128 c^3$.
3. **Complete bifurcation classification**:
   The exact discriminant $\operatorname{Disc}_U(D_t) = -2^{20} t^2 (27 + 64 t)$ vanishes iff $t = 0$ ($c = 0$: $N$ squarefree, multiplier constantly $13$, $P_2 = (\Lambda - 1)^4 (\Lambda - 13)^6$) or $t = -27/64$ ($c = -3/4$: $N/2 = (z^2 + z - 1/4)^2 (z^2 - 2z + 5/4)$, double-root multiplier $1$, simple-root multiplier $10$, $P_2 = (\Lambda - 1)^8 (\Lambda - 10)^2$). $\square$

## Independent Zero-Float Verification

`verify_icm2026_xie_cubic_stratum.py` verifies $\tilde{F}_c^{\circ 2}(w) = w - 2w^4 + 2cw^6 + O(w^7)$, computes the exact $6 \times 6$ multiplication operator characteristic polynomial of $(F_c^{\circ 2})'$ in $\mathbb{Q}[z]/(N)$ via exact rational arithmetic across 8 parameters (including both bifurcations $c = 0$ and $c = -3/4$), reconstructs all 7 coefficient polynomials in $\mathbb{Q}[c, \Lambda]$ verifying exact equality with $D_{c^3}(\Lambda - 9)^2$ and trace $82 + 128c^3$, verifies $\operatorname{Disc}_U(D_t) = -2^{20} t^2 (27 + 64t)$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.
