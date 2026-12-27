# Minimal-Moduli Elementary Abelian Spectrum $A_{\min}(q)$, Dimension-3 Cyclotomic Spectral Blindspot, and Independent Bareiss Verification for Toroidal $[k]$-Roman Domination (`arXiv:2612.39457v1`)

## Target Problem & Exact Scope

**Simon Brezovnik and Janez Zerovnik (`arXiv:2612.39457v1` [math.CO], submitted 23 Dec 2026, 28 pp.)** (*Simple Quotients and Spanning-Tree Enumeration in $[k]$-Roman Domination of Toroidal Grids*):

On the $d$-dimensional toroidal grid $T(m_1, \dots, m_d) = C_{m_1} \square \cdots \square C_{m_d}$ ($m_i \ge 3$), each vertex has closed Lee ball of size $q = 2d + 1$. A $1$-perfect code (efficient dominating set) $C \subseteq V(T)$ partitions $V(T)$ into disjoint radius-$1$ Lee balls and achieves the exact $[k]$-Roman domination minimum $\gamma_{[k]R}(T) = (k + 1)|C|$, which is preserved by every spanning tree containing the disjoint star forest $F_C \cong |C| \cdot K_{1, 2d}$.

## Priority & Source Attribution Note (`PARTIAL_OVERLAP` with Source Paper)

- **Full Credit to Brezovnik and Zerovnik (`arXiv:2612.39457v1`) and Classical Prior Art**: The finite abelian group homomorphism construction (`Proposition 3.5`, p. 7), the complete four-dimensional torus characterization $3 \mid m_i$ for arbitrary cycle lengths including nonlinear codes (`Theorem 3.9`, pp. 10-11), the 2D Lee-code divisibility $5 \mid m_1, 5 \mid m_2$ (Golomb and Welch 1970; Dejter and Serra 2003), the triple-edge 4-regular quotient $Q_{5a,5b}$ and $3^{5ab-1} \tau(Q_{5a,5b})$ lift formula (`Theorem 4.2` and `Corollary 4.3`, pp. 22-23), the explicit Fibonacci formula $3^{5b-1} (5b) F_{5b}^2$ (`Corollary 4.7`, p. 25, via Kleitman and Golden 1975 / Baron et al. 1985), and the $C_5 \square C_5$ evaluation `10,125` with `5` of `20` shared star edges across translates (`Example 4.8`, p. 25) are proved in `arXiv:2612.39457v1` prior to this entry and are credited in full to the source authors.
- **Complementary Contributions of This Entry** (toward the Section 5 homomorphism question on p. 26): (i) the explicit squarefree order inverse-pair spectrum $c(\ell) = \frac{1}{2}\prod_{p_j \mid \ell} (p_j^{e_j} - 1)$ on the componentwise minimal-moduli group $A_{\min}(q) = \prod \mathbb{F}_{p_j}^{e_j}$ (yielding $T(3^4, 5^2, 15^{16})$ at $d = 22, q = 45$); (ii) the $d = 3$ ($q = 7$) cyclotomic spectral blindspot $S(\zeta_3, \zeta_4, \zeta_4) = 0 \pmod{\Phi_{12}(z)}$ obstructing single-step character-projection rigidity proofs; and (iii) independent Bareiss Laplacian cofactor verification at $b = 1$ (`10,125`) and $b = 2$ (`595,410,750`). (Three post-dated WorldResearchState preprints by Zixuan He on 26-27 Dec 2026, `WRS-P012784`, `WRS-P013005`, and `WRS-P013044`, address other Section 5 questions.)

**Main Unconditional Theorems (independently verified across two zero-shared derivations and pure-integer machine certificates)**:

1. **Theorem 1 (Exact Necessary & Sufficient Classification of Abelian Homomorphism 1-Perfect Codes & Minimal-Moduli Group $A_{\min}(q)$)**:
   Let $q = 2d + 1 = \prod_{j=1}^s p_j^{e_j}$. A homomorphism-kernel $1$-perfect code $C = \ker \bar{\Phi}$ exists on $T(m_1, \dots, m_d)$ if and only if there is a finite abelian group $A$ of order $q$ and an inverse-pair transversal $\{a_1, \dots, a_d\}$ of $A \setminus \{0\}$ with $\operatorname{ord}_A(a_i) \mid m_i$ for every $1 \le i \le d$.
   - Unconditionally, $\gcd(m_i, 2d + 1) > 1$ for all $i$.
   - Componentwise minimal cycle lengths are achieved simultaneously by the elementary abelian product $A_{\min}(q) = \prod_{j=1}^s \mathbb{F}_{p_j}^{e_j}$, whose inverse-pair count of squarefree order $\ell \mid \operatorname{rad}(q)$ ($\ell > 1$) is $c(\ell) = \frac{1}{2}\prod_{p_j \mid \ell} (p_j^{e_j} - 1)$.
   - In particular: for $d = 4$ ($q = 9$), $T(m_1, m_2, m_3, m_4)$ admits a homomorphism $1$-perfect code $\iff 3 \mid m_i$ for all $i$, yielding the minimal zero-$9$-period torus $T(3, 3, 3, 3)$ ($|V| = 81, |C| = 9, d_{\mathrm{Lee}} = 3, \gamma_{[3]R} = 36$); for $d = 7$ ($q = 15$), $T(3, 5, 5, 15^4)$; and for $d = 22$ ($q = 45$), $T(3^4, 5^2, 15^{16})$ has all $22$ cycle lengths not divisible by $45$.
2. **Theorem 2 (Nonlinear Rigidity in 2D and 4D Slices & $d \ge 3$ Cyclotomic Spectral Blindspot Barrier)**:
   - **2D absolute rigidity**: Every (possibly nonlinear, nonperiodic) $1$-perfect code in $\mathbb{Z}^2$ is a coset of $x \pm 2y \equiv 0 \pmod 5$. Thus $C_{m_1} \square C_{m_2}$ admits an arbitrary $1$-perfect code $\iff 5 \mid m_1$ and $5 \mid m_2$ (verified exhaustively: $0$ codes on $C_5 \square C_m$ for $m \in \{3, 4, 6, 7\}$, exactly $2$ pinned codes on $C_5 \square C_5$).
   - **4D coset-stacking rigidity**: $C_3^3 \square C_{m_4}$ admits an arbitrary (not necessarily linear) $1$-perfect code $\iff 3 \mid m_4$.
   - **$d \ge 3$ cyclotomic spectral blindspot**: For $d = 3$ ($q = 7$), the radius-$1$ Lee ball Laurent polynomial $S(\omega_1, \omega_2, \omega_3) = 1 + \sum_{i=1}^3 (\omega_i + \omega_i^{-1})$ vanishes identically at $(\zeta_3, \zeta_4, \zeta_4) \in \mathbb{Q}(\zeta_{12})$ ($\gcd(12, 7) = 1$, verified via exact polynomial division modulo $\Phi_{12}(z) = z^4 - z^2 + 1$), obstructing single-step Fourier divisibility proofs of higher-dimensional nonlinear rigidity.
3. **Theorem 3 (Triple-Edge Quotient Multigraph, Explicit Fibonacci Protected Spanning-Tree Formula, and Strict Containment -- Replication & $b = 2$ Bareiss Check of `arXiv:2612.39457v1` Section 4)**:
   On $C_{5a} \square C_{5b}$ with $C = \{x + 2y \equiv 0 \pmod 5\}$, contracting the $5ab$ disjoint $4$-stars of $F_C$ yields a connected $4$-regular abelian Cayley quotient graph $Q_{a,b}$ where every simple quotient edge represents exactly $3$ original torus edges, giving $\tau_{\mathrm{prot}}(C_{5a} \square C_{5b}; F_C) = 3^{5ab - 1} \tau(Q_{a,b})$. When $a = 1$, $Q_{1,b} \cong C_{5b}^2$ and Binet-Kirchhoff yields $\tau(C_n^2) = n F_n^2$, hence
   $$\tau_{\mathrm{prot}}(C_5 \square C_{5b}; F_C) = 3^{5b - 1} \cdot 5b \cdot F_{5b}^2$$
   (`10,125` for $b = 1$; `595,410,750` for $b = 2$). Translating $C$ to $C' = \{x + 2y \equiv 1 \pmod 5\}$ shares only $5$ of $20$ star edges on $C_5 \square C_5$, confirming $\mathcal{T}_{\mathrm{prot}}(F_C) \subsetneq \mathcal{T}_{\mathrm{opt}}(C_{5a} \square C_{5b})$.

## Proof of Complementary Results

- **Minimal-Moduli Order Spectrum**: In $A_{\min}(q) = \prod_{j=1}^s \mathbb{F}_{p_j}^{e_j}$ ($q = 2d + 1$ odd), an element $a = (a^{(1)}, \dots, a^{(s)})$ has order $\ell = \prod_{p_j \mid \ell} p_j$ ($\ell > 1$ squarefree divisor of $\operatorname{rad}(q)$) iff $a^{(j)} \neq 0$ precisely for $p_j \mid \ell$. Since each $\mathbb{F}_{p_j}^{e_j} \setminus \{0\}$ has $p_j^{e_j} - 1$ elements and inversion $a \mapsto -a$ acts freely on $A_{\min}(q) \setminus \{0\}$ (as $q$ is odd), pairing inverse elements gives exactly $c(\ell) = \frac{1}{2}\prod_{p_j \mid \ell} (p_j^{e_j} - 1)$ inverse pairs of order $\ell$.
- **Dimension-3 Cyclotomic Blindspot**: Evaluating $S(\omega_1, \omega_2, \omega_3) = 1 + \sum_{i=1}^3 (\omega_i + \omega_i^{-1})$ at $(\zeta_3, \zeta_4, \zeta_4) = (z^4, z^3, z^3)$ in $\mathbb{Z}[z]/(\Phi_{12}(z))$ (where $z^{12} = 1$, $\Phi_{12}(z) = z^4 - z^2 + 1$) yields the exact polynomial factorization $1 + (z^4 + z^8) + 2(z^3 + z^9) = (2z^5 + z^4 + 2z^3 + z^2 + 1)(z^4 - z^2 + 1) \equiv 0 \pmod{\Phi_{12}(z)}$.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_brezovnik_2612_39457_torus.py
python -B -S -O verify_brezovnik_2612_39457_torus.py
```

Verified in both `-B -S` and `-B -S -O` modes (byte-identical stdout, zero stderr):
- Exhaustive verification of $T(3,3,3,3)$ ($81$ vertices, $|C|=9$, $d_{\mathrm{Lee}}=3$, exact $1$-cover, $\gamma_{[3]R}=36$), $A_{\min}(15)$ and $A_{\min}(45)$ inverse-pair order spectra.
- Exhaustive backtracking for arbitrary nonlinear $1$-perfect codes on $C_5 \square C_m$ ($m \in \{3, 4, 5, 6, 7\}$) and exact polynomial division of the $3$D Lee ball polynomial modulo $\Phi_{12}(z) = z^4 - z^2 + 1$.
- Exact Bareiss integer Laplacian cofactor determinants for $C_5 \square C_5$ ($10{,}125$) and $C_5 \square C_{10}$ ($595{,}410{,}750$) matching $3^{5b-1} \cdot 5b \cdot F_{5b}^2$ identically, plus strict-subset witness.

## References

1. Simon Brezovnik and Janez Zerovnik, *Simple Quotients and Spanning-Tree Enumeration in [k]-Roman Domination of Toroidal Grids*, `arXiv:2612.39457v1` [math.CO], submitted 23 December 2026, 28 pp.
2. Solomon W. Golomb and Lloyd R. Welch, *Perfect Codes in the Lee Metric and the Packing of Polyominoes*, SIAM Journal on Applied Mathematics **18** (1970), no. 2, 302-317, DOI: `10.1137/0118025`.
3. D. J. Kleitman and B. Golden, *Counting Trees in a Certain Class of Graphs*, The American Mathematical Monthly **82** (1975), no. 1, 40-44, DOI: `10.1080/00029890.1975.11993767`.
4. G. Baron, H. Prodinger, R. F. Tichy, F. T. Boesch, and J. F. Wang, *The Number of Spanning Trees in the Square of a Cycle*, The Fibonacci Quarterly **23** (1985), no. 3, 258-264, DOI: `10.1080/00150517.1985.12429821`.
5. Italo J. Dejter and Oriol Serra, *Efficient dominating sets in Cayley graphs*, Discrete Applied Mathematics **129** (2003), no. 2-3, 319-328, DOI: `10.1016/s0166-218x(02)00573-5`.
6. Bader AlBdaiwi, Peter Horak, and Lorenzo Milazzo, *Enumerating and decoding perfect linear Lee codes*, Designs, Codes and Cryptography **52** (2009), no. 2, 155-162, DOI: `10.1007/s10623-009-9273-3`.
7. Simon Brezovnik and Janez Zerovnik, *Upper Bounds for Double Roman Domination and [k]-Roman Domination of Cylindrical Graphs Cm box Pn*, Axioms **15** (2026), no. 5, 382, DOI: `10.3390/axioms15050382`.
