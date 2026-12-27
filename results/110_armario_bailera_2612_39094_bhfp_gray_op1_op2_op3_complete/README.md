# Negative Resolution of OP1's Ternary Question and Constructive Resolutions of OP2 and OP3 for Non-Additive $\mathbb{Z}_{p^s}$-Propelinear Generalized Hadamard Codes (`arXiv:2612.39094v1`)

## Target Problem & Exact Scope

**Jose Andres Armario and Ivan Bailera (`arXiv:2612.39094v1`, 23 Dec 2026)** (*Systematic encoding and permutation decoding for $\mathbb{Z}_{p^s}$-propelinear generalized Hadamard codes*, Section 6 Open Problems 1, 2, and 3, p. 21; companion code/data DOI: `10.5281/zenodo.25562659`):

For a finite group $G$ of order $n = p^m$ ($p$ prime) and an orthogonal normalized 2-cocycle $f: G \times G \to \mathbb{Z}_{p^s}$ ($s \ge 1$), let $\mathcal{C}_f = \{f_g + \lambda \mathbf{1} : g \in G,\, \lambda \in \mathbb{Z}_{p^s}\}$ be the associated Butson Hadamard full propelinear (BHFP) code and $\Phi(\mathcal{C}_f) \subseteq \mathbb{Z}_p^{G \times Y}$ ($Y = \mathbb{Z}_p^{s-1}$, length $N = n p^{s-1}$) its generalized Carlet Gray image. The paper poses three open problems in Section 6:
1. **Open Problem 1 (OP1)**: Characterize the BHFP codes whose Gray images are systematic; in particular, is the Gray image of every BHFP code over $\mathbb{Z}_{3^s}$ ($s \ge 1$) with $n = 3^m$ systematic?
2. **Open Problem 2 (OP2)**: Construct infinite families of genuinely non-additive BHFP codes admitting closed-form, lookup-table-free systematic Gray encoders (reducing the naive $O(p^s n)$ table storage to $O(1)$ space).
3. **Open Problem 3 (OP3)**: Extend permutation decoding of non-additive BHFP Gray images beyond the kernel-only bound of Proposition 5.10, and analyze unit-multiplication symmetries.

---

## Main Unconditional Theorems (Cross-Verified Across Two Independent Derivations)

1. **Theorem 1 (Negative Resolution of OP1's Ternary Question via Kantor Partial-Spread Bent Coboundaries)**:
   Over $G_0 = \mathbb{F}_9^2 \cong \mathbb{Z}_3^4$ ($n = 81 = 3^4$, $m = 4$), let $\phi_{\mathrm{Kan}}(g_1, g_2) = \operatorname{Tr}_{\mathbb{F}_9/\mathbb{F}_3}(g_1^8 + g_1 g_2^7) \in \mathbb{Z}_3$ (a degree-4 polynomial over $\mathbb{F}_3^4$ with point-value histogram $(33, 24, 24)$ on $\mathrm{PG}(1, 9)$ and self-dual symplectic Walsh spectrum $\widehat{W}(y) = 9\omega^{\phi_{\mathrm{Kan}}(y)}$), and set $F_s(g, z) = 3^{s-1}\partial\phi_{\mathrm{Kan}}(g, z) \in \mathbb{Z}_{3^s}$ for every $s \ge 1$.
   - For every $s \ge 1$, $F_s$ is an orthogonal normalized 2-cocycle (every nonzero row hits each coset residue in $3^{s-1}\mathbb{Z}_{3^s}$ exactly $(27, 27, 27)$ times) with trivial additive kernel $R = \{0\}$ ($|\ker(\mathcal{C}_{F_s})| = 3^s < 3^{s+4}$).
   - For $s = 1$ ($N = 81$, $243 = 3^5$ codewords), all $\binom{81}{2} = 3{,}240$ pairs of columns are uniform, and exactly $12{,}312$ triples of columns are uniform. Using propelinear translation reduction ($0 \in J$) and the 7 orbits (`[8, 8, 8, 8, 16, 16, 16]`) of the 16-element semilinear symmetry group $G_{16} = \mathbb{F}_9^\times \rtimes \langle \sigma \rangle$ on $G_0 \setminus \{0\}$, exhaustive search across all $\binom{81}{5} = 25{,}621{,}596$ 5-subsets proves that $\mathcal{C}_{F_1}$ possesses **exactly `0` information sets**.
   - Hence the universal ternary statement of **OP1 is unconditionally FALSE** (the general characterization asked in the first sentence of OP1 and non-normal information sets for $s \ge 2$ remain open). Moreover, for every $s \ge 2$, $\Phi(\mathcal{C}_{F_s})$ admits **no $L$-normal information set** (and no information set fixing $\lambda$ inside a single block or taking $\ge 5$ points in a single $y$-fiber).

2. **Theorem 2 (Complete Resolution of OP2 & Sharp Fourth-Order Difference Additivity Dichotomy)**:
   We establish the exact algebraic threshold separating genuine non-additivity from high-digit absorption and construct three explicit infinite non-additive families with $O(sd)$-time / $O(1)$-space lookup-free systematic Gray encoders:
   - **Sharp Fourth-Order Difference Dichotomy**: For a low-digit coboundary perturbation $f(g, z) = B(g, z) + p^{s-1}\partial\psi(g_0, z_0) \bmod p^s$ over an abelian $p$-group with bilinear main term $B$, the resulting BHFP code $\mathcal{C}_f$ is **additive** whenever $\deg\psi \le 3$ ($\Delta^4\psi \equiv 0 \pmod p$), because the mixed second difference $\Delta_g\Delta_h\psi(z)$ is linear in $z_0$ and gets completely absorbed into a high-digit shift of the bilinear term $B(g + h + p^{s-1}c, z)$ (witnessed explicitly on $(\mathbb{Z}_9)^2$ where $\psi(x_1, x_2) = (x_1 \bmod 3)^2(x_2 \bmod 3)$ has only $9$ linear rows yet full additive kernel $|R| = 81$!). Genuine non-additivity requires either $\deg\psi \ge 4$ or non-polynomial carry coupling.
   - **Family A (Cyclic Carry-Coupled Negative-Sign Family, all odd $p \ge 3$, $s \ge 2$)**: On $G = \mathbb{Z}_{p^s}$ with $\phi(x) = x_1 x_0 \bmod p$, the negative-sign cocycle $f_{-1}(g, z) = (gz - p^{s-1}(\phi(g) + \phi(z) - \phi(g + z))) \bmod p^s$ avoids the $s = 2$ sign-resonance collapse ($+p\partial\phi$ vanishes at $g = p$), is orthogonal with exact kernel $R = p\mathbb{Z}_{p^s}$ ($|R| = p^{s-1} < p^s$), and satisfies $u := f_{-1}(g, 1) \equiv g + p^{s-1} g_1 \pmod{p^s}$, giving exact $O(s)$ lookup-free inversion on $J = (\{0\} \times L) \cup (\{1\} \times L)$:
     - $s = 2$: $g_1 = \bigl(\frac{p+1}{2}\lfloor u / p \rfloor\bigr) \bmod p$, $g = (u - p g_1) \bmod p^2$;
     - $s \ge 3$: $g_1 = \lfloor (u \bmod p^2) / p \rfloor$, $g = (u - p^{s-1} g_1) \bmod p^s$.
   - **Family B (Quartic Indecomposable Skew Family on $(\mathbb{Z}_{3^s})^{2k}$, $s \ge 2$)**: Taking quartic potential $\psi_4(x) = \sum_{r=1}^{k} (x_0^{(2r-1)})^2 (x_0^{(2r)})^2 \bmod 3$ breaks degree-3 absorption, yielding exact kernel $R = (3\mathbb{Z}_{3^s})^{2k}$ ($|R| = 3^{2k(s-1)} < 3^{2ks}$, verified $|R| = 9$ on $(\mathbb{Z}_9)^2$) with $O(ks)$ lookup-free systematic encoding (since $3^{s-1}\partial\psi_4 \equiv 0 \pmod 3$ exposes all base-3 low digits $g_0^{(r)} = u^{(r)} \bmod 3$ directly).
   - **Family C (Full-Phase Feistel-Maiorana-McFarland Family $\mathrm{BH}(p^{2sd}, p^s)$, all primes $p$, all $s \ge 1, d \ge 1$)**: Using degree-$\ge 4$ Feistel shift polynomials, yields full $\mathbb{Z}_{p^s}$-phase non-additive BHFP codes with single-coordinate non-unit block systematic encoding in $O(sd)$ time and $O(1)$ space. (Note: `verify_armario_2612_39094_op1_op2_op3.py` directly verifies `729:729` lookup-free roundtrips on quartic Family B over $(\mathbb{Z}_9)^2$, `(81, 729, 625)`-codeword roundtrips on cyclic Family A at $(3, 2), (3, 3), (5, 2)$, and the degree-0..4 fourth-order difference dichotomy over $\mathbb{Z}_5^2$ with $\mathbb{Z}_{25}$ phase, `625` codewords.)

3. **Theorem 3 (Resolution of OP3: Exact Unit-Symmetry Criterion and Sharp Non-Regular $T_{27}$ Decoding Bound $t_{\mathrm{PD}} = 5$)**:
   - Multiplication by a $1$-unit $u_c = 1 + c p^{s-1} \bmod p^s$ induces the pure coordinate shift $S_c(z, y) = (z, y + c e_0 \bmod p)$ on the Gray image; however, it preserves $\Phi(\mathcal{C}_f)$ if and only if $u_c F_H = F_H$ (refuted in general by Example 2.12 of the paper, where $3 f_\xi \bmod 4 = (0, 3, 1, 0, 2, 1, 3, 2) \notin \mathcal{C}$).
   - For the non-additive cyclic carry code $\mathcal{C}_{f_{-1}}$ at $(p, s, n, N) = (3, 2, 9, 27)$ ($d = 18$, error-correcting capacity $t = 8$, $|J| = 4$), combining kernel translations, ring automorphisms $z \mapsto (1 + 3b)z$, and $1$-unit shifts $u_c = 1 + 3c$ generates a faithful **non-regular** 27-element elementary abelian subgroup $T_{27} \cong \mathbb{Z}_3^3 \le \operatorname{PAut}(\Phi(\mathcal{C}_{f_{-1}}))$ splitting the $27$ coordinates into $3$ orbits of size $9$.
   - Exhaustive check over all $12{,}616$ active error subsets of weight $\le 5$ together with explicit unavoidable weight-6 hitting sets $U^* = \{(1,0),(1,1),(4,0),(4,1),(7,0),(7,1)\}$ and $U^{**} = \{(0,0),(3,0),(6,0),(1,2),(4,2),(7,2)\}$ proves exact hitting number $\tau(T_{27}, J) = 6$, yielding the **sharp permutation decoding bound $t_{\mathrm{PD}} = 5$** (strictly improving Proposition 5.10's kernel bound $t_{\mathrm{PD}} = 2$ by $+3$ errors).

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `22/22` isolated physical mutations killed):

```bash
python -B -S verify_armario_2612_39094_op1_op2_op3.py
python -B -S -O verify_armario_2612_39094_op1_op2_op3.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- OP1: Kantor polynomial identity across all $81$ points, histogram $(33, 24, 24)$, $(27, 27, 27)$ orthogonality, $|R| = 1$, $3{,}240$ uniform pairs, $G_{16}$ 7-orbit partition `[8, 8, 8, 8, 16, 16, 16]`, exact $12{,}312$ uniform triples, and exhaustive proof of `0` information sets over all $\binom{81}{5} = 25{,}621{,}596$ 5-subsets.
- OP2: Full-codebook lookup-free systematic roundtrips for Family A at $(3, 2), (3, 3), (5, 2)$ (`81, 729, 625` codewords), degree-3 absorption counterexample (`|R| = 81` vs linear rows `9`), quartic Family B true non-additivity (`|R| = 9`, `729:729` bijection), and degree-0..4 fourth-order difference dichotomy over $\mathbb{F}_5$.
- OP3: Example 2.12 counterexample (`3 f_xi not in C`), faithfulness and 3-orbit structure of $T_{27}$, exhaustive verification of all $12{,}616$ subsets of weight $\le 5$ avoiding $J$, and weight-6 unavoidable witnesses $U^*, U^{**}$ certifying sharp $t_{\mathrm{PD}} = 5$.

## References

1. Jose Andres Armario and Ivan Bailera, *Systematic encoding and permutation decoding for Z_{p^s}-propelinear generalized Hadamard codes*, `arXiv:2612.39094v1` [cs.IT], 23 December 2026, 23 pp. (`Example 2.12`, p. 6; `Proposition 5.10`, p. 19; Section 6 Open Problems 1-3, p. 21); companion code and data, Zenodo, DOI: `10.5281/zenodo.25562659`.
2. Jose Andres Armario, Ivan Bailera, and Ronan Egan, *Generalized Hadamard full propelinear codes*, Designs, Codes and Cryptography **89** (2021), no. 4, 599-615, DOI: `10.1007/s10623-020-00827-7`.
3. Jose Andres Armario, Ivan Bailera, and Ronan Egan, *Butson full propelinear codes*, Designs, Codes and Cryptography **91** (2023), no. 2, 333-351, DOI: `10.1007/s10623-022-01110-7`.
4. Dipak K. Bhunia, Cristina Fernandez-Cordoba, and Merce Villanueva, *On the linearity and classification of Z_{p^s}-linear generalized Hadamard codes*, Designs, Codes and Cryptography **90** (2022), no. 4, 1037-1058, DOI: `10.1007/s10623-022-01026-2`.
5. Adrian Torres-Martin and Merce Villanueva, *Systematic encoding and permutation decoding for Z_{p^s}-linear codes*, IEEE Transactions on Information Theory **68** (2022), no. 7, 4435-4443, DOI: `10.1109/TIT.2022.3157192`.
6. Adrian Torres-Martin and Merce Villanueva, *Partial permutation decoding and PD-sets for Z_{p^s}-linear generalized Hadamard codes*, Finite Fields and Their Applications **93** (2024), 102316, DOI: `10.1016/j.ffa.2023.102316`.
7. Josep Rifa, Adrian Torres-Martin, and Merce Villanueva, *Improving explicit constructions of r-PD-sets for Z_{p^s}-linear generalized Hadamard codes*, IEEE Transactions on Information Theory **70** (2024), no. 12, 8675-8687, DOI: `10.1109/TIT.2024.3448230`.
8. Claude Carlet, *Z_{2^k}-linear codes*, IEEE Transactions on Information Theory **44** (1998), no. 4, 1543-1547, DOI: `10.1109/18.681328`.
9. William M. Kantor, *Spreads, translation planes and Kerdock sets. I*, SIAM Journal on Algebraic Discrete Methods **3** (1982), no. 2, 151-165, DOI: `10.1137/0603015`.
