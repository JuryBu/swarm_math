# Complete Resolution of Thejitha-Fathima (`arXiv:2612.36872v1`) Sec. 4 Multi-Color Partition Congruences & Exact Modular-Shift Self-Similar Family

## Target Problem

**M. P. Thejitha and S. N. Fathima (`arXiv:2612.36872v1`, 22 Dec 2026), Section 4 (*Concluding Remarks*)** (*Congruences for Cubic Partition Triples*):
Let $f_m := \prod_{j\ge 1}(1-q^{mj})$, and let $a_{2,3}^k(n)$ denote the $k$-tuple multi-color partition count (2 colors for even parts, 3 colors for odd parts) with generating function
$$\sum_{n=0}^{\infty} a_{2,3}^k(n) q^n = \frac{f_2^k}{f_1^{3k}}.$$
Based on numerical evidence, the authors stated two open congruences in Section 4 without proof:
- **(A1)** $a_{2,3}^3(63n+29) \equiv a_{2,3}^3(63n+50) \equiv 0 \pmod{7}$ for all $n \ge 0$;
- **(A2)** $a_{2,3}^5(77n+74) \equiv 0 \pmod{11}$ for all $n \ge 0$ with $n \not\equiv 4 \pmod{7}$.

## Main Results (Independently Audited & Verified)

1. **Theorem 1 -- Closed-Form Parent Identity, Exact Integer 3-Dissection, and Complete Proof of (A1) (Sturm bounds `24 + 18`)**:
   - In $S_{12}(\Gamma_0(14))$ (index $24$, Sturm bound $B = 24$), applying $U_7$ to the holomorphic $\eta$-product $g_{A1}(z) = \eta^5(z)\eta^3(2z)\eta^{13}(7z)\eta^3(14z)$ yields $g_{A1}\mid U_7 \equiv 2\Delta(z) \pmod{7}$, hence
     $$\sum_{m=0}^{\infty} a_{2,3}^3(7m+1)q^m \equiv 2\,\frac{f_1^9}{f_2^3} \pmod{7}.$$
   - In $S_{18}(\Gamma_0(6))$ (index $12$, Sturm bound $B = 18$), applying $U_3$ to $\Theta_{A1}(z) = \eta^9(z)\eta^{-3}(2z)\eta^{21}(3z)\eta^9(6z)$ establishes the exact identity over $\mathbb{Z}$:
     $$\sum_{k=0}^{\infty}\left([q^{3k+1}]\frac{f_1^9}{f_2^3}\right)q^k = -9\,\frac{f_3^9}{f_6^3}.$$
     Since the right-hand side lies in $\mathbb{Z}[[q^3]]$, coefficients at $k=3n+1, 3n+2$ vanish identically, giving $a_{2,3}^3(63n+29)\equiv a_{2,3}^3(63n+50)\equiv 0 \pmod{7}$ unconditionally.

2. **Theorem 2 -- Closed-Form Parent Identity, Complete Proof of (A2) (Full Sturm bound `336`), and Sharpness of $n \not\equiv 4 \pmod{7}$**:
   - In $S_{14}(\Gamma_0(154))$ (index $288$, Sturm bound $B = 336$), applying $U_{77}$ to $g_{A2}(z) = \eta^7(z)\eta^5(2z)\eta^{-2}(11z)\eta^{11}(77z)\eta^7(154z)$ and matching against $R_{A2}(z) = 2\eta^{11}(z)\eta^7(2z)\eta^3(7z)\eta^7(14z) \in S_{14}(\Gamma_0(14)) \subset M_{14}(\Gamma_0(154))$ through all $0 \le m \le 338$ proves
     $$\sum_{n=0}^{\infty} a_{2,3}^5(77n+74)q^{n+2} \equiv 2 q^6 f_7^3 f_{14}^7 \pmod{11}.$$
   - Thus $a_{2,3}^5(77n+74)\equiv 0\pmod{11}$ for all $n\not\equiv 4\pmod{7}$, whereas on the exceptional class $n=7k+4$ we obtain $\sum_{k\ge 0} a_{2,3}^5(539k+382)q^k \equiv 2 f_1^3 f_2^7 \pmod{11}$. The exact 67-digit integer
     $$a_{2,3}^5(382) = 6942256644148723807324751637253632948522411895503257799854794341360 \equiv 2 \not\equiv 0 \pmod{11}$$
     proves that $n \not\equiv 4 \pmod{7}$ is strictly sharp.

3. **Theorem 3 -- Exact Modular-Shift Self-Similar Family & Refutation of Naive Generalizations**:
   - Iterating $[q^{9m+1}](f_1^9/f_2^3) = 81[q^m](f_1^9/f_2^3)$ preserves $8N - 1 = 7\cdot 9^r(72n + 8c + 1)$ and proves for all $r\ge 0$, $n\ge 0$, $c\in\{4,7\}$:
     $$a_{2,3}^3\!\left(7\cdot 9^r(9n+c) + 7\cdot\frac{9^r-1}{8} + 1\right) \equiv 0 \pmod{7}$$
     (e.g., $r=1$ gives $567n+260$ and $567n+449$, both verified $\equiv 0 \pmod{7}$).
   - Naive scaling without the $-1/8$ modular shift fails immediately: $a_{2,3}^3(253)\equiv 4\pmod{7}$ and $a_{2,3}^3(442)\equiv 4\pmod{7}$. Likewise, naive periodicity $k \mapsto k+p$ fails due to Frobenius convolution mixing ($c_1 = 3$): $a_{2,3}^{10}(50)\equiv 1, a_{2,3}^{10}(92)\equiv 2\pmod{7}$, $a_{2,3}^{16}(536)\equiv 5\pmod{11}$, and $a_{2,3}^1(29)\equiv 6, a_{2,3}^1(442)\equiv 2\pmod{7}$.

## Independent Verification

- Script: `verify_thejitha_fathima_congruences.py` (pure 7-bit ASCII, zero floating-point arithmetic, zero division operators, Python 3.9+ stdlib only).
- Re-verifies all Newman-Ligozat level/weight/character/cusp-order conditions (confirming strictly positive integer orders at every divisor cusp despite negative $\eta$-exponents in $\Theta_{A1}$ and $g_{A2}$), full Sturm-bound expansions (`24+18` for A1, `336` via $q$-expansion up to $n=25,946$ for A2), exact integer arithmetic through $n=460$, 67-digit sharpness at $n=382$, self-similar indices $260/449$, naive-generalization counterexamples ($253, 442, k=1, 10, 16$), and **18** self-contained source-mutation negative controls.
- Verified byte-for-byte identical under both `python -B -S` and `python -B -S -O` on native Windows with empty `stderr` (`186 B` LF stdout, 16-hex SHA-256 prefix `39e7938252546fcd`).
- **Verification Scope Note**: This directory contains a single standalone pure-integer verifier (no second zero-shared verifier script); classical modular-form theorems (Newman-Ligozat holomorphicity, $U_t$ level preservation for $t \mid N$, and Sturm's congruence theorem) are invoked at the paper level.

## References

1. M. P. Thejitha and S. N. Fathima, *Congruences for Cubic Partition Triples*, arXiv:2612.36872v1 (22 Dec 2026), https://arxiv.org/abs/2612.36872.
2. M. P. Thejitha, S. N. Fathima, and James A. Sellers, *Arithmetic properties of generalized cubic partitions*, arXiv:2601.15680v1 (Jan 2026), https://arxiv.org/abs/2601.15680.
3. Hei-Chi Chan, *Ramanujan's cubic continued fraction and an analog of his 'most beautiful identity'*, International Journal of Number Theory **6** (2010), no. 3, 673-680, https://doi.org/10.1142/S1793042110003150.
4. Ken Ono, *The Web of Modularity: Arithmetic of the Coefficients of Modular Forms and $q$-series*, CBMS Regional Conference Series in Mathematics **102**, American Mathematical Society, 2004.
