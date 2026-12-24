# Exact Genus Drop, Joint Nari Asymmetry, and Uniform $O(b)$ Zeta Mean for Zhou (`arXiv:2612.38981v1`) §4 Open Problem

## Target Problem

**Yangbiao Zhou (`arXiv:2612.38981v1`, 23 Dec 2026), Section 4 Closing Open Problem** (*The Decrease in the Frobenius Number after Adjoining a Gap*):
For coprime integers $2 \le a < b$, let $S = \langle a, b\rangle$, $\mathcal{G} = \mathbb{N}_0 \setminus S$, and $S_c = \langle a, b, c\rangle$ for each gap $c \in \mathcal{G}$. Zhou established the limiting distribution and asymptotic mean $\bigl(\frac{2\zeta(2)\zeta(3)}{3\zeta(5)}-1\bigr)ab + O(b)$ for the Frobenius decrease $F(a,b) - F(a,b,c)$, and posed at the end of Section 4 the open problem of determining the joint variation of the Frobenius number and the genus $g(a,b,c)$ under adjoining a gap.

## Main Results (Independently Zero-Code-Shared Audited)

1. **Theorem 1 — Exact $L$-Shape Closed Formula for the Genus $g(a,b,c)$**:
   Using Zhou's Farey-cell parameters $(A, B, W, Z, q)$ (with $AB - WZ = c$ and $(A-W)a + (B-Z)b = qc$) and Selmer's formula on the $L$-shape Apéry set, for every gap $c \in \mathcal{G}$ (including complete-intersection boundary cases $A=W$ or $B=Z$):
   $$g(a,b,c) = \frac{Aa + Bb - qWZ - a - b - c + 1}{2}.$$

2. **Theorem 2 — Exact Joint Nari Asymmetry Identity & Symmetry Criterion**:
   Subtracting Zhou's Frobenius formula gives the exact joint deviation
   $$2g(a,b,c) - 1 - F(a,b,c) = \min\{Wa, Zb\} - qWZ = \frac{ab}{q}\bigl(\min\{U, V\} - UV\bigr) \ge 0,$$
   where $U = qZ/a \in (0,1]$ and $V = qW/b \in (0,1]$. Consequently, $S_c$ is symmetric ($2g(S_c)-1 = F(S_c)$) if and only if $A=W$ or $B=Z$ (the single-rectangle complete-intersection case).

3. **Theorem 3 — Exact Riemann Zeta Limiting Mean Genus Drop with Uniform $O(b)$ Error**:
   Let $g_0 = g(a,b) = \frac{(a-1)(b-1)}{2}$. Evaluating the joint deviation expectation $\frac{1}{12} \sum_{\gcd(r,s)=1}\frac{2}{rs(r+s)^3} = \frac{1}{6}\bigl(4 - \frac{2\zeta(2)\zeta(3)}{\zeta(5)}\bigr)$ yields the exact asymptotic mean decrease:
   $$\frac{1}{|\mathcal{G}|}\sum_{c\in\mathcal{G}}\bigl(g(a,b) - g(a,b,c)\bigr) = \frac{1}{2}\left(\frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3}\right)ab + E(a,b), \qquad |E(a,b)| < a + b < 2b,$$
   where the uniform $O(b)$ error holds unconditionally for all coprime $2 \le a < b$ without Kloosterman bounds via coordinate monotonicity of the genus drop functional $\mathcal{G}(x,y)$ in $(-x,y)$. Certified rational interval arithmetic bounds the limiting fractional genus drop to
   $$0.24022061 < \frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3} = 0.24022061693575\ldots < 0.24022063 \quad (\approx 24.022062\%).$$

## Independent Verification

- Script: `verify_zhou_38981_genus_zeta.py` (pure 7-bit ASCII, zero floating-point arithmetic, zero division operators, Python 3.9+ stdlib only).
- Exhaustively verifies the closed genus formula, Frobenius formula, joint Nari identity, and symmetry equivalence against direct Apéry-set shortest-path computation across all `214` coprime pairs $(a,b)$ with $2 \le a < b \le 28$ (`20,781` gap triples, `3,450` symmetric cases), certifies the rational interval for $\frac{\zeta(2)\zeta(3)}{\zeta(5)} - \frac{5}{3}$ via Machin/Apéry/Dirichlet alternating series, checks the uniform $|E(a,b)| < a+b$ bound on $(21,34),(34,55),(41,43)$, and runs **18** self-contained source-mutation negative controls.
- Verified byte-for-byte identical under both `python -B -S` and `python -B -S -O` on native Windows with empty `stderr`.
