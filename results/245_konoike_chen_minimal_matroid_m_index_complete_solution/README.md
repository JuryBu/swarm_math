# [PREEMPTED / INDEPENDENT REPRODUCTION] Elementary Proof of $\mathrm{m\text{-}index}(B(T_{k,n})) = n - k$ for All $1 \le k \le \lfloor n/2 \rfloor$ (Konoike `arXiv:2504.21395v1` Q5.5 & Chen et al. `arXiv:2610.32050v1` Q1)

> **Priority & Preemption Disclosure (Updated 2026-12-28 after B656 15-source audit)**:
> This entry was first committed on `2026-12-25T08:24:45Z` (`fd4a8536`). A subsequent external prior-art audit identified **three earlier independent public resolutions / proof outlines** establishing the same exact formula $\mathrm{m\text{-}index}(B(T_{k,n})) = \max(k, n - k)$ via the same negative-integer sign-alternation and root-interlacing method:
> 1. **Arun Saha**, *Exact Magic-Positivity Index for Base Polytopes of Minimal Matroids*, GitHub `arunsahabytes/math-research/tree/main/minimal-matroid-m-index` (commit `6f10c666`, `2026-12-05T07:31:59Z`, **$-20.04$ days**) and Zenodo DOI [`10.5281/zenodo.24856615`](https://doi.org/10.5281/zenodo.24856615) (`2026-12-05T08:13:24Z`);
> 2. **Zixuan He**, *Magic dilation thresholds for three families of lattice polytopes*, WorldResearchState [`WRS-P011551`](https://worldresearchstate.com/research/papers/WRS-P011551/v/1/) v1 (PDF `2026-12-20T08:29:53Z`, **$-5.00$ days**);
> 3. **`the-omega-institute/trureturing` Issue `#25135`** (`2026-11-01T06:23:02Z`, **$-54.08$ days**), containing the complete four-step paper proof outline.
>
> Accordingly, full priority belongs to those prior works. This directory is retained strictly as a transparent **independent reproduction** and an executable zero-float Newton forward-difference verification certificate (`verify_minimal_matroid_m_index_complete.py`, `22,352` exact cells across $k \le 32$).

## Target Problem & Exact Scope

**Masato Konoike (`arXiv:2504.21395v1`, p. 8, Question 5.5)** and **Jiaxuan Chen, Chance Crigler, Shengtao Ding, Dana Paquin, and Julian Schennach (`arXiv:2610.32050v1`, p. 2 Theorem 1 & p. 3 Question 1)**:

For $1 \le k \le \lfloor n / 2 \rfloor$, let $B(T_{k,n})$ be the base polytope of the minimal matroid $T_{k,n}$ of rank $k$ on $n$ elements. By Luis Ferroni (*Discrete & Computational Geometry* **68**(1) (2022), Theorem 1.3), its Ehrhart polynomial has the closed formula
$$D_{k,n}(x) = \frac{1}{\binom{n - 1}{k - 1}}\, Q_{k,n}(x)\, S_{k,n}(x), \qquad Q_{k,n}(x) = \binom{x + m}{m}, \qquad S_{k,n}(x) = \sum_{h=0}^{k - 1} \binom{m - 1 + h}{h} \binom{x + h}{h},$$
where $m = n - k \ge k \ge 1$ and $d = n - 1$. Both papers ask whether the magic-positivity dilation index satisfies $\mathrm{m\text{-}index}(B(T_{k,n})) = n - k$ (note that Chen et al., Theorem 1, p. 2, already proved the lower bound $\mathrm{m\text{-}index}(B(T_{k,n})) \ge n - k$ for $1 \le k < \lfloor n / 2 \rfloor$, while the root-blocking step below also uniformly covers the boundary case $n = 2k$).

*(Exact scope & boundary: Retained as a **preempted independent reproduction** of the elementary ten-line proof across $1 \le k \le \lfloor n / 2 \rfloor$, together with a standalone zero-float Newton forward-difference certificate cross-checking all $k \le 32$. We distinguish real-rootedness of the Ehrhart polynomial $D_{k,n}(x)$ from Ferroni's $h^*$-polynomial real-rootedness.)*

## Main Theorem (Complete Resolution for All $1 \le k \le \lfloor n / 2 \rfloor$)

For every pair of integers $1 \le k \le \lfloor n / 2 \rfloor$,
$$\mathrm{m\text{-}index}\big(B(T_{k, n})\big) = n - k.$$

## Complete Proof

Set $m = n - k \ge k \ge 1$ and $d = n - 1$.

1. **Lower Bound ($\mathrm{m\text{-}index} \ge m$)**: For any integer $1 \le \sigma < m$, evaluate at $x = -m / \sigma < -1$. Then $Q_{k,n}(\sigma x) = \binom{0}{m} = 0$, so $D_{k,n}(\sigma x) = 0$. On the other hand, at $x < -1$ both $x < 0$ and $x + 1 < 0$, so every magic basis element $x^i (x + 1)^{d - i}$ ($0 \le i \le d$) has the **same strict sign** $(-1)^d$. Since $D_{k,n}(0) = 1$, the magic-basis expansion of $D_{k,n}(\sigma x)$ cannot vanish identically; hence its coefficients cannot all be nonnegative.
2. **Upper Bound ($\mathrm{m\text{-}index} \le m$)**: For $j = 1, \dots, k$, evaluating $S_{k,n}$ at $x = -j$ kills all terms $h \ge j$ and uses $\binom{h - j}{h} = (-1)^h \binom{j - 1}{h}$ for $h < j$:
   $$S_{k,n}(-j) = \sum_{h=0}^{j - 1} (-1)^h \binom{j - 1}{h} \binom{m - 1 + h}{h} = [z^{j - 1}] (1 + z)^{j - 1} (1 + z)^{-m} = \binom{j - 1 - m}{j - 1} = (-1)^{j - 1} \binom{m - 1}{j - 1}.$$
   Since $1 \le j \le k \le m$, $\binom{m - 1}{j - 1} > 0$, so $S_{k,n}(-1), S_{k,n}(-2), \dots, S_{k,n}(-k)$ **strictly alternate in sign**. Because $\deg S_{k,n} = k - 1$ with positive leading coefficient, the intermediate value theorem forces a simple real root of $S_{k,n}$ in each open interval $(-j - 1, -j)$ ($1 \le j \le k - 1$), accounting for all $k - 1$ roots (and $S_{1,n} \equiv 1$). Meanwhile, the $m$ roots of $Q_{k,n}$ are precisely $-1, -2, \dots, -m$. Thus **every** root of $D_{k,n}(x)$ is a real number $-r$ with $0 < r \le m$, and its leading coefficient is positive. Dilating by $m$, every linear factor splits as
   $$m x + r = (m - r) x + r (x + 1), \qquad m - r \ge 0,\; r > 0.$$
   Expanding the product of these nonnegative linear combinations immediately yields a nonnegative magic-basis expansion for $D_{k,n}(m x)$. $\square$

## Independent Zero-Float Verification

`verify_minimal_matroid_m_index_complete.py` verifies with exact integer and `Fraction` arithmetic the negative-integer alternating identity $S_{k,n}(-j) = (-1)^{j-1}\binom{m-1}{j-1}$ for all $1 \le j \le m \le 41$, computes 22,352 exact Newton forward differences of the homogenized polynomial $d_0! (1 - t)^{d_0} S_{k, m+k}(mt / (1 - t))$ across all $1 \le k \le 32$ confirming nonnegativity and exact degree vanishing, certifies the lower-bound vanishing root $z = m / (m - \sigma)$ for all $1 \le \sigma < m$, checks odd-critical leading terms, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_minimal_matroid_m_index_complete.py
python -B -S -O verify_minimal_matroid_m_index_complete.py
```

## References

1. Masato Konoike, *On the magic positivity of Ehrhart polynomials of dilated polytopes*, `arXiv:2504.21395v1` (2025), Proposition 5.4 and Question 5.5 (p. 8).
2. Jiaxuan Chen, Chance Crigler, Shengtao Ding, Dana Paquin, and Julian Schennach, *On the magic positivity of the Ehrhart polynomials of dilated base polytope of minimal matroid*, `arXiv:2610.32050v1` (2026), Theorem 1 (p. 2) and Question 1 (p. 3).
3. Arun Saha, *Exact Magic-Positivity Index for Base Polytopes of Minimal Matroids*, Zenodo (2026-12-05), DOI: `10.5281/zenodo.24856615` (GitHub: `arunsahabytes/math-research/tree/main/minimal-matroid-m-index`, commit `6f10c666`, `2026-12-05T07:31:59Z`). **[Prior independent resolution]**
4. Zixuan He, *Magic dilation thresholds for three families of lattice polytopes*, WorldResearchState `WRS-P011551` v1 (2026-12-20), `https://worldresearchstate.com/research/papers/WRS-P011551/v/1/`. **[Prior independent resolution]**
5. `the-omega-institute/trureturing`, Issue `#25135`: *[2504.21395] Proof of Konoike Question 5.5 / Chen et al. Question 1* (`2026-11-01T06:23:02Z`). **[Prior public proof outline]**
6. Luis Ferroni, *On the Ehrhart Polynomial of Minimal Matroids*, Discrete & Computational Geometry **68** (2022), no. 1, 255–273, DOI: `10.1007/s00454-021-00313-4`.
7. Luis Ferroni and Akihiro Higashitani, *Examples and counterexamples in Ehrhart theory*, EMS Surveys in Mathematical Sciences (2024), DOI: `10.4171/EMSS/86`.
8. Petter Brändén, *On linear transformations preserving the Pólya frequency property*, Transactions of the American Mathematical Society **358** (2006), no. 8, 3697–3716, DOI: `10.1090/S0002-9947-06-03856-6`.
