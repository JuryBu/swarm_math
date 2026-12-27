# Normal Subset Squaring and Inverse-Closed Dichotomies in Finite Classical Groups: Symplectic, Projective Linear, Binary Linear, Unitary, and Centerless Orthogonal Bounds for Larsen's ICM 2022 Section 4 Problem

## Abstract

In his ICM 2022 lecture (*Character estimates for finite simple groups and applications*, Section 4, *Products of conjugacy classes*, pp. 1629–1630), Michael Larsen asks whether, for every sufficiently dense normal (conjugacy-invariant) subset $S$ of a finite simple group $G$, the square $S^2$ covers all non-identity elements of $G$, i.e., $S^2 \cup \{1\} = G$. Working in the **fixed-field, unbounded-rank** regime and rigorously separating arbitrary normal subsets ($\alpha(G)$) from **inverse-closed** normal subsets ($\alpha_{\mathrm{inv}}(G)$, $S = S^{-1}$), we establish a panoramic set of zero-limit theorems, center-subsequence dichotomies, quantitative positive-density lower bounds, and exact finite spectra across all major classical group families:

1. **Projective Symplectic Groups $\mathrm{PSp}_{2n}(q)$ ($q$ odd) — Arbitrary-Subset Counterexample at $q = 3$ vs. Universal Odd-$q$ Inverse-Closed Zero Limit**:
   - Refuting the expectation that $\alpha(\mathrm{PSp}_{2n}(q)) \to 0$ for every odd prime power $q$, we construct at $q = 3$ an explicit center-saturated, non-inverse-closed normal subset $S \subset \mathrm{Sp}_{2n}(3)$ whose square omits both projective lifts of a signed symplectic transvection, proving
     $$\liminf_{n \to \infty} \alpha\bigl(\mathrm{PSp}_{2n}(3)\bigr) \;\ge\; \frac{25}{82944} \;>\; 0.$$
     The proof restricts first to the orthogonal complement $H_0^\perp$ of an identity hyperbolic plane to establish nonsingularity of the Schur-complement determinant ratio $D$ without circularity, derives the rank-$1$ Wall-parameter update $a' = -a + b u^2/D$, rules out both $a' = 0$ (semisimple identity plane) and $a' = a$ over $\mathbb{F}_3$, and evaluates the asymptotic complement density via Steinberg's unipotent count and Fulman's symplectic cycle index.
   - By contrast, for **every** fixed odd prime power $q$, inverse-closed normal subsets obey $\alpha_{\mathrm{inv}}(\mathrm{PSp}_{2n}(q)) \to 0$ as $n \to \infty$ (via non-degenerate small-support embedding, Fulman's unordered reciprocal-pair sieve over odd degrees $d > 1$, Nielsen's symplectic covering theorem `arXiv:2509.26237v2` Thm. 1.1(1), and Larsen–Tiep *Ann. Math.* 2024 Cor. 5.6). When $q \equiv 1 \pmod 4$, every conjugacy class of $\mathrm{Sp}_{2n}(q)$ is real (by Wonenburger's antisymplectic involution scaled by $i$ with $i^2 = -1$), forcing $\alpha(\mathrm{PSp}_{2n}(q)) = \alpha_{\mathrm{inv}}(\mathrm{PSp}_{2n}(q)) \to 0$ rank by rank. For fixed $q \equiv 3 \pmod 4$ with $q > 3$, non-real classes retain positive asymptotic density while the $q = 3$ parameter barrier fails via explicit $D = 1$ field solutions $u = (k + k^{-1})/2$, $r = (k - k^{-1})/2 \neq 0$; the behavior of $\alpha(\mathrm{PSp}_{2n}(q))$ for $q \equiv 3 \pmod 4, q > 3$ is unresolved here and, to the best of our search of the public literature cited below, remains open.
2. **Projective Special Linear Groups $\mathrm{PSL}_n(q)$ ($q > 2$ fixed) — Complete Center-Subsequence Dichotomy**:
   - Along the **full-center subsequence** $q - 1 \mid n$, every inverse-closed normal subset satisfies $\alpha_{\mathrm{inv}}(\mathrm{PSL}_n(q)) \to 0$ (adjusting each conjugator $(h g_i) c_i \in \mathrm{SL}_n(q)$ independently via the surjective field-norm determinant on a multiplicity-$1$ simple block).
   - Along **all partial-center dimensions** $q - 1 \nmid n$ (extending Sheinfeld `arXiv:2609.22004v1` Thm. 8.2 / Rem. 8.3 beyond $\gcd(n, q - 1) = 1$ to every $q - 1 \nmid n$), determinant-matched irreducible quadratic blocks $B_\delta$ yield a uniform positive lower bound $\liminf_{q - 1 \nmid n} \alpha_{\mathrm{inv}}(\mathrm{PSL}_n(q)) > 0$ without assuming determinant independence. Hence the full sequence $\alpha_{\mathrm{inv}}(\mathrm{PSL}_n(q))$ neither tends to $0$ nor converges.
3. **Projective Unitary Groups $\mathrm{PSU}_n(q)$ ($q + 1 \nmid n$) — Character Clarification, Unconditional $5$-Dimensional Block, All-$q$ Bounds, and Characteristic-$2$ Bound $s_n \ge 1/99$**:
   - Clarifying that simple $\mathrm{PSU}_n(q)$ has **no** nontrivial $1$-dimensional complex characters (the determinant quotient $C_{q+1}$ belongs to ambient $\mathrm{GU}_n(q)$, while the projective obstruction arises from non-central norm-$1$ scalars), we give an unconditional determinant-matched $5$-dimensional self-dual unitary-block construction over $\mathbb{F}_{q^{10}}$ proving positive inverse-closed density without determinant independence.
   - We retain and integrate our explicit all-$q$ finite-dimensional rational lower bound $\min\{L_q/(2|U_{q+2}|), 1/|U_{M+q+2}|\} > 0$ (with coprime coset rotation $\gcd(m, q + 1) = 1$ and the sharp non-coprime counter-stratum $(2, 5, 2, 3)$), together with the sharper characteristic-$2$ enlarged-block bound $s_n \ge 1/99$ (in fact $> 1/98$) for **all** $n \ge 2$ with $3 \nmid n$ (simple for $n \ge 4$), exact $C_3$ Fourier deconvolution $s_2, \dots, s_{20}$ with endpoint correction $D_0 = 3$, exact $B_{18}$ tail gap, and limit $\lim_{3 \nmid n} s_n = F_2(1) \sum_{j \ge 2} a_j \ge F_2(1)/18 > 1/98$.
4. **Centerless Odd-Characteristic Orthogonal Groups $\Omega(V)$**:
   - Across all four centerless families—$\Omega_{2n+1}(q)$ ($n \ge 4$), $\Omega^+_{2n}(q)$ ($q \equiv 3 \pmod 4$, odd $n \ge 5$), $\Omega^-_{2n}(q)$ ($q \equiv 3 \pmod 4$, even $n \ge 6$), and $\Omega^-_{2n}(q)$ ($q \equiv 1 \pmod 4$, $n \ge 5$)—we prove the threshold-free finite-dimensional explicit rational lower bound $c_\Omega(q) > 0$ for inverse-closed normal subsets via Cayley-transform avoidance $b \ge 19/864$, a self-contained $4$-dimensional dual-spinor hyperbolic calibrator $P = D \oplus D^\vee$, a Burnside/Witt-extension second moment over possibly degenerate spans inside non-degenerate $W_0$, and trace-norm models for $3 \le s \le 4$.
5. **Binary Linear Groups $\mathrm{GL}_n(2)$ — Sharpened Inverse-Closed Exponential Bound, Exact Six-Group Finite Spectra, and Non-Inverse-Closed $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$**:
   - For inverse-closed normal subsets avoiding transvections, primary-class mass estimation with exact radical elimination yields the explicit exponential bound
     $$\alpha_{\mathrm{inv}, T}\bigl(\mathrm{GL}_n(2)\bigr) \;\le\; B_n \;\le\; \frac{34 \cdot 2^{-n/2}}{n} \qquad \text{for all } n \ge 2.$$
     Combined with Sheinfeld (`arXiv:2609.22004v1`, Thm. 1.3) and the elementary class-number bound $k(\mathrm{GL}_n(2)) \le 2^{2n}$, this immediately yields $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \le \max\{B_n, 2^{2n}|\mathrm{GL}_n(2)|^{-\eta}\} \le 34 \cdot 2^{-n/2}/n$ for all sufficiently large $n$ (we also retain an independent proof via Nielsen `arXiv:2606.17885v2` Thm. 1.4 and smooth generating functions).
   - For unrestricted normal subsets, we establish $D_n^2 = \mathrm{GL}_n(2)$ ($n \ge 3$), exact extremal densities across all six small classical groups $\mathrm{GL}_3(2)$–$\mathrm{GL}_6(2)$, $\mathrm{PSp}_2(5)$, and $\mathrm{PSp}_4(3)$ (verified via both ATLAS splitting-prime Frobenius reconstruction and direct matrix/transvection group generation), and the uniform all-$n \ge 6$ non-inverse-closed lower bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$.

---

## 1. Problem Formulation, Spectral Mixing Preliminaries, and Stratified Prior-Art Attribution

### 1.1 Definitions, Quantifier Discipline, and Master Panorama

Let $G$ be a finite group endowed with the uniform counting probability measure $\mu(A) = |A|/|G|$. A subset $S \subseteq G$ is **normal** (written $S \trianglelefteq_{\mathrm{set}} G$) if $g S g^{-1} = S$ for all $g \in G$, i.e., $S$ is a union of conjugacy classes of $G$. We do **not** assume inverse closure $S = S^{-1}$ automatically; when $S = S^{-1}$ holds we state explicitly that $S$ is **inverse-closed**. Note that $S^2 = S S^{-1}$ when $S$ is inverse-closed, whereas for general normal subsets $S^2$ and $S S^{-1}$ diverge sharply (as shown dramatically by both $\mathrm{GL}_n(2)$ and $\mathrm{PSp}_{2n}(3)$).

For $|G| > 1$, define the **arbitrary** and **inverse-closed** extremal non-covering normal densities by
$$\alpha(G) \;:=\; \max \left\{ \frac{|S|}{|G|} \;:\; S \trianglelefteq_{\mathrm{set}} G,\;\; S^2 \cup \{1\} \neq G \right\}, \tag{1.1}$$
$$\alpha_{\mathrm{inv}}(G) \;:=\; \max \left\{ \frac{|S|}{|G|} \;:\; S \trianglelefteq_{\mathrm{set}} G,\;\; S = S^{-1},\;\; S^2 \cup \{1\} \neq G \right\}. \tag{1.2}$$
For $G = \mathrm{GL}_n(2)$ ($n \ge 2$), let $T \subset \mathrm{GL}_n(2)$ denote the unique conjugacy class of transvections ($\operatorname{rank}(t - I_n) = 1$, $|T| = (2^n - 1)(2^{n-1} - 1)$), and define
$$\alpha_{\mathrm{inv}, T}\bigl(\mathrm{GL}_n(2)\bigr) \;:=\; \max \left\{ \frac{|S|}{|\mathrm{GL}_n(2)|} \;:\; S \trianglelefteq_{\mathrm{set}} \mathrm{GL}_n(2),\;\; S = S^{-1},\;\; T \cap S^2 = \emptyset \right\}. \tag{1.3}$$
Clearly $\alpha_{\mathrm{inv}, T}(\mathrm{GL}_n(2)) \le \alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \le \alpha(G)$ whenever applicable.

Two logical distinctions govern all statements below:
1. **Universal vs. existential quantifiers over normal subsets**: Thompson-conjecture-type theorems (Larsen–Tiep `arXiv:2403.09046`, `arXiv:2403.09047v2`; Guralnick–Malle `arXiv:1005.3756`; Guralnick–Tiep `arXiv:1302.0333`) assert the *existence* of a conjugacy class $C$ with $C^2 \cup \{1\} = G$. Larsen's ICM 2022 Section 4 question (alongside Shalev's ECM Question 1.5 and Pyber's Problem 20.74(a), distinguished carefully in Sheinfeld `arXiv:2609.22004v1`, §§1, 8) carries the opposite quantifier: whether *every* sufficiently dense normal subset $S$ satisfies $S^2 \cup \{1\} = G$.
2. **Fixed field, unbounded rank vs. bounded rank, large field**: Throughout this monograph, the base field $\mathbb{F}_q$ is **fixed** while the Lie rank / dimension $n \to \infty$. Bounded-rank covering or growth theorems as $q \to \infty$ (e.g., Larsen–Shalev–Tiep *Trans. AMS* 2024 Thm. A; Skresanov `arXiv:2406.12506`) lie in an orthogonal asymptotic regime.

#### Master Panorama of Proven Bounds and Dichotomies (Fixed Field $\mathbb{F}_q$, Unbounded Rank $n$)

| Classical Group Family / Subsequence | Arbitrary Normal Subsets $\alpha(G)$ | Inverse-Closed Normal Subsets $\alpha_{\mathrm{inv}}(G)$ | Scope Boundary / Open Variant |
|---|---|---|---|
| $\mathrm{PSp}_{2n}(3)$ | $\liminf_{n \to \infty} \alpha \ge \mathbf{25/82944}$ (omits $\pm t_{v,a}$; Theorem 4.2) | $\alpha_{\mathrm{inv}} \to 0$ (Theorem 4.1) | Refutes all-odd-$q$ arbitrary-subset zero limit; does not claim $\lim \alpha$ exists |
| $\mathrm{PSp}_{2n}(q)$, fixed $q \equiv 1 \pmod 4$ | $\alpha \to 0$ (Theorem 4.1; equals $\alpha_{\mathrm{inv}}$ rank by rank) | $\alpha_{\mathrm{inv}} \to 0$ (Theorem 4.1) | All conjugacy classes real via Wonenburger ($ij \in \mathrm{Sp}_{2n}(q)$) |
| $\mathrm{PSp}_{2n}(q)$, fixed $q \equiv 3 \pmod 4$, $q > 3$ | **Unresolved here** (positive density of non-real elements does not settle $\alpha$) | $\alpha_{\mathrm{inv}} \to 0$ (Theorem 4.1) | $q = 3$ Wall-parameter barrier fails via $D = 1$ solutions $u = (k+k^{-1})/2$; open to the best of our literature search |
| $\mathrm{PSL}_n(q)$, fixed $q > 2$, $q - 1 \mid n$ | Not classified in general here | $\alpha_{\mathrm{inv}} \to 0$ (Theorem 3.2(1)) | Full-center subsequence |
| $\mathrm{PSL}_n(q)$, fixed $q > 2$, $q - 1 \nmid n$ | $\liminf \alpha \ge \liminf \alpha_{\mathrm{inv}} > 0$ | Uniform positive $\liminf > 0$ across **all** $q - 1 \nmid n$ (Theorem 3.2(2)) | Full sequence $\alpha_{\mathrm{inv}}(\mathrm{PSL}_n(q))$ neither tends to $0$ nor has a limit |
| $\mathrm{GL}_n(2)$ (all ranks) | $\alpha \ge \mathbf{5/24696}$ for all $n \ge 6$ (Theorem 2.3); exact for $n = 3, 4, 5, 6$ | $\alpha_{\mathrm{inv}, T} \le \mathbf{34 \cdot 2^{-n/2}/n}$ ($n \ge 2$, Thm. 2.1); $\alpha_{\mathrm{inv}} \to 0$ (and $\le 34 \cdot 2^{-n/2}/n$ for large $n$, Thm. 2.2) | Existence of $\lim \alpha(\mathrm{GL}_n(2))$ remains open; $D_n^2 = \mathrm{GL}_n(2)$ for all $n \ge 3$ |
| $\mathrm{PSU}_n(q)$, $q + 1 \nmid n$ | $\alpha \ge \alpha_{\mathrm{inv}} > 0$ | Positive density via unconditional $5$D unitary block (Prop. 5.2) and explicit all-$q$ rational bound $\min\{L_q/(2|U_{q+2}|), 1/|U_{M+q+2}|\}$ (Thm. 5.4) | $q + 1 \mid n$ not classified here; simple $\mathrm{PSU}_n(q)$ has no nontrivial $1$D characters |
| $\mathrm{PSU}_n(2)$, $3 \nmid n$ ($n \ge 2$) | $\alpha \ge \alpha_{\mathrm{inv}} \ge 1/99$ | $s_n \ge \mathbf{1/99}$ ($> 1/98$) for all $n \ge 2, 3 \nmid n$; $\lim_{3 \nmid n} s_n \ge F_2(1)/18 > 1/98$ (Thm. 5.6) | $n = 2$ non-simple ($\cong S_3$); simple for $n \ge 4$; $3 \mid n$ gives $\mathrm{SU}$ slice only |
| Centerless odd-$q$ $\Omega(V)$ (4 families) | $\alpha \ge \alpha_{\mathrm{inv}} \ge c_\Omega(q) > 0$ | Explicit finite-dimensional rational $c_\Omega(q) = b_W(q)/(4 q^6) > 0$ (Thm. 6.6) | Centerless cases only ($\Omega_{2n+1}$ $n \ge 4$; $\Omega^+_{2n}$ $q \equiv 3(4)$ odd $n \ge 5$; $\Omega^-_{2n}$ $q \equiv 3(4)$ even $n \ge 6$; $\Omega^-_{2n}$ $q \equiv 1(4)$ $n \ge 5$) |

---

### 1.2 Spectral Mixing for Entire Normal Subsets and Geometric Support Bounds

A foundational tool for Sections 2–4 is spectral mixing applied directly to the **entire** normal subset $S$, without replacing $S$ by a single large conjugacy class and without requiring $S = S^{-1}$.

**Proposition 1.1 (Whole-Set Spectral Mixing Criterion).**
*Let $G$ be a finite **perfect** group (so the trivial character $1_G$ is the unique $1$-dimensional irreducible complex character), and let $S \subseteq G$ be any normal subset (not necessarily inverse-closed) with density $\delta = |S|/|G| > 0$. For any target $w \in G$, define*
$$\rho(w) \;:=\; \max_{\substack{\chi \in \operatorname{Irr}(G) \\ \chi \neq 1_G}} \frac{|\chi(w)|}{\chi(1)}. \tag{1.4}$$
*Then the number of ordered pairs $N(w) = \#\{(s, t) \in S \times S : st = w\}$ satisfies*
$$|G| N(w) \;=\; |S|^2 + \sum_{\substack{\chi \in \operatorname{Irr}(G) \\ \chi \neq 1_G}} \frac{a_\chi^2 \, \overline{\chi(w)}}{\chi(1)}, \qquad a_\chi \;:=\; \sum_{s \in S} \chi(s), \tag{1.5}$$
*and in particular $N(w) > 0$ (so $w \in S^2$) whenever $\rho(w) < \delta / (1 - \delta)$ — a fortiori whenever $\rho(w) < \varepsilon \le \delta$.*

*Proof.* The central group-algebra element $K = \sum_{s \in S} s \in Z(\mathbb{C}[G])$ acts on each irreducible representation affording character $\chi$ as multiplication by the scalar $a_\chi / \chi(1)$. Since each irreducible character $\chi$ occurs with multiplicity $\chi(1)$ in the regular representation, taking the regular trace of $K^2 w^{-1}$ yields
$$|G| N(w) \;=\; \operatorname{Tr}_{\mathrm{reg}}(K^2 w^{-1}) \;=\; \sum_{\chi \in \operatorname{Irr}(G)} \chi(1) \cdot \left(\frac{a_\chi}{\chi(1)}\right)^2 \chi(w^{-1}) \;=\; |S|^2 + \sum_{\chi \neq 1_G} \frac{a_\chi^2 \, \overline{\chi(w)}}{\chi(1)},$$
noting carefully that the numerator carries $a_\chi^2$ (not $|a_\chi|^2$; complex-conjugate characters pair to keep the sum real). Expanding the indicator class function $1_S$ in the orthonormal basis $\operatorname{Irr}(G)$ gives Parseval's identity $\sum_{\chi \in \operatorname{Irr}(G)} |a_\chi|^2 = |G| |S|$, so $\sum_{\chi \neq 1_G} |a_\chi|^2 = |G||S| - |S|^2$. Applying the triangle inequality with $|a_\chi^2| = |a_\chi|^2$ gives
$$\left| \sum_{\chi \neq 1_G} \frac{a_\chi^2 \, \overline{\chi(w)}}{\chi(1)} \right| \;\le\; \rho(w) \sum_{\chi \neq 1_G} |a_\chi|^2 \;=\; \rho(w) \bigl(|G||S| - |S|^2\bigr).$$
Dividing by $|G|^2$, the main term $\delta^2$ strictly exceeds the error $\rho(w)\delta(1 - \delta)$ whenever $\rho(w) < \delta / (1 - \delta)$ (in particular, whenever $\rho(w) < \varepsilon \le \delta$). For a projective quotient $\overline{G} = G / Z$ with $G$ quasisimple (hence perfect), pulling a normal subset back to $G$ preserves density and leaves all central lifts available. $\square$

For a linear operator $g$ on an $N$-dimensional natural module $V$ over $\mathbb{F}_q$, define its **geometric support** over the algebraic closure $\overline{\mathbb{F}}_q$ by
$$s(g) \;:=\; N - \max_{\lambda \in \overline{\mathbb{F}}_q} \dim_{\overline{\mathbb{F}}_q} \ker(g - \lambda I_N) \tag{1.6}$$
(using geometric eigenspace dimension, not algebraic multiplicity, and never conflated with $\operatorname{rank}(g - I_N)$). We invoke the exponential character-ratio theorem of **M. Larsen and P. H. Tiep** (*Ann. of Math.* **200** (2024), 1–70, `arXiv:2403.09046`), distinguishing precisely between **Theorem 5.5** (the degree-power bound) and **Corollary 5.6** (the exponential ratio bound for all nontrivial characters of quasisimple classical groups):
$$\frac{|\chi(g)|}{\chi(1)} \;\le\; q^{-\gamma \, s(g)} \qquad \text{for every } \chi \in \operatorname{Irr}(G) \text{ with } \chi(1) > 1, \tag{1.7}$$
with explicit constant $\gamma = (19521 \cdot 2^{21} \cdot 10^{18})^{-1}$ from the end of the proof of Corollary 5.6 (applicable to large-rank quasisimple $\mathrm{SL}_N(q)$ — including $\mathrm{GL}_N(2) = \mathrm{SL}_N(2)$ for $N \ge 3$ — and $\mathrm{Sp}_{2n}(q)$, though not to general $\mathrm{GL}_N(q)$ determinant characters).

Fix any $\varepsilon \in (0, 1)$ and set $R := \max\bigl(2, \lceil \log_q(1/\varepsilon)/\gamma \rceil\bigr)$. Then every element $w$ with $s(w) > R$ satisfies $\rho(w) < \varepsilon$ and is automatically covered by $S^2$ whenever $|S|/|G| \ge \varepsilon$. For the remaining **bounded-support** targets $s(w) \le R$, assume $N > 2R$. Then the maximal geometric eigenspace $\ker(w - \lambda I_N)$ has dimension $\ge N - R > N/2$, so $\lambda$ is the unique eigenvalue with eigenspace dimension $> N/2$; consequently $\lambda$ is fixed by the Frobenius automorphism $\lambda \mapsto \lambda^q$, forcing $\lambda \in \mathbb{F}_q^\times$:
- in $\mathrm{GL}_N(2)$, $\mathbb{F}_2^\times = \{1\}$, so $\lambda = 1$ and $s(w) \ge \min(\operatorname{rank}(w - I_N), N/2)$ for all $w \in \mathrm{GL}_N(2)$;
- in $\mathrm{Sp}_{2n}(q)$, similarity of $w$ to $w^{-T}$ implies $\dim \ker(w - \lambda^{-1} I) = \dim \ker(w - \lambda I) > N/2$, forcing $\lambda = \lambda^{-1}$, i.e., $\lambda \in \{\pm 1\}$.

**Remark 1.2 (Binary Permutation Character $\tau$ vs. Steinberg Character; cf. Larsen–Tiep Ex. 5.7).**
The action of $\mathrm{GL}_N(2)$ on $\mathbb{F}_2^N \setminus \{0\}$ is $2$-transitive (any two distinct nonzero vectors over $\mathbb{F}_2$ are linearly independent), so subtracting $1_G$ from the permutation character gives an irreducible character $\tau$ of degree $\tau(1) = 2^N - 2$ (not the Steinberg character, which has degree $2^{N(N-1)/2}$). For any $g \in \mathrm{GL}_N(2)$ with $r = \operatorname{rank}(g - I_N)$, the fixed subspace has $2^{N-r} - 1$ nonzero vectors, so
$$\tau(g) \;=\; 2^{N - r} - 2, \qquad \frac{|\tau(g)|}{\tau(1)} \;=\; \begin{cases} \dfrac{2^{N-r} - 2}{2^N - 2} \;\le\; 2^{-r} & (0 \le r < N), \\[8pt] \dfrac{1}{2^N - 2} & (r = N). \end{cases} \tag{1.8}$$
In particular, on a transvection ($r = 1$), $\tau(t) = 2^{N-1} - 2$ and $|\tau(t)|/\tau(1) < 1/2$ (writing $1 - O(2^{-r})$ would invert the decay behavior).

---

### 1.3 Stratified Prior-Art Attribution and Delimited Contributions

To preserve strict priority boundaries between classical foundations, direct covering or obstruction theorems in recent literature, and the incremental theorems proved here, we organize all sources into three tiers:

#### Tier 1: Classical Counting, Cycle Indices, Character Estimates, Reality, and Derangement Foundations

- **Linear and classical cycle indices & generating functions**: **J. P. S. Kung** (*Linear Algebra Appl.* **36**, 1981, 141–155) introduced the cycle index of $\mathrm{GL}_n(q)$, and **R. Stong** (*Adv. Appl. Math.* **9**, 1988, 167–199) developed its asymptotic statistics (these are two separate papers). **J. Fulman** (*J. Group Theory* **2**, 1999, 251–289; `arXiv:math/9712239`, Thms. 10, 12, 18) established the cycle indices for linear, symplectic, orthogonal, and unitary groups; **J. Fulman** (`arXiv:math/0003010`) gave probabilistic derivations including Steinberg's unipotent counts; **J. Fulman, P. M. Neumann, and C. E. Praeger** (*Mem. Amer. Math. Soc.* **176**, 2005, no. 830) unified matrix generating functions; earlier eigenvalue-free counts appear in **P. M. Neumann and C. E. Praeger** (*JLMS* **58**, 1998, 564–586).
- **Special unitary determinant Fourier sieve & odd-$q$ orthogonal asymptotics**: **J. R. Britnell** (*J. Group Theory* **9**, 2006, 547–569) established the determinant-character DFT cycle index of $\mathrm{SU}_n(q)$. **J. Fulman, D. Garzoni, and R. M. Guralnick** (`arXiv:2403.17291`, Thms. 2.4, 2.6, §5, Appendix) studied $\mathrm{SU}_n(q)$ determinant cosets and avoidance limits (their $q = 2, t = 1$ limit matches $F_2(1)$ and their Appendix specializes to $b_m$ in Section 5.4). **J. Fulman and R. M. Guralnick** (`subspace04_13_2015v2.pdf`, Thm. 9.24(1)) proved that in odd-$q$ $\Omega_{2n}^\pm(q)$, the asymptotic proportion of regular semisimple elements avoiding $\mathbb{F}_q$ is $\ge 0.348$ (qualitative large-rank density without a threshold-free finite-dimensional rational bound).
- **Classical-group conjugacy invariants and reality**: **G. E. Wall** (*J. Austral. Math. Soc.* **3**, 1963, 1–62) classified conjugacy classes and centralizers in unitary, symplectic, and orthogonal groups; **P. H. Tiep and A. E. Zalesski** (*J. Group Theory* **8**, 2005, 291–315) classified real classes in finite quasisimple groups; for all-real classes in $\mathrm{Sp}_{2n}(q)$ ($q \equiv 1 \pmod 4$), we use directly **M. J. Wonenburger** (*J. Math. Mech.* **16**, 1966, Thm. 2) as expounded in **C. R. Vinroot** (*A factorization in $\mathrm{GSp}(V)$*).
- **Character bounds and derangements**: **R. M. Guralnick, M. Larsen, and P. H. Tiep** (*Invent. Math.* **235**, 2024, 151–210, Thm. 1.3) established character-level bounds under centralizer hypotheses; **M. Larsen and P. H. Tiep** (*Ann. of Math.* **200**, 2024, 1–70, `arXiv:2403.09046`, Thm. 5.5, Cor. 5.6, Ex. 5.7) supplied the full geometric-support bound (1.7). **M. Larsen, A. Shalev, and P. H. Tiep** (*Trans. AMS* **377**, 2024, 863–885, Thm. A, Thm. 5.3, Cor. 5.4) proved bounded-rank large-field covering and constructed *distinct* two-subset counterexamples $ST$; their *Forum Math. Sigma* Theorem A covers large-rank derangements; **T. C. Burness and M. Fusari** (`arXiv:2409.01043`, Thm. E, Rem. 1.8) cataloged derangement bounds and the $P_1$ exclusion.

#### Tier 2: Direct Covering and Obstruction Precedents in Prior Literature

- **Transvections in products of cyclic linear classes**: **F. Bünger and K. Nielsen** (*Linear Algebra Appl.* **297**, 1999, Thm. 4.2), as cited in **K. Nielsen** (`arXiv:2509.26237v2`, Lemma 1.6(2)), proved that the product of two non-mutually-inverse cyclic invertible conjugacy classes of compatible determinant contains a transvection. Taking both classes equal already covers Step 2 of Theorem 2.1 below (non-self-reciprocal cyclic class self-squares contain a transvection); our matrix-determinant lemma proof is presented strictly as a short self-contained proof, not a new structural theorem.
- **Linear and symplectic cyclic class-product covering**: **K. Nielsen** (`arXiv:2606.17885v2`, 2026-08-11, Thm. 1.4, §4.2) proved that over any field $K$ and $n \ge 4$ ($n \ge 5$ if $K = \mathbb{F}_3$), the product of two $(m, n - m)$-cyclic conjugacy classes (without any semisimplicity assumption and permitting $m = 1$) covers all non-scalar matrices of compatible determinant. Separately, **K. Nielsen** (`arXiv:2509.26237v2`, 2026-05-20, Thm. 1.1(1), Ex. 1.2) proved that the product of two cyclic symplectic conjugacy classes covers all non-scalar symplectic transformations whenever $\dim U \ge 6$, as well as when $\dim U = 4$ over $K = \mathbb{F}_3$ or when both classes are triangulable; Example 1.2 ($\mathrm{Sp}_4(5)$) refutes general $4$-dimensional symplectic covering only.
- **Polynomial-rank Lipschitz obstruction, binary large-class covering, and coprime $\mathrm{PSL}$ counterexamples**: **O. Sheinfeld** (`arXiv:2609.22004v1`, 2026-09-18) established:
  - **Theorem 1.2, Lemma 6.1, Theorem 6.2, §2.5**: the polynomial-rank Lipschitz inequality, repeated reciprocal companion-block obstruction, and centralizer orders;
  - **Theorem 1.3 (§5)**: for $\mathrm{GL}_n(2)$, any conjugacy class $C$ of size $\ge |G|^{1 - \eta}$ satisfies $C C^{-1} \supseteq G \setminus T$; combined with our primary-class transvection bound $B_n$ and the elementary class-number bound $k(\mathrm{GL}_n(2)) \le 2^{2n}$, this **immediately implies** not only $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \to 0$ across all targets, but the sharper explicit exponential bound $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \le \max\{B_n, 2^{2n}|G|^{-\eta}\} \le 34 \cdot 2^{-n/2}/n$ for all sufficiently large $n$;
  - **Theorem 1.6, Theorem 8.2, Remark 8.3**: inverse-closed density $1/960$ in $\mathrm{SL}_n(5)$ for odd $n \ge 5$, extended in Remark 8.3 to fixed $q \ge 3$ with $\gcd(n, q - 1) = 1$.

#### Tier 3: Stratified Delimited Contributions of This Monograph

Building transparently upon Tiers 1 and 2, our contributions are stratified into **primary** structural breakthroughs and **secondary** explicit bounds / reusable tools:

- **Primary Contributions**:
  1. **Symplectic ternary counterexample (Theorem 4.2)**: Construction and proof of $\liminf_{n \to \infty} \alpha(\mathrm{PSp}_{2n}(3)) \ge 25/82944 > 0$, refuting the all-odd-$q$ zero-limit expectation for arbitrary normal subsets in projective symplectic groups, backed by a direct $51{,}840$-matrix second channel and exhaustive verification of the $80$-element $n = 2$ counterexample.
  2. **All-odd-$q$ inverse-closed symplectic zero limit and complete $\mathrm{PSL}_n(q)$ center-subsequence dichotomy (Theorems 4.1 and 3.2)**: Proof that $\alpha_{\mathrm{inv}}(\mathrm{PSp}_{2n}(q)) \to 0$ for every odd $q$ (with $\alpha = \alpha_{\mathrm{inv}} \to 0$ when $q \equiv 1 \pmod 4$) via strict hyperbolic cyclic pairs and Nielsen's symplectic covering theorem; and the exact dichotomy in $\mathrm{PSL}_n(q)$ ($q > 2$) separating $q - 1 \mid n$ ($\alpha_{\mathrm{inv}} \to 0$) from **all** partial-center dimensions $q - 1 \nmid n$ (uniform positive $\liminf$ via determinant-matched irreducible quadratics, without assuming determinant independence).
  3. **Projective unitary groups $\mathrm{PSU}_n(q)$ ($q + 1 \nmid n$) (Section 5)**: Clarification of the absence of $1$-dimensional characters on simple $\mathrm{PSU}_n(q)$, unconditional $5$-dimensional self-dual unitary-block construction over $\mathbb{F}_{q^{10}}$ (with rigorous convergence of self-dual unitary local factors), explicit all-$q$ finite-dimensional rational lower bound (with coprime coset rotation and the sharp $(2, 5, 2, 3)$ counter-stratum), and the sharp characteristic-$2$ enlarged-block bound $s_n \ge 1/99$ ($> 1/98$) for all $n \ge 2, 3 \nmid n$ with exact $C_3$ convolution table $s_2, \dots, s_{20}$, $D_0 = 3$ domination, and $B_{18}$ tail gap.
  4. **Centerless odd-characteristic orthogonal families (Section 6)**: Threshold-free finite-dimensional explicit rational lower bound $c_\Omega(q) > 0$ across all four centerless families via Cayley-transform bound $b \ge 19/864$, the $4$-dimensional dual-spinor hyperbolic calibrator $P = D \oplus D^\vee$, Burnside/Witt-extension second moment (with explicit degenerate-span extension inside non-degenerate $W_0$), and trace-norm models for $3 \le s \le 4$.
- **Secondary Explicit Bounds, Reusable Tools, and Exact Finite Certificates**:
  5. **Binary linear groups $\mathrm{GL}_n(2)$ (Section 2 & Section 7)**: Explicit transvection-avoiding primary-class envelope $\alpha_{\mathrm{inv}, T}(\mathrm{GL}_n(2)) \le B_n \le 34 \cdot 2^{-n/2}/n$ (for all $n \ge 2$), the consequence $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \le 34 \cdot 2^{-n/2}/n$ for large $n$ via Sheinfeld Thm. 1.3 alongside an independent Nielsen / smooth-generating-function proof of $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \to 0$, exact six-group finite spectra ($\mathrm{GL}_3(2)$–$\mathrm{GL}_6(2)$, $\mathrm{PSp}_2(5)$, $\mathrm{PSp}_4(3)$) across arbitrary, inverse-closed, and binary $T$-avoiding objectives, and the all-$n \ge 6$ non-inverse-closed lower bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$.

---

## 2. Binary Linear Groups $\mathrm{GL}_n(2)$: Inverse-Closed Exponential Decay, Derangement Covering, and Non-Inverse-Closed $\alpha \ge 5/24696$

### 2.1 Explicit Inverse-Closed Transvection-Avoiding Bound $\alpha_{\mathrm{inv}, T}(\mathrm{GL}_n(2)) \le 34 \cdot 2^{-n/2}/n$

**Theorem 2.1 (Primary-Class Obstruction and Explicit Transvection-Avoiding Upper Bound).**
*Let $S \subseteq \mathrm{GL}_n(2)$ ($n \ge 2$) be an inverse-closed normal subset whose square $S^2$ omits the transvection class $T$. Then every element of $S$ is primary (its minimal polynomial is a power of a single irreducible polynomial $P \in \mathbb{F}_2[X] \setminus \{X\}$), and no element of $S$ has an irreducible characteristic polynomial $P$ of degree $n$ with $P \neq P^*$, where $P^*(X) = X^{\deg P} P(X^{-1}) / P(0)$ denotes the monic reciprocal polynomial. Writing $m = \lfloor n/2 \rfloor$,*
$$\alpha_{\mathrm{inv}, T}\bigl(\mathrm{GL}_n(2)\bigr) \;\le\; B_n \;:=\; \frac{16 \cdot 2^{m - n}}{m} + \mathbf{1}_{2 \mid n} \frac{2^{n/2} + 1}{n (2^n - 1)} \;\le\; \frac{34 \cdot 2^{-n/2}}{n}. \tag{2.1}$$

*Proof.* We proceed in three steps.

**Step 1 (Coprime Sylvester shear — inverse closure required).** Suppose $z \in S$ is not primary. Then $z$ is conjugate to a block-diagonal matrix $A \oplus B$ where the minimal polynomials $\mu_A, \mu_B \in \mathbb{F}_2[X]$ are coprime ($\dim A = n_1 \ge 1$, $\dim B = n_2 \ge 1$). Consider the $\mathbb{F}_2$-linear endomorphism $L(D) = A D - D B$ on $M_{n_1 \times n_2}(\mathbb{F}_2)$. If $L(D) = 0$, then $A D = D B$, hence $f(A) D = D f(B)$ for every polynomial $f$; setting $f = \mu_A$ gives $0 = D \mu_A(B)$, and since $\gcd(\mu_A, \mu_B) = 1$, $\mu_A(B)$ is invertible, forcing $D = 0$. Thus $L$ is bijective. Choose any nonzero column vector $u \in \mathbb{F}_2^{n_1}$ and nonzero row vector $v \in (\mathbb{F}_2^{n_2})^\vee$, embedded into the first and second direct summands so that $v u = 0$ while $u v \neq 0$ has rank $1$. Then $t = I_n + u v \in T$ is a transvection, and
$$z t \;=\; \begin{pmatrix} A & A u v \\ 0 & B \end{pmatrix}.$$
Let $D \in M_{n_1 \times n_2}(\mathbb{F}_2)$ be the unique solution to $A D - D B = A u v$, and put $U = \bigl(\begin{smallmatrix} I_{n_1} & D \\ 0 & I_{n_2} \end{smallmatrix}\bigr) \in \mathrm{GL}_n(2)$. Direct multiplication shows $U^{-1} (z t) U = A \oplus B = z$, so $z t \in C_z \subseteq S$. Since $S$ is inverse-closed, $z^{-1} \in S$, and hence $t = z^{-1} (z t) \in S^2$, contradicting $T \cap S^2 = \emptyset$. Therefore every $z \in S$ is primary.

**Step 2 (Non-self-reciprocal irreducible cyclic classes self-square onto $T$; short self-contained proof of a special case of Bünger–Nielsen 1999, Thm. 4.2 / Nielsen `2509.26237v2`, Lem. 1.6(2)).** Suppose $A \in S$ has irreducible characteristic polynomial $P$ of degree $n$ with $P \neq P^*$, and set $B = A^{-1}$ (whose characteristic polynomial is $P^*$). Fix any nonzero column vector $u \in \mathbb{F}_2^n$; because $P^*$ is irreducible, $B u$ is a cyclic vector for $B$ (the vectors $B u, B^2 u, \dots, B^n u$ form a basis of $\mathbb{F}_2^n$). Consider the $\mathbb{F}_2$-linear map
$$\Phi : (\mathbb{F}_2^n)^\vee \longrightarrow \mathbb{F}_2[X]_{< n}, \qquad v \longmapsto v \operatorname{adj}(X I_n - B) B u.$$
If $\Phi(v) = 0$, expanding $v (X I_n - B)^{-1} B u = \sum_{j \ge 0} (v B^{j+1} u) X^{-j-1}$ at infinity shows $v B^{j+1} u = 0$ for all $0 \le j < n$, forcing $v = 0$ since $\{B^{j+1} u\}_{j=0}^{n-1}$ spans $\mathbb{F}_2^n$. By equality of dimensions, $\Phi$ is bijective. By the matrix determinant lemma,
$$\det\bigl(X I_n - B(I_n + u v)\bigr) \;=\; \det(X I_n - B) - v \operatorname{adj}(X I_n - B) B u \;=\; P^*(X) - \Phi(v).$$
Since $\deg(P^* - P) < n$, there is a unique row vector $v \in (\mathbb{F}_2^n)^\vee$ with $\Phi(v) = P^* - P$, giving $\det(X I_n - B(I_n + u v)) = P(X)$. Because $P \neq P^*$, we have $v \neq 0$. Evaluating at $X = 0$ gives $1 = P(0) = \det(B) \det(I_n + u v) = 1 + v u$ in $\mathbb{F}_2$, so $v u = 0$ and $t = I_n + u v \in T$ is a transvection. Since $P$ is irreducible, $B t$ is conjugate to $A$ (hence $B t \in C_A \subseteq S$), and $A (B t) = t \in C_A^2 \subseteq S^2$, a contradiction. (Note that this step does not even require inverse closure, as both factors $A$ and $B t$ lie in $C_A$; when $P = P^*$, the unique solution is $v = 0$ and the construction does not apply.)

**Step 3 (Exact primary-class mass and tightened radical-free bound $34$).** Fix an irreducible polynomial $P \in \mathbb{F}_2[X] \setminus \{X\}$ of degree $d \mid n$, set $k = n/d$, and put $Q = 2^d$. In the finite local ring $R_k = \mathbb{F}_2[X]/(P^k)$, lifting the simple roots of $Y^Q - Y$ (whose derivative is $-1$ in characteristic $2$) via Hensel's lemma embeds the residue field $\mathbb{F}_Q$ uniquely as Teichmüller representatives, with $P$ acting as a uniformizer; thus $R_k \cong \mathbb{F}_Q[t]/(t^k)$ as rings. Consequently, the conjugacy classes of $P$-primary matrices in $\mathrm{GL}_n(2)$ correspond bijectively to partitions $\lambda \vdash k$ with identical centralizer orders as nilpotent endomorphisms of $\mathbb{F}_Q^k$ of Jordan type $\lambda$. Summing over all $P$-primary classes gives total $\mathrm{GL}_n(2)$-mass $M_P(n) = N_k(Q) / |\mathrm{GL}_k(Q)|$, where $N_k(Q)$ is the number of nilpotent matrices in $M_k(\mathbb{F}_Q)$. Decomposing every $X \in M_k(\mathbb{F}_Q)$ uniquely via Fitting decomposition into its nilpotent part on an $i$-dimensional subspace and invertible part on a complementary $(k - i)$-dimensional subspace gives
$$\frac{Q^{k^2}}{|\mathrm{GL}_k(Q)|} \;=\; \sum_{i=0}^k \frac{N_i(Q)}{|\mathrm{GL}_i(Q)|} \quad \implies \quad M_P(n) \;=\; \frac{Q^{k^2}}{|\mathrm{GL}_k(Q)|} - \frac{Q^{(k-1)^2}}{|\mathrm{GL}_{k-1}(Q)|} \;=\; \frac{Q^{-k}}{\prod_{j=1}^k (1 - Q^{-j})}, \tag{2.2}$$
where $Q^{-k} = 2^{-n}$. For every $Q \ge 2$ and every $k \ge 1$,
$$\prod_{j=1}^k \bigl(1 - Q^{-j}\bigr) \;\ge\; \prod_{j=1}^\infty \bigl(1 - 2^{-j}\bigr) \;=\; \left(1 - \frac{1}{2}\right)\left(1 - \frac{1}{4}\right)\prod_{j=3}^\infty \bigl(1 - 2^{-j}\bigr) \;\ge\; \frac{1}{2} \cdot \frac{3}{4} \cdot \left(1 - \sum_{j=3}^\infty 2^{-j}\right) \;=\; \frac{9}{32} \;>\; \frac{1}{4},$$
so $M_P(n) < 4 \cdot 2^{-n}$.

We now sum over all admissible primary classes in $S$:
- **Proper divisors $d \mid n$ with $d < n$**: Necessarily $1 \le d \le m = \lfloor n/2 \rfloor$. The number of monic irreducibles of degree $d$ over $\mathbb{F}_2$ is at most $2^d / d$. We claim that for every integer $m \ge 1$,
  $$\sum_{d=1}^m \frac{2^d}{d} \;\le\; \frac{4 \cdot 2^m}{m}. \tag{2.3}$$
  *Base cases*: for $m = 1$, $2^1/1 = 2 \le 8$; for $m = 2$, $2^1/1 + 2^2/2 = 2 + 2 = \mathbf{4} \le 4 \cdot 4 / 2 = 8$. *Induction step ($m \ge 3$)*: assuming (2.3) for $m - 1$, we have
  $$\sum_{d=1}^m \frac{2^d}{d} \;\le\; \frac{4 \cdot 2^{m-1}}{m - 1} + \frac{2^m}{m} \;=\; \frac{2^m}{m}\left(\frac{2m}{m - 1} + 1\right) \;\le\; \frac{4 \cdot 2^m}{m},$$
  since $2m/(m - 1) \le 3 \iff 2m \le 3(m - 1) \iff m \ge 3$. Multiplying by $4 \cdot 2^{-n}$ bounds the total mass of all proper-divisor primary classes by $16 \cdot 2^{m - n}/m$.
- **Full-degree self-reciprocal irreducibles ($d = n > 1$, $P = P^*$)**: Let $\alpha \in \mathbb{F}_{2^n}^\times$ be a root of $P$. Since $\alpha = \alpha^{-1}$ in characteristic $2$ forces $\alpha = 1$ (excluded for $n > 1$), inversion $\alpha \mapsto \alpha^{-1}$ acts on the $n$-element Frobenius orbit of $\alpha$ as a non-identity involution in the cyclic group $\langle \mathrm{Frob} \rangle \cong C_n$. Hence $n = 2m$ must be **even** and $\alpha^{-1} = \alpha^{2^m}$, i.e., $\alpha^{2^m + 1} = 1$. Since each irreducible consumes $n$ roots, there are at most $(2^{n/2} + 1)/n$ such polynomials, and each defines a single Singer conjugacy class with centralizer $\mathbb{F}_{2^n}^\times$ of order $2^n - 1$, hence mass $1/(2^n - 1)$.

Adding both contributions yields $\alpha_{\mathrm{inv}, T}(\mathrm{GL}_n(2)) \le B_n$. Finally, we eliminate the radical cleanly in both parities:
- **Even $n = 2m$ ($m \ge 1$)**:
  $$n \cdot 2^{n/2} B_n \;=\; (2m) \cdot 2^m \cdot \frac{16 \cdot 2^{-m}}{m} + (2m) \cdot 2^m \cdot \frac{2^m + 1}{2m(2^{2m} - 1)} \;=\; 32 + \frac{2^m}{2^m - 1} \;\le\; 32 + 2 \;=\; 34$$
  (attained with equality at $n = 2$, $m = 1$, where $B_2 = 17/2$).
- **Odd $n = 2m + 1$ ($m \ge 1$)**:
  $$n \cdot 2^{n/2} B_n \;=\; (2m + 1) \cdot 2^{m + 1/2} \cdot \frac{16 \cdot 2^{-(m+1)}}{m} \;=\; \frac{16(2m + 1)}{m \sqrt{2}} \;\le\; 24\sqrt{2} \;<\; 34,$$
  since $(24\sqrt{2})^2 = 1152 < 1156 = 34^2$.

This proves (2.1) for every $n \ge 2$. (At $n = 2, \dots, 10$, the exact values of $B_n$ are $17/2, 4, 25/12, 1, 29/42, 1/3, 31/120, 1/8, 16/155$. Values exceeding $1$ at small $n$ are valid upper bounds; the constant $34$ is tight for the intermediate envelope $B_n$ at $n = 2$, not an optimal density constant for $\alpha_{\mathrm{inv}, T}$.) $\square$

---

### 2.2 Inverse-Closed Zero Limit Across All Targets: Exponential Shortcut via Sheinfeld and Independent Smooth-Block Proof

**Theorem 2.2 (Inverse-Closed Zero Limit and Exponential Upper Bound for $\mathrm{GL}_n(2)$).**
*As $n \to \infty$, $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \to 0$. More sharply, combining Theorem 2.1 with Sheinfeld (`arXiv:2609.22004v1`, Thm. 1.3), for all sufficiently large $n$ every inverse-closed normal subset satisfies*
$$\alpha_{\mathrm{inv}}\bigl(\mathrm{GL}_n(2)\bigr) \;\le\; \max\left\{ B_n,\; 2^{2n} \, |\mathrm{GL}_n(2)|^{-\eta} \right\} \;\le\; \frac{34 \cdot 2^{-n/2}}{n}, \tag{2.4}$$
*where $\eta > 0$ is the absolute constant of Sheinfeld Theorem 1.3.*

*Proof 1 (Direct exponential bound via Sheinfeld Thm. 1.3).* The rational canonical form of a matrix in $\mathrm{GL}_n(2)$ is a sequence of monic invariant factors $f_1 \mid f_2 \mid \dots \mid f_r$ whose degrees sum to $n$. Ignoring the divisibility constraints, there are $2^{n-1}$ compositions of $n$ and at most $2^d$ choices of monic polynomial of degree $d$ over $\mathbb{F}_2$, giving the elementary conjugacy-class-number upper bound
$$k\bigl(\mathrm{GL}_n(2)\bigr) \;\le\; 2^{n-1} \cdot 2^n \;<\; 2^{2n}.$$
Let $S \subset \mathrm{GL}_n(2)$ be inverse-closed with $S^2 \cup \{1\} \neq \mathrm{GL}_n(2)$. If $S^2$ omits a transvection, Theorem 2.1 gives $|S|/|\mathrm{GL}_n(2)| \le B_n$. If $S^2 = S S^{-1}$ omits a non-transvection $w \notin T \cup \{1\}$, then by **Sheinfeld** (`arXiv:2609.22004v1`, Thm. 1.3), no conjugacy class $C \subseteq S$ can satisfy $|C| \ge |\mathrm{GL}_n(2)|^{1 - \eta}$; summing over all classes in $S$ yields $|S|/|\mathrm{GL}_n(2)| \le k(\mathrm{GL}_n(2)) |\mathrm{GL}_n(2)|^{-\eta} \le 2^{2n} |\mathrm{GL}_n(2)|^{-\eta}$. Since $|\mathrm{GL}_n(2)| = \Theta(2^{n^2})$, we have $2^{2n} |\mathrm{GL}_n(2)|^{-\eta} = o(2^{-n/2}/n)$, proving (2.4) for all sufficiently large $n$.

*Proof 2 (Independent self-contained proof of $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \to 0$ via Nielsen Thm. 1.4 and smooth generating functions).* We retain this completely independent proof as a reusable tool that does not depend on Sheinfeld Thm. 1.3. Fix any $\varepsilon \in (0, 1)$, set $R = \max(2, \lceil \log_2(1/\varepsilon)/\gamma \rceil)$ with $\gamma$ from (1.7), and put $D = \max(3, 2R)$. For $n > 2R$, every target $w$ with $s(w) > R$ is covered by $S^2$ by Proposition 1.1 and Larsen–Tiep Corollary 5.6. Suppose $w \neq 1$ has $s(w) \le R$; then $r = \operatorname{rank}(w - I_n) = s(w) \le R$. In the primary decomposition of $w$, each nontrivial $1$-primary Jordan block of size $a \ge 2$ contributes $a - 1$ to $r$ and satisfies $a \le 2(a - 1)$, while every non-$1$ primary block contributes its entire dimension to $r$. Hence $w \sim w_0 \oplus I_{n - d_0}$ with $d_0 \le 2r \le 2R \le D$.

Call $z \in \mathrm{GL}_n(2)$ **good** if $z$ is non-primary and contains a cyclic primary summand $A = C_{P^a}$ of dimension $d_1 = a \deg P \ge D$. Choose any second cyclic primary summand $B = C_{Q^b}$ of $z$ with irreducible $Q \neq P$ ($d_2 = b \deg Q \ge 1$). By the Chinese Remainder Theorem, $A \oplus B$ is $(d_1, d_2)$-cyclic on $U$ of dimension $d_1 + d_2 \ge D + 1 \ge 4$, and $z^{-1}|_U$ is likewise $(d_1, d_2)$-cyclic. Embedding $w_0 \oplus I_{d_1 + d_2 - d_0}$ into $U$ gives a non-scalar element of $\mathrm{GL}(U)$ (the only scalar in $\mathrm{GL}(U)$ over $\mathbb{F}_2$ is $I_U$). By **Nielsen** (`arXiv:2606.17885v2`, Thm. 1.4, §4.2 — requiring no semisimplicity and allowing $d_2 = 1$), $C_{z|_U} C_{z^{-1}|_U}$ contains every non-scalar element of $\mathrm{GL}(U)$; cancelling the complementary summand $z|_{U^\perp}$ with $z^{-1}|_{U^\perp}$ yields $w \in C_z C_{z^{-1}} \subseteq S^2$.

It remains to verify that the proportion of **exceptional** (non-good) matrices vanishes as $n \to \infty$. An exceptional matrix is either:
1. **Primary**: summing $M_P(n) < 4 \cdot 2^{-n}$ over proper divisors (by Theorem 2.1, $\le 16 \cdot 2^{m-n}/m = O(2^{-n/2}/n)$) plus all full-degree irreducibles (at most $2^n/n$ classes, each of mass $1/(2^n - 1)$, giving $O(1/n)$) yields total primary mass $O(1/n + 2^{-n/2}/n) = o(1)$.
2. **Smooth ($D$-bounded primary blocks)**: every irreducible factor $P \neq X$ occurring in $z$ has $\deg P < D$ (an upper envelope, not an equivalence, since repeated small-degree blocks could also exceed $D$). Using (2.2) across independent primary components (Kung 1981 / Fulman 1999), the generating function for all matrices whose irreducible factors all have degree $< D$ is
   $$F_D(u) \;=\; \prod_{\substack{P \neq X \\ \deg P < D}} \prod_{j \ge 1} \left(1 - \frac{u^{\deg P}}{2^{j \deg P}}\right)^{-1}, \tag{2.5}$$
   where the single-factor identity $H(v) = \prod_{j \ge 1}(1 - v/Q^j)^{-1}$ follows coefficient-by-coefficient from $H(v/Q) = (1 - v/Q) H(v)$. Separating the $j = 1$ factors from the finite product over $j \ge 2$, the $j \ge 2$ product converges uniformly on compact subsets of $|u| < 4$ (hence is holomorphic there), while the $j = 1$ product contributes finitely many poles on $|u| = 2$, each of order $\le K := \#\{P \neq X : \deg P < D\}$ (with order exactly $K$ at $u = 2$). Subtracting the principal parts of all poles on $|u| = 2$ leaves a function holomorphic on $|u| < r$ for any $2 < r < 4$, so Cauchy's integral formula gives $[u^n] F_D(u) = O_D(n^{K - 1} 2^{-n}) = o(1)$.

Note carefully that the primary-class error $O(1/n + 2^{-n/2}/n)$ is kept strictly separate from the smooth-matrix error $O_D(n^{K-1} 2^{-n})$ (never absorbed into $n^{K-1} 2^{-n}$). For all sufficiently large $n$, the total exceptional density falls below $\varepsilon$, so every inverse-closed $S$ of density $\ge \varepsilon$ contains a good element $z$ and covers every non-identity target. Hence $\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \to 0$. $\square$

---

### 2.3 Derangement Covering $D_n^2 = \mathrm{GL}_n(2)$ for All $n \ge 3$

Let $D_n = \{ g \in \mathrm{GL}_n(2) : \det(g - I_n) \neq 0 \}$ be the inverse-closed normal subset of derangements (density $\to \prod_{j \ge 1}(1 - 2^{-j}) \approx 0.2888$). Despite its large density, $D_n^2 = \mathrm{GL}_n(2)$ for every $n \ge 3$:
1. **Elementary self-contained transvection induction (all $n \ge 3$)**: Encoding an $n \times n$ binary matrix by its $n$ row bitmasks $(r_0, \dots, r_{n-1})$ (bit $j$ of $r_i$ is entry $(i, j)$), direct binary multiplication verifies that $A = (7, 5, 1), B = (4, 1, 6) \in D_3$ satisfy $A B = I_3 + E_{01}$; $A = (9, 7, 13, 6), B = (10, 15, 7, 9) \in D_4$ satisfy $A B = I_4 + E_{01}$; and the $2 \times 2$ induction block $C = (2, 3), C^{-1} = (3, 1) \in D_2$ satisfies $C C^{-1} = I_2$. Appending $C$ to $A$ and $C^{-1}$ to $B$ inductively covers the transvection class for all $n \ge 3$.
2. **Full covering $D_n^2 = \mathrm{GL}_n(2)$ (all $n \ge 3$)**: For every $n \ge 5$, choosing irreducible binary polynomials of distinct degrees $2$ and $n - 2$ gives a $(2, n - 2)$-cyclic derangement class whose square covers all non-identity elements by Nielsen (`arXiv:2606.17885v2`, Thm. 1.4), while $1 = g g^{-1} \in D_n^2$. (At $n = 4$, two degree-$2$ blocks cannot be coprime over $\mathbb{F}_2$.) For $n = 3, 4, 5$, summing the exact class-multiplication tensors of Section 7 gives strictly positive minimum representation counts across every target $h \in \mathrm{GL}_n(2)$:
   $$\min_{h \in \mathrm{GL}_n(2)} \#\{(a, b) \in D_n^2 : ab = h\} \;=\; \begin{cases} 12 & (n = 3), \\ 1568 & (n = 4), \\ 807168 & (n = 5). \end{cases} \tag{2.6}$$

---

### 2.4 Non-Inverse-Closed Uniform Lower Bound $\alpha(\mathrm{GL}_n(2)) \ge 5/24696$ ($n \ge 6$)

In sharp contrast to Theorem 2.2 ($\alpha_{\mathrm{inv}}(\mathrm{GL}_n(2)) \to 0$), dropping inverse closure yields a uniform positive lower bound for every $n \ge 6$. Using Sheinfeld's polynomial-rank Lipschitz lemma and repeated reciprocal companion-block mechanism (`arXiv:2609.22004v1`, §§2.5, 6), consider the mutually reciprocal irreducible binary cubics
$$p(X) \;=\; X^3 + X + 1, \qquad p^\vee(X) \;=\; X^3 + X^2 + 1, \tag{2.7}$$
let $C \in \mathrm{GL}_3(2)$ be the companion matrix of $p(X)$, and for every $n \ge 6$ define the (non-inverse-closed) normal subset
$$S_n \;:=\; \Bigl\{ g \in \mathrm{GL}_n(2) \;:\; g \sim C \oplus C \oplus W,\;\; W \in \mathrm{GL}_{n - 6}(2) \text{ has neither } p \text{ nor } p^\vee \text{ as a primary factor} \Bigr\}. \tag{2.8}$$

**Theorem 2.3 (Uniform All-$n \ge 6$ Non-Inverse-Closed Binary Linear Lower Bound).**
*For every integer $n \ge 6$, the normal subset $S_n \subset \mathrm{GL}_n(2)$ omits the entire transvection class $T$ from $S_n^2$ and satisfies*
$$\alpha\bigl(\mathrm{GL}_n(2)\bigr) \;\ge\; \frac{|S_n|}{|\mathrm{GL}_n(2)|} \;\ge\; \frac{5}{24696}, \qquad \lim_{n \to \infty} \frac{|S_n|}{|\mathrm{GL}_n(2)|} \;=\; \frac{1}{3528} \prod_{j \ge 1} \bigl(1 - 8^{-j}\bigr)^2. \tag{2.9}$$
*Consequently, $\liminf_{n \to \infty} \alpha(\mathrm{GL}_n(2)) \ge 5/24696 > 0$.*

*Proof.*
1. **Transvection exclusion (Sheinfeld's polynomial-rank Lipschitz bound)**: For any $A, D \in M_n(\mathbb{F}_2)$ and any $p(X) = \sum_{r=0}^d c_r X^r$ of degree $d$, telescoping $A^r - D^r = \sum_{j=0}^{r-1} A^{r-1-j}(A - D) D^j$ and grouping by rightmost powers of $D$ yields $\operatorname{rank}(p(A) - p(D)) \le d \operatorname{rank}(A - D)$. If $A, B \in S_n$ satisfy $A B = t \in T$, set $D = B^{-1}$. Then $\operatorname{rank}(A - D) = \operatorname{rank}((t - I_n) D) = 1$, so $\operatorname{rank}(p(A) - p(D)) \le 3$. Yet $\dim \ker p(A) = 6$ (from $C \oplus C$), while $B$ has no $p^\vee$-primary component so $D = B^{-1}$ has no $p$-primary component and $p(D)$ is invertible; restricting $p(A) - p(D)$ to $\ker p(A)$ gives rank $6 > 3$, contradiction.
2. **Exact density factorization**: The primary decomposition $\mathbb{F}_2^n = \ker p(g) \oplus \operatorname{im} p(g)$ is canonical, and the centralizer of $C \oplus C$ in $\mathrm{GL}_6(2)$ is $\mathrm{GL}_2(8)$ of order $(8^2 - 1)(8^2 - 8) = 3528$. Thus $|S_n|/|\mathrm{GL}_n(2)| = \Pr(W \in \mathrm{GL}_m(2) \text{ avoids } p, p^\vee) / 3528$ ($m = n - 6$).
3. **Six-line first-moment avoidance bound ($\ge 5/7$ for every $m \ge 0$)**: For $m < 3$, the avoidance probability is $1 \ge 5/7$. For $m \ge 3$ and uniformly random $W \in \mathrm{GL}_m(2)$, let $N_p(W)$ count injective linear maps $f : \mathbb{F}_2^3 \hookrightarrow \mathbb{F}_2^m$ satisfying $W f = f C$. Since $\mathrm{GL}_m(2)$ acts transitively on $\operatorname{Inj}(\mathbb{F}_2^3, \mathbb{F}_2^m)$, each fixed $f$ satisfies $\Pr(W f = f C) = 1 / |\operatorname{Inj}(\mathbb{F}_2^3, \mathbb{F}_2^m)|$, so linearity of expectation gives $\mathbb{E}[N_p(W)] = 1$. Whenever $W$ has a $p$-primary component, it contains a simple $\mathbb{F}_2[X]/(p) \cong \mathbb{F}_8$-submodule, and precomposing with $\mathbb{F}_8^\times$ yields at least $7$ distinct embeddings ($N_p(W) \ge 7$). By Markov's inequality, $\Pr(p \mid \chi_W) \le 1/7$, and similarly $\Pr(p^\vee \mid \chi_W) \le 1/7$; the union bound gives avoidance probability $\ge 1 - 1/7 - 1/7 = 5/7$ (exact at $m = 3$, where $120/168 = 5/7$). Dividing by $3528$ yields $5/24696$, and Fulman's $\mathrm{GL}_m(2)$ cycle index gives the limiting density of the family $S_n$ (this does not assert that $\lim_{n \to \infty} \alpha(\mathrm{GL}_n(2))$ itself exists). $\square$

---

## 3. Complete Center-Subsequence Dichotomy for $\mathrm{PSL}_n(q)$ ($q > 2$ Fixed)

Fix a prime power $q > 2$. Let $Z = Z(\mathrm{SL}_n(q)) = \{ a I_n : a \in \mathbb{F}_q^\times,\; a^n = 1 \}$, of order $\gcd(n, q - 1)$. Any normal subset of $\mathrm{PSL}_n(q) = \mathrm{SL}_n(q)/Z$ pulls back to a $Z$-saturated normal subset of $\mathrm{SL}_n(q)$ of identical density.

### 3.1 Finite Local-Factor Independence Lemma

**Lemma 3.1 (Finite Local-Factor Asymptotic Independence and Parity Sieve in $\mathrm{GL}_n(q)$).**
*Fix a finite set $E$ of monic irreducible polynomials $P \in \mathbb{F}_q[X] \setminus \{X\}$, and assign to each $P \in E$ a primary partition $\lambda_P$ with generating monomial $m_P(u) = c_P u^{|\lambda_P| \deg P}$. In $\mathrm{GL}_n(q)$, let $L_P(u) = \prod_{j \ge 1}(1 - u^{\deg P}/q^{j \deg P})^{-1}$ be the local cycle-index factor. Then as $n \to \infty$, the probability that a uniformly random $g \in \mathrm{GL}_n(q)$ has exact $P$-primary type $\lambda_P$ for every $P \in E$ converges to*
$$\prod_{P \in E} \frac{c_P}{L_P(1)}. \tag{3.1}$$
*In particular, for every fixed integer $D \ge 2$, the probability that a random $g \in \mathrm{SL}_n(q)$ possesses **two distinct** irreducible polynomials $P_1, P_2$ of degrees $\deg P_1, \deg P_2 \ge D$ each appearing as a **multiplicity-$1$ simple primary block** (so the full $P_i$-primary part of $g$ is $C_{P_i}$) tends to $1$ as $n \to \infty$.*

*Proof.* By the cycle index of $\mathrm{GL}_n(q)$ (Kung 1981; Stong 1988; Fulman 1999), the unrestricted probability generating function is $\sum_{n \ge 0} u^n = (1 - u)^{-1}$. Replacing the local factor $L_P(u)$ by $m_P(u)$ for each $P \in E$ produces the generating function $H(u)/(1 - u)$, where $H(u) = \prod_{P \in E} m_P(u) / L_P(u)$ is holomorphic on a disk $|u| < r_0$ with $r_0 > 1$ (since $L_P(u)^{-1} = \prod_{j \ge 1}(1 - u^{\deg P}/q^{j \deg P})$ is entire). Because $[u^n] (H(u)/(1 - u))$ is the $n$-th partial sum of the absolutely convergent series $H(1) = \sum_{k \ge 0} [u^k] H(u)$, the probability converges to $H(1) = \prod_{P \in E} c_P / L_P(1)$, establishing (3.1).

For a single irreducible $P$ of degree $d$, the exact multiplicity-$1$ simple block $C_P$ has centralizer $\mathbb{F}_{q^d}^\times$ of order $q^d - 1$, so $c_P = 1/(q^d - 1)$ and its limiting probability is $p_P := L_P(1)^{-1}/(q^d - 1)$. Since $L_P(1)^{-1} = \prod_{j \ge 1}(1 - q^{-jd}) \ge 1 - \sum_{j \ge 1} q^{-jd} = 1 - (q^d - 1)^{-1}$, for all sufficiently large $d$ we have $p_P \ge q^{-d}/2$. By Möbius inversion, the number of monic irreducibles of degree $d$ over $\mathbb{F}_q$ is at least $(q^d - \sum_{j \le d/2} q^j)/d \sim q^d/d$, so both the even-degree sum $\sum_{2 \mid d,\, d \ge D} \sum_{\deg P = d} p_P$ and the odd-degree sum $\sum_{2 \nmid d,\, d \ge D} \sum_{\deg P = d} p_P$ diverge.

To avoid exchanging two infinite limits, fix any tolerance $\eta > 0$. Choose **fixed finite** subsets $E_{\mathrm{even}}, E_{\mathrm{odd}}$ of irreducibles of even and odd degrees $\ge D$ such that $\prod_{P \in E_{\mathrm{even}}}(1 - p_P) < \eta$ and $\prod_{P \in E_{\mathrm{odd}}}(1 - p_P) < \eta$. Applying (3.1) to the fixed finite set $E_{\mathrm{even}}$ (with complement probabilities $1 - p_P$) shows that for all sufficiently large $n$, the $\mathrm{GL}_n(q)$-probability that $g$ misses every $P \in E_{\mathrm{even}}$ as a multiplicity-$1$ simple block is $< 2\eta$, and likewise $< 2\eta$ for $E_{\mathrm{odd}}$. By the union bound, the failure probability in $\mathrm{GL}_n(q)$ is $< 4\eta$. Conditioning on $\det(g) = 1$ (index $q - 1$ in $\mathrm{GL}_n(q)$, without asserting independence in $\mathrm{SL}_n(q)$) multiplies the failure probability by at most $q - 1$, giving $< 4(q - 1)\eta$. Since $\eta > 0$ is arbitrary, the claim follows. $\square$

---

### 3.2 Complete Dichotomy Theorem for $\mathrm{PSL}_n(q)$

**Theorem 3.2 (Exact Center-Subsequence Dichotomy for $\mathrm{PSL}_n(q)$, Fixed $q > 2$).**
*Fix a prime power $q > 2$.*
1. *(Full-center subsequence) Along dimensions satisfying $q - 1 \mid n$,*
   $$\lim_{\substack{n \to \infty \\ q - 1 \mid n}} \alpha_{\mathrm{inv}}\bigl(\mathrm{PSL}_n(q)\bigr) \;=\; 0. \tag{3.2}$$
2. *(All partial-center dimensions) Along **all** dimensions satisfying $q - 1 \nmid n$ (not merely $\gcd(n, q - 1) = 1$),*
   $$\liminf_{\substack{n \to \infty \\ q - 1 \nmid n}} \alpha_{\mathrm{inv}}\bigl(\mathrm{PSL}_n(q)\bigr) \;\ge\; \frac{q - 1}{|\mathrm{GL}_2(q)| \, (q^2 - 1)} \prod_{P \in E} L_P(1)^{-1} \;>\; 0, \tag{3.3}$$
   *where $E$ is a fixed finite set of $2(q - 1)$ linear and quadratic irreducible polynomials specified below. Consequently, the full sequence $\alpha_{\mathrm{inv}}(\mathrm{PSL}_n(q))$ neither tends to $0$ nor possesses a limit as $n \to \infty$.*

*Proof.*

**Part (1): $q - 1 \mid n$.** Fix $\varepsilon \in (0, 1)$, let $S \subset \mathrm{SL}_n(q)$ be a $Z$-saturated inverse-closed normal subset with $|S|/|\mathrm{SL}_n(q)| \ge \varepsilon$, and set $R = \max(2, \lceil \log_q(1/\varepsilon)/\gamma \rceil)$ with $\gamma$ from (1.7), and $D = \max(5, 2R + 1)$. For $n$ sufficiently large (in particular $n > 2R$ and $\mathrm{SL}_n(q)$ perfect), every target $w \in \mathrm{SL}_n(q)$ with $s(w) > R$ lies in $S^2$ by Proposition 1.1 and Larsen–Tiep Corollary 5.6.

By Lemma 3.1, for all sufficiently large $n$, $S$ contains an element $z$ possessing two distinct multiplicity-$1$ simple primary blocks $A_1 = C_{P_1}$ and $A_2 = C_{P_2}$ with $d_1 = \deg P_1 \ge D$ and $d_2 = \deg P_2 \ge D$; let $U$ be the direct sum of their two primary subspaces ($\dim U = d_1 + d_2 \ge 2D \ge 10$) and $U^\perp$ the remaining primary complement, so $z = z_U \oplus z_{U^\perp}$ where $z_U = A_1 \oplus A_2$ is $(d_1, d_2)$-cyclic.

Now let $w \in \mathrm{SL}_n(q) \setminus Z$ have $s(w) \le R$. Since $n > 2R$, its maximal geometric eigenspace has unique eigenvalue $a \in \mathbb{F}_q^\times$. Because $q - 1 \mid n$, we have $a^n = 1$, so $a I_n \in Z$; replacing $w$ by $w' = a^{-1} w \in \mathrm{SL}_n(q) \setminus Z$ (and using $Z$-saturation of $S$ at the end) reduces to the case where $\operatorname{rank}(w' - I_n) = s(w) \le R$. As in Section 2.2, $w'$ is $\mathrm{GL}_n(q)$-conjugate to $v = v_0 \oplus I_{n - d_0}$ with $d_0 \le 2R < D$: explicitly, there exists $h \in \mathrm{GL}_n(q)$ such that $w' = h v h^{-1}$, where $v = v_U \oplus I_{U^\perp}$ acts on $U$ with $\det(v_U) = \det(w') = 1$ and is non-scalar on $U$ (since $v_U$ has a nonzero fixed subspace inside $U$ of dimension $d_1 + d_2 - d_0 \ge D + 1 > 0$ and is not $I_U$ because $w' \notin Z$).

By **Nielsen** (`arXiv:2606.17885v2`, Thm. 1.4, applied on $U$ with $\dim U \ge 10$), there exist $g_1, g_2 \in \mathrm{GL}(U)$ such that $(g_1 z_U g_1^{-1})(g_2 z_U^{-1} g_2^{-1}) = v_U$. Extending $g_1, g_2$ by the identity on $U^\perp$ (where $z_{U^\perp}$ and $z_{U^\perp}^{-1}$ cancel directly) yields
$$\bigl((h g_1) z (h g_1)^{-1}\bigr)\bigl((h g_2) z^{-1} (h g_2)^{-1}\bigr) \;=\; h v h^{-1} \;=\; w'.$$
It remains to adjust both conjugators $h g_1, h g_2 \in \mathrm{GL}_n(q)$ into $\mathrm{SL}_n(q)$ without altering the product. Because $A_1 = C_{P_1}$ appears with multiplicity $1$ as the complete $P_1$-primary component of $z$, the centralizer $C_{\mathrm{GL}_n(q)}(z) = C_{\mathrm{GL}_n(q)}(z^{-1})$ contains the field-multiplication torus $\mathbb{F}_{q^{d_1}}^\times$ acting on the $P_1$-block and as the identity elsewhere. Its determinant map is the finite-field norm $N_{\mathbb{F}_{q^{d_1}}/\mathbb{F}_q} : \mathbb{F}_{q^{d_1}}^\times \twoheadrightarrow \mathbb{F}_q^\times$, which is surjective. Choose $c_1, c_2 \in C_{\mathrm{GL}_n(q)}(z)$ independently with $\det(c_i) = \det(h g_i)^{-1}$ ($i = 1, 2$), and put $k_i = (h g_i) c_i \in \mathrm{SL}_n(q)$. Because $c_i$ commutes with $z$ and $z^{-1}$, each conjugated factor is **preserved individually**:
$$(k_1 z k_1^{-1})(k_2 z^{-1} k_2^{-1}) \;=\; \bigl((h g_1) z (h g_1)^{-1}\bigr)\bigl((h g_2) z^{-1} (h g_2)^{-1}\bigr) \;=\; w'.$$
Thus $w' \in C_z^{\mathrm{SL}} C_{z^{-1}}^{\mathrm{SL}} \subseteq S^2$, and by $Z$-saturation $w = (a I_n) w' \in S^2$. Therefore $\alpha_{\mathrm{inv}}(\mathrm{PSL}_n(q)) \to 0$ along $q - 1 \mid n$.

**Part (2): $q - 1 \nmid n$.** Because $q - 1 \nmid n$, there exists $\lambda \in \mathbb{F}_q^\times$ with $\lambda^n \neq 1$, so $\lambda I_n \notin Z$. Define the non-central target
$$w \;=\; \operatorname{diag}\bigl(\lambda^{-(n-1)}, \lambda, \dots, \lambda\bigr) \;\in\; \mathrm{SL}_n(q) \setminus Z, \qquad \operatorname{rank}(w - \lambda I_n) \;=\; 1.$$
Let $S_0 \subset \mathrm{SL}_n(q)$ be the set of all matrices whose unique $\mathbb{F}_q$-eigenvalue is $1$, with $\dim \ker(g - I_n) \ge 2$, and set $S = Z S_0 \subset \mathrm{SL}_n(q)$. Inversion maps $\mathbb{F}_q$-eigenvalues to their inverses while preserving $\dim \ker(g - I_n)$, so $S_0$ and $S$ are normal, inverse-closed, and $Z$-saturated. Suppose $x, y \in S_0$ and $z_0 \in Z$ satisfy $x y = z_0 w$. Writing $y - \lambda z_0 x^{-1} = x^{-1}(z_0 w - \lambda z_0 I_n)$ shows $\operatorname{rank}(y - \lambda z_0 x^{-1}) = 1$. Since $\lambda z_0 \neq 1$ (as $\lambda \notin Z$) and $\dim \ker(\lambda z_0 x^{-1} - \lambda z_0 I_n) = \dim \ker(x - I_n) \ge 2$, the matrix $y$ must still have a nontrivial $(\lambda z_0)$-eigenspace of dimension $\ge 1$, contradicting $y \in S_0$. Hence $w Z \notin (S/Z)^2$.

To lower-bound $|S|/|\mathrm{SL}_n(q)|$ uniformly across **all** $q - 1 \nmid n$ without assuming determinant independence, observe that the field norm $N_{\mathbb{F}_{q^2}/\mathbb{F}_q} : \mathbb{F}_{q^2}^\times \twoheadrightarrow \mathbb{F}_q^\times$ has fibers of size $q + 1 > 2$, whereas at most $2$ elements $\xi \in \mathbb{F}_q^\times$ satisfy $\xi^2 = \delta^{-1}$ (valid in both odd and even characteristic $q > 2$). Thus for each $\delta \in \mathbb{F}_q^\times$, there exists a monic irreducible quadratic $Q_\delta \in \mathbb{F}_q[X]$ with constant term $Q_\delta(0) = \delta^{-1}$ (so its companion matrix $B_\delta \in \mathrm{GL}_2(q)$ has $\det(B_\delta) = \delta^{-1}$ and no $\mathbb{F}_q$-eigenvalues), and distinct $\delta$ yield distinct polynomials $Q_\delta$. Let
$$E \;=\; \{ X - c : c \in \mathbb{F}_q^\times \} \;\cup\; \{ Q_\delta : \delta \in \mathbb{F}_q^\times \} \qquad (|E| = 2(q - 1)).$$
For every $n \ge 4$ and every $h \in \mathrm{GL}_{n-4}(q)$ avoiding all primary factors in $E$, put $\delta = \det(h)$ and form the direct sum $I_2 \oplus B_\delta \oplus h \in S_0$. Because the three blocks $I_2$, $B_\delta$, and $h$ have pairwise coprime minimal polynomials, the primary decomposition is canonically recovered from the matrix itself; the centralizers of $I_2$ and $B_\delta$ have orders $|\mathrm{GL}_2(q)|$ and $q^2 - 1$, respectively. Summing over all $\mathrm{GL}_n(q)$-conjugates of such matrices and normalizing by $|\mathrm{GL}_n(q)|/|\mathrm{SL}_n(q)| = q - 1$ yields
$$\frac{|S|}{|\mathrm{SL}_n(q)|} \;\ge\; \frac{|S_0|}{|\mathrm{SL}_n(q)|} \;\ge\; \frac{q - 1}{|\mathrm{GL}_2(q)|(q^2 - 1)} \, \Pr\bigl(h \in \mathrm{GL}_{n - 4}(q) \text{ avoids } E\bigr).$$
(Note that this inequality gives a uniform lower bound on $\liminf$; we do not claim equality with $|S_0|/|\mathrm{SL}_n(q)|$.) Applying Lemma 3.1 to $E$ gives $\Pr(h \text{ avoids } E) \to \prod_{P \in E} L_P(1)^{-1} > 0$, proving (3.3). Since both subsequences $q - 1 \mid n$ and $q - 1 \nmid n$ are infinite, $\alpha_{\mathrm{inv}}(\mathrm{PSL}_n(q))$ has no limit as $n \to \infty$. $\square$

---

## 4. Projective Symplectic Groups $\mathrm{PSp}_{2n}(q)$ ($q$ Odd): Inverse-Closed Zero Limit vs. Arbitrary Normal Counterexample at $q = 3$

Let $q$ be an odd prime power and let $(V, \langle \cdot, \cdot \rangle)$ be a $2n$-dimensional non-degenerate alternating space over $\mathbb{F}_q$ with isometry group $\mathrm{Sp}_{2n}(q)$ and center $Z = \{\pm I_{2n}\}$, so $\mathrm{PSp}_{2n}(q) = \mathrm{Sp}_{2n}(q)/\{\pm I_{2n}\}$.

### 4.1 All-Odd-$q$ Inverse-Closed Zero Limit and Reality Collapse for $q \equiv 1 \pmod 4$

**Theorem 4.1 (Universal Odd-$q$ Inverse-Closed Zero Limit in $\mathrm{PSp}_{2n}(q)$ and $q \equiv 1 \pmod 4$ Equivalence).**
*For every fixed odd prime power $q$,*
$$\lim_{n \to \infty} \alpha_{\mathrm{inv}}\bigl(\mathrm{PSp}_{2n}(q)\bigr) \;=\; 0. \tag{4.1}$$
*Moreover, when $q \equiv 1 \pmod 4$, every conjugacy class of $\mathrm{Sp}_{2n}(q)$ is real, so $\alpha(\mathrm{PSp}_{2n}(q)) = \alpha_{\mathrm{inv}}(\mathrm{PSp}_{2n}(q))$ for every $n \ge 1$, and consequently $\lim_{n \to \infty} \alpha(\mathrm{PSp}_{2n}(q)) = 0$ across all normal subsets.*

*Proof.* Fix $\varepsilon \in (0, 1)$, let $S \subset \mathrm{Sp}_{2n}(q)$ be a $\{\pm I\}$-saturated inverse-closed normal subset of density $\ge \varepsilon$, and set $R = \max(2, \lceil \log_q(1/\varepsilon)/\gamma \rceil)$ with $\gamma$ from (1.7). By Proposition 1.1 and Larsen–Tiep Corollary 5.6, for $n$ sufficiently large every target $w \in \mathrm{Sp}_{2n}(q)$ with $s(w) > R$ lies in $S^2$.

**Step 1 (Non-degenerate symplectic embedding of bounded-support targets).** Let $w \in \mathrm{Sp}_{2n}(q) \setminus \{\pm I\}$ have $s(w) \le R$, and assume $2n > 2R$. By Section 1.2, the unique eigenvalue with eigenspace dimension $> n$ is $\pm 1$; multiplying $w$ by $-I$ if needed (using $\{\pm I\}$-saturation of $S$), we may assume $F := \ker(w - I_{2n})$ has codimension $s = s(w) \le R$. Crucially, $F$ need not be non-degenerate. Put $K = \operatorname{rad}(F) = F \cap F^\perp$; then $j := \dim K \le \dim F^\perp = s$. Lifting a symplectic basis of the non-degenerate alternating quotient $F/K$ into $F$ produces a non-degenerate subspace $E \subseteq F$ with $F = E \perp K$. Since $w$ fixes $E$ pointwise, $w$ stabilizes the non-degenerate orthogonal complement $E^\perp$, whose dimension satisfies
$$\dim E^\perp \;=\; 2n - \dim E \;=\; 2n - (\dim F - j) \;=\; s + j \;\le\; 2s \;\le\; 2R.$$
Because all non-degenerate alternating spaces of the same even dimension are isometric, Witt's theorem embeds $E^\perp$ (extended by an identity hyperbolic complement) into **any** non-degenerate symplectic block $U \subset V$ of even dimension $\dim U \ge 2R + 2$. In particular, on $U$ the embedded target $w_U$ fixes a nonzero subspace of dimension $\ge 2$ while remaining non-identity (as $w \notin \{\pm I\}$), so $w_U$ is **never scalar** (neither $+I_U$ nor $-I_U$).

**Step 2 (Asymptotic ubiquity of a large strictly hyperbolic cyclic block via Fulman's reciprocal-pair sieve).** For any monic irreducible $P \in \mathbb{F}_q[X] \setminus \{X\}$ of degree $d$ with $P \neq P^*$, if a symplectic matrix $z \in \mathrm{Sp}_{2n}(q)$ has $P$-primary component $V_P$ and $P^*$-primary component $V_{P^*}$ each consisting of a single simple block ($C_P$ and $C_{P^*}$), then because $z$ preserves $\langle \cdot, \cdot \rangle$, non-trivial pairing can occur only between reciprocal primary components. Hence both $V_P$ and $V_{P^*}$ are totally isotropic and dually paired, forming a non-degenerate $2d$-dimensional symplectic subspace $U = V_P \oplus V_{P^*}$ on which $z|_U \sim C_P \oplus C_P^{-T}$. Since $\gcd(P, P^*) = 1$, $z|_U$ (and likewise $z^{-1}|_U$) is cyclic with minimal polynomial $P P^*$, i.e., **strictly hyperbolic** (not merely semisimple).

In **Fulman** (*J. Group Theory* **2**, 1999, `arXiv:math/9712239`, Thm. 12), re-indexed in the half-dimension variable $u$ (replacing $u^{2n}$ by $u^n$), each **unordered** non-self-reciprocal pair $\{P, P^*\}$ of degree $d$ contributes a **single** local factor $L_P(u) = \prod_{j \ge 1}(1 - u^d/q^{jd})^{-1}$ (identical to the $\mathrm{GL}$ factor, because the actions on $V_P$ and $V_{P^*}$ determine each other via duality, yielding a single centralizer $\mathrm{GL}_1(\mathbb{F}_{q^d}) = \mathbb{F}_{q^d}^\times$ of order $q^d - 1$). The unrestricted symplectic generating function is $(1 - u)^{-1}$, so the exact same fixed-finite-truncation argument of Lemma 3.1 gives asymptotic independence of any finite collection of unordered pairs $\{P, P^*\}$, with limiting probability $p_{\{P, P^*\}} = L_P(1)^{-1}/(q^d - 1) \ge q^{-d}/2$ for large $d$ that a pair occurs as a multiplicity-$1$ strictly hyperbolic block.

For every **odd** integer $d > 1$, there are **no** self-reciprocal irreducibles of degree $d$ over $\mathbb{F}_q$ (as inversion cannot be a nontrivial involution in a cyclic Frobenius orbit of odd order $d$, and $\alpha = \alpha^{-1} \implies \alpha = \pm 1$ has degree $1$). Hence the number of unordered non-self-reciprocal pairs of odd degree $d$ is asymptotically $q^d / (2d)$, and the sum of probabilities $\sum_{\text{odd } d \ge \max(3, R + 1)} \sum_{\{P, P^*\}} p_{\{P, P^*\}}$ diverges (asymptotically at least a positive constant multiple of $\sum_{\text{odd } d} 1/(4d)$). Choosing a fixed finite set of odd-degree pairs with $d \ge \max(3, R + 1)$ (so $\dim U = 2d \ge \max(6, 2R + 2)$) and letting $n \to \infty$ proves that the proportion of elements in $\mathrm{Sp}_{2n}(q)$ lacking such a strictly hyperbolic cyclic block $U$ tends to $0$. (Observe that this cannot be reduced to smoothness alone, since a matrix with a large *self-reciprocal* irreducible factor need not possess a strictly hyperbolic block.)

**Step 3 (Symplectic covering and $q \equiv 1 \pmod 4$ reality).** For $n$ sufficiently large, $S$ contains an element $z = z_U \perp z_{U^\perp}$ with strictly hyperbolic cyclic block $z_U$ of even dimension $\dim U = 2d \ge \max(6, 2R + 2)$. By **K. Nielsen** (`arXiv:2509.26237v2`, Thm. 1.1(1)), the product of two cyclic symplectic conjugacy classes covers every non-scalar symplectic transformation whenever $\dim U \ge 6$ (note that Nielsen's Theorem 1.1(1) also covers $\dim U = 4$ over $K = \mathbb{F}_3$ and the case where both classes are triangulable, whereas Example 1.2 in $\mathrm{Sp}_4(5)$ refutes universal covering only for general $4$-dimensional classes; our condition $\dim U \ge 6$ serves as a uniform sufficient hypothesis valid for all odd $q$). Applying Nielsen's theorem to $C_{z_U}$ and $C_{z_U^{-1}}$ covers the non-scalar target $w_U$ on $U$, while the complementary summands $z_{U^\perp}$ and $z_{U^\perp}^{-1}$ cancel identically on $U^\perp$. Therefore $w \in C_z C_{z^{-1}} \subseteq S^2$, proving (4.1).

Finally, assume $q \equiv 1 \pmod 4$, and pick $i \in \mathbb{F}_q$ with $i^2 = -1$. By **M. J. Wonenburger** (1966, Thm. 2; see **C. R. Vinroot**, *A factorization in $\mathrm{GSp}(V)$*), every $g \in \mathrm{Sp}_{2n}(q)$ is inverted by an antisymplectic involution $j$ (satisfying $j^T J j = -J$ and $j g j^{-1} = g^{-1}$). Then $k = i j$ satisfies $k^T J k = i^2 (-J) = J$, so $k \in \mathrm{Sp}_{2n}(q)$ and $k g k^{-1} = g^{-1}$ (note that $k^2 = -I$; only reality, not strong reality, is needed). Thus every conjugacy class of $\mathrm{Sp}_{2n}(q)$ is real, every normal subset is automatically inverse-closed, and $\alpha(\mathrm{PSp}_{2n}(q)) = \alpha_{\mathrm{inv}}(\mathrm{PSp}_{2n}(q)) \to 0$. $\square$

---

### 4.2 Arbitrary Normal-Subset Counterexample at $q = 3$: $\liminf \alpha(\mathrm{PSp}_{2n}(3)) \ge 25/82944$

Fix $q = 3$. For any nonzero vector $v \in V$ and scalar $b \in \mathbb{F}_3^\times$, define the symplectic transvection
$$t_{v, b}(x) \;:=\; x + b \, v \, \langle v, x \rangle. \tag{4.2}$$
Two transvections $t_{v, a}$ and $t_{w, b}$ are conjugate in $\mathrm{Sp}_{2n}(3)$ if and only if $a$ and $b$ lie in the same square class of $\mathbb{F}_3^\times$ — i.e., if and only if $a = b$ (since $(\mathbb{F}_3^\times)^2 = \{1\}$). Fix $a = 1 \in \mathbb{F}_3^\times$ (the sign $a = 2$ works symmetrically).

For every $n \ge 2$, partition the set of $\pm 1$-avoiding elements $h \in \mathrm{Sp}_{2(n-2)}(3)$ into two buckets according to the value $\det(I - h) \in \mathbb{F}_3^\times = \{1, 2\}$, and choose $d_n \in \mathbb{F}_3^\times$ to be a bucket of larger (or equal) cardinality (at $n = 2$, the complement is $0$-dimensional with empty determinant $d_2 = 1$). Define $S_+ \subset \mathrm{Sp}_{2n}(3)$ to be the normal subset consisting of all $x \in \mathrm{Sp}_{2n}(3)$ whose orthogonal primary decomposition takes the form
$$V \;=\; H_0 \perp P_0 \perp W, \qquad x|_{H_0} = I_{H_0}, \quad x|_{P_0} = t_{e, a}, \quad x|_W = h, \tag{4.3}$$
where $H_0$ and $P_0 = \langle e, f \rangle$ ($\langle e, f \rangle = 1$) are hyperbolic planes (so the full $+1$-primary block of $x$ has dimension $4$ and geometric fixed space $\ker(x - I) = H_0 \oplus \langle e \rangle$ of dimension $3$), while $h = x|_W \in \mathrm{Sp}_{2(n-2)}(3)$ has **neither $+1$ nor $-1$** as an eigenvalue and satisfies $\det(I - h) = d_n$. Set
$$S \;:=\; S_+ \cup (-S_+) \;\subset\; \mathrm{Sp}_{2n}(3). \tag{4.4}$$
Because $x \in S_+$ has no $-1$-eigenvalue while $-x \in -S_+$ has no $+1$-eigenvalue, $S_+$ and $-S_+$ are **disjoint**; moreover $S$ is normal and $\{\pm I\}$-saturated (though not inverse-closed, since $t_{e, a}^{-1} = t_{e, -a}$).

**Theorem 4.2 (Positive-Density Counterexample for Arbitrary Normal Subsets in $\mathrm{PSp}_{2n}(3)$).**
*For every $n \ge 2$, the $\{\pm I\}$-saturated normal subset $S \subset \mathrm{Sp}_{2n}(3)$ defined by (4.3)–(4.4) omits both projective lifts $\pm t_{v, a}$ from $S^2$, and its projective image $[S] = S / \{\pm I\} \subset \mathrm{PSp}_{2n}(3)$ satisfies*
$$\alpha\bigl(\mathrm{PSp}_{2n}(3)\bigr) \;\ge\; \frac{|[S]|}{|\mathrm{PSp}_{2n}(3)|} \;=\; \frac{|S|}{|\mathrm{Sp}_{2n}(3)|} \;\ge\; \frac{p_{n - 2}}{1296}, \qquad \liminf_{n \to \infty} \alpha\bigl(\mathrm{PSp}_{2n}(3)\bigr) \;\ge\; \frac{25}{82944}, \tag{4.5}$$
*where $p_m$ denotes the proportion of elements in $\mathrm{Sp}_{2m}(3)$ avoiding both $+1$ and $-1$.*

*Proof.* Since $S^2 = S_+^2 \cup (-S_+^2)$, to prove $\pm t_{v, a} \notin S^2$ it suffices to show that no $x, y \in S_+$ satisfy $x y = \pm t_{v, a}$.

**Step 1 (Eliminating the negative lift $x y = -t_{v, a}$).** If $x y = -t_{v, a}$ with $x, y \in S_+$, then $y = (-x^{-1}) t_{v, a}$. Since $x \in S_+$ has no $-1$-eigenvalue, $-x^{-1}$ has no $+1$-eigenvalue, so $\dim \ker(-x^{-1} - I) = 0$. Multiplying by the rank-$1$ perturbation $t_{v, a}$ increases the $1$-eigenspace dimension by at most $1$, giving $\dim \ker(y - I) \le 1$, contradicting $\dim \ker(y - I) = 3$ (valid for all $n \ge 2$, including $n = 2$ where $W = 0$).

**Step 2 (Localizing $v$ inside $H_0^\perp$ for the positive lift $x y = t_{v, b}$).** Write $A = x^{-1}$ and $B = y = A t_{v, b}$, keeping $b \in \mathbb{F}_3^\times$ general until the final step. Since $A \in \mathrm{Sp}(V)$ has symplectic adjoint $A^{-1}$, we have $\operatorname{im}(A - I) = \ker(A - I)^\perp$. Suppose $v \notin \operatorname{im}(A - I)$. Then $A v = v + (A - I)v \equiv v \not\equiv 0 \pmod{\operatorname{im}(A - I)}$, so the equation $(B - I) u = (A - I)u + b A v \langle v, u \rangle = 0$ reduced modulo $\operatorname{im}(A - I)$ forces $\langle v, u \rangle = 0$, hence $(A - I)u = 0$. Thus $\ker(B - I) = \ker(A - I) \cap v^\perp$ has dimension $3 - 1 = 2 < 3$, contradicting $B \in S_+$.

Therefore $v \in \ker(A - I)^\perp$. In the orthogonal primary decomposition $V = H_0 \perp P_0 \perp W$ of $x$ (and hence of $A = x^{-1}$, where $A|_{H_0} = I_{H_0}$, $P_0 = \langle e, f \rangle$ with $\langle e, f \rangle = 1$, $A e = e$, $A f = f - a e$, and $h_0 := A|_W = h^{-1}$), we have $\ker(A - I) = H_0 \oplus \langle e \rangle$, so $\ker(A - I)^\perp = \langle e \rangle \oplus W$. Consequently,
$$v \;=\; u e + z \qquad (u \in \mathbb{F}_3,\;\; z \in W),$$
with zero component in $H_0$ and zero component along $f$. In particular, both $A$ and $t_{v, b}$ — hence $B = A t_{v, b}$ — **fix $H_0$ pointwise** and preserve the non-degenerate orthogonal complement $H_0^\perp = P_0 \perp W$. Note also that $h_0 = h^{-1}$ avoids $\pm 1$ on $W$ and satisfies
$$\det(I_W - h_0) \;=\; \det(-h^{-1}) \det(I_W - h) \;=\; (-1)^{\dim W} \det(h)^{-1} d_n \;=\; d_n,$$
since $\dim W = 2(n - 2)$ is even and $\det(h) = 1$.

**Step 3 (Restriction to $H_0^\perp$, characteristic-polynomial factorization, and non-circular proof of $D = 1$).** Restrict $B$ to the non-degenerate subspace $H_0^\perp = P_0 \perp W$ (avoiding any contamination by $H_0$). Set $\ell := \langle e \rangle \subset H_0^\perp$, so $\ell^\perp \cap H_0^\perp = \ell \oplus W$. Because $v \in \ell \oplus W$, we have $B e = e$, $B$ preserves $\ell \oplus W$, and on the $1$-dimensional quotient $H_0^\perp / (\ell \oplus W) \cong \langle f \rangle$ we have $B f \equiv A f = f - a e \equiv f \pmod{\ell \oplus W}$, so $B$ induces the identity on both $\ell$ and $H_0^\perp / (\ell \oplus W)$. Let $h'$ denote the symplectic transformation induced by $B$ on the non-degenerate quotient $(\ell \oplus W)/\ell \cong W$. For any $x_W \in W$,
$$B x_W \;=\; A\bigl(x_W + b(u e + z)\langle z, x_W \rangle\bigr) \;=\; h_0\bigl(x_W + b z \langle z, x_W \rangle\bigr) + b u \langle z, x_W \rangle e \;\equiv\; (h_0 t_{z, b})(x_W) \pmod{\ell},$$
so $h' = h_0 t_{z, b}$. By the $B$-invariant flag $0 \subset \ell \subset \ell \oplus W \subset H_0^\perp$, the characteristic polynomial of $B|_{H_0^\perp}$ factors exactly as
$$\operatorname{char}_{B|_{H_0^\perp}}(X) \;=\; (X - 1)^2 \, \operatorname{char}_{h'}(X). \tag{4.6}$$
Now use $B \in S_+$: because $B$ already acts as the identity on the $2$-dimensional plane $H_0$, while its full $+1$-primary block on $V$ has dimension $4$ and $B$ has no $-1$-eigenvalue, the algebraic multiplicity of $+1$ in $B|_{H_0^\perp}$ is **exactly $2$** and $-1$ is not an eigenvalue of $B|_{H_0^\perp}$. By (4.6), $h'$ has **neither $+1$ nor $-1$** as an eigenvalue. In particular, $\det(I_W - h') \neq 0$, establishing **a priori** (before solving for $w$ below, with zero circularity) that
$$D \;:=\; \frac{\det(I_W - h')}{\det(I_W - h_0)} \;\neq\; 0.$$
Furthermore, let $W_B \subset H_0^\perp$ be the non-$1$ primary direct summand of $B|_{H_0^\perp}$. Since $B$ preserves $\langle \cdot, \cdot \rangle$, $W_B$ is orthogonal to the $+1$-primary block of $B|_{H_0^\perp}$ (which contains $\ell$), so $W_B \subseteq \ell^\perp \cap H_0^\perp = \ell \oplus W$, $W_B \cap \ell = \{0\}$, and $\dim W_B = \dim(H_0^\perp) - 2 = \dim W$. Hence the canonical projection $\ell \oplus W \to (\ell \oplus W)/\ell \cong W$ restricts to a vector-space isomorphism $W_B \xrightarrow{\sim} W$ intertwining $B|_{W_B}$ with $h'$. Consequently, $\det(I_W - h') = \det(I_{W_B} - B|_{W_B}) = d_n$, forcing
$$D \;=\; \frac{d_n}{d_n} \;=\; 1. \tag{4.7}$$

**Step 4 (Schur-complement Wall-parameter update and elimination of $a' = 0$ and $a' = a$).** Since $I_W - h_0$ is invertible and $D \neq 0$, put $Z := (I_W - h_0)^{-1} h_0 z \in W$. By the matrix determinant lemma applied to $I_W - h' = (I_W - h_0) - b (h_0 z) \langle z, \cdot \rangle$, we obtain
$$D \;=\; 1 - b \, \langle z, Z \rangle. \tag{4.8}$$
Now seek $w \in W$ such that $(B - I)(f + w) \in \ell$. Put $L := \langle v, f + w \rangle = u + \langle z, w \rangle$. Computing $B(f + w) - (f + w)$ directly in $P_0 \perp W$:
- the $W$-component is $(h_0 - I_W)w + b L h_0 z$, which vanishes if and only if $w = b L Z$;
- substituting $w = b L Z$ into $L = u + \langle z, w \rangle$ gives $(1 - b\langle z, Z \rangle) L = u$, i.e., $D L = u$, hence $L = u / D$ (valid since $D \neq 0$ was proved in Step 3);
- the $e$-component is $-a + b u L = -a + b u^2 / D$.

Thus $(B - I)(f + w) = a' e$, where
$$a' \;:=\; -a + \frac{b u^2}{D}. \tag{4.9}$$
Observe that the $2$-dimensional subspace $P' := \langle e, f + w \rangle \subset H_0^\perp$ satisfies $\langle e, f + w \rangle = \langle e, f \rangle = 1$, so $P'$ is a $B$-invariant non-degenerate hyperbolic plane on which $B|_{P'} = t_{e, a'}$:
- **If $a' = 0$**, then $B|_{P'} = I_{P'}$, so $B$ acts as the identity on the $4$-dimensional non-degenerate subspace $H_0 \perp P'$ (semisimple identity block), contradicting the definition of $B \in S_+$, whose $+1$-primary block on $H_0^\perp$ is an indecomposable size-$2$ Jordan block (giving $\dim \ker(B - I) = 3$, not $4$).
- **If $a' \neq 0$**, changing the symplectic basis of $P'$ multiplies the transvection parameter $a'$ only by a nonzero square in $(\mathbb{F}_3^\times)^2 = \{1\}$. Since $B \in S_+$ requires $B|_{P'}$ to be conjugate to $t_{e, a}$, this forces $a' = a$.

However, setting $b = a \in \mathbb{F}_3^\times$ and $D = 1$ (from (4.7)) in (4.9) with $u^2 \in \{0, 1\} \pmod 3$ gives
$$a' \;=\; -a + a u^2 \;\in\; \{-a,\, 0\},$$
which can **never** equal $a$ (as $2a \not\equiv 0 \pmod 3$). This contradiction covers all $u, z$ uniformly and proves $\pm t_{v, a} \notin S^2$.

**Step 5 (Exact density lower bound $25/82944$).** Inside $\mathrm{Sp}_4(3)$ (of order $3^4(3^2 - 1)(3^4 - 1) = 51{,}840$), there are $3^4 - 1 = 80$ nonzero vectors, and $t_{v, a} = t_{w, a} \iff w = \pm v$, so the conjugacy class of $t_{e, a}$ in $\mathrm{Sp}_4(3)$ has size $80/2 = 40$ and centralizer order $51{,}840 / 40 = 1{,}296$. Because the $+1$-primary subspace $H_0 \perp P_0$ and its complement $W$ are uniquely canonically determined by $x \in S_+$, choosing the larger bucket $d_n$ gives $\mu(S_+) \ge p_{n-2}/(2 \cdot 1296)$. Since $S_+$ and $-S_+$ are disjoint of equal size,
$$\mu(S) \;=\; 2 \mu(S_+) \;\ge\; \frac{p_{n - 2}}{1296}.$$
By Steinberg's unipotent count (see also Fulman `arXiv:math/0003010`), the number of unipotent elements in $\mathrm{Sp}_{2m}(q)$ is $q^{2m^2}$, so the total unipotent mass is $q^{2m^2}/|\mathrm{Sp}_{2m}(q)| = q^{-m} / \prod_{j=1}^m (1 - q^{-2j})$. By Euler's identity, the local generating function for each of the two linear primary factors $X - 1$ and $X + 1$ in the half-dimension variable $u$ is $\prod_{j \ge 1}(1 - u / q^{2j-1})^{-1}$. Removing both factors from $(1 - u)^{-1}$ (Fulman 1999, Thm. 12) yields a numerator holomorphic near $u = 1$, hence
$$\lim_{m \to \infty} p_m \;=\; \prod_{j \ge 1} \bigl(1 - 3^{-(2j - 1)}\bigr)^2 \;\ge\; \left(1 - \sum_{j \ge 1} 3^{-(2j - 1)}\right)^2 \;=\; \left(1 - \frac{3}{8}\right)^2 \;=\; \frac{25}{64}. \tag{4.10}$$
Therefore $\liminf_{n \to \infty} \alpha(\mathrm{PSp}_{2n}(3)) \ge (25/64)/1296 = 25/82944$. (We neither assert that $\lim_{n \to \infty} \alpha(\mathrm{PSp}_{2n}(3))$ exists nor claim $25/82944$ is optimal.) $\square$

---

### 4.3 Scope Boundary for $q \equiv 3 \pmod 4, q > 3$ and Signed Cayley Perturbation Note

**Remark 4.3 ($q \equiv 3 \pmod 4, q > 3$ Boundary and Explicit $D = 1$ Field Solutions).**
1. **Positive non-real density does not settle $\alpha$**: For every $q \equiv 3 \pmod 4$, the same signed $4$-dimensional transvection-plus-identity primary block with a $\pm 1$-avoiding complement $W$ gives a positive asymptotic density of **non-real** conjugacy classes in $\mathrm{PSp}_{2n}(q)$ (inversion maps $a \mapsto -a$, which lies in the opposite square class since $-1 \notin (\mathbb{F}_q^\times)^2$, while the central sign $-I$ swaps the $+1$- and $-1$-primary multiplicities $4$ and $0$). However, positive non-real density does **not** by itself force $S^2$ to omit any target.
2. **Failure of the $q = 3$ Wall-parameter barrier for $q > 3$ via exact $D = 1$ field solutions**: For any odd prime power $q > 3$, the set $\mathbb{F}_q^\times \setminus \{\pm 1\}$ is nonempty. Choosing any $k \in \mathbb{F}_q^\times \setminus \{\pm 1\}$ and setting
   $$u \;=\; \frac{k + k^{-1}}{2}, \qquad r \;=\; \frac{k - k^{-1}}{2} \;\in\; \mathbb{F}_q^\times$$
   satisfies the exact algebraic identity $u^2 - r^2 = 1$. Substituting into (4.9) at $D = 1$ and $b = a$ yields
   $$a' \;=\; -a + a u^2 \;=\; a(u^2 - 1) \;=\; a r^2, \tag{4.11}$$
   which lies in the **same** nonzero square class as $a$ (for instance, in $\mathbb{F}_7$, taking $k = 2$ gives $u = 3, r = 1$ and $u^2 - 1 = 8 \equiv 1 \pmod 7$, so $a' = a$ directly). This refutes extending the single-parameter $a'$ obstruction to $q > 3$, without proving that all targets are covered. For fixed $q \equiv 3 \pmod 4$ with $q > 3$, the asymptotic behavior of $\alpha(\mathrm{PSp}_{2n}(q))$ is **unresolved here and, to the best of our search of the public literature cited below, remains open**.
3. **Signed Cayley perturbation identities**: When $I \pm g$ are both invertible for $g \in \mathrm{Sp}_{2n}(q)$, the Cayley transform $X = (I - g)(I + g)^{-1}$ transforms as $X \mapsto X^{-1}$ under $g \mapsto -g$, and satisfies $(I - g)^{-1} g = (X^{-1} - I)/2$, $(I + g)^{-1} g = (I - X)/2$. For a transvection $t = t_{v, b}$, since $v^T J v = 0$, the matrix determinant lemma yields **negative signs in both ratios**:
   $$\frac{\det(I - g t)}{\det(I - g)} \;=\; 1 - \frac{b}{2} v^T J X^{-1} v, \qquad \frac{\det(I + g t)}{\det(I + g)} \;=\; 1 - \frac{b}{2} v^T J X v. \tag{4.12}$$
   Surjectivity of each quadratic form individually does not imply joint surjectivity, nor does the Cayley chart constrain singular $\pm 1$-primary constructions such as Theorem 4.2, which operates outside the Cayley chart.

---

## 5. Projective Unitary Groups $\mathrm{PSU}_n(q)$ ($q + 1 \nmid n$): Character Clarification, Unconditional $5$-Dimensional Block, All-$q$ Bounds, and Characteristic-$2$ Bound $s_n \ge 1/99$

### 5.1 Center-Saturated Rank Obstruction and $1$-Dimensional Character Clarification

Let $q$ be a prime power and let $V = \mathbb{F}_{q^2}^n$ carry a non-degenerate Hermitian form with isometry group $U_n = \mathrm{GU}_n(q)$. Let $K = \mu_{q+1} = \{ \lambda \in \mathbb{F}_{q^2}^\times : \lambda^{q+1} = 1 \}$ be the group of unit-norm scalars, and let $Z = Z(\mathrm{SU}_n(q)) = \{ \alpha I_n : \alpha \in K,\; \alpha^n = 1 \} \cong \mu_d$, where $d = |Z| = \gcd(n, q + 1)$.

**Clarification on $1$-dimensional characters**: The determinant quotient $\mathrm{GU}_n(q)/\mathrm{SU}_n(q) \cong C_{q+1}$ belongs strictly to the **ambient** unitary group $\mathrm{GU}_n(q)$ (where the discrete Fourier sieve over $C_{q+1}$ operates). The simple group $\mathrm{PSU}_n(q)$ ($n \ge 4$, or $n = 3, q \ge 3$) is perfect and has **no** nontrivial $1$-dimensional complex characters — exactly like large-rank $\mathrm{GL}_n(2) = \mathrm{SL}_n(2)$. Explaining the differing behaviors of $\mathrm{PSU}_n(q)$ and $\mathrm{GL}_n(2)$ by claiming that "one simple group possesses a $1$-dimensional character" is false. The genuine projective obstruction in $\mathrm{PSU}_n(q)$ when $q + 1 \nmid n$ is that $Z \subsetneq K$, leaving form-preserving norm-$1$ scalars outside $Z(\mathrm{SU}_n(q))$.

Assume $n \ge 2$ and $q + 1 \nmid n$, fix a generator $\omega \in K \setminus Z$, and define in an orthonormal basis
$$h \;=\; \operatorname{diag}(\omega, \omega, \dots, \omega, \omega^{1 - n}) \;\in\; \mathrm{SU}_n(q). \tag{5.1}$$
Then $\omega^{1-n} \neq \omega$, $h Z \neq 1$, $\det(h) = 1$, and $\operatorname{rank}(h - \omega I_n) = 1$. Define $\widetilde{S} \subset \mathrm{SU}_n(q)$ to be the set of all $g \in \mathrm{SU}_n(q)$ such that:
1. there exists $\alpha \in Z$ with $\dim_{\mathbb{F}_{q^2}} \ker(g - \alpha I_n) \ge 2$; and
2. $g$ has **no** eigenvalue in $K \setminus \{\alpha\}$.

**Proposition 5.1 (Inverse-Closed Projective Non-Covering).**
*For every prime power $q$ and every $n \ge 2$ with $q + 1 \nmid n$, $\widetilde{S} \subset \mathrm{SU}_n(q)$ is normal, inverse-closed, and $Z$-saturated. Its image $S = \widetilde{S}/Z \subset \mathrm{PSU}_n(q)$ is normal, inverse-closed, and satisfies $h Z \notin S^2$.*

*Proof.* Normality, inverse closure ($\lambda \mapsto \lambda^{-1}$ preserves $K$ and $Z$), and $Z$-saturation ($g \mapsto zg$ shifts $\alpha \mapsto z\alpha$) are immediate. If $A B^{-1} = z h$ for $A, B \in \widetilde{S}$ and $z \in Z$, let $\alpha \in Z$ be the unique $K$-eigenvalue of $A$ and $W_A = \ker(A - \alpha I_n)$ ($\dim W_A \ge 2$). Any $v \in W_A$ with $(A - z\omega B)v = 0$ satisfies $B v = (\alpha/(z\omega)) v$ with $\alpha/(z\omega) \in K \setminus Z$, forcing $v = 0$ because $B$ avoids $K \setminus Z$. Hence $1 = \operatorname{rank}(z h - z \omega I_n) = \operatorname{rank}(A - z\omega B) \ge \dim W_A \ge 2$, contradiction. $\square$

---

### 5.2 Unconditional $5$-Dimensional Self-Dual Unitary Block Construction

Before presenting the finer all-$q$ coset-rotation bound (Section 5.3) and characteristic-$2$ bound $1/99$ (Section 5.4), we give a completely unconditional asymptotic positive-density proof across all $q$ and all $q + 1 \nmid n$ that requires **no** determinant-independence hypothesis, paralleling Theorem 3.2(2).

**Proposition 5.2 (Unconditional $5$-Dimensional Self-Dual Unitary-Block Density Mechanism).**
*For every fixed prime power $q$, there exist $q + 1$ distinct monic irreducible unitary-self-dual quintic polynomials $\{P_\delta\}_{\delta \in K} \subset \mathbb{F}_{q^2}[X]$ realizing every determinant $\delta^{-1} \in K$, yielding across all $n \ge 7$ with $q + 1 \nmid n$*
$$\liminf_{\substack{n \to \infty \\ q + 1 \nmid n}} \frac{|\widetilde{S}|}{|\mathrm{SU}_n(q)|} \;\ge\; \frac{q + 1}{|U_2(q)| \, (q^5 + 1)} \prod_{\lambda \in K} L_{X - \lambda}^{(U)}(1)^{-1} \prod_{\delta \in K} L_{P_\delta}^{(U)}(1)^{-1} \;>\; 0, \tag{5.2}$$
*where each unitary self-dual local inverse factor converges absolutely and is strictly nonzero at $u = 1$.*

*Proof.* Consider the degree-$5$ field extension $E = \mathbb{F}_{q^{10}} / \mathbb{F}_{q^2}$ with involution $\theta(y) = y^{q^5}$, which restricts to the $q$-Frobenius conjugation $c \mapsto c^q$ on $\mathbb{F}_{q^2}$. Define the Hermitian form $H(x, y) := \operatorname{Tr}_{E/\mathbb{F}_{q^2}}(x y^{q^5})$ on $E \cong \mathbb{F}_{q^2}^5$. Because $\operatorname{Tr}$ commutes with $\theta$, $H(y, x) = H(x, y)^q$, and because $E/\mathbb{F}_{q^2}$ is separable, the trace pairing is non-degenerate (even in characteristic $5$ where $\operatorname{Tr}(1) = 0$).

Let $T_5 = \{ \alpha \in E^\times : \alpha^{q^5 + 1} = 1 \}$ be the cyclic norm-$1$ torus of order $o = q^5 + 1$. Multiplication by $\alpha \in T_5$ preserves $H$ (as $\alpha \theta(\alpha) = 1$) and therefore lies in $U_5(q)$, with $\mathbb{F}_{q^2}$-linear determinant equal to the field norm $N_{E/\mathbb{F}_{q^2}}(\alpha) = \alpha^e$, where
$$e \;=\; \frac{q^{10} - 1}{q^2 - 1} \;=\; \frac{q^5 + 1}{q + 1} \cdot \frac{q^5 - 1}{q - 1} \;=\; f \cdot h, \qquad f := \frac{q^5 + 1}{q + 1}, \quad h := q^4 + q^3 + q^2 + q + 1.$$
Evaluating modulo $q + 1$ (putting $q \equiv -1$) gives $h \equiv 1 - 1 + 1 - 1 + 1 = 1 \pmod{q + 1}$, so $\gcd(h, q + 1) = 1$, hence $\gcd(o, e) = f$ and the determinant image has exact order $o / f = q + 1$ (surjecting onto $K$). Each determinant fiber $\delta^{-1} \in K$ has size
$$f \;=\; \frac{q^5 + 1}{q + 1} \;=\; q^4 - q^3 + q^2 - q + 1 \;>\; q^2 \qquad (q \ge 2),$$
so every fiber contains an element $\alpha_\delta \in T_5 \setminus \mathbb{F}_{q^2}$. Because $5$ is prime, the minimal polynomial $P_\delta \in \mathbb{F}_{q^2}[X]$ of $\alpha_\delta$ has degree $5$ (and distinct $\delta$ give distinct $P_\delta$ via constant terms). Moreover, $\alpha_\delta^{-1} = \alpha_\delta^{q^5}$ implies $\alpha_\delta^{-q} = \alpha_\delta^{q^6} = (\alpha_\delta^{q^2})^{q^4}$, which lies in the same $q^2$-Frobenius orbit as $\alpha_\delta$; hence $P_\delta$ is **unitary self-dual** ($\widetilde{P}_\delta = P_\delta$), and its centralizer in $U_5(q)$ is $E^\times \cap U_5(q) = T_5$ of order $q^5 + 1$.

For any $n \ge 7$ and any $h \in U_{n-7}(q)$ avoiding the $q + 1$ linear factors $\{X - \lambda : \lambda \in K\}$ and the $q + 1$ quintics $\{P_\delta : \delta \in K\}$, setting $\delta = \det(h)$ and forming $I_2 \perp \text{mult}(\alpha_\delta) \perp h \in \widetilde{S}$ yields a canonical orthogonal primary decomposition (since all non-degenerate Hermitian spaces of a given dimension are isometric and the three blocks have pairwise coprime spectra). Multiplying $U$-class masses and normalizing by $|U_n(q)|/|\mathrm{SU}_n(q)| = q + 1$ yields
$$\frac{|\widetilde{S}|}{|\mathrm{SU}_n(q)|} \;\ge\; \frac{q + 1}{|U_2(q)| (q^5 + 1)} \, \Pr\bigl(h \in U_{n-7}(q) \text{ avoids } K \cup \{P_\delta\}\bigr).$$
In Fulman's unitary cycle index (`arXiv:math/9712239`, Thm. 18), each unitary self-dual irreducible polynomial $P$ of odd degree $d$ (here $d = 1$ or $d = 5$) carries the alternating local factor $L_P^{(U)}(u) = \prod_{j \ge 1}(1 - (-1)^{j-1} u^d / q^{jd})^{-1}$ (not the $\mathrm{GL}$ local factor). Its reciprocal $L_P^{(U)}(u)^{-1} = \prod_{j \ge 1}(1 - (-1)^{j-1} u^d / q^{jd})$ converges absolutely and uniformly on compact subsets of $|u| < q$ (since $\sum_{j \ge 1} q^{-jd} < \infty$) and has every factor strictly nonzero at $u = 1$. Taking $n \to \infty$ yields (5.2). (Note: Proposition 5.2 establishes the unconditional all-$q$ positive-density mechanism; it does not replace the sharper finite-dimensional constant $1/99$ proved for $q = 2$ in Section 5.4.) $\square$

---

### 5.3 Local Primary Factors, Coprime Coset Rotation, and Uniform All-$q$ Explicit Rational Bounds

We recall from Fulman (`arXiv:math/9712239`, Thm. 18) and Fulman–Neumann–Praeger (*Mem. AMS* **176**, no. 830) the exact unitary group order and local primary factors:
$$|U_j| \;=\; q^{j(j-1)/2} \prod_{i=1}^j \bigl(q^i - (-1)^i\bigr), \qquad c_U(\pi) \;=\; q^{\sum_{i \ge 1} (\pi'_i)^2} \prod_{h \ge 1} \prod_{i=1}^{m_h(\pi)} \bigl(1 - (-q)^{-i}\bigr). \tag{5.3}$$
Summing $1/c_U(\pi)$ over all $\pi \vdash j$ yields the unipotent mass $p_j = q^{j(j-1)} / |U_j| = q^{-j} / \prod_{i=1}^j (1 - r^i)$ ($r = -1/q$), with generating function
$$P(u) \;=\; \sum_{j \ge 0} p_j u^j \;=\; \prod_{i \ge 1} \left(1 - \frac{(-1)^{i-1} u}{q^i}\right)^{-1}. \tag{5.4}$$
Removing all $q + 1$ linear primary factors indexed by $\lambda \in K$ yields the exact proportion $B_m$ of $K$-avoiding elements in $U_m$:
$$B_m \;=\; [u^m] \frac{F_q(u)}{1 - u}, \qquad F_q(u) \;:=\; P(u)^{-(q+1)} \;=\; \prod_{i \ge 1} \left(1 - \frac{(-1)^{i-1} u}{q^i}\right)^{q+1}. \tag{5.5}$$

**Lemma 5.3 (Exact Stratum Density Under $\gcd(m, q + 1) = 1$ and Sharp Non-Coprime Counter-Stratum).**
*Fix $k \ge 2$ and put $m = n - k \ge 0$. Consider the stratum $\widetilde{S}_{n, k} \subset \widetilde{S}$ of elements $g \in \mathrm{SU}_n(q)$ having a non-degenerate scalar $k$-block $\alpha I_k$ ($\alpha \in Z$) and a $K$-avoiding orthogonal complement $g|_W \in U_m$.*
1. *In $U_n$, the analogous stratum for a fixed $\alpha \in Z$ has exact proportion $B_m / |U_k|$.*
2. *Whenever **$\gcd(m, q + 1) = 1$**, restriction to $\mathrm{SU}_n(q)$ preserves the conditional density per branch, giving*
   $$\frac{|\widetilde{S}_{n, k}|}{|\mathrm{SU}_n(q)|} \;=\; \frac{|\widetilde{S}_{n, k} / Z|}{|\mathrm{PSU}_n(q)|} \;=\; \frac{d \, B_m}{|U_k|} \qquad \bigl(\gcd(m, q + 1) = 1\bigr). \tag{5.6}$$
3. *The coprimality hypothesis $\gcd(m, q + 1) = 1$ is **essential**: at the sharp counter-stratum $(q, n, k, m) = (2, 5, 2, 3)$, the $\mathrm{GU}_5(2)$ stratum has density $B_3/|U_2| = (2/9)/18 = 1/81$, whereas the $\mathrm{SU}_5(2)$ stratum density is **$0$**, matching the exact $\mathrm{GU}_3(2)$ determinant-coset avoidance counts $(0, 72, 72)$ out of $(216, 216, 216)$ for $\det = 1, t, t + 1$.*

*Proof.* (1) By Witt's theorem, there are $|U_n|/(|U_k||U_m|)$ non-degenerate $k$-subspaces, giving $|U_n| B_m / |U_k|$. (2) For $\lambda \in K$, the bijection $x \mapsto \lambda x$ on $U_m$ preserves $K$-avoidance and multiplies $\det(x)$ by $\lambda^m$. When $\gcd(m, q + 1) = 1$, $\lambda \mapsto \lambda^m$ permutes $K$ bijectively, so every determinant coset of $U_m$ has exact conditional $K$-avoiding density $B_m$; summing over the $d$ disjoint $\alpha \in Z$ branches gives (5.6). (3) Exhaustive enumeration of all $648$ ordered orthonormal bases of $\mathbb{F}_4^3$ (and independently $D_3 = B_3 + 2 b_3 = 2/9 - 2/9 = 0$ in Section 5.4) confirms coset avoidance counts $(0, 72, 72)$ out of $(216, 216, 216)$, so $B_3 = 2/9$, $\mathrm{GU}_5(2)$ stratum density is $1/81$, and $\mathrm{SU}_5(2)$ stratum density is $0$. $\square$

**Theorem 5.4 (Uniform All-$q$ Explicit Finite-Dimensional Rational Lower Bound for $\mathrm{PSU}_n(q)$, $q + 1 \nmid n$).**
*For every fixed prime power $q$, define*
$$L_q \;:=\; \left[\left(1 - \frac{1}{q}\right)\left(1 - \frac{1}{q(q - 1)}\right)\right]^{q+1} \;>\; 0, \tag{5.7}$$
*and pick an integer $M = M(q) \ge 1$ with $729 / 2^{M+1} < L_q / 2$. Then for every $n \ge 2$ with $q + 1 \nmid n$, the inverse-closed normal subset $S = \widetilde{S}/Z \subset \mathrm{PSU}_n(q)$ of Proposition 5.1 satisfies*
$$\frac{|S|}{|\mathrm{PSU}_n(q)|} \;\ge\; \min\left\{ \frac{L_q}{2 \, |U_{q+2}|},\; \frac{1}{|U_{M + q + 2}|} \right\} \;>\; 0. \tag{5.8}$$

*Proof.* Dropping even-$i$ factors $(1 + q^{-i})^{q+1} > 1$ in $F_q(1)$ and bounding $\prod_{r \ge 1}(1 - q^{-(2r+1)}) \ge 1 - 1/(q(q^2 - 1)) > 1 - 1/(q(q - 1))$ gives $F_q(1) \ge L_q$. For $f_j = [u^j] F_q(u)$, $\sum_{j \ge 0} |f_j| 2^j \le \prod_{i \ge 1}(1 + 2/q^i)^{q+1} \le \exp(2(q+1)/(q-1)) \le e^6 < 729$, so $|B_m - F_q(1)| < 729 / 2^{M+1} < L_q/2$ and $B_m > L_q/2$ for all $m \ge M$. For $n \ge M + q + 2$, some $k \in \{2, \dots, q + 2\}$ satisfies $m = n - k \equiv 1 \pmod{q + 1}$, whence $\gcd(m, q + 1) = 1$, $m \ge M$, and Lemma 5.3(2) gives $\ge L_q/(2|U_{q+2}|)$. For $2 \le n < M + q + 2$, $I_n \in \widetilde{S}$ gives $\ge 1/|U_{M + q + 2}|$. $\square$

---

### 5.4 Characteristic $2$ ($\mathrm{PSU}_n(2)$, $3 \nmid n$): Enlarged Block, Exact $C_3$ Fourier Sieve, and Uniform Bound $s_n \ge 1/99$

When $q = 2$ and $3 \nmid n$, we have $d = 1$, $Z = \{1\}$, and $\mathrm{PSU}_n(2) = \mathrm{SU}_n(2)$ (simple for all $n \ge 4$; $n = 2$ gives non-simple $S_3$). Evaluating the **full** inverse-closed subset $S = \widetilde{S} \subset \mathrm{SU}_n(2)$ of Proposition 5.1 (allowing any $1$-primary Jordan partition $\pi \vdash j$ with geometric eigenspace dimension $\ell(\pi) \ge 2$), put
$$a_j \;:=\; \sum_{\substack{\pi \vdash j \\ \ell(\pi) \ge 2}} \frac{1}{c_U(\pi)}, \qquad j \ge 0 \qquad (a_0 = a_1 = 0,\;\; a_2 = 1/18,\;\; 0 \le a_j \le p_j). \tag{5.9}$$
Weighting $U_m$ by either nontrivial character $\chi$ of $K = \mu_3 \cong C_3$ (Britnell 2006; Fulman–Garzoni–Guralnick `arXiv:2403.17291`) yields the total generating function $1$ and twisted $K$-avoiding series $H(u^3) = \sum_{m \ge 0} b_m u^m = \prod_{i \ge 1}(1 - (-1)^{i-1} u^3 / 8^i)$, with exact coefficients
$$b_m \;=\; \begin{cases} \displaystyle \frac{(-1)^{r(r+1)/2}}{\prod_{j=1}^r \bigl(8^j - (-1)^j\bigr)}, & m = 3r \;\;(r \ge 0), \\[10pt] 0, & 3 \nmid m, \end{cases} \qquad D_m \;:=\; B_m + 2 b_m. \tag{5.10}$$

**Lemma 5.5 (Exact Convolution Formula and Endpoint Separation at $m = 0$).**
*For every $n \ge 2$, the $\mathrm{SU}_n(2)$-proportion $s_n$ of elements whose $1$-primary block has $\ell(\pi) \ge 2$ and whose complement avoids $\mu_3$ satisfies:*
1. *$0 \le D_m \le 1$ for every $m \ge 1$ (exact conditional probability inside $\mathrm{SU}_m(2)$), whereas **$D_0 = B_0 + 2 b_0 = 3$**;*
2. *$s_n = \sum_{j=0}^n a_j D_{n-j} = 3 a_n + \sum_{j=0}^{n-1} a_j D_{n-j}$ (in particular $s_2 = 3 a_2 = 1/6$).*

*Proof.* By $C_3$ orthogonality, the $U_m$-measure of $K$-avoiding determinant-$1$ elements is $\frac{1}{3} D_m$ for all $m \ge 0$ (including $m = 0$, where $1 = \frac{1}{3}(1 + 2)$). Dividing the $U_n$-measure $\sum_{j=0}^n a_j \cdot \frac{1}{3} D_{n-j}$ by $|\mathrm{SU}_n(2)|/|U_n| = 1/3$ cancels $1/3$ uniformly across all $0 \le j \le n$. $\square$

**Theorem 5.6 (Uniform Characteristic-$2$ Unitary Bound and Limit Existence).**
*For every integer $n \ge 2$ with $3 \nmid n$, the inverse-closed normal subset $S \subset \mathrm{PSU}_n(2)$ satisfies $h \notin S^2$ and*
$$s_n \;=\; \frac{|S|}{|\mathrm{PSU}_n(2)|} \;\ge\; \frac{1}{99} \qquad (\text{in fact } s_n > 1/98), \qquad \lim_{\substack{n \to \infty \\ 3 \nmid n}} s_n \;=\; F_2(1) \sum_{j \ge 2} a_j \;\ge\; \frac{F_2(1)}{18} \;>\; \frac{1}{98}. \tag{5.11}$$

*Proof.* At radius $R = 3$, $\sum_{j \ge 0} |f_j| 3^j \le \prod_{i \ge 1}(1 + 3/2^i)^3 \le e^9 < 3^9$, so $|B_m - F_2(1)| < 3^{8-m}$ for all $m \ge 0$. For $m \ge 18$, $|B_m - B_{18}| < 2 \cdot 3^{-10}$ and $|b_m| \le 7^{-6}$, hence $D_m > B_{18} - 2 \cdot 3^{-10} - 2 \cdot 7^{-6}$. Exact rational deconvolution gives
$$B_{18} \;=\; \frac{101083141870045717029585702718501136}{549580685634000602526103267002307875},$$
$$B_{18} - \frac{2}{3^{10}} - \frac{2}{7^6} - \frac{18}{98} \;=\; \frac{38345177122866843624550381823223023}{188506175172462206666453420581791601125} \;>\; 0. \tag{5.12}$$
Thus for every $n \ge 20$ with $3 \nmid n$, retaining just $a_2 D_{n-2}$ ($a_2 = 1/18$) gives $s_n > 1/98 > 1/99$. Exact evaluation for $2 \le n \le 20$ (tabulated below) confirms $s_n > 1/98 > 1/99$ for all $3 \nmid n$ (minimum $s_5 = 3019/213840 \approx 0.014118$; note that the narrower exact $k = 2$ scalar-block stratum attains $B_5/18 = 1/99$ with equality at $n = 7$, while we do not claim $1/99$ is optimal for enlarged $S$). Finally, $0 \le D_m \le 3$ for all $m \ge 0$, $D_m \to F_2(1)$, and $\sum_{j \ge 0} 3 a_j \le 3 P(1) < \infty$, so discrete dominated convergence yields (5.11). $\square$

#### Exact Characteristic-$2$ Coefficients ($m = 0, \dots, 7$) and Convolution Values $s_2, \dots, s_{20}$

| $m$ | $B_m$ | $b_m$ | $D_m = B_m + 2 b_m$ | Remark |
|---|---|---|---|---|
| $0$ | $1$ | $1$ | **$3$** | Endpoint $D_0 = 3 \notin [0, 1]$ (contributes $3 a_n$) |
| $1, 2$ | $0, 0$ | $0, 0$ | $0, 0$ | Every $1 \times 1$ or $2 \times 2$ unitary matrix over $\mathbb{F}_4$ has a $\mu_3$ eigenvalue |
| $3$ | $2/9$ | $-1/9$ | **$0$** | Sharp counter-stratum: $\mathrm{GU}_3(2)$ cosets avoid `0, 72, 72` / `216` |
| $4$ | $1/5$ | $0$ | $1/5$ | $\gcd(4, 3) = 1 \implies D_4 = B_4$ |
| $5$ | $2/11$ | $0$ | $2/11$ | $\gcd(5, 3) = 1 \implies D_5 = B_5$ ($B_5 / 18 = 1/99$) |
| $6$ | $104/567$ | $-1/567$ | $34/189$ | $3 \mid 6$: $D_6 \neq B_6$ |
| $7$ | $356/1935$ | $0$ | $356/1935$ | $\gcd(7, 3) = 1 \implies D_7 = B_7$ |

| $n$ | Group Status | Exact $s_n = \sum_{j=0}^n a_j D_{n-j}$ | Approx. ($6$ d.p.) |
|---|---|---|---|
| $2$ | $3 \nmid n$, **non-simple** ($\mathrm{PSU}_2(2) \cong S_3$) | `1/6` | `0.166667` |
| $3$ | $3 \mid n$ ($\mathrm{SU}_3(2)$ eigenvalue-$1$ slice only) | `5/108` | `0.046296` |
| $4$ | $3 \nmid n$, simple $\mathrm{PSU}_4(2)$ | `107/3240` | `0.033025` |
| $5$ | $3 \nmid n$, simple $\mathrm{PSU}_5(2)$ | `3019/213840` | `0.014118` |
| $6$ | $3 \mid n$ ($\mathrm{SU}_6(2)$ eigenvalue-$1$ slice only) | `505957/26943840` | `0.018778` |
| $7$ | $3 \nmid n$, simple $\mathrm{PSU}_7(2)$ | `117272933/6951510720` | `0.016870` |
| $8$ | $3 \nmid n$, simple $\mathrm{PSU}_8(2)$ | `59847054107/3545270467200` | `0.016881` |
| $9$ | $3 \mid n$ ($\mathrm{SU}_9(2)$ eigenvalue-$1$ slice only) | `61364018451739/3637447499347200` | `0.016870` |
| $10$ | $3 \nmid n$, simple $\mathrm{PSU}_{10}(2)$ | `125566959661175269/7442217583664371200` | `0.016872` |
| $11$ | $3 \nmid n$, simple $\mathrm{PSU}_{11}(2)$ | `514572912056562653669/30498207657856593177600` | `0.016872` |
| $12$ | $3 \mid n$ ($\mathrm{SU}_{12}(2)$ eigenvalue-$1$ slice only) | `4214351533561550905206299/249780320717845498124544000` | `0.016872` |
| $13$ | $3 \nmid n$, simple $\mathrm{PSU}_{13}(2)$ | `69056366608090816424201483803/4092900335282616332268777984000` | `0.016872` |
| $14$ | $3 \nmid n$, simple $\mathrm{PSU}_{14}(2)$ | `2262700908222997581559251795532261/134107972385870206743118779423744000` | `0.016872` |
| $15$ | $3 \mid n$ ($\mathrm{SU}_{15}(2)$ eigenvalue-$1$ slice only) | `148292892123738096833572878546551200229/8789168294225161609530518565873334272000` | `0.016872` |
| $16$ | $3 \nmid n$, simple $\mathrm{PSU}_{16}(2)$ | `2776678481519853014015160125391880076934221/164570898332013133165880724061288274718720000` | `0.016872` |
| $17$ | $3 \nmid n$, simple $\mathrm{PSU}_{17}(2)$ | `391943546193501939868369325496474879593084488903/23230093769154415665255444463722564034684231680000` | `0.016872` |
| $18$ | $3 \mid n$ ($\mathrm{SU}_{18}(2)$ eigenvalue-$1$ slice only) | `2671376682774882698692748035885766397820945485565811173/158329768244113595629163507429394226697349942177546240000` | `0.016872` |
| $19$ | $3 \nmid n$, simple $\mathrm{PSU}_{19}(2)$ | `2801146819270720939519048555781231929925393353637403914164709/166021111725876145877637012293299339441853807668647081246720000` | `0.016872` |
| $20$ | $3 \nmid n$, simple $\mathrm{PSU}_{20}(2)$ | `19516362299114924977786520884473524058476057237157832431549677927/1156714865302063652250121130667417640234165158645525669224448000000` | `0.016872` |

---

## 6. Centerless Odd-Characteristic Orthogonal Groups: Uniform Finite-Dimensional Rational Lower Bounds

### 6.1 Center Triviality, Spinor Norms, Target Elements, and Rank Obstruction

Let $q$ be an odd prime power and let $(V, Q)$ be a non-degenerate quadratic space over $\mathbb{F}_q$ with symmetric bilinear form $B(u, v) = Q(u + v) - Q(u) - Q(v)$. Throughout Section 6, $\det(W) \in \mathbb{F}_q^\times / (\mathbb{F}_q^\times)^2$ denotes the square class of the **Gram determinant** of a non-degenerate subspace $W$ (not the signed discriminant). Let $\delta \in \mathbb{F}_q^\times \setminus (\mathbb{F}_q^\times)^2$ denote the non-square class, $H$ a hyperbolic plane ($\det H = -1$), and $A$ an anisotropic plane ($\det A = -\delta$). Thus an even-dimensional space of dimension $2s$ has Gram determinant $(-1)^s$ in plus-type ($H^s$) and $(-1)^s \delta$ in minus-type ($H^{s-1} \perp A$).

In odd characteristic, $\Omega(V) = \ker(\theta|_{\mathrm{SO}(V)})$, where $\theta : O(V) \to \mathbb{F}_q^\times / (\mathbb{F}_q^\times)^2$ is the spinor norm normalized by $\theta(R_v) = Q(v) \bmod (\mathbb{F}_q^\times)^2$, giving $\theta(-I_W) = \det(W) \bmod (\mathbb{F}_q^\times)^2$ on any even-dimensional non-degenerate subspace $W$. In the four families below, $-I_V \notin \Omega(V)$, so $Z(\Omega(V)) = 1$ and $\mathrm{P}\Omega(V) = \Omega(V)$. Decompose $V = L \perp W$ with $\dim L \le 2$, $\dim W$ even, and $\det(W) \in (\mathbb{F}_q^\times)^2$, and set
$$h \;=\; I_L \perp (-I_W) \;\in\; \Omega(V), \qquad \operatorname{rank}(h + I_V) \;=\; \dim L \;\le\; 2. \tag{6.1}$$

| Family and Parameters | Center Check ($-I_V \notin \Omega$) | Decomposition $V = L \perp W$ and $\theta(-I_W) = \det(W)$ | Fixed-Space Choice $U$ and Complement $W_0 = U^\perp$ |
|---|---|---|---|
| $\Omega_{2n+1}(q)$, $n \ge 4$ | $\det(-I_V) = -1$ | Non-singular line $L$ with $\det(L) = \det(V)$; $\det(W) = 1$ | Non-degenerate $3$-space $U$ ($k = 3$); $\dim W_0 = 2s = 2n - 2 \ge 6$ |
| $\Omega^+_{2n}(q)$, $q \equiv 3 \pmod 4$, odd $n \ge 5$ | $\det(V) = (-1)^n = -1 \notin \square$ | $L = H$, $W$ plus-type of dim $2n - 2$, $\det(W) = 1 \in \square$ | Plus-type $4$-space $U = H^2$ ($k = 4$); $\dim W_0 = 2s = 2n - 4 \ge 6$ |
| $\Omega^-_{2n}(q)$, $q \equiv 3 \pmod 4$, even $n \ge 6$ | $\det(V) = (-1)^n \delta = \delta \notin \square$ | $L = H$, $W$ minus-type of dim $2n - 2$, $\det(W) = -\delta \in \square$ | Plus-type $4$-space $U = H^2$ ($k = 4$); $\dim W_0 = 2s = 2n - 4 \ge 6$ |
| $\Omega^-_{2n}(q)$, $q \equiv 1 \pmod 4$, $n \ge 5$ | $\det(V) = (-1)^n \delta = \delta \notin \square$ | $L = A$, $W$ plus-type of dim $2n - 2$, $\det(W) = 1 \in \square$ | Plus-type $4$-space $U = H^2$ ($k = 4$); $\dim W_0 = 2s = 2n - 4 \ge 6$ |

Fix the non-degenerate $k$-subspace type $U$ in the rightmost column (in odd dimension $2n + 1$, $k = 3$ is minimal so $\dim W_0$ is even), and define $S \subset \Omega(V)$ to be the set of all $g \in \Omega(V)$ with $\operatorname{Fix}(g) = \ker(g - I_V)$ non-degenerate of type $U$ and $g|_{\operatorname{Fix}(g)^\perp}$ avoiding both $+1$ and $-1$.

**Proposition 6.1 (Inverse-Closed Orthogonal Non-Covering).**
*In all four centerless families above, $S \subset \Omega(V)$ is normal and inverse-closed, and $h \notin S^2$.*

*Proof.* Normality and inverse closure are immediate. If $A, B \in S$ satisfy $A B^{-1} = h$, then $-1$ is not an eigenvalue of $B$ on all of $V$, so $(A + B)|_{\operatorname{Fix}(A)} = (I_V + B)|_{\operatorname{Fix}(A)}$ is injective, forcing $\operatorname{rank}(h + I_V) = \operatorname{rank}(A + B) \ge \dim \operatorname{Fix}(A) = k > \dim L = \operatorname{rank}(h + I_V)$, contradiction. $\square$

---

### 6.2 Finite-Dimensional Cayley-Transform Bound $b \ge 19/864$

**Lemma 6.2 (Cayley Avoidance Density in $O_{2r}^\epsilon(q)$).**
*Let $q$ be odd and let $E$ be a non-degenerate quadratic space over $\mathbb{F}_q$ of even dimension $2r \ge 6$ and type $\epsilon \in \{+, -\}$. The proportion $b$ of elements $g \in O(E)$ avoiding $\pm 1$ satisfies $b \ge 19/864$, and every element counted lies in $\mathrm{SO}(E)$.*

*Proof.* Skew-adjoint operators $X$ ($X^T B + B X = 0$) biject via $Y = B X$ with $2r \times 2r$ alternating matrices $Y$ ($q^{r(2r-1)}$ matrices). Alternating Schur-complement induction gives $\Pr(\det X \neq 0) = \prod_{j=1}^r (1 - q^{-(2j-1)}) \ge 1 - q/(q^2 - 1)$. Any nonzero $v$ with $X v = -v$ satisfies $B(v, v) = -B(v, v) = 0$ (isotropic); for each fixed isotropic line $\mathbb{F}_q v$, the linear functional $u \mapsto Y(v, u)$ vanishes on $v$ and is uniform over the $q^{2r-1}$ such functionals, giving $\Pr(X v = -v) = q^{-(2r-1)}$. Since $E$ has $N_{2r}^\epsilon = q^{2r-1} + \epsilon(q - 1) q^{r-1}$ isotropic vectors (including $0$), the union bound over $(N_{2r}^\epsilon - 1)/(q - 1)$ isotropic lines gives $\Pr(\det(I + X) = 0) < (q - 1)^{-1} + q^{-r}$. For $q \ge 3, r \ge 3$,
$$\Pr\bigl(\det X \neq 0 \text{ and } \det(I + X) \neq 0\bigr) \;\ge\; 1 - \frac{3}{8} - \frac{1}{2} - \frac{1}{27} \;=\; \frac{19}{216}.$$
The Cayley map $g = (I - X)(I + X)^{-1}$ is an injection into $\mathrm{SO}(E)$ avoiding $\pm 1$ (since $g + I = 2(I + X)^{-1}$ and $g - I = -2 X(I + X)^{-1}$). Because $|O_{2r}^\epsilon(q)| = 2 q^{r(2r-1)}(1 - \epsilon q^{-r})\prod_{j=1}^{r-1}(1 - q^{-2j}) < 4 q^{r(2r-1)}$, we obtain $b \ge (19/216)/4 = 19/864$. $\square$

---

### 6.3 Four-Dimensional Dual-Spinor Calibrator and Burnside/Witt-Extension Second Moment

**Lemma 6.3 (Four-Dimensional Dual-Spinor Hyperbolic Calibrator).**
*On $P = D \oplus D^\vee \cong H^2$ ($D = \mathbb{F}_{q^2}$ totally isotropic), for every $M \in \mathrm{GL}_2(\mathbb{F}_q)$, $\iota(M) = \operatorname{diag}(M, M^{-T}) \in \mathrm{SO}(P)$ satisfies $\theta(\iota(M)) = \det(M) \bmod (\mathbb{F}_q^\times)^2$. Taking $M_1 = \text{mult}(\gamma)$ and $M_2 = \text{mult}(\gamma^2)$ for a primitive root $\gamma \in \mathbb{F}_{q^2}^\times$ produces two $\pm 1$-avoiding isometries of opposite spinor norms.*

*Proof.* Elementary transvections generate $\mathrm{SL}_2(\mathbb{F}_q)$ and have odd order $p = \operatorname{char}(\mathbb{F}_q)$, so $\theta \circ \iota$ factors through $\det$. On $\operatorname{diag}(a, 1)$, $\iota(\operatorname{diag}(a, 1))$ acts on the first hyperbolic plane $\langle e, f \rangle$ as $R_{e + f} R_{e + af}$ with $Q(e + f) = 1$ and $Q(e + af) = a$, giving $\theta = a \bmod \square$. The determinants $N(\gamma)$ and $N(\gamma)^2$ lie in opposite square classes, and the eigenvalues $\gamma^{\pm 1}, \gamma^{\pm q}$ and $\gamma^{\pm 2}, \gamma^{\pm 2q}$ have orders $\ge (q^2 - 1)/2 \ge 4 > 2$. $\square$

**Proposition 6.4 (Burnside/Witt-Extension Second-Moment Spinor Bound for $s \ge 5$).**
*Let $W_0$ be non-degenerate over $\mathbb{F}_q$ ($q$ odd) of even dimension $2s \ge 10$. The proportion $b_{W_0}$ of elements in $O(W_0)$ lying in $\Omega(W_0)$ and avoiding $\pm 1$ satisfies*
$$b_{W_0} \;\ge\; \frac{1}{q^{100}} \left( \frac{19}{864 \, |O_4^+(q)|} \right)^2. \tag{6.2}$$

*Proof.* Let $\mathcal{P}$ be the set of all plus-type $4$-subspaces $P \subset W_0$ (with $E = P^\perp$ of dimension $2r = 2s - 4 \ge 6$). For random $g \in O(W_0)$, let $Y(g)$ count $P \in \mathcal{P}$ stabilized by $g$, and $X_{\mathrm{good}}(g)$ count $P \in \mathcal{P}$ stabilized by $g$ such that $g|_{P^\perp} \in \mathrm{SO}(P^\perp)$ avoids $\pm 1$ and $g|_P \in \{\iota(M_1), \iota(M_2)\}$ matches $\theta(g|_{P^\perp})$. By Witt transitivity and Lemmas 6.2–6.3, $\mathbb{E}[X_{\mathrm{good}}] \ge b / |O_4^+(q)| \ge 19/(864 |O_4^+(q)|)$.

By Burnside's lemma, $\mathbb{E}[X_{\mathrm{good}}^2] \le \mathbb{E}[Y^2] = \#(O(W_0) \backslash (\mathcal{P} \times \mathcal{P}))$. Lifting $(P_1, P_2)$ to an $8$-tuple $\mathbf{v} = (v_1, \dots, v_8) \in W_0^8$ cannot decrease orbit count. To $\mathbf{v}$, attach its symmetric $8 \times 8$ Gram matrix $G(\mathbf{v})$ ($\le q^{36}$ choices) and linear-relation kernel $K(\mathbf{v}) = \ker(f_{\mathbf{v}}) \subseteq \mathbb{F}_q^8$ ($\le q^{64}$ choices), where $f_{\mathbf{v}}(e_i) = v_i$. If $\mathbf{v}^{(1)}, \mathbf{v}^{(2)}$ share $(G, K)$, then $\varphi(f_1(c)) = f_2(c)$ defines a metric isomorphism between their possibly **degenerate** spans $U_1, U_2 \le W_0$ sending $\operatorname{rad}(U_1) = f_1(\ker G)$ onto $\operatorname{rad}(U_2) = f_2(\ker G)$. Splitting $U_i = U_i^{\mathrm{nd}} \perp \operatorname{rad}(U_i)$, because $W_0$ is **non-degenerate**, $(U_i^{\mathrm{nd}})^\perp$ is non-degenerate and embeds $\operatorname{rad}(U_i)$ into an orthogonal sum of $\dim \operatorname{rad}(U_i)$ hyperbolic planes $H_i \le (U_i^{\mathrm{nd}})^\perp$, extending $\varphi$ to an isometry between non-degenerate subspaces $U_1^{\mathrm{nd}} \perp H_1 \xrightarrow{\sim} U_2^{\mathrm{nd}} \perp H_2$; Witt cancellation then extends it to $O(W_0)$. Thus $\mathbb{E}[X_{\mathrm{good}}^2] \le q^{36} \cdot q^{64} = q^{100}$, and Cauchy–Schwarz gives (6.2). $\square$

---

### 6.4 Small Codimensions $3 \le s \le 4$, Unified Explicit Bound $c_\Omega(q)$, and Boundaries

**Lemma 6.5 (Existence of $\pm 1$-Avoiding Elements in $\Omega(W_0)$ for $3 \le s \le 4$).**
*For even $\dim W_0 = 2s$ with $s \in \{3, 4\}$ ($q$ odd), $\Omega(W_0)$ contains a $\pm 1$-avoiding element, so $b_{W_0} \ge 1/|O(W_0)| > 1/(4 q^{28})$.*

*Proof.* In plus-type ($H^s = \mathbb{F}_{q^s} \oplus \mathbb{F}_{q^s}^\vee$), squaring $\operatorname{diag}(\text{mult}(\alpha), \text{mult}(\alpha)^{-T})$ for primitive $\alpha \in \mathbb{F}_{q^s}^\times$ lies in $\Omega(W_0)$ with eigenvalue orders $(q^s - 1)/2 \ge 13$. In minus-type, on $E = \mathbb{F}_{q^{2s}}$ with $K = \mathbb{F}_{q^s}$ and $Q(x) = \operatorname{Tr}_{K/\mathbb{F}_q}(x^{q^s + 1})$, the form is non-degenerate with $1 + (q^{s-1} - 1)(q^s + 1) = N_{2s}^-$ isotropic vectors (minus-type); for a generator $\beta$ of $\ker(N_{E/K})$ (order $q^s + 1$), $g = \text{mult}(\beta^2) \in \Omega(W_0)$ has eigenvalue orders $(q^s + 1)/2 \ge 14$. Finally $|O(W_0)| < 4 q^{s(2s-1)} \le 4 q^{28}$. $\square$

**Theorem 6.6 (Uniform Finite-Dimensional Explicit Rational Bound Across All Four Centerless Orthogonal Families).**
*For every odd prime power $q$, put*
$$b_W(q) \;:=\; \min\left\{ \frac{1}{4 q^{28}},\; \frac{1}{q^{100}}\left(\frac{19}{864 \, |O_4^+(q)|}\right)^2 \right\}, \qquad c_\Omega(q) \;:=\; \frac{b_W(q)}{4 q^6} \;>\; 0. \tag{6.3}$$
*Then for every $\Omega(V)$ in the four centerless families of Section 6.1, the inverse-closed normal subset $S \subset \Omega(V)$ satisfies $h \notin S^2$ and $|S|/|\Omega(V)| \ge c_\Omega(q) > 0$.*

*Proof.* Each $g \in S$ uniquely determines $U = \operatorname{Fix}(g)$. Witt transitivity, Proposition 6.4 ($s \ge 5$), Lemma 6.5 ($s \in \{3, 4\}$), and $|O(U)| < 4 q^6$ (both $|O_3(q)| = 2 q(q^2 - 1)$ and $|O_4^+(q)| = 2 q^2(q^2 - 1)^2$) give $|S|/|\Omega(V)| \ge |S|/|O(V)| \ge b_W(q)/|O(U)| \ge c_\Omega(q)$. $\square$

**Remark 6.7 (Central Orthogonal Families and Characteristic $2$).** In $\Omega_{2n}^\epsilon(q)$ when $q^n \equiv \epsilon \pmod 4$, $-I_V \in \Omega(V)$ creates a second projective lift $-h$ that swaps the large $(-1)$-eigenspace for a $(+1)$-eigenspace, blocking this single-lift rank barrier; in characteristic $2$, $+1$ and $-1$ coincide. These are limitations of this rank-obstruction method, not impossibility proofs.

---

## 7. Exact Finite Spectra Across Six Classical Groups and Dual-Channel Reproducible Verification

### 7.1 Exact Class-Multiplication Tensors and Six-Group Finite Spectrum

For a finite group $G$ with conjugacy classes $C_0 = \{1\}, C_1, \dots, C_{k-1}$ and fixed target representative $h \in C_h$, define the per-element class-multiplication tensor
$$T_{h, i, j} \;:=\; \#\{ a \in C_i : a^{-1} h \in C_j \} \;=\; \frac{|C_i| |C_j|}{|G|} \sum_{\chi \in \operatorname{Irr}(G)} \frac{\chi(C_i) \chi(C_j) \overline{\chi(C_h)}}{\chi(1)}. \tag{7.1}$$
For a fixed non-identity target $h \neq 0$, normal subsets $S = \bigcup_{i \in I} C_i$ avoiding $h$ in $S^2$ correspond bijectively to independent sets in the weighted graph $\Gamma_h$ (deleting vertices with self-loops $T_{h, i, i} > 0$, placing edge $\{i, j\}$ when $T_{h, i, j} > 0$, vertex weights $w_i = |C_i|$). Inverse-closed normal subsets correspond bijectively to independent sets of the quotient graph obtained by contracting each inverse-class orbit $\{i, i^{-1}\}$ (turning internal edges into self-loops and summing weights). Exact branch-and-bound / memoized maximum-weight independent-set optimization across **every** non-identity target determines $\alpha(G)$, $\alpha_{\mathrm{inv}}(G)$, and (for binary linear groups) $\alpha_{\mathrm{inv}, T}(G)$ with zero heuristics.

All numerators below are normalized by the exact group order $|G|$ in the same row (class weights are conjugacy class cardinalities, never class counts):

| Group $G$ | Order $|G|$ | Classes $k$ | Arbitrary $\alpha$ Numerator | Inverse-Closed $\alpha_{\mathrm{inv}}$ Numerator | Binary $T$-Avoiding $\alpha_{\mathrm{inv}, T}$ Numerator | Exact Ratios and Key Structural Features |
|---|---:|---:|---:|---:|---:|---|
| $\mathrm{GL}_3(2) \cong L_3(2)$ | $168$ | $6$ | **$25$** | **$22$** | **$1$** | $\alpha = 25/168$, $\alpha_{\mathrm{inv}} = 11/84$, $\alpha_{\mathrm{inv}, T} = 1/168$ |
| $\mathrm{GL}_4(2) \cong A_8$ | $20{,}160$ | $14$ | **$1{,}457$** | **$1{,}457$** | **$1{,}457$** | $\alpha = \alpha_{\mathrm{inv}} = \alpha_{\mathrm{inv}, T} = 1457/20160$ |
| $\mathrm{GL}_5(2) \cong L_5(2)$ | $9{,}999{,}360$ | $27$ | **$52{,}856$** | **$52{,}856$** | **$1$** | $\alpha = \alpha_{\mathrm{inv}} = 6607/1249920$ (all $8$ derangement targets optimal; witness weight $52{,}856$) |
| $\mathrm{GL}_6(2) \cong L_6(2)$ | $20{,}158{,}709{,}760$ | $60$ | **$331{,}518{,}465$** | **$331{,}518{,}465$** | **$331{,}518{,}465$** | $\alpha = \alpha_{\mathrm{inv}} = \alpha_{\mathrm{inv}, T} = 7367077/447971328$; **unique** optimal target `2A` (size $1953$); strict $> 3\times$ non-monotone jump from $n = 5$ |
| $\mathrm{PSp}_2(5) \cong A_5$ | $60$ | $5$ | **$13$** | **$13$** | N/A | $\alpha = \alpha_{\mathrm{inv}} = 13/60$ (all classes real, $q \equiv 1 \pmod 4$) |
| $\mathrm{PSp}_4(3) \cong U_4(2)$ | $25{,}920$ | $20$ | **$3{,}725$** | **$3{,}725$** | N/A | $\alpha = \alpha_{\mathrm{inv}} = 745/5184$ |

Additional verified structural facts from the finite census:
- **Complete $\mathrm{GL}_5(2)$ 26-target spectrum**: In matrix canonical order, the exact maximum-weight optima across all $26$ non-identity targets are
  $$(1, 466, 466, 466, 1, 466, 466, 466, 466, 6976, 6976, 6976, 6976, 6976, 6976, 466, 1, \underbrace{52856, \dots, 52856}_{8\text{ derangements}}, 1), \tag{7.2}$$
  identified with ATLAS/CTblLib class order via the tensor-preserving permutation
  $$(0, 2, 9, 7, 6, 5, 10, 8, 13, 14, 17, 18, 11, 12, 15, 16, 4, 3, 19, 20, 21, 22, 23, 25, 24, 26, 1). \tag{7.3}$$
- **$\mathrm{GL}_6(2)$ optimal witness and binary sextic remark**: The global optimum $331{,}518{,}465$ in $\mathrm{GL}_6(2)$ (both unrestricted and inverse-closed) is uniquely attained at transvection target `1` (`2A`, size $1953$) by the $5$-class witness `{0, 4, 19, 20, 26}` ($1 + 111104 + 5713920 + 5713920 + 319979520$). Over $\mathbb{F}_2$, $X^6 + X^5 + X^3 + X + 1 = (X^2 + X + 1)^3$ is reducible; the unique irreducible self-reciprocal sextic is $X^6 + X^3 + 1$ (whose roots are primitive $9$th roots of unity, with $\operatorname{ord}_9(2) = 6$).

---

### 7.2 Dual-Channel Independent Mechanical Verification

The standalone verification script [`verify_larsen_s4_classical_groups.py`](verify_larsen_s4_classical_groups.py) uses exclusively the Python 3.9+ standard library with exact integer and `Fraction` arithmetic (pure 7-bit ASCII, pure LF, maximum line width $112 \le 115$ columns, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`, Python 3.9 AST-validated, with `sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))` and `sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))` as the first two statements of `main()`). It cross-validates every algebraic theorem and finite spectrum across **two independent channels** plus **48 physical source-mutation tests**:

1. **Channel 1 — Lossless Splitting-Prime Frobenius Reconstruction from Public ATLAS Character Tables (No GAP Runtime)**:
   - **CTblLib 1.3.4 (`ct5`, `ct6`)**: Embedded public numerical entries of `L5(2)` and `L6(2)` from `ctoline5.tbl` (optional `--source <path/to/ctoline5.tbl>` checks file SHA-256 `d8645054fc7b255254be683c8a50dcc88d73a7b1bcbb9f6db2aca4b7dc604009`). Verified via trial-division-certified splitting primes $p = 10{,}005{,}871$ (`L5(2)`) and two independent primes $p_1 = 20{,}158{,}885{,}531$, $p_2 = 20{,}159{,}373{,}781$ (`L6(2)`), confirming primitive roots, $\sum \chi(1)^2 = |G|$, full row orthogonality, exact integer bounds $0 \le T_{h,i,j} \le \min(|C_i|, |C_j|) < |G| < p$ (guaranteeing unique lossless integer recovery), row marginals, complete $26$-target spectrum (7.2), $D_5^2$ minimum `807168`, and identical `GL_6(2)` $216{,}000$-entry tensor SHA-256 `1884edcaa1bbe6cdfae04c7cdc8367c1d0364e31d6bcdbcc5f57fab2fda5aee8`.
   - **CTblLib 1.3.10 (`atlas6`)**: Embedded public numerical character-table images of all six groups `L3(2)`, `A8`, `L5(2)`, `L6(2)`, `A5`, `U4(2)` from official archive `ctbllib-1.3.10.tar.gz` (archive SHA-256 `5dabe5f16d8b1fbcc99f2da3d54420c79de1fb368d3cba1c3805d118456f5b7f`) at six trial-division-certified splitting primes $M = (21000000029, 21000000841, 21000016591, 21000042631, 21000000031, 21000000019)$, checking column orthogonality, class inversion, identity multiplication, class-product bounds and mass conservation, and confirming all six exact triples `(free, inv, T_inv)` in Section 7.1.
2. **Channel 2 — Direct Matrix / Transvection Group Generation (Zero Character Tables)**:
   - **`gl` (`GL_3(2)`, `GL_4(2)`)**: Full bit-matrix generation of all $168$ and $20{,}160$ matrices, transvection derangement base pairs and $2 \times 2$ induction block, direct verification of non-self-reciprocal Singer self-square transvections across all $14$ and $30$ nonzero directions, $D_n^2$ minima (`12` and `1568`), and global independent-set optima (`25` and `1457`).
   - **`sp2`, `sp4` ($\mathrm{Sp}_2(5)$, $\mathrm{Sp}_4(3)$)**: Direct generation from symplectic transvections of all $120$ matrices of $\mathrm{Sp}_2(5)$ ($\mathrm{PSp}_2(5)$ order $60$, $5$ classes, extrema `13, 13`) and all $51{,}840$ matrices of $\mathrm{Sp}_4(3)$ ($\mathrm{PSp}_4(3)$ order $25{,}920$, $20$ classes, extrema `3725, 3725`) — matching Channel 1 identically. In addition, inside $\mathrm{Sp}_4(3)$: (i) the strictly hyperbolic cyclic class $H = A \oplus A^{-T}$ ($A = \bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 1 \end{smallmatrix}\bigr)$) is verified to have size $6{,}480$ and its square covers all $51{,}840$ elements of $\mathrm{Sp}_4(3)$; (ii) the $n = 2$ counterexample $S = S_+ \cup (-S_+)$ of Theorem 4.2 is verified to have exact cardinality $40 + 40 = 80$, and all $80 \times 80 = 6{,}400$ pairwise products avoid both signed transvection classes $\pm T^+$.
3. **Exact Algebraic, Sieve, and Structural Modules**:
   - **`unit` & `gu`**: Partition-by-partition evaluation of $p_k, a_k$ ($k \le 20$), $\mathbb{Q}[C_3]$ determinant-ring deconvolution, $D_0 = 3$, $0 \le D_m \le 1$ ($m \ge 1$), counter-stratum $(2, 5, 2, 3)$ and exhaustive $648$-basis $\mathrm{GU}_3(2)$ census (`[0, 72, 72] / [216, 216, 216]`), $s_2 \dots s_{20}$, exact $B_{18}$ and positive tail gap (5.12).
   - **`orth` & `extra`**: Exhaustive $4 \times 4$ ($729$ matrices per Gram sign: `252`, `288` good) and sampled $6 \times 6$ (`262`, `266` good) $\mathbb{F}_3$ Cayley checks; $4$D dual-spinor calibrators via Zassenhaus formula and full $O_4^+(3)$ reflection-generator BFS ($1{,}152$ elements, spinor-$1$ subgroup $576$); minus-type trace-norm spaces in dimensions $6$ and $8$ (`225`, `2133` zero vectors); $19/216$ and $19/864$.
   - **`recip`**: $\mathrm{GL}_3(2)$ reciprocal cubic classes (`24`, `24`), sharp $m = 3$ ratio $5/7$, $\mathbb{E}[N_p(W)] = 1$, two-block rank lower bound $6$ vs. Lipschitz bounds `{6, 12, 18}`, and $5/24696$.
   - **`arith`**: Tightened constant **$34$** exact integer-square verification $B_n^2 n^2 2^n \le 34^2$ across $n = 2, \dots, 30$ (equality at $n = 2$), exact induction base $m = 2 \mapsto 4 \le 8$, exact primary envelope and self-reciprocal counts (`sr(1..5) = [1, 1, 1, 2, 3]`), $(X^2 + X + 1)^3$ and $X^6 + X^3 + 1$ checks; unitary $5$D self-dual block norm congruence and fiber sizes across $15$ prime powers $q \in [2, 49]$; $\mathrm{PSp}_{2n}(3)$ constant $25/82944$; exact $D = 1$ field construction (4.11) across $60$ pairs in $q \in \{5, 7, 11, 13, 19, 23\}$ (including $\mathbb{F}_7, u = 3$); $9$ Sylvester shear uniqueness checks; binary permutation character $\tau$ ratios ($n = 3, \dots, 17$); $33$ direct vector-action Jordan traces; and binary cycle-index coefficients up to degree $8$.
   - **`schur` & `cayley_sp`**: Exhaustive $\mathbb{F}_3$ Schur-complement updates across both the $336$-case ($\pm 1$-avoiding, nonzero $(u, z)$, $24$ barrier hits) and complete $1{,}044$-case (all $\det(I - h) \neq 0$, $234$ barrier hits) spaces; and all $26{,}304$ signed symplectic Cayley perturbation pairs (4.12) across $q \in \{3, 5, 7\}$.
   - **`mutants`**: Built-in AST/ASCII/LF hygiene validator plus **48 physical temporary-file source mutants** covering every verification module, each parsed with Python 3.9 AST and executed as an independent subprocess in **both** `-B -S` and `-B -S -O` modes ($96$ child process runs), verifying exit code `1`, `0` bytes on `stderr`, and exact expected `FAIL <tag>` semantic rejection.

**Verified Execution Record (Windows x86-64, CPython 3.9.13, `PYTHONUTF8=0`)**:
- Source file `verify_larsen_s4_classical_groups.py`: `57,762` bytes, SHA-256 `2521f266b8d5d09754876b028ee31e39da5c35141b3a33643988c08af2cfc1d9` (max line width `112 <= 115`, pure 7-bit ASCII, pure LF, Python 3.9 AST validated).
- Under both `PYTHONUTF8=0 python -B -S verify_larsen_s4_classical_groups.py --mutate` (`25.22s`) and `PYTHONUTF8=0 python -B -S -O verify_larsen_s4_classical_groups.py --mutate` (`23.54s`): exit code `0`, `0` bytes on `stderr`, `48/48` physical semantic source mutants killed in both `-B -S` and `-B -S -O` modes ($96$ rejections), and byte-identical `3,280`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `e9e7415ff11e7362b08f7c5e729401016632fb5beed920ded292f8ecab941950`.

**Honest Verification Boundary**: Finite exact arithmetic computations certify small-rank spectra, explicit inequalities, local algebraic formulas, matrix-generated small groups, and verifier mutation sensitivity; they do **not** substitute for the unbounded-rank analytic, representation-theoretic, and Witt-extension proofs in Sections 2–6, nor do they independently re-derive the published CTblLib ordinary character tables of `L5(2)` and `L6(2)`.

---

## 8. Comprehensive Literature Comparison and Primary Bibliography

### 8.1 Literature Alignment Table

| Primary Source & Exact Location | Scope and Established Result | Exact Relationship to This Monograph |
|---|---|---|
| **Larsen**, ICM 2022 (§4, pp. 1629–1630); **Shalev**, ECM Q1.5 | Formulates normal-subset squaring $S^2 \cup \{1\} = G$ (distinguished from Pyber's Problem 20.74(a) logarithmic-density formulation; see Sheinfeld §8) | Problem source; Sections 2–6 establish sharp positive/negative regimes across all classical families |
| **Larsen–Shalev–Tiep**, *Trans. AMS* **377** (2024), 863–885 (Thm. A, Thm. 5.3, Cor. 5.4) | Bounded-rank large-field covering (Thm. A); fixed-field counterexamples for *two distinct* normal subsets $ST$ (Thm. 5.3, Cor. 5.4) | Distinct regime / two-set product; does not automatically produce single-subset inverse-closed $S^2$ counterexamples |
| **Guralnick–Larsen–Tiep**, *Invent. Math.* **235** (2024), 151–210 (Thm. 1.3) | Character-level bounds $|\chi(g)| \le \chi(1)^\varepsilon$ under centralizer upper bounds $|C_G(g)| \le |G|^{\delta(\varepsilon)}$ | Precursor character estimates; does not cover all slowly growing supports uniformly without Cor. 5.6 below |
| **Larsen–Tiep**, *Ann. of Math.* **200** (2024), 1–70 (`2403.09046`, Thm. 5.5, Cor. 5.6, Ex. 5.7) | Degree-power bound (Thm. 5.5), exponential geometric-support bound $|\chi(g)|/\chi(1) \le q^{-\gamma s(g)}$ for $\chi(1) > 1$ (Cor. 5.6), binary permutation character $\tau$ (Ex. 5.7) | Core Tier-1 spectral input (1.7) for Theorems 2.2, 3.2(1), and 4.1 |
| **Bünger–Nielsen**, *LAA* **297** (1999), Thm. 4.2; **Nielsen**, `2509.26237v2` (2026-05-20, Lem. 1.6(2), Thm. 1.1(1), Ex. 1.2) | Non-mutually-inverse cyclic classes contain transvections (Lem. 1.6(2)); symplectic cyclic class-product covering for $\dim \ge 6$ or $\dim = 4, \mathbb{F}_3$ or triangulable (Thm. 1.1(1)), $\mathrm{Sp}_4(5)$ counterexample (Ex. 1.2) | Lem. 1.6(2) already covers Step 2 of Theorem 2.1; Thm. 1.1(1) is the covering engine for Theorem 4.1 ($\dim U \ge 6$ used as uniform sufficient condition) |
| **Nielsen**, `2606.17885v2` (2026-08-11, Thm. 1.4, §4.2) | Product of two $(m, n - m)$-cyclic invertible classes covers all compatible-determinant non-scalars ($n \ge 4$; $n \ge 5$ over $\mathbb{F}_3$), no semisimplicity required | Covering engine for Theorem 2.2 (Proof 2), Section 2.3 ($D_n^2 = \mathrm{GL}_n(2)$ for $n \ge 5$), and Theorem 3.2(1) |
| **Sheinfeld**, `2609.22004v1` (2026-09-18, Thms. 1.2, 1.3, 1.6, §§2.5, 5–8, Lem. 6.1, Thm. 6.2, Thm. 8.2, Rem. 8.3) | Repeated reciprocal-block rank obstruction (Thm. 1.2, §6); $C C^{-1} \supseteq \mathrm{GL}_n(2) \setminus T$ for $|C| \ge |G|^{1-\eta}$ (Thm. 1.3); inverse-closed $1/960$ in $\mathrm{SL}_n(5)$ odd $n \ge 5$ extended to $\gcd(n, q - 1) = 1$ (Thm. 8.2, Rem. 8.3) | Direct Tier-2 precedent: Thm. 1.3 + Thm. 2.1 immediately yields (2.4); §6 underpins Thm. 2.3 ($5/24696$); Thm. 3.2(2) extends Rem. 8.3 to all $q - 1 \nmid n$; neither complete center dichotomy nor $\mathrm{PSp}_{2n}(3)$ Thm. 4.2 appears in v1 |
| **Wall** (1963), **Wonenburger** (1966, Thm. 2), **Vinroot**, **Tiep–Zalesski** (*JGT* **8**, 2005) | Classical conjugacy invariants, antisymplectic involutions, and real conjugacy classes | Wonenburger Thm. 2 (via Vinroot) proves all classes real in $\mathrm{Sp}_{2n}(q)$ for $q \equiv 1 \pmod 4$ (Theorem 4.1) |
| **Kung** (*LAA* **36**, 1981) & **Stong** (*AAM* **9**, 1988) | Linear cycle index (Kung) and asymptotic statistics (Stong) — two distinct papers | Classical Tier-1 foundations for Sections 2–3 |
| **Fulman** (*JGT* **2**, 1999, `math/9712239`, Thms. 10, 12, 18), **Fulman** (`math/0003010`), **Fulman–Neumann–Praeger** (*Mem. AMS* **176**, 2005) | Classical cycle indices (symplectic Thm. 12, unitary Thm. 18), probabilistic unipotent/Steinberg counts, matrix generating functions | Classical Tier-1 inputs for Sections 2, 4, and 5 |
| **Britnell** (*JGT* **9**, 2006) & **Fulman–Garzoni–Guralnick** (`2403.17291`, Thms. 2.4, 2.6, §5, Appendix) | $\mathrm{SU}_n(q)$ determinant DFT cycle index and coset-sieve asymptotics ($q = 2, t = 1$ matches $F_2(1)$ and $b_m$) | Direct Tier-1 counting precedents for Section 5.4; our increment is the finite-dimensional uniform $s_n \ge 1/99$ bound and $D_0 = 3$ convolution |
| **Fulman–Guralnick** (`subspace04_13_2015v2.pdf`, Thm. 9.24(1)) | Asymptotic proportion $\ge 0.348$ of regular semisimple $\mathbb{F}_q$-eigenvalue-free elements in odd-$q$ $\Omega_{2n}^\pm(q)$ | Direct Tier-1 asymptotic precedent for Section 6; our increment is the threshold-free finite-dimensional explicit rational bound $c_\Omega(q)$ |
| **Larsen–Shalev–Tiep** (*Forum Math. Sigma*, Thm. A) & **Burness–Fusari** (`2409.01043`, Thm. E, Rem. 1.8) | Large-rank derangement covering $D^2 = G$ and $P_1$ stabilizer exclusions | Tier-1 derangement background for Section 2.3 |
| **Larsen–Tiep** (`2403.09047v2`), **Larsen–Taylor–Tiep** (`2204.09262`), **Guralnick–Malle** (`1005.3756`), **Guralnick–Tiep** (`1302.0333`) | Asymptotic Thompson Conjecture, selected regular semisimple covering, effective Waring bounds | Opposite quantifier ($\exists$ covering class vs. $\forall$ dense normal subset) |
| **Breuer**, GAP CTblLib 1.3.4 & 1.3.10 | Public ordinary character tables of `L3(2)`, `A8`, `L5(2)`, `L6(2)`, `A5`, `U4(2)` | Public numerical input data for Channel 1 in Section 7 |

---

### 8.2 Primary Bibliography

1. M. Larsen, *Character estimates for finite simple groups and applications*, Proc. ICM 2022, Vol. 3, EMS Press, pp. 1622–1635 (§4, *Products of conjugacy classes*, pp. 1629–1630), `doi:10.4171/ICM2022/14`, `https://ems.press/books/standalone/275/5442`.
2. A. Shalev, *Some results and problems in the theory of word maps*, Erdős Centennial / ECM Question 1.5, `https://ems.press/books/standalone/262/5207`.
3. M. Larsen, A. Shalev, and P. H. Tiep, *Products of normal subsets*, Trans. Amer. Math. Soc. **377** (2024), 863–885, `doi:10.1090/tran/8960` (`https://par.nsf.gov/servlets/purl/10527973`).
4. M. Larsen, A. Shalev, and P. H. Tiep, *Products of derangements in simple permutation groups*, Forum Math. Sigma **10** (2022), Paper No. e83, `doi:10.1017/fms.2022.69`.
5. R. M. Guralnick, M. Larsen, and P. H. Tiep, *Character levels and character bounds for finite classical groups*, Invent. Math. **235** (2024), 151–210, `doi:10.1007/s00222-023-01221-5`.
6. M. Larsen and P. H. Tiep, *Uniform character bounds for finite classical groups*, Ann. of Math. **200** (2024), 1–70, `https://annals.math.princeton.edu/2024/200-1/p01` (`arXiv:2403.09046`, Thm. 5.5, Cor. 5.6, Ex. 5.7).
7. M. Larsen and P. H. Tiep, *Character estimates for finite classical groups and the asymptotic Thompson Conjecture*, `arXiv:2403.09047v2` (v1 titled *Thompson's Conjecture for Large Unitary Groups*).
8. O. Sheinfeld, *On Shalev's Quantitative Version of Thompson's Conjecture*, `arXiv:2609.22004v1` (2026-09-18), `https://arxiv.org/abs/2609.22004v1` (Thms. 1.2, 1.3, 1.6, §§2.5, 5–8, Lem. 6.1, Thm. 6.2, Thm. 8.2, Rem. 8.3).
9. K. Nielsen, *Products of nonprimary cyclic conjugacy classes in the general linear group*, `arXiv:2606.17885v2` (2026-08-11), `https://arxiv.org/abs/2606.17885v2` (Thm. 1.4, §4.2).
10. K. Nielsen, *Products of strictly hyperbolic conjugacy classes in symplectic groups*, `arXiv:2509.26237v2` (2026-05-20), `https://arxiv.org/abs/2509.26237v2` (Thm. 1.1(1), Ex. 1.2, Lem. 1.6(2)).
11. F. Bünger and K. Nielsen, *A matrix-decomposition theorem for $GL_n(K)$*, Linear Algebra Appl. **298** (1999), 39–50, `doi:10.1016/S0024-3795(99)00138-X` (Thm. 4.2).
12. G. E. Wall, *On the conjugacy classes in the unitary, symplectic and orthogonal groups*, J. Austral. Math. Soc. **3** (1963), 1–62, `doi:10.1017/S1446788700027622`.
13. M. J. Wonenburger, *Transformations which are products of two involutions*, J. Math. Mech. **16** (1966), 327–338 (Thm. 2); see also C. R. Vinroot, *A factorization in $\mathrm{GSp}(V)$*, `https://www.math.wm.edu/~vinroot/gspfactor.pdf`.
14. P. H. Tiep and A. E. Zalesski, *Real conjugacy classes in algebraic groups and finite groups of Lie type*, J. Group Theory **8** (2005), 291–315, `doi:10.1515/jgth.2005.8.3.291`.
15. J. P. S. Kung, *The cycle structure of a linear transformation over a finite field*, Linear Algebra Appl. **36** (1981), 141–155, `doi:10.1016/0024-3795(81)90227-5`.
16. R. Stong, *Some asymptotic results on finite vector spaces*, Adv. Appl. Math. **9** (1988), 167–199, `doi:10.1016/0196-8858(88)90012-7`.
17. J. Fulman, *Cycle indices for the finite classical groups*, J. Group Theory **2** (1999), 251–289, `doi:10.1515/jgth.1999.017` (`arXiv:math/9712239`, Thms. 10, 12, 18).
18. J. Fulman, *A probabilistic approach to conjugacy classes in the finite symplectic and orthogonal groups*, J. Algebra **234** (2000), 207–224, `arXiv:math/0003010`.
19. J. Fulman, P. M. Neumann, and C. E. Praeger, *A generating function approach to the enumeration of matrices in classical groups over finite fields*, Mem. Amer. Math. Soc. **176** (2005), no. 830, `doi:10.1090/memo/0830`.
20. J. R. Britnell, *Cyclic, separable and semisimple transformations in the special unitary groups over a finite field*, J. Group Theory **9** (2006), 547–569, `doi:10.1515/JGT.2006.037`.
21. J. Fulman, D. Garzoni, and R. M. Guralnick, *Shifted partial derangements in finite classical groups*, `arXiv:2403.17291`, `https://arxiv.org/abs/2403.17291` (Thms. 2.4, 2.6, §5, Appendix).
22. J. Fulman and R. M. Guralnick, preprint `subspace04_13_2015v2.pdf`, `https://dornsife.usc.edu/jason-fulman/wp-content/uploads/sites/224/2023/06/subspace04_13_2015v2.pdf` (Thm. 9.24(1)).
23. P. M. Neumann and C. E. Praeger, *Derangements and eigenvalue-free elements in finite classical groups*, J. London Math. Soc. **58** (1998), 564–586, `doi:10.1112/S0024610798006772`.
24. T. C. Burness and M. Fusari, *On derangements in simple permutation groups*, `arXiv:2409.01043v2`, `https://arxiv.org/abs/2409.01043v2` (Thm. E, Rem. 1.8, Rem. 3.17, Lem. 3.18).
25. M. Larsen, J. Taylor, and P. H. Tiep, *Character bounds for regular semisimple elements and asymptotic results on Thompson's conjecture*, Math. Z. **303** (2023), no. 2, Paper No. 47, `doi:10.1007/s00209-022-03193-3`, `arXiv:2204.09262`.
26. S. V. Skresanov, *Expanders and growth of normal subsets in finite simple groups of Lie type*, Bull. Lond. Math. Soc., `doi:10.1112/blms.70161`, `arXiv:2406.12506`.
27. D. Dona, A. Maróti, and L. Pyber, *Growth of normal subsets in finite simple groups*, Bull. Lond. Math. Soc. **56** (2024), no. 8, 2704–2710, `doi:10.1112/blms.13093`, `arXiv:2401.12128`.
28. M. Larsen and P. H. Tiep, `arXiv:2305.04806` (conjugacy-class squares and normal subsets in alternating groups).
29. R. M. Guralnick, G. Malle, and P. H. Tiep, `arXiv:1202.2627` (Arad–Herzog single-class product questions); R. M. Guralnick and G. Malle, `arXiv:1005.3756`; R. M. Guralnick and P. H. Tiep, `arXiv:1302.0333`.
30. M. W. Liebeck and A. Shalev, *Diameters of finite simple groups: sharp bounds and applications*, Ann. of Math. **154** (2001), 383–406.
31. J. Fulman and R. M. Guralnick, `arXiv:0902.2238`; M. Larsen, A. Shalev, and P. H. Tiep, *Characteristic covering numbers*, `arXiv:2101.02682`.
32. T. Breuer, *The GAP Character Table Library (CTblLib)*: version 1.3.4 (`gap-character-tables_1.3.4-1_all.deb`, `ctoline5.tbl` SHA-256 `d8645054fc7b255254be683c8a50dcc88d73a7b1bcbb9f6db2aca4b7dc604009`) and version 1.3.10 (`https://www.math.rwth-aachen.de/~Thomas.Breuer/ctbllib/ctbllib-1.3.10.tar.gz`, archive SHA-256 `5dabe5f16d8b1fbcc99f2da3d54420c79de1fb368d3cba1c3805d118456f5b7f`, tables `L3(2)`, `A8`, `L5(2)`, `L6(2)`, `A5`, `U4(2)`).
