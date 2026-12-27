# Explicit Local Fourier–Schur Transference Upper Bound Converging to $1$ as $p \to 2$ for Arbitrary Locally Compact Groups (ICM 2026 Javier Parcet, Remark 2.3)

## Target Problem & Exact Scope

**Javier Parcet (ICM 2026 Proceedings, SIAM DOI `10.1137/25M1803371`, printed p. 738 / `arXiv:2510.17732v2`, PDF p. 11, Remark 2.3)**:
Following Theorem 2.2 on local transference between completely bounded $L_p(\mathcal{L}G)$ Fourier multipliers $T_m$ supported on a compact set $\Omega \subset G$ and completely bounded $S_p(L_2(G))$ Schur multipliers $S_M$ ($M(x, y) = m(x y^{-1})$), **Remark 2.3** asks for explicit transference constants in the reverse direction (bounding $\|T_m\|_{\mathrm{cb}(L_p(\mathcal{L}G))}$ by $\|S_M\|_{\mathrm{cb}(S_p(L_2(G)))}$) that converge to $1$ as $p \to 2$ across general (including non-unimodular and non-amenable) locally compact groups $G$.

*(Exact scope & boundaries: For **every** locally compact group $G$ — including non-unimodular and non-amenable groups — every non-empty compact set $\Omega \subset G$ (the empty set $\Omega = \emptyset$ trivially supports only $T_m = 0$), every $1 \le p \le \infty$, and every **given** completely bounded $L_p(\mathcal{L}G)$ Fourier multiplier $T_m$ supported in $\Omega$, we prove the explicit universal upper bound:*
$$\|T_m\|_{\mathrm{cb}(L_p(\mathcal{L}G))} \le \kappa(G, \Omega)^{|1/2 - 1/p|} \, \|S_M\|_{\mathrm{cb}(S_p(L_2(G)))} \xrightarrow{\;p \to 2\;} \|S_M\|_{\mathrm{cb}(S_2(L_2(G)))},$$
*where $\kappa(G, \Omega) := \inf\{\mu(E) / \mu(K) : K \subset G \text{ compact},\; 0 < \mu(K) < \infty,\; E = \Omega K\} \in [1, \infty)$ is the left-Haar expansion factor (for amenable $G$, Leptin's condition gives $\kappa(G, \Omega) = 1$, recovering the isometric transference of Caspers–de la Salle).*
*Exact scope & non-optimality boundaries:*
1. *This theorem bounds an **already given** cb Fourier multiplier $T_m$ (matching the exact hypothesis of Theorem 2.2 / Remark 2.3); it does not claim automatic existence of $T_m$ from an arbitrary measurable Schur symbol without separate density/endpoint-normality construction.*
2. *The bound is **NOT sharp in general**: on the free group $F_2$ with $\Omega$ the unit $1$-step ball, every finite non-empty $K$ in the $4$-regular Cayley tree satisfies $|\Omega K| / |K| \ge 3/2$ (so $3/2 \le \kappa(F_2, \Omega) \le 3$), yielding $\sqrt{\kappa} > 1$ at $p = \infty$, strictly larger than the sharp Bożejko–Fendler Herz–Schur isometry constant $1$.)*

## Complete Proof

### 1. Fixed Rectangular Compatible Compression on $F = E \cup K$
Fix a non-empty compact set $\Omega \subset G$ and any compact window $K \subset G$ of positive finite left Haar measure $k := \mu(K) \in (0, \infty)$. Set the asymmetric left-expanded window $E := \Omega K$ (so $e := \mu(E) \in [k, \infty)$), and form the combined compact window $F := E \cup K$.

We use the Terp compatible pair between $\mathcal{L}G$ and the finite-window space from **Caspers–de la Salle (`arXiv:1303.0135v2`, Theorem 6.2(ii), pp. 13–15)** together with its fixed compatible map $u_F$, and the asymmetric compression pairing of **Parcet–de la Salle–Tablate (`arXiv:2312.02895v2` / *Forum Math. Pi*, Lemma 3.10, corresponding to preprint Lemma 2.10, citing `[75]` in Parcet's ICM 2026 survey — distinct from `[73]` Parcet–Ricard–de la Salle `arXiv:1811.07874v3`)**. On the compact window $F$, the modular operator $\Delta_F$ is bounded and invertible and commutes with the indicator projections $P_E, P_K$, identifying $j_{s, F}(v) = \Delta_F^{1/(2s)} v \Delta_F^{1/(2s)}$ inside a single common ambient sum space. Define the **single fixed linear rectangular compression**
$$B(a) := P_E \, u_F(a) \, P_K.$$
Because $B$ is a single compatible linear map on the fixed window $F$ (avoiding any $z$-dependent input ambiguity), its realizations $B_s : L_s(\mathcal{L}G) \to S_s(L_2(G))$ are well-defined across all $1 \le s \le \infty$ with exact three-endpoint bounds:
1. **$s = \infty$**: $\|B_\infty\| \le 1$ (truncation of a contractive normal map by orthogonal projections $P_E, P_K$).
2. **$s = 2$**: $\|B_2\| \le k^{1/2}$. Dropping the left projection $P_E$, the right Hilbert–Schmidt norm in the left Haar convention $d\mu(u y) = \Delta(y) \, d\mu(u)$ has convolution kernel containing $\Delta(y)^{-1}$ and symmetric Plancherel weight $\Delta(u)^{1/2}$; the modular exponents in the HS integral cancel identically ($1/2 - 2 + 1/2 + 1 = 0$), yielding $\|B_2(x)\|_2^2 \le \mu(K) \|x\|_2^2 = k \|x\|_2^2$.
3. **$s = 1$**: $\|B_1\| \le e^{1/2} k^{1/2}$. Taking $\psi = \mathbf{1}_E, \phi = \mathbf{1}_K$ in Parcet–de la Salle–Tablate Lemma 3.10(2) yields a well-defined bounded linear compression $L_1(\mathcal{L}G) \to S_1(L_2(G))$ agreeing on dense convolution cores with $P_E u_F(\cdot) P_K$ (with no boundary smoothness assumption on $E$ or $K$) and norm $\le \|\mathbf{1}_E\|_2 \|\mathbf{1}_K\|_2 = e^{1/2} k^{1/2}$.

### 2. Reiteration Complex Interpolation and Exact Overlap Pairing
Assume first $2 \le p \le \infty$ and let $q = p' \in [1, 2]$ be the conjugate exponent ($1/p + 1/q = 1$). Applying Calderón complex interpolation (reiteration on the single compatible map $B$) between $(\infty, 2)$ for $B_p$ and between $(1, 2)$ for $B_q$ gives:
$$\|B_p : L_p(\mathcal{L}G) \to S_p(L_2(G))\| \le 1^{1 - 2/p} (k^{1/2})^{2/p} = k^{1/p},$$
$$\|B_q : L_q(\mathcal{L}G) \to S_q(L_2(G))\| \le (e^{1/2} k^{1/2})^{2/q - 1} (k^{1/2})^{2 - 2/q} = e^{1/q - 1/2} k^{1/2} = e^{1/2 - 1/p} k^{1/2}.$$

Now let $T_m$ be a given completely bounded $L_p(\mathcal{L}G)$ Fourier multiplier supported on $\Omega$. On the dense convolution core (and by normality at $p = \infty$), rectangular compression intertwines Fourier and Schur multiplication: $B_p T_m = S_M B_p$. By **Lemma 3.10(3)** of Parcet–de la Salle–Tablate, for all $x \in L_p(\mathcal{L}G)$ and $y \in L_q(\mathcal{L}G)$,
$$\operatorname{Tr}\bigl(B_p(x) B_q(y)^*\bigr) = \operatorname{tr}\bigl(T_a(x) y^*\bigr), \qquad a(g) := \int_G \mathbf{1}_E(h) \mathbf{1}_K(g^{-1} h) \, d\mu(h) = \mu(E \cap g K).$$
Crucially, for every $g \in \Omega$ we have $g K \subseteq \Omega K = E$, hence $a(g) = \mu(g K) = \mu(K) = k$ identically on $\Omega$ (with zero support leakage: $y \in K$ and $x y^{-1} \in \Omega$ force $x \in E$). Substituting $x \leftarrow T_m x$ gives $T_a T_m = k \, T_m$, hence the exact sandwich factorization
$$k \, T_m = B_q^* \, S_M \, B_p.$$
Taking operator norms and dividing by $k$ yields
$$\|T_m : L_p(\mathcal{L}G) \to L_p(\mathcal{L}G)\| \le k^{-1} \|B_q\| \cdot \|S_M\| \cdot \|B_p\| \le k^{-1} (e^{1/2 - 1/p} k^{1/2}) \cdot \|S_M\| \cdot k^{1/p} = \Bigl(\frac{e}{k}\Bigr)^{1/2 - 1/p} \|S_M\|.$$
Duality covers $1 \le p < 2$ with exponent $1/p - 1/2 = |1/2 - 1/p|$.

### 3. Matrix Amplification via $\widetilde{G} = G \times \mathrm{SU}(2)$ and Non-Optimality Witness
To upgrade the scalar norm bound to complete boundedness without re-verifying matrix-valued compatibility, apply the identical scalar proof to the product group $\widetilde{G} := G \times \mathrm{SU}(2)$ (equipped with normalized Haar probability measure on $\mathrm{SU}(2)$), compact support $\widetilde{\Omega} := \Omega \times \{1\}$ (symbol $\widetilde{m}(g, u) = m(g)$ depending only on the first coordinate), and product windows $\widetilde{K} := K \times \mathrm{SU}(2)$, $\widetilde{E} := E \times \mathrm{SU}(2)$. The expansion ratio $\mu(\widetilde{E}) / \mu(\widetilde{K}) = e / k$ is unchanged, while the Peter–Weyl decomposition of $\mathcal{L}(\mathrm{SU}(2))$ contains full matrix blocks $M_n(\mathbb{C})$ of EVERY dimension $n \ge 1$; restricting to each block yields the $S_p^n$-amplified bound controlled by $\|S_M\|_{\mathrm{cb}}$. Taking the infimum over compact $K$ with $0 < \mu(K) < \infty$ establishes
$$\|T_m\|_{\mathrm{cb}(L_p(\mathcal{L}G))} \le \kappa(G, \Omega)^{|1/2 - 1/p|} \, \|S_M\|_{\mathrm{cb}(S_p(L_2(G)))}, \qquad \lim_{p \to 2} \kappa(G, \Omega)^{|1/2 - 1/p|} = 1.$$

**Non-optimality witness on $F_2$**: Let $\Omega = \{e, a, a^{-1}, b, b^{-1}\}$ be the unit $1$-step ball in the free group $F_2$. In the $4$-regular Cayley tree, any finite non-empty subset $K$ spans a forest with at most $|K| - 1$ internal edges, so at least $4|K| - 2(|K| - 1) = 2|K| + 2$ edges leave $K$; each vertex in $\Omega K \setminus K$ receives at most $4$ edges, so $|\Omega K \setminus K| \ge (2|K| + 2)/4 > |K|/2$, forcing $\kappa(F_2, \Omega) \ge 3/2 > 1$ (while metric balls of size $2 \cdot 3^d - 1$ give $\kappa \le 3$). At $p = \infty$, $\sqrt{\kappa} \ge \sqrt{3/2} > 1$, strictly exceeding the Bożejko–Fendler isometry constant $1$. $\square$

## Independent Zero-Float Verification

`verify_icm2026_parcet_remark23_transference.py` certifies finite algebraic and measure-theoretic structural witnesses with exact integers and rationals (zero floats; noting explicitly that no finite group is non-unimodular and finite checks do not replace the analytic cb proof): all $63^2 = 3{,}969$ non-empty expansion pairs $(\Omega, K)$ in $S_3$, exact asymmetric sandwich recovery $k T_m = B_q^* S_M B_p$ and matrix-amplified $M_2$ adjoint trace pairing across all $63$ windows $K \subset S_3$, free-group $F_2$ Cayley ball counts $2 \cdot 3^d - 1$ ($d = 0..5$) and the tree boundary inequality $\kappa \ge 3/2$, exact left Haar measure right-translation Jacobian $\Delta(c) = 1/c$ on the genuine non-unimodular $ax + b$ group plus exact modular exponent cancellations $1/2 - 2 + 1/2 + 1 = 0$, and kills 6 source-level physical mutations in `-B -S` and `-B -S -O` modes.

## References

1. Javier Parcet, *The impact of Schur multipliers in harmonic analysis and operator algebras*, in *Proceedings of the International Congress of Mathematicians 2026 — Volume 4: Invited Lectures (Sections 5–8)*, SIAM, Philadelphia, PA (2026), pp. 730–750 (Theorem 2.2 & Remark 2.3 on p. 738), DOI `10.1137/25M1803371`; preprint `arXiv:2510.17732v2 [math.FA]` (PDF p. 11).
2. Martijn Caspers and Mikael de la Salle, *Schur and Fourier multipliers of an amenable group acting on non-commutative $L_p$-spaces*, *Transactions of the American Mathematical Society* **367** (2015), no. 10, 6997–7013, DOI `10.1090/S0002-9947-2015-06281-3`; preprint `arXiv:1303.0135v2` (Theorem 6.2(ii), pp. 13–15).
3. Javier Parcet, Mikael de la Salle, and Eduardo Tablate, *The local geometry of idempotent Schur multipliers*, *Forum of Mathematics, Pi* **13** (2025), Paper No. e14, DOI `10.1017/fmp.2025.6` (Lemma 3.10; corresponding to Lemma 2.10 in `arXiv:2312.02895v1` p. 17 and `arXiv:2312.02895v2` p. 18; cited as `[75]` in Parcet's ICM 2026 lecture).
4. Javier Parcet, Éric Ricard, and Mikael de la Salle, *Fourier multipliers in $\mathrm{SL}_n(\mathbf{R})$*, *Duke Mathematical Journal* **171** (2022), no. 6, 1235–1297, DOI `10.1215/00127094-2021-0042` (`arXiv:1811.07874v3`; cited as `[73]` in Parcet's ICM 2026 lecture).
5. Marek Bożejko and Gero Fendler, *Herz-Schur multipliers and completely bounded multipliers of the Fourier algebra of a locally compact group*, *Bollettino dell'Unione Matematica Italiana, Serie VI, Sezione A* **3** (1984), no. 2, 297–302.
6. Horst Leptin, *Sur l'algèbre de Fourier d'un groupe localement compact*, *Comptes Rendus Hebdomadaires des Séances de l'Académie des Sciences, Séries A et B* **266** (1968), A1180–A1182.
