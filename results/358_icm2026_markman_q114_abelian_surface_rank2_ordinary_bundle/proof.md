# A Rank-Two Ordinary Vector Bundle Counterexample on an Abelian Surface to Weak Semiregularity on the Hochschild Evaluation Image (Markman ICM 2026 Question 11.4)

## Abstract

In his ICM 2026 lecture (Section 11.4, Question 11.4; `arXiv:2509.23403v2`, *Proc. ICM 2026*, Vol. 3, `doi:10.1137/25M1803796`), Eyal Markman asks whether the surjectivity hypothesis on the Hochschild evaluation map $\mathrm{ev}_E : HH^2(Y) \to \operatorname{Ext}^2(E, E)$ is needed in Lemma 11.3, and whether injectivity of the Buchweitz–Flenner semiregularity map $\sigma$ merely on the evaluation image $\operatorname{im}(\mathrm{ev}_E)$ suffices to preserve the deformation-extension conclusion of Theorem 2.1 (for ordinary or twisted coherent sheaves).

We establish an explicit negative answer to the literal (unrestricted) question in the minimal possible dimension $g = 2$ by constructing an **ordinary** (untwisted, locally free, non-simple, non-semistable) rank-$2$ vector bundle $E$ on the product abelian surface $Y = D \times D$, where $D = \mathbb{C}/(\mathbb{Z} + i\mathbb{Z})$, as the unique non-split extension
$$0 \longrightarrow L \xrightarrow{\;i\;} E \xrightarrow{\;q\;} I_p L^{-1} \longrightarrow 0, \qquad L = \mathcal{O}_D(0) \boxtimes \mathcal{O}_D(0), \quad p = (0, 0).$$
Specifically:
1. $E$ is a locally free ordinary vector bundle with $\det(E) \simeq \mathcal{O}_Y$, $\operatorname{ch}(E) = 2 + [p]$, $c_2(E) = -[p]$, $\dim \operatorname{End}(E) = 5$, $\dim \operatorname{Ext}^1(E, E) = 6$, and $\dim \operatorname{Ext}^2(E, E) = 5$. Its square-zero endomorphism radical $J = i\,\operatorname{Hom}(I_p L^{-1}, L)\,q$ has dimension $4$ and is Serre-orthogonal to the entire Hochschild evaluation image $\operatorname{im}(e_E)$. Consequently, $\operatorname{im}(e_E) = J^\perp$ is $1$-dimensional, and the semiregularity map $\sigma = \operatorname{tr}$ restricts to an isomorphism on $\operatorname{im}(e_E)$ (whereas $\sigma$ is not injective on all of $\operatorname{Ext}^2(E, E)$).
2. Along an explicit smooth $(1, 2)$-polarized analytic disc family $\mathcal{Y} \to \Delta$ ($|t| < 1/\sqrt{2}$) with central fiber $Y$, every fiber is a projective abelian surface and all Chern character components of $E$ remain flat of Hodge type throughout $\Delta$. Every first-order obstruction $v \lrcorner \mathrm{At}(E)$ vanishes, so $E$ admits first-order locally free deformations over $R_1 = \mathbb{C}[t]/(t^2)$.
3. **No** first-order deformation of $E$ along $\mathcal{Y}$ extends to second order $R_2 = \mathbb{C}[t]/(t^3)$ (and hence $E$ admits no flat coherent extension over any analytic neighborhood of $0 \in \Delta$). After normalizing $\det(V_2) \simeq \mathcal{O}_{Y_2}$ directly over $R_2$ via the finite binomial inverse square root, the relative Fourier–Mukai pushforward $C_2 = \mathbf{R}p_{2*}(p_1^* V_2 \otimes \mathcal{P}_2)$ on the dual family $\widehat{\mathcal{Y}}_2$ has three consecutive line bundles $S_0, S_1, S_2$ as central cohomology. Relative Serre duality under inversion $\iota : P \mapsto P^{-1}$ forces the two global first-order Bockstein maps $a : S_0 \to S_1$ and $b : S_1 \to S_2$ to vanish simultaneously. Since the $(1, 2)$-polarization isogeny pulls $S_0$ back to a class leaving Hodge type at first order, $S_0$ cannot deform over $R_1$, forcing $a \neq 0$, hence $b \neq 0$, hence $b a \neq 0$ on the integral surface $\widehat{Y}$, contradicting the second-order complex identity $d^1 d^0 = t^2 \tilde{b}\tilde{a} = 0$.

**Three-Tier Attribution and Honest Scope**:
- **Prior general negative claim (high dimension)**: The 2026 preprint `rStation 51 (v3)` already claims a general negative answer to Question 11.4 via twisted sheaves on $8$-dimensional abelian varieties (Theorem A) and ordinary bundles on Brauer–Severi spaces over $8$-dimensional abelian varieties (Theorem B); its high-dimensional computations and supplemental certificates are **not** independently verified here. We **do not** claim the first general negative answer to Question 11.4.
- **Classical construction form**: Extending an ideal sheaf of a point twisted by a line bundle by a line bundle on a complex $2$-torus, and distinguishing saturated invertible subsheaves from subbundles, follows the classical construction form of **Elencwajg–Forster** (*Ann. Inst. Fourier* **32**(4), 1982, 25–51, §§1.1–1.3, §3, Prop. 4.9).
- **Delimited contribution of this work**: An elementary, self-contained, $2$-dimensional abelian-surface example of a rank-$2$ **ordinary** vector bundle satisfying full-$HH^2$ weak semiregularity along a smooth $(1, 2)$-polarized disc preserving $\operatorname{ch}(E)$, where **every** first-order lift is obstructed at second order by direct $R_2$ determinant square-root normalization and the three-line self-dual relative Fourier–Mukai Bockstein obstruction ($ba = 0$), requiring no external computer-algebra certificates.
- **Scope boundaries**: This construction does **not** apply to simple bundles, slope-(semi)stable bundles, or the $8$-dimensional Weil secant-sheaf setting; it does **not** contradict the Buchweitz–Flenner semiregularity theorem (which assumes injectivity of $\sigma$ on all of $\operatorname{Ext}^2(E, E)$); it implies nothing about non-algebraicity of Hodge or Weil classes; and this manuscript has not undergone independent journal peer review, nor does absence of literature hits certify absolute priority.

---

## 1. Exact Statement of Question 11.4, Conventions, and Minimal Dimension

### 1.1 Quantifiers in Markman ICM 2026 §2 and §11.4

In Markman's ICM 2026 lecture (`arXiv:2509.23403v2`, *Proc. ICM 2026*, Vol. 3, `doi:10.1137/25M1803796`):
- **Section 2 (Theorem 2.1)** starts with a coherent sheaf $E$ on a compact Kähler manifold $Y$ and defines the Buchweitz–Flenner semiregularity components
  $$\sigma_q : \operatorname{Ext}^2(E, E) \longrightarrow H^{q+2}(Y, \Omega_Y^q), \qquad \sigma_q(x) = \operatorname{tr}\!\left(x \circ \frac{\mathrm{At}(E)^q}{q!}\right), \qquad 0 \le q \le \dim Y - 2.$$
  When $\sigma = (\sigma_q)_q$ is injective on all of $\operatorname{Ext}^2(E, E)$ and every component of $\operatorname{ch}(E)$ stays horizontal of Hodge type along a smooth analytic deformation $\mathcal{Y} \to B$ of $Y = \mathcal{Y}_0$, Theorem 2.1 asserts that $E$ extends as a flat coherent sheaf over some analytic neighborhood of $0 \in B$. Note that the conclusion asserts the existence of *some* extension over an analytic neighborhood of $0$, not that every pre-chosen first-order lift extends; therefore a genuine counterexample must rule out **all** first-order lifts. On a surface, simplicity of $E$ is mentioned as a *sufficient* condition for $\operatorname{tr} : \operatorname{Ext}^2(E, E) \to H^2(\mathcal{O}_Y)$ to be an isomorphism, not as a standing hypothesis of Theorem 2.1 or Question 11.4.
- **Section 11.4 (Lemma 11.3 and Question 11.4)** reintroduces a general smooth projective variety $Y$ (specializing to an abelian variety for the kernel criterion) and a coherent sheaf $E$ without imposing simplicity, stability, rigidity, or restriction to a specific secant sheaf. The literal text asks:
  > *"Is the surjectivity of $\mathrm{ev}_E$ needed in Lemma 11.3?"*
  followed by asking whether injectivity of $\sigma$ restricted to the image of the full Hochschild evaluation map $\mathrm{ev}_E$ suffices to deduce Theorem 2.1 (including twisted sheaves, which does not exclude ordinary sheaves). See also Markman's long paper (`arXiv:2502.03415v2`, §§7.1, 7.3–7.4, Eq. (8.3.4), Lemma 8.3.4, Rem. 8.3.5, Lemma 8.3.10), where dropping surjectivity leaves injectivity on $\operatorname{im}(\mathrm{ev}_E)$ and the distinction between ordinary and twisted sheaves is explicit.

Deformations here mean **flat** coherent deformations in the standard sense (without flatness, pushing $E$ forward along the closed central embedding would trivially restrict to $E$). Over an Artinian local base $R_n = \mathbb{C}[t]/(t^{n+1})$, any flat coherent sheaf $V_n$ on a flat thickening $Y_n \to \operatorname{Spec} R_n$ whose central fiber $E = V_n|_{Y}$ is locally free is automatically locally free: lifting a local basis of $E$ near $y \in Y$ yields a morphism $\mathcal{O}_{Y_n, y}^{\oplus r} \to V_{n, y}$ which is surjective by Nakayama's lemma; flatness of $V_{n, y}$ over $R_n$ implies that the kernel $K$ satisfies $K \otimes_{R_n} \mathbb{C} = 0$, hence $K = 0$ by Nakayama's lemma.

### 1.2 Full HKR Action, Sign Conventions, and Dimension Count

Let $Y$ be a $g$-dimensional complex abelian variety. Its tangent bundle $T_Y$ is trivial, so the Todd class satisfies $\operatorname{td}(Y) = 1$ (no Todd correction). Let $A_E = \mathrm{At}(E) \in \operatorname{Ext}^1(E, E \otimes \Omega_Y^1)$ denote the Atiyah class under the sign convention $\operatorname{tr}\exp(A_E) = \operatorname{ch}(E)$. (Buchweitz–Flenner `arXiv:math/9912245` uses $-\mathrm{At}(E)$ in parts of its introduction; one must keep a consistent convention within a calculation. On a surface only $q = 0$, i.e., $\sigma = \operatorname{tr}$, enters.)

Under the Hochschild–Kostant–Rosenberg (HKR) isomorphism
$$HH^2(Y) \cong H^2(Y, \mathcal{O}_Y) \oplus H^1(Y, T_Y) \oplus H^0(Y, \wedge^2 T_Y),$$
writing elements as triples $(z, v, \pi)$, the full Hochschild evaluation map $e_E = \mathrm{ev}_E : HH^2(Y) \to \operatorname{Ext}^2(E, E)$ induced by $\exp(A_E)$ takes the form
$$e_E(z, v, \pi) = z \cdot \mathrm{id}_E + v \lrcorner A_E + \pi \lrcorner \frac{A_E^2}{2!}.$$
With compatible HKR cup-product and contraction conventions (as in the commutative diagram in the proof of Markman Lemma 11.3, `arXiv:2509.23403v2`, and `arXiv:2502.03415v2`, Eq. (8.3.4)—note that Lemma 11.2 is a linearization statement rather than the source of the full HKR diagram), the composition $\sigma \circ e_E$ is given on each component $0 \le p \le g - 2$ by
$$(\sigma \circ e_E)_p(z, v, \pi) = z \wedge \operatorname{ch}_p(E) + v \lrcorner \operatorname{ch}_{p+1}(E) + \pi \lrcorner \operatorname{ch}_{p+2}(E) \in H^{p+2}(Y, \Omega_Y^p).$$

Two structural remarks are essential:
1. **Mixed-component kernel criterion**: Weak injectivity—injectivity of $\sigma$ restricted to $\operatorname{im}(e_E)$—is equivalent to the single global kernel equality
   $$\ker(e_E) = \ker(\sigma \circ e_E) \subset HH^2(Y).$$
   It is **not** equivalent to comparing kernels separately on the three HKR summands, because cancellations can occur between distinct summands (such as $z$ and $\pi$ in our example).
2. **Ordinary Chern character vs. $\kappa$**: For an ordinary (untwisted) sheaf of nonzero rank $r$, preserving $\operatorname{ch}(E)$ is equivalent to preserving both $c_1(E)$ and $\kappa(E) = \operatorname{ch}(E)\exp(-c_1(E)/r)$; preserving $\kappa(E)$ alone does not suffice. In our example $c_1(E) = 0$, so $\operatorname{ch}(E) = \kappa(E)$ and both conditions coincide.
3. **Minimal dimension**: For a $g$-dimensional abelian variety, the dimensions of the three HKR summands and the semiregularity target $\bigoplus_{p=0}^{g-2} H^{p+2}(\Omega_Y^p)$ are
   $$\left(\binom{g}{2},\; g^2,\; \binom{g}{2};\;\; \sum_{p=0}^{g-2} \binom{g}{p}\binom{g}{p+2}\right),$$
   yielding $(0, 1, 0;\, 0)$ for $g = 1$, $(1, 4, 1;\, 1)$ for $g = 2$, $(3, 9, 3;\, 6)$ for $g = 3$, and $(6, 16, 6;\, 28)$ for $g = 4$. For $g = 1$ (an elliptic curve), $\operatorname{Ext}^2(E, E) = 0$ for every vector bundle, so Theorem 2.1 already holds unconditionally. Hence $g = 2$ is the **minimal possible dimension** for an ordinary vector bundle counterexample.

---

## 2. The Central Rank-Two Ordinary Vector Bundle $E$ on $Y = D^2$

Let $D = \mathbb{C}/(\mathbb{Z} + i\mathbb{Z})$ be the square elliptic curve, $Y = D \times D$, $p = (0, 0) \in Y$, and
$$L := \mathcal{O}_D(0) \boxtimes \mathcal{O}_D(0).$$
Denote by $e_1, e_2 \in H^2(Y, \mathbb{Z})$ the pullbacks of the positive degree-$1$ classes from the two elliptic factors, so that $e_1^2 = e_2^2 = 0$ and $e_1 \smile e_2 = [p]$ (the point class). Then $l := c_1(L) = e_1 + e_2$ and $l^2 = 2[p]$. Set $Q := I_p \otimes L^{-1}$, fitting into the short exact sequence
$$0 \longrightarrow Q \longrightarrow L^{-1} \longrightarrow k_p \otimes L_p^{-1} \longrightarrow 0. \tag{2.1}$$

### 2.1 Existence, Local Freeness, and Chern Invariants

**Proposition 2.1.** *Up to nonzero scaling, there exists a unique non-split extension*
$$0 \longrightarrow L \xrightarrow{\;i\;} E \xrightarrow{\;q\;} Q \longrightarrow 0 \tag{2.2}$$
*on $Y$. The middle term $E$ is an ordinary (untwisted, locally free) rank-$2$ vector bundle on $Y$ with*
$$\det(E) \simeq \mathcal{O}_Y, \qquad \operatorname{ch}(E) = 2 + [p], \qquad c_1(E) = 0, \qquad c_2(E) = -[p].$$
*Moreover, $i : L \hookrightarrow E$ is a positive-slope saturated invertible subsheaf, which is a subbundle outside $p$; at $p$ the induced fiber map $i_p : L_p \to E_p$ vanishes, so (2.2) is not locally split as a sequence of vector bundles at $p$.*

*Proof.*
1. **Extension group**: On $D$, Riemann–Roch gives $h^\bullet(\mathcal{O}_D(2 \cdot 0)) = (2, 0)$. By the Künneth formula, $L^2 = \mathcal{O}_D(2\cdot 0) \boxtimes \mathcal{O}_D(2\cdot 0)$ satisfies
   $$h^0(Y, L^2) = 4, \qquad h^1(Y, L^2) = 0, \qquad h^2(Y, L^2) = 0.$$
   Applying $\operatorname{Hom}(-, L)$ to (2.1) yields the exact sequence
   $$0 = H^1(Y, L^2) \longrightarrow \operatorname{Ext}^1(Q, L) \xrightarrow{\;\sim\;} \operatorname{Ext}^2(k_p \otimes L_p^{-1}, L) \longrightarrow H^2(Y, L^2) = 0.$$
   By Serre duality (or local Koszul resolution at $p$), $\operatorname{Ext}^2(k_p \otimes L_p^{-1}, L) \cong \mathbb{C}$, concentrated at $p$. Thus $\operatorname{Ext}^1(Q, L) \cong \mathbb{C}$, and any nonzero global class $\xi \in \operatorname{Ext}^1(Q, L)$ has a nonzero image in the local group $\operatorname{Ext}^1_{\mathcal{O}_{Y, p}}(I_{p, p}, \mathcal{O}_{Y, p}) \cong \mathbb{C}$.

2. **Local freeness**: Away from $p$, $Q|_{Y \setminus \{p\}} = L^{-1}|_{Y \setminus \{p\}}$ is invertible, so (2.2) is locally split as a sequence of vector bundles and $E$ is locally free of rank $2$ with $L|_{Y\setminus \{p\}}$ as a line subbundle. At $p$, let $R = \mathcal{O}_{Y, p}$ with maximal ideal $\mathfrak{m} = (x, y)$. The Koszul resolution of $\mathfrak{m}$ is
   $$0 \longrightarrow R \xrightarrow{\;(-y,\, x)^T\;} R^2 \xrightarrow{\;(x,\, y)\;} \mathfrak{m} \longrightarrow 0.$$
   Applying $\operatorname{Hom}_R(-, R)$ shows $\operatorname{Ext}^1_R(\mathfrak{m}, R) \cong R/\mathfrak{m} \cong \mathbb{C}$, generated by the Koszul extension itself. Any nonzero class in $\operatorname{Ext}^1_R(\mathfrak{m}, R)$ is represented by a unit $u \in R^\times$ times the generator; pushing out along multiplication by $u$ preserves freeness of the middle term $R^2$. Hence $E_p \simeq R^2$, so $E$ is locally free everywhere on $Y$. Because the map $R \to R^2$ sends $1 \mapsto (-y, x)^T \in \mathfrak{m} R^2$, the fiber map $i_p : L_p \to E_p$ is zero; $L \hookrightarrow E$ is nevertheless an injection of coherent sheaves whose quotient $Q = I_p L^{-1}$ is torsion-free, so $L$ is a saturated invertible subsheaf of $E$.

3. **Determinant and Chern character**: Since $Q^{\vee\vee} = L^{-1}$, $\det(E) \simeq L \otimes Q^{\vee\vee} \simeq \mathcal{O}_Y$. By additivity of the Chern character across (2.1) and (2.2), using $e^l = 1 + l + [p]$, $e^{-l} = 1 - l + [p]$, and $\operatorname{ch}(k_p \otimes L_p^{-1}) = [p]$,
   $$\operatorname{ch}(E) = \operatorname{ch}(L) + \operatorname{ch}(L^{-1}) - \operatorname{ch}(k_p \otimes L_p^{-1}) = (1 + l + [p]) + (1 - l + [p]) - [p] = 2 + [p].$$
   Hence $c_1(E) = 0$ and $c_2(E) = \frac{1}{2} c_1(E)^2 - \operatorname{ch}_2(E) = -[p]$. For any polarization $h = a e_1 + b e_2$ ($a, b > 0$), and in particular $h = e_1 + 2 e_2$, the saturated subsheaf $L$ has slope $\mu_h(L) = c_1(L) \cdot h = (e_1 + e_2)\cdot(e_1 + 2e_2) = 3 > 0 = \mu_h(E)$, so $E$ is not $h$-semistable (consistent with $c_2(E) < 0$ and Bogomolov's inequality). $\square$

### 2.2 Endomorphism Algebra, Ext Dimensions, and Full Hochschild Evaluation Image

**Proposition 2.2.** *The bundle $E$ has the following endomorphism, Ext, and Hochschild evaluation invariants:*
1. $\operatorname{End}(E) = \mathbb{C}\cdot \mathrm{id}_E \oplus J$, *where $J = \{i \circ g \circ q : g \in \operatorname{Hom}(Q, L)\}$ is a $4$-dimensional ideal with $J^2 = 0$. In particular, $E$ is non-simple but indecomposable, and*
   $$\bigl(\dim \operatorname{Hom}(E, E),\; \dim \operatorname{Ext}^1(E, E),\; \dim \operatorname{Ext}^2(E, E)\bigr) = (5,\, 6,\, 5).$$
2. *For every $x \in HH^2(Y)$, the evaluation $e_E(x) \in \operatorname{Ext}^2(E, E)$ is Serre-orthogonal to $J$. Consequently, $\operatorname{im}(e_E) = J^\perp$ is $1$-dimensional, and the semiregularity map $\sigma = \operatorname{tr} : \operatorname{Ext}^2(E, E) \to H^2(Y, \mathcal{O}_Y)$ restricts to an isomorphism $\operatorname{im}(e_E) \xrightarrow{\sim} H^2(Y, \mathcal{O}_Y)$.*
3. *Explicitly, with $e_j = \frac{i}{2} dz_j \wedge d\bar{z}_j$, $[p] = \frac{1}{4} dz_1 \wedge dz_2 \wedge d\bar{z}_1 \wedge d\bar{z}_2$, and contraction convention $\iota_{s \wedge t} = \iota_t \iota_s$ (so $(\partial_{z_1}\wedge \partial_{z_2}) \lrcorner [p] = +\frac{1}{4} d\bar{z}_1 \wedge d\bar{z}_2$),*
   $$(\sigma \circ e_E)(z, v, \pi) = 2z + \pi \lrcorner [p], \qquad \ker(e_E) = \ker(\sigma \circ e_E) = \{(z, v, \pi) \in HH^2(Y) : 2z + \pi \lrcorner [p] = 0\}.$$
   *Thus $\dim HH^2(Y) = 6$, $\dim \ker(e_E) = 5$, $\dim \operatorname{im}(e_E) = 1$, and $\dim \operatorname{coker}(e_E) = 4$. For every Kodaira–Spencer class $v \in H^1(Y, T_Y)$, $v \lrcorner A_E = e_E(0, v, 0) = 0$.*

*Proof.*
1. **Endomorphisms and Ext dimensions**: Since $L^{-2}$ has negative degree on both elliptic factors, $\operatorname{Hom}(L, Q) = H^0(Y, I_p L^{-2}) = 0$. Therefore every $\phi \in \operatorname{End}(E)$ preserves the subsheaf $i(L)$, inducing endomorphisms $\phi_L \in \operatorname{End}(L)$ and $\phi_Q \in \operatorname{End}(Q)$. Clearly $\operatorname{End}(L) = \mathbb{C}$. On the open set $U = Y \setminus \{p\}$, $Q|_U = L^{-1}|_U$, so any endomorphism of $Q$ is given on $U$ by multiplication by a regular function on $U$, which extends across the codimension-$2$ point $p$ to a constant $\mu \in \mathbb{C}$ on $Y$; since $Q \subset L^{-1}$ is torsion-free, $\phi_Q = \mu \cdot \mathrm{id}_Q$. Letting $\phi_L = \lambda \cdot \mathrm{id}_L$, morphism compatibility with the extension class $\xi \in \operatorname{Ext}^1(Q, L)$ forces $\lambda \xi = \mu \xi$; as $\xi \neq 0$, we obtain $\lambda = \mu$.

   Subtracting $\lambda \cdot \mathrm{id}_E$, the residual endomorphism $\psi = \phi - \lambda \cdot \mathrm{id}_E$ satisfies $\psi \circ i = 0$ and $q \circ \psi = 0$, hence factors uniquely as $\psi = i \circ g \circ q$ for a unique $g \in \operatorname{Hom}(Q, L)$. Since $i$ is injective and $q$ is surjective, $g \mapsto i \circ g \circ q$ is injective. By Hartogs extension across codimension $2$ (or directly from $\mathcal{H}om_R(\mathfrak{m}, R) = R$ via the Koszul resolution, with no vanishing condition at $p$),
   $$\operatorname{Hom}(Q, L) = \operatorname{Hom}(I_p, L^2) = H^0(Y, L^2) \cong \mathbb{C}^4.$$
   Clearly $(i g_1 q)(i g_2 q) = 0$ because $q \circ i = 0$, so $J^2 = 0$ and $\dim \operatorname{End}(E) = 1 + 4 = 5$. The only idempotents in $\mathbb{C} \oplus J$ are $0$ and $1$, so $E$ is indecomposable. Because $\omega_Y \simeq \mathcal{O}_Y$, Serre duality gives $\dim \operatorname{Ext}^2(E, E) = \dim \operatorname{End}(E) = 5$. By Hirzebruch–Riemann–Roch on the abelian surface $Y$ ($\operatorname{td}(Y) = 1$, $\operatorname{ch}(E^\vee) = 2 + [p]$),
   $$\chi(E, E) = \int_Y \operatorname{ch}(E^\vee)\operatorname{ch}(E) = \int_Y (2 + [p])^2 = \int_Y 4[p] = 4.$$
   Therefore $\dim \operatorname{Ext}^1(E, E) = \dim \operatorname{Hom}(E, E) + \dim \operatorname{Ext}^2(E, E) - \chi(E, E) = 5 + 5 - 4 = 6$.

2. **Naturality of the full Hochschild evaluation $e_E(x) \circ i = i[2] \circ e_L(x)$ (two independent verifications)**:
   - *Diagonal-kernel route*: Represent any $x \in HH^2(Y) = \operatorname{Ext}^2_{Y \times Y}(\mathcal{O}_\Delta, \mathcal{O}_\Delta)$ as a morphism $x : \mathcal{O}_\Delta \to \mathcal{O}_\Delta[2]$ in $D^b(Y \times Y)$. Applying the Fourier–Mukai functor $\mathbf{R}p_{2*}(p_1^*(-) \otimes^{\mathbf{L}} -)$ to the pair of morphisms $(i : L \to E,\; x : \mathcal{O}_\Delta \to \mathcal{O}_\Delta[2])$ yields a commutative square in $D^b(Y)$:
     $$e_E(x) \circ i = i[2] \circ e_L(x) : L \longrightarrow E[2]. \tag{2.3}$$
     This uses only bifunctoriality of $\otimes^{\mathbf{L}}$ and $\mathbf{R}p_{2*}$—it requires neither splitting of (2.2), nor fiberwise injectivity of $i$, nor local freeness of $Q$.
   - *Componentwise Atiyah route*: Functoriality of the first jet extension (equivalently, the universal Atiyah morphism from the first-order neighborhood of $\Delta \subset Y \times Y$) gives $A_E \circ i = (i \otimes \mathrm{id}_{\Omega_Y^1})[1] \circ A_L$. Iterating once, taking the wedge product in $\Omega_Y^2$, dividing by $2!$, and contracting with $v \in H^1(T_Y)$ or $\pi \in H^0(\wedge^2 T_Y)$ commutes with $i$; scalar cup product with $z \in H^2(\mathcal{O}_Y)$ trivially commutes with $i$. Thus (2.3) holds identically on all three HKR summands (without claiming that $A_E$ is block-diagonal).

3. **Serre orthogonality to $J$ and exact evaluation-trace formula**: Fix a nonzero holomorphic $2$-form $\Omega \in H^0(Y, \omega_Y)$ to define the Serre trace pairing $\langle \alpha, \phi \rangle = \operatorname{Tr}_E(\phi[2] \circ \alpha)$ between $\operatorname{Ext}^2(E, E)$ and $\operatorname{End}(E)$. For any $x \in HH^2(Y)$ and any $i g q \in J$, set $h' := g \circ q : E \to L$. By trace cyclicity for the degree-$0$ morphism $i : L \to E$ (introducing no Koszul sign), together with (2.3) and $h' \circ i = g \circ q \circ i = 0$,
   $$\langle e_E(x),\, i g q \rangle = \operatorname{Tr}_E\bigl(i[2] \circ h'[2] \circ e_E(x)\bigr) = \operatorname{Tr}_L\bigl(h'[2] \circ e_E(x) \circ i\bigr) = \operatorname{Tr}_L\bigl(h'[2] \circ i[2] \circ e_L(x)\bigr) = 0.$$
   (Notice that no trace is ever taken on the singular quotient $Q$.) Because the Serre pairing is perfect and $\dim J = 4$, the orthogonal complement $J^\perp \subset \operatorname{Ext}^2(E, E)$ has dimension $5 - 4 = 1$, so $\operatorname{im}(e_E) \subseteq J^\perp$. On the other hand, for $0 \neq z \in H^2(Y, \mathcal{O}_Y)$,
   $$\sigma(e_E(z, 0, 0)) = \operatorname{tr}(z \cdot \mathrm{id}_E) = 2z \neq 0,$$
   so $\operatorname{im}(e_E) = J^\perp$ has dimension exactly $1$, and $\sigma|_{\operatorname{im}(e_E)} : \operatorname{im}(e_E) \xrightarrow{\sim} H^2(Y, \mathcal{O}_Y)$ is an isomorphism.

   In coordinates $dz_j = dx_j + i\,dy_j$, $e_j = dx_j \wedge dy_j = \frac{i}{2} dz_j \wedge d\bar{z}_j$, reordering yields
   $$[p] = e_1 \wedge e_2 = -\frac{1}{4} dz_1 \wedge d\bar{z}_1 \wedge dz_2 \wedge d\bar{z}_2 = \frac{1}{4} dz_1 \wedge dz_2 \wedge d\bar{z}_1 \wedge d\bar{z}_2.$$
   With $\iota_{s \wedge t} = \iota_t \iota_s$, contracting $\pi = \partial_{z_1} \wedge \partial_{z_2}$ gives $\pi \lrcorner [p] = +\frac{1}{4} d\bar{z}_1 \wedge d\bar{z}_2 \neq 0$. Since $\operatorname{tr}(A_E^2/2!) = \operatorname{ch}_2(E) = [p]$ (with no additional factor of $1/2$) and $\operatorname{tr}(A_E) = c_1(E) = 0$,
   $$(\sigma \circ e_E)(z, v, \pi) = 2z + v \lrcorner 0 + \pi \lrcorner [p] = 2z + \pi \lrcorner [p].$$
   In particular, $\ker(e_E) = \ker(\sigma \circ e_E)$ has dimension $5$ and contains mixed vectors $(z, 0, \pi)$ with $2z + \pi \lrcorner [p] = 0$ for which neither $z$ nor $\pi$ vanishes individually. Every ordinary Kodaira–Spencer direction $v \in H^1(Y, T_Y)$ satisfies $\sigma(e_E(0, v, 0)) = 0$, hence $v \lrcorner A_E = e_E(0, v, 0) = 0$ because $\sigma$ is injective on $\operatorname{im}(e_E)$.

4. **Existence of first-order lifts**: For any first-order deformation $Y_1 \to \operatorname{Spec} R_1$ of $Y$ with Kodaira–Spencer class $v \in H^1(Y, T_Y)$, the obstruction to lifting the locally free bundle $E$ to a locally free bundle $V_1$ on $Y_1$ is the Čech $2$-cocycle class $v \lrcorner A_E \in \operatorname{Ext}^2(E, E)$ measuring the triple-overlap discrepancy of local lifts of the transition matrices (see Huybrechts–Thomas `arXiv:0805.3527`, Cor. 3.4, and Markman `arXiv:2509.23403v2`, §2). Since $v \lrcorner A_E = 0$ for every $v \in H^1(Y, T_Y)$, $E$ admits first-order lifts along every first-order deformation of $Y$. $\square$

---

## 3. An Explicit $(1, 2)$-Polarized Analytic Disc Family

We construct an explicit smooth $1$-parameter family of $(1, 2)$-polarized projective abelian surfaces $\mathcal{Y} \to \Delta$ centered at $Y = D^2$ along which $\operatorname{ch}(E) = 2 + [p]$ stays of Hodge type while the class $e_1 + 4 e_2$ leaves Hodge type at first order.

Let $\Lambda = \mathbb{Z}^4$ be the constant integral first-homology lattice of $Y = D^2$ with standard real coordinates $(x_1, y_1, x_2, y_2)$ and constant vector fields $X_j = \partial_{x_j}$, $Y_j = \partial_{y_j}$ ($j = 1, 2$). At $t = 0$, the complex structure on $V_{\mathbb{R}} = \Lambda \otimes_{\mathbb{Z}} \mathbb{R}$ is given by $J_0(X_j) = Y_j$, $J_0(Y_j) = -X_j$. Define the $(1, 0)$- and $(0, 1)$-vectors at $t = 0$ by
$$Z_j := X_j - i Y_j = 2 \partial_{z_j}, \qquad \bar{Z}_j := X_j + i Y_j = 2 \partial_{\bar{z}_j} \qquad (j = 1, 2).$$
For the integral $2$-forms $e_j = dx_j \wedge dy_j$, we have $e_j(X_j, Y_j) = 1$, and direct bilinear evaluation gives the orientation constant
$$c := e_j(Z_j, \bar{Z}_j) = e_j(X_j - i Y_j,\, X_j + i Y_j) = 2i \qquad (j = 1, 2). \tag{3.1}$$
(If one uses $\partial_{z_j}, \partial_{\bar{z}_j}$ instead, the same constant scales uniformly to $i/2$.)

Set $h := e_1 + 2 e_2 \in \wedge^2 \Lambda^\vee = H^2(Y, \mathbb{Z})$. For $t \in \Delta := \{t \in \mathbb{C} : |t| < 1/\sqrt{2}\}$, define the $2$-dimensional holomorphic subbundle $U_t \subset V_{\mathbb{C}} = \Lambda \otimes_{\mathbb{Z}} \mathbb{C}$ spanned by
$$u(t) := \bar{Z}_1 + t Z_2, \qquad w(t) := \bar{Z}_2 + 2t Z_1. \tag{3.2}$$

**Proposition 3.1 (Riemann Bilinear Relations, Period Matrix, and Polarization Isogeny).**
*For every $t \in \Delta = \{|t| < 1/\sqrt{2}\}$:*
1. *(Transversality)* $U_t \cap \bar{U}_t = \{0\}$, *so $\mathcal{Y}_t := (V_{\mathbb{C}} / U_t) / \Lambda$ defines a smooth holomorphic family of complex $2$-tori $\pi : \mathcal{Y} \to \Delta$ with zero section and central fiber $\mathcal{Y}_0 = Y$.*
2. *(First Riemann bilinear relation and Hodge departure)* *For any class $D_{a, b} = a e_1 + b e_2$,*
   $$D_{a, b}\bigl(u(t), w(t)\bigr) = (b - 2a)\, c t = 2i(b - 2a) t. \tag{3.3}$$
   *In particular, $h(u(t), w(t)) \equiv 0$ identically on $\Delta$, so $h \in H^{1, 1}(\mathcal{Y}_t) \cap H^2(\mathcal{Y}_t, \mathbb{Z})$ throughout $\Delta$, whereas $(e_1 + 4 e_2)(u(t), w(t)) = 4 i t$ has nonzero first-order $(0, 2)$-component.*
3. *(Second Riemann bilinear relation)* *On the basis $(u(t), w(t))$ of $U_t$, the Hermitian pairing satisfies*
   $$i\, h\bigl(U_t, \bar{U}_t\bigr) = 2\bigl(1 - 2|t|^2\bigr) \begin{pmatrix} 1 & 0 \\ 0 & 2 \end{pmatrix}, \tag{3.4}$$
   *which is strictly positive definite on $\Delta = \{|t| < 1/\sqrt{2}\}$.*
4. *(Normalized period matrix and relative polarization)* *Writing $M(t) = \bigl(\begin{smallmatrix} 0 & 2t \\ t & 0 \end{smallmatrix}\bigr)$, the projected real basis blocks (after multiplying by $2$) are $A(t) = I - M(t)$ and $B(t) = i(I + M(t))$, yielding the normalized period matrix*
   $$\tau(t) = A(t)^{-1} B(t) = \frac{i}{1 - 2t^2} \begin{pmatrix} 1 + 2t^2 & 4t \\ 2t & 1 + 2t^2 \end{pmatrix}, \tag{3.5}$$
   *with $\tau(0) = i I_2$ and weighted symmetry $D_h \tau(t) = (D_h \tau(t))^T$ for $D_h = \operatorname{diag}(1, 2)$. Hence $h$ defines a relative $(1, 2)$-polarization on $\mathcal{Y} \to \Delta$ (each fiber $\mathcal{Y}_t$ is a projective abelian surface; shrinking $\Delta$ if desired provides a relative ample line bundle) and a family of polarization isogenies*
   $$\lambda_h : \mathcal{Y} \longrightarrow \widehat{\mathcal{Y}} \qquad \text{over } \Delta.$$
5. *(Flatness of $\operatorname{ch}(E)$)* *Every component of $\operatorname{ch}(E) = 2 + [p] \in H^0(Y, \mathbb{Z}) \oplus H^4(Y, \mathbb{Z})$ remains horizontal of Hodge type along all of $\Delta$ (the top class $[p]$ is represented by the zero section).*

*Proof.*
1. Writing $U_t$ as the graph $\bar{Z}_j \mapsto -\sum_k M_{kj}(t) Z_k$ with $M(t) = \bigl(\begin{smallmatrix} 0 & 2t \\ t & 0 \end{smallmatrix}\bigr)$, we have $M(t)\overline{M(t)} = 2|t|^2 I_2$. For $|t| < 1/\sqrt{2}$, $2|t|^2 < 1$, so $I_2 - M(t)\overline{M(t)}$ is invertible and $U_t \cap \bar{U}_t = \{0\}$.
2. Because $e_j(Z_k, Z_m) = e_j(\bar{Z}_k, \bar{Z}_m) = 0$ and $e_j$ pairs only the $j$-th factor,
   $$e_1(u(t), w(t)) = e_1(\bar{Z}_1, 2t Z_1) = -2t\, e_1(Z_1, \bar{Z}_1) = -2 c t, \qquad e_2(u(t), w(t)) = e_2(t Z_2, \bar{Z}_2) = c t.$$
   Taking the linear combination $a e_1 + b e_2$ gives (3.3). Setting $(a, b) = (1, 2)$ gives $h(u(t), w(t)) \equiv 0$; setting $(a, b) = (1, 4)$ gives $2 c t = 4 i t$.
3. Direct bilinear evaluation with $\bar{u}(t) = Z_1 + \bar{t}\bar{Z}_2$ and $\bar{w}(t) = Z_2 + 2\bar{t}\bar{Z}_1$ yields:
   - $h(u, \bar{u}) = e_1(\bar{Z}_1, Z_1) + 2 e_2(t Z_2, \bar{t} \bar{Z}_2) = -c + 2|t|^2 c = -2i(1 - 2|t|^2)$, so $i\,h(u, \bar{u}) = 2(1 - 2|t|^2)$;
   - $h(w, \bar{w}) = e_1(2t Z_1, 2\bar{t} \bar{Z}_1) + 2 e_2(\bar{Z}_2, Z_2) = 4|t|^2 c - 2c = -4i(1 - 2|t|^2)$, so $i\,h(w, \bar{w}) = 4(1 - 2|t|^2)$;
   - $h(u, \bar{w}) = e_1(\bar{Z}_1, 2\bar{t}\bar{Z}_1) + 2 e_2(t Z_2, Z_2) = 0$, and similarly $h(w, \bar{u}) = 0$.
   This proves (3.4). (When passing to the holomorphic tangent space $\bar{U}_t$, the sign of $i$ reverses accordingly.)
4. In the quotient $V_{\mathbb{C}}/U_t$, we have $\bar{Z}_j \equiv -\sum_k M_{kj}(t) Z_k$. Since $2 X_j = Z_j + \bar{Z}_j$ and $2 Y_j = i(Z_j - \bar{Z}_j)$, expressing $(2 X_1, 2 X_2)$ and $(2 Y_1, 2 Y_2)$ in the holomorphic basis $(Z_1, Z_2)$ gives the column blocks $A(t) = I - M(t)$ and $B(t) = i(I + M(t))$. Since $\det A(t) = 1 - 2t^2 \neq 0$ on $\Delta$, inverting $A(t)$ directly yields (3.5), and $D_h \tau(t) = \frac{i}{1 - 2t^2}\bigl(\begin{smallmatrix} 1+2t^2 & 4t \\ 4t & 2(1+2t^2) \end{smallmatrix}\bigr)$ is symmetric. The integral alternating form $h$ on $\Lambda$ has constant elementary divisors $(1, 2)$, so $h$ defines a $(1, 2)$-polarization on every fiber and a family of polarization isogenies $\lambda_h : \mathcal{Y} \to \widehat{\mathcal{Y}}$ over $\Delta$.
5. Degrees $0$ and $4$ are purely of Hodge types $(0, 0)$ and $(2, 2)$ on every fiber. $\square$

**Lemma 3.2 (First-Order Line-Bundle Obstruction Criterion).**
*Let $N$ be a holomorphic line bundle on $Y$ with $c_1(N) = a e_1 + b e_2$. If $b - 2a \neq 0$, then $N$ does not extend to a line bundle on the first-order thickening $Y_1 = \mathcal{Y} \times_\Delta \operatorname{Spec} R_1$.*

*Proof.* By the exponential exact sequence (equivalently, the rank-$1$ Atiyah evaluation $v \lrcorner c_1(N) \in H^2(Y, \mathcal{O}_Y)$), a necessary condition for $N$ to extend over $R_1$ is that the first-order $(0, 2)$-component of the flat class $c_1(N)$ along $Y_1$ vanish in $H^{0, 2}(Y)$. Evaluating the translation-invariant closed $2$-form $c_1(N)$ on the varying $(0, 1)$-frame $(u(t), w(t))$ produces the nonzero constant $(0, 2)$-form $2i(b - 2a)\, t\, d\bar{z}_1 \wedge d\bar{z}_2$ at order $t$ (up to a nonzero scalar). On a complex torus, a nonzero translation-invariant $(0, 2)$-form is harmonic and cannot be $\bar{\partial}$-exact; hence the first-order obstruction in $H^2(Y, \mathcal{O}_Y)$ is nonzero. $\square$

---

## 4. Relative Fourier–Mukai Bockstein Obstruction for Every First-Order Lift

For $n \ge 0$, set $R_n := \mathbb{C}[t]/(t^{n+1})$, and let $Y_n := \mathcal{Y} \times_\Delta \operatorname{Spec} R_n$ and $\widehat{Y}_n := \widehat{\mathcal{Y}} \times_\Delta \operatorname{Spec} R_n$ be the $n$-th order truncations of our $(1, 2)$-polarized family and its dual abelian family. Let $\mathcal{P}_n$ be the relative Poincaré line bundle on $Y_n \times_{R_n} \widehat{Y}_n$, rigidified along the zero sections $\{0\} \times_{R_n} \widehat{Y}_n$ and $Y_n \times_{R_n} \{0\}$. For any locally free sheaf $V_n$ on $Y_n$, define its forward relative Fourier–Mukai transform
$$C_n := \mathbf{R}p_{2*}\bigl(p_1^* V_n \otimes \mathcal{P}_n\bigr) \in D^b_{\mathrm{perf}}(\widehat{Y}_n), \qquad p_1 : Y_n \times_{R_n} \widehat{Y}_n \to Y_n, \quad p_2 : Y_n \times_{R_n} \widehat{Y}_n \to \widehat{Y}_n.$$
Because $p_2$ is smooth and proper of relative dimension $2$ and $p_1^* V_n \otimes \mathcal{P}_n$ is locally free, $C_n$ is a perfect complex on $\widehat{Y}_n$ and commutes with arbitrary base change $R_n \to R_m$ ($m \le n$) and to closed points $y \in \widehat{Y}$. (We use only forward pushforward and relative Serre duality; we never invoke derived equivalence as an equivalence of ordinary sheaf deformations.)

### 4.1 Central Fiber Cohomology: Three Consecutive Line Bundles

**Lemma 4.1.** *For $C_0 = \mathbf{R}p_{2*}(p_1^* E \otimes \mathcal{P}_0)$ on $\widehat{Y}$, the cohomology sheaves $S_j := \mathcal{H}^j(C_0)$ are zero for $j \notin \{0, 1, 2\}$, and in degrees $0, 1, 2$ are the three line bundles*
$$S_0 = \Phi^0(L), \qquad S_1 \simeq \mathcal{P}_0|_{\{p\} \times \widehat{Y}} \otimes L_p^{-1} \simeq \mathcal{O}_{\widehat{Y}}, \qquad S_2 = \Phi^2(L^{-1}).$$
*Moreover, under the central polarization isogeny $\lambda_{h, 0} : Y \to \widehat{Y}$,*
$$c_1\bigl(\lambda_{h, 0}^* S_0\bigr) = -(e_1 + 4 e_2). \tag{4.1}$$
*Consequently, $S_0$ does not extend to a line bundle on $\widehat{Y}_1$.*

*Proof.*
1. **Fiberwise cohomology**: Every point $P \in \widehat{Y}$ decomposes as $P = P_1 \boxtimes P_2$ with $P_j \in \operatorname{Pic}^0(D)$. By elliptic-curve Riemann–Roch, Serre duality, and the Künneth formula, for every $P \in \widehat{Y}$:
   - $h^\bullet(Y, L \otimes P) = (1, 0, 0)$, so $\mathbf{R}\Phi(L) = \Phi^0(L)$ is a line bundle in degree $0$;
   - $h^\bullet(Y, L^{-1} \otimes P) = (0, 0, 1)$, so $\mathbf{R}\Phi(L^{-1}) = \Phi^2(L^{-1})[-2]$ is a line bundle in degree $2$;
   - $h^\bullet(Y, k_p \otimes L_p^{-1} \otimes P) = (1, 0, 0)$, so $\mathbf{R}\Phi(k_p \otimes L_p^{-1}) = \mathcal{P}_0|_{\{p\} \times \widehat{Y}} \otimes L_p^{-1}$ is a line bundle in degree $0$ (trivial because $p = 0$ and $\mathcal{P}_0$ is rigidified along $\{0\} \times \widehat{Y}$).

   Applying $\mathbf{R}\Phi$ to (2.1) yields $\Phi^0(Q) = 0$, an isomorphism $\Phi^0(k_p \otimes L_p^{-1}) \xrightarrow{\sim} \Phi^1(Q)$ (via the connecting morphism $\partial$), and an isomorphism $\Phi^2(Q) \xrightarrow{\sim} \Phi^2(L^{-1})$. Applying $\mathbf{R}\Phi$ to (2.2), every connecting homomorphism $\Phi^0(Q) \to \Phi^1(L)$, $\Phi^1(Q) \to \Phi^2(L)$, and $\Phi^2(Q) \to \Phi^3(L)$ vanishes because either its source or target is zero. Thus $S_0 = \Phi^0(L)$, $S_1 \simeq \Phi^1(Q) \simeq \mathcal{O}_{\widehat{Y}}$, and $S_2 \simeq \Phi^2(Q) \simeq \Phi^2(L^{-1})$ are line bundles, and $\mathcal{H}^j(C_0) = 0$ for $j \notin \{0, 1, 2\}$. (We do not claim that $C_0$ splits globally in $D^b(\widehat{Y})$, nor is any splitting needed.)

2. **Chern class of $\lambda_{h, 0}^* S_0$ and non-extendability**: Let $\lambda_l : Y \xrightarrow{\sim} \widehat{Y}$ be the central product principal polarization associated to $L$. By the seesaw theorem (Mukai 1981, §3), up to a constant rigidifying line,
   $$(1 \times \lambda_l)^* \mathcal{P}_0 \simeq m^* L \otimes p_1^* L^{-1} \otimes p_2^* L^{-1},$$
   where $m : Y \times Y \to Y$ is addition. Tensoring with $p_1^* L$, applying the coordinate change $(x, y) \mapsto (x + y, y)$, and pushing forward along $p_2$ gives
   $$\lambda_l^* S_0 = \lambda_l^* \Phi^0(L) \simeq H^0(Y, L) \otimes_{\mathbb{C}} L^{-1} \simeq L^{-1}$$
   (up to a constant $1$-dimensional vector space), so $c_1(\lambda_l^* S_0) = -l = -(e_1 + e_2)$. At the central fiber, the $(1, 2)$-polarization isogeny factors as $\lambda_{h, 0} = \lambda_l \circ ([1]_D \times [2]_D)$. On the second elliptic factor, multiplication by $2$ scales both real $1$-forms $dx_2, dy_2$ by $2$, hence scales $e_2 = dx_2 \wedge dy_2$ by $2^2 = 4$. Therefore
   $$c_1\bigl(\lambda_{h, 0}^* S_0\bigr) = ([1]_D \times [2]_D)^*(-e_1 - e_2) = -(e_1 + 4 e_2),$$
   proving (4.1). Crucially, $\lambda_h : \mathcal{Y} \to \widehat{\mathcal{Y}}$ extends over the entire disc $\Delta$ (unlike $\lambda_l$). If $S_0$ extended to a line bundle $\widetilde{S}_0$ on $\widehat{Y}_1$, then $\lambda_{h, 1}^* \widetilde{S}_0$ would be a line bundle on $Y_1$ lifting $\lambda_{h, 0}^* S_0$ of class $-(e_1 + 4 e_2)$; since $(-4) - 2(-1) = -2 \neq 0$, this contradicts Lemma 3.2. $\square$

### 4.2 Minimal Local Free Model and Global Bockstein Obstruction

**Lemma 4.2 (Minimal Local Free Complex and Global $ba = 0$ Criterion).**
*Let $C_1$ be a perfect complex on $\widehat{Y}_1$ whose central base change $C_0 = C_1 \otimes^{\mathbf{L}}_{R_1} \mathbb{C}$ has cohomology sheaves $S_j = \mathcal{H}^j(C_0)$ that are line bundles for $j \in \{0, 1, 2\}$ and zero otherwise.*
1. *(Global Bockstein morphisms)* *The short exact sequence of complexes $0 \to C_0 \xrightarrow{\,t\,} C_1 \to C_0 \to 0$ (formed from any flat-term representative of $C_1$ on the common underlying space $|\widehat{Y}|$) induces canonical $\mathcal{O}_{\widehat{Y}}$-linear connecting morphisms*
   $$a := \delta_0 : S_0 \longrightarrow S_1, \qquad b := \delta_1 : S_1 \longrightarrow S_2.$$
2. *(Minimal local representative)* *For every point $y \in \widehat{Y}$, over the local ring $A_n := \mathcal{O}_{\widehat{Y}_n, y}$ (for $n = 1$, and for $n = 2$ whenever $C_1$ extends to a perfect complex $C_2$ on $\widehat{Y}_2$), $C_n$ is quasi-isomorphic on a neighborhood of $y$ to a $3$-term complex of rank-$1$ free modules in degrees $0, 1, 2$:*
   $$A_n \xrightarrow{\;d^0\;} A_n \xrightarrow{\;d^1\;} A_n, \qquad d^0 \equiv 0,\; d^1 \equiv 0 \pmod{t}. \tag{4.2}$$
   *Over $R_1$, we have $d^0 = t \tilde{a}$ and $d^1 = t \tilde{b}$, where the images of $\tilde{a}, \tilde{b}$ modulo $t$ are precisely the local representations of the global Bockstein maps $a, b$ (independent of all elimination choices).*
3. *(First-order extension criterion for $S_0$)* *If $a = 0$ globally, then $\mathcal{H}^0(C_1)$ is a line bundle on $\widehat{Y}_1$ whose restriction to $\widehat{Y}$ maps isomorphically onto $S_0$.*
4. *(Second-order obstruction)* *If $C_1$ extends to a perfect complex $C_2$ on $\widehat{Y}_2$, then the global composition vanishes:*
   $$b \circ a = 0 \in \operatorname{Hom}_{\widehat{Y}}(S_0, S_2). \tag{4.3}$$

*Proof.*
1. Choose a bounded complex of flat $\mathcal{O}_{\widehat{Y}_1}$-modules representing $C_1$. Since $\widehat{Y}_1$ is flat over $R_1$, multiplication by $t$ yields the short exact sequence $0 \to t C_1 \to C_1 \to C_0 \to 0$ with $t C_1 \cong C_0$. Taking cohomology sheaves yields the long exact sequence with connecting homomorphisms $\delta_j : S_j \to S_{j+1}$. Even though the base $\widehat{Y}_1$ is a nontrivial deformation of $\widehat{Y}$, each $\delta_j$ is $\mathcal{O}_{\widehat{Y}}$-linear: locally any section $f \in \mathcal{O}_{\widehat{Y}}$ lifts to $\tilde{f} \in \mathcal{O}_{\widehat{Y}_1}$, which commutes with the differentials of the complex and hence with the snake-lemma construction of $\delta_j$.
2. Fix $y \in \widehat{Y}$ and work over the local ring $A_n = \mathcal{O}_{\widehat{Y}_n, y}$ (which is flat over $R_n$, with residue field $k(y)$). Represent $C_n$ near $y$ by a bounded complex of finite free $A_n$-modules. Whenever any differential matrix has a unit entry in $A_n$, splitting off the resulting contractible $2$-term summand $A_n \xrightarrow{\sim} A_n$ by invertible column/row operations preserves the quasi-isomorphism class. Iterating eliminates all unit entries, leaving a minimal free complex $(F^\bullet, d^\bullet)$ over $A_n$ whose differentials vanish modulo the maximal ideal $\mathfrak{m}_y$. Consequently,
   $$\operatorname{rank}_{A_n} F^j = \dim_{k(y)} H^j\bigl(F^\bullet \otimes_{A_n} k(y)\bigr) = \dim_{k(y)} \mathcal{H}^j\bigl(C_0 \otimes^{\mathbf{L}}_{\mathcal{O}_{\widehat{Y}}} k(y)\bigr).$$
   Because each cohomology sheaf $S_j = \mathcal{H}^j(C_0)$ is locally free of rank $1$ for $j \in \{0, 1, 2\}$ and zero otherwise, the Tor spectral sequence $E_2^{p, q} = \operatorname{Tor}_{-p}^{\mathcal{O}_{\widehat{Y}, y}}(S_{q, y}, k(y)) \Rightarrow \mathcal{H}^{p+q}(C_0 \otimes^{\mathbf{L}} k(y))$ degenerates with $E_2^{p, q} = 0$ for all $p \neq 0$. Thus $\operatorname{rank}_{A_n} F^j = 1$ for $j \in \{0, 1, 2\}$ and $F^j = 0$ otherwise. The same unit-pivot elimination extends over a Zariski/analytic open neighborhood $U \ni y$ where the eliminated pivots remain invertible. For every point $y' \in U \cap \widehat{Y}$, the differential of $F^\bullet \otimes_{R_n} \mathbb{C}$ vanishes in the fiber $k(y')$ (as its cohomology has ranks $(1, 1, 1)$ at every point $y' \in \widehat{Y}$); since $\widehat{Y}$ is reduced, $d^0$ and $d^1$ vanish identically modulo $t$ on $U$. Writing $d^0 = t \tilde{a}$ and $d^1 = t \tilde{b}$ modulo $t^2$, the connecting map of $0 \to F^\bullet/t \xrightarrow{t} F^\bullet/t^2 \to F^\bullet/t \to 0$ lifts a cocycle $s \in F^j/t$, applies $d^j$, divides by $t$, and reduces modulo $t$, giving precisely multiplication by $\tilde{a} \bmod t$ and $\tilde{b} \bmod t$.
3. If $a = 0$ globally, then on every neighborhood $U$ we have $\tilde{a} \equiv 0 \pmod{t}$, hence $d^0 = t \tilde{a} = 0$ in $\mathcal{O}_{\widehat{Y}_1}(U)$. Since $F^{-1} = 0$ (no incoming differential), $\mathcal{H}^0(C_1)|_U = \ker(d^0) = F^0|_U \simeq \mathcal{O}_{\widehat{Y}_1}|_U$, which is free of rank $1$ and maps isomorphically onto $F^0|_U / t F^0|_U \simeq S_0|_U$ under base change. (The right-hand differential $d^1 = t \tilde{b}$ does not affect $\mathcal{H}^0(C_1)$.)
4. If $C_2$ exists on $\widehat{Y}_2$, the local minimal representative over $A_2 = \mathcal{O}_{\widehat{Y}_2, y}$ has differentials $d^0 = t \tilde{a} + t^2 a'$ and $d^1 = t \tilde{b} + t^2 b'$. The complex identity $d^1 \circ d^0 = 0$ in $A_2$ reads
   $$0 = (t \tilde{b} + t^2 b')(t \tilde{a} + t^2 a') = t^2 \tilde{b}\tilde{a} \in A_2$$
   (all terms involving $a'$ or $b'$ lie in $t^3 A_2 = 0$). By flatness of $\widehat{Y}_2$ over $R_2$, multiplication by $t^2$ identifies $\mathcal{O}_{\widehat{Y}, y} \xrightarrow{\sim} t^2 A_2 \subset A_2$. Hence $\tilde{b}\tilde{a} \equiv 0 \pmod{t}$ at every $y \in \widehat{Y}$, which means $b \circ a = 0$ globally in $\operatorname{Hom}_{\widehat{Y}}(S_0, S_2)$. $\square$

### 4.3 Determinant Normalization over $R_2$, Relative Serre Duality, and Main Theorem

**Theorem 4.3 (Main Theorem).**
*Let $Y = D^2$, $E$ be the rank-$2$ ordinary vector bundle of Proposition 2.1, and $\mathcal{Y} \to \Delta$ be the smooth $(1, 2)$-polarized analytic disc family of Proposition 3.1. Then:*
1. *$E$ satisfies weak semiregularity on the full Hochschild evaluation image: $\sigma|_{\operatorname{im}(e_E)} : \operatorname{im}(e_E) \xrightarrow{\sim} H^2(Y, \mathcal{O}_Y)$ is an isomorphism (equivalently $\ker(e_E) = \ker(\sigma \circ e_E)$), while $\sigma$ is not injective on $\operatorname{Ext}^2(E, E)$.*
2. *All Chern character components of $E$ stay horizontal of Hodge type over $\Delta$, and $E$ admits locally free first-order lifts $V_1$ on $Y_1$.*
3. ***No** flat coherent lift $V_1$ of $E$ on $Y_1$ extends to a flat coherent sheaf $V_2$ on $Y_2$; in particular, $E$ admits no flat coherent extension to any analytic neighborhood of $0 \in \Delta$.*

*Proof.*
Parts (1) and (2) were proved in Propositions 2.1, 2.2, and 3.1. To prove (3), assume for contradiction that there exists a flat coherent sheaf $V_2$ on $Y_2$ with $V_2|_Y \simeq E$. As noted in §1.1, $V_2$ is locally free of rank $2$ on $Y_2$.

**Step 1 (Direct determinant normalization over $R_2$).**
Fix a central trivialization $\det(E) \xrightarrow{\sim} \mathcal{O}_Y$. Choose an open cover $\{U_\alpha\}$ of $Y$ and local frames of $\det(V_2)$ on $U_\alpha$ compatible with this trivialization. On overlaps $U_{\alpha\beta}$, the transition functions of $\det(V_2)$ have the form
$$g_{\alpha\beta} = 1 + \eta_{\alpha\beta} \in \mathcal{O}_{Y_2}(U_{\alpha\beta})^\times, \qquad \eta_{\alpha\beta} \in (t), \quad \eta_{\alpha\beta}^3 = 0.$$
Define
$$r_{\alpha\beta} := 1 - \frac{1}{2}\eta_{\alpha\beta} + \frac{3}{8}\eta_{\alpha\beta}^2 \in \mathcal{O}_{Y_2}(U_{\alpha\beta})^\times.$$
Because $(1 + \eta)^{-1/2} = \exp(-\frac{1}{2}\log(1 + \eta))$ truncates identically to $1 - \frac{1}{2}\eta + \frac{3}{8}\eta^2$ on any commutative $\mathbb{Q}$-algebra ideal with $\eta^3 = 0$, the map $1 + \eta \mapsto 1 - \frac{1}{2}\eta + \frac{3}{8}\eta^2$ is a group homomorphism satisfying $r_{\alpha\beta}^2 g_{\alpha\beta} = 1$. Hence $\{r_{\alpha\beta}\}$ is a $1$-cocycle defining a line bundle $T$ on $Y_2$ with $T|_Y \simeq \mathcal{O}_Y$ and $T^{\otimes 2} \simeq (\det V_2)^{-1}$.

Replace $V_2$ by $V_2^{\mathrm{norm}} := V_2 \otimes_{\mathcal{O}_{Y_2}} T$, and let $V_1 := V_2^{\mathrm{norm}}|_{Y_1}$. Then $V_2^{\mathrm{norm}}$ is a locally free rank-$2$ lift of $E$ on $Y_2$ with $\det(V_2^{\mathrm{norm}}) \simeq \mathcal{O}_{Y_2}$, and its truncation $V_1$ satisfies $\det(V_1) \simeq \mathcal{O}_{Y_1}$. (Normalizing directly on $R_2$ avoids any need to lift a separate first-order choice of square root.) Because $V_1$ has rank $2$ and trivial determinant, the non-degenerate exterior pairing $V_1 \otimes V_1 \to \det(V_1) \simeq \mathcal{O}_{Y_1}$ induces a canonical isomorphism
$$V_1^\vee \simeq V_1 \qquad \text{on } Y_1. \tag{4.4}$$

**Step 2 (Relative Serre duality and cochain sign relation).**
Let $C_n := \mathbf{R}p_{2*}(p_1^* V_n^{\mathrm{norm}} \otimes \mathcal{P}_n)$ for $n = 1, 2$ (with $V_1^{\mathrm{norm}} = V_1$), and let $\iota : \widehat{Y}_1 \to \widehat{Y}_1$ be the group inversion $P \mapsto P^{-1}$. Since $\mathcal{P}_1$ is rigidified along the zero sections, $(1 \times \iota)^* \mathcal{P}_1 \simeq \mathcal{P}_1^\vee$ with no additional Picard torsion factor. The relative canonical bundle $\omega_{p_2}$ is the pullback of the Hodge line bundle from the Artinian local base $\operatorname{Spec} R_1$ and is therefore trivializable over $R_1$ (fixing a relative holomorphic $2$-form). By Grothendieck–Serre duality for the smooth proper morphism $p_2$ of relative dimension $2$, together with (4.4),
$$C_1^\vee := \mathbf{R}\mathcal{H}om_{\widehat{Y}_1}(C_1, \mathcal{O}_{\widehat{Y}_1}) \simeq \mathbf{R}p_{2*}\bigl(p_1^* V_1^\vee \otimes \mathcal{P}_1^\vee \otimes \omega_{p_2}\bigr)[2] \simeq \mathbf{R}p_{2*}\bigl(p_1^* V_1 \otimes (1 \times \iota)^*\mathcal{P}_1\bigr)[2] \simeq \iota^* C_1[2]. \tag{4.5}$$
(More explicitly, the pairing on $Y_1 \times_{R_1} \widehat{Y}_1$ followed by trace/integration induces a morphism $\iota^* C_1[2] \to C_1^\vee$ of perfect complexes on $\widehat{Y}_1$; at every point of the central fiber $\widehat{Y}$ it restricts to the classical perfect Serre duality pairing on $Y$, hence is a quasi-isomorphism on $\widehat{Y}_1$ by Nakayama's lemma for perfect complexes.)

Now examine (4.5) in a minimal local free representative over $\mathcal{O}_{\widehat{Y}_1, y}$ (Lemma 4.2(2)), where $C_1$ sits in cohomological degrees $0, 1, 2$:
$$\mathcal{O} \xrightarrow{\;t\tilde{a}\;} \mathcal{O} \xrightarrow{\;t\tilde{b}\;} \mathcal{O}.$$
Under our cochain dual convention $(d_{K^\vee})^k = (-1)^{k+1} (d_K^{-k-1})^T$, the dual complex $C_1^\vee$ sits in degrees $-2, -1, 0$ with differentials
$$\mathcal{O} \xrightarrow{\;-t\tilde{b}^T\;} \mathcal{O} \xrightarrow{\;+t\tilde{a}^T\;} \mathcal{O} \qquad (\text{degrees } -2 \to -1 \to 0).$$
Applying the shift $[-2]$ to (4.5) (equivalently shifting $C_1^\vee$ by $[+2]$, an even shift that does not alter vanishing) compares $\iota^* C_1$ in degrees $0, 1, 2$ with $C_1^\vee[-2]$ in degrees $0, 1, 2$—or equivalently compares the global Bockstein connecting homomorphisms of $C_1^\vee$ and $\iota^* C_1[2]$. Because the quasi-isomorphism (4.5) commutes with the short exact sequence $0 \to t(-) \to (-) \to (-)/t \to 0$ and induces invertible central line-bundle identifications on $\mathcal{H}^j$, the global Bockstein maps satisfy:
$$b \in \operatorname{Hom}_{\widehat{Y}}(S_1, S_2) \text{ is nonzero} \iff \iota^* a \in \operatorname{Hom}_{\widehat{Y}}(\iota^* S_0, \iota^* S_1) \text{ is nonzero} \iff a \neq 0. \tag{4.6}$$
(Note that (4.6) holds globally on $\widehat{Y}$ without assuming $P = P^{-1}$ or equating sections pointwise at non-$2$-torsion points.)

**Step 3 (Contradiction via $ba = 0$).**
If $a = 0$, then by Lemma 4.2(3) the sheaf $\mathcal{H}^0(C_1)$ would be a line bundle on $\widehat{Y}_1$ extending $S_0$, contradicting Lemma 4.1. Hence $a \neq 0$. By (4.6), it follows that $b \neq 0$ as well.

Because $\widehat{Y}$ is a smooth, irreducible (hence integral) complex surface, any nonzero morphism between line bundles on $\widehat{Y}$ is injective and becomes an isomorphism at the generic point (over the function field $\mathbb{C}(\widehat{Y})$). Therefore the composition of the two nonzero line-bundle morphisms $a : S_0 \to S_1$ and $b : S_1 \to S_2$ is nonzero:
$$b \circ a \neq 0 \in \operatorname{Hom}_{\widehat{Y}}(S_0, S_2)$$
(even if $a$ and $b$ each vanish along some divisors). On the other hand, since $C_1$ extends to $C_2$ on $\widehat{Y}_2$, Lemma 4.2(4) requires $b \circ a = 0$. Contradiction.

Finally, any flat coherent extension of $E$ over an analytic neighborhood of $0 \in \Delta$ would restrict to a flat coherent lift $V_2$ on $Y_2$, so no analytic neighborhood extension exists either. Because the contradiction applies to *every* hypothetical $V_2$, no first-order lift $V_1$ of $E$ extends to second order. $\square$

### 4.4 Structural Boundaries and Negative Controls

It is instructive to pinpoint why each hypothesis in Theorem 4.3 is indispensable:
- **Non-simplicity is essential on a surface**: On any abelian surface, a simple bundle satisfies $\dim \operatorname{Ext}^2(E, E) = \dim \operatorname{End}(E) = 1$ by Serre duality, so $\sigma = \operatorname{tr}$ is already an isomorphism on all of $\operatorname{Ext}^2(E, E)$ (true Buchweitz–Flenner semiregularity holds). The $4$-dimensional square-zero radical $J$ is what creates the gap between $\dim \operatorname{im}(e_E) = 1$ and $\dim \operatorname{Ext}^2(E, E) = 5$.
- **Moving the base vs. $\operatorname{Pic}^0(Y)$**: On the fixed central surface $Y$, tensoring $E$ with $P \in \operatorname{Pic}^0(Y)$ gives actual unobstructed deformations. In Theorem 4.3, $\widehat{Y} = \operatorname{Pic}^0(Y)$ serves solely as the parameter space recording the first-order Bockstein differentials induced by *deforming the base surface* along $\mathcal{Y} \to \Delta$.
- **Four failure modes for naive generalization**: The three-line Bockstein contradiction $a \neq 0 \Rightarrow b \neq 0 \Rightarrow ba \neq 0$ relies simultaneously on (i) rank-$1$ central cohomology sheaves $S_0, S_1, S_2$ (higher-rank maps can compose to zero even when both are nonzero), (ii) an integral parameter base $\widehat{Y}$ (on a reducible base, $a$ and $b$ could be supported on distinct components), (iii) a polarization isogeny $\lambda_h$ extending along the family $\mathcal{Y} \to \Delta$ (the central principal polarization $\lambda_l$ does not extend), and (iv) determinant-normalized self-duality tying $b$ to $\iota^* a$.

---

## 5. Comparison with Prior Literature

| Primary Source | Scope & Exact Result | Relationship to This Work |
|---|---|---|
| **Markman (ICM 2026, `arXiv:2509.23403v2`, `doi:10.1137/25M1803796`)** | Theorem 2.1 (semiregular extension), §11.1–11.4, Lemma 11.2 (linearization), Lemma 11.3 (full $HH^2$ diagram), Question 11.4, Prop. 11.5 (semiregularity on a specific quotient), §12 | Source of Question 11.4. Our Theorem 4.3 resolves the literal unrestricted Question 11.4 negatively on a $2$-dimensional abelian surface for an ordinary rank-$2$ bundle; it does not affect Prop. 11.5 or §12's simple/secant setting. |
| **Markman (`arXiv:2502.03415v2`)** | Eqs. (6.1.1)–(6.1.2) (integral kernel), §§7–8, Eq. (8.3.4), Lemma 8.3.4, Rem. 8.3.5, Lemma 8.3.10, Prop. 9.1, Cor. 9.2 | Formalizes dropping surjectivity to weak injectivity on $\operatorname{im}(e_E)$ and distinguishes ordinary vs. twisted sheaves; Lemma 8.3.10 transfers kernel conditions, not higher-order liftability of ordinary families. |
| **rStation Paper 51 (v3)** (`rstation.ai/.../51`) | Claims general negative answer via twisted sheaves on $8$-dimensional abelian varieties (Thm. A) and ordinary bundles on Brauer–Severi spaces (Thm. B); §§4, 6–8 | **Prior claim of a general negative answer** in dimension $8$ (not independently verified here; none of its certificates are used). Our result is a distinct, elementary $2$-dimensional abelian-surface ordinary bundle counterexample. |
| **Elencwajg–Forster (*Ann. Inst. Fourier* 32(4), 1982, 25–51)** | §§1.1–1.3, §3, Prop. 4.9: extensions of twisted ideal sheaves of points by line bundles on $2$-tori; saturated invertible subsheaves vs. subbundles; deformations on non-algebraic $2$-tori | **Closest classical construction precedent** for the rank-$2$ bundle form (2.2); does not formulate full-$HH^2$ weak semiregularity, $(1, 2)$-polarized algebraic discs, or universal second-order obstruction for all first-order lifts. |
| **Buchweitz–Flenner (`math/9912245`, `doi:10.1023/A:1023999012081`; `math/0606730`)** | Full semiregularity map $\sigma$ on $\operatorname{Ext}^2(E, E)$ and unobstructedness when $\sigma$ is injective; global Hochschild characteristic morphism (`math/0606730`, Prop. 6.2.1, Cor. 6.3.2) | Fully consistent with Theorem 4.3: here $\sigma$ has $4$-dimensional kernel in $\operatorname{Ext}^2(E, E)$, and the second-order obstruction lies in $\ker(\sigma) \setminus \operatorname{im}(e_E)$. |
| **Mukai (*Nagoya Math. J.* 81, 1981)** | Thm. 2.2, §3: Poincaré duality, translation/tensor formulas, and polarization pullback formulas on abelian varieties | Classical foundation for the Poincaré line bundle pullback $(1 \times \lambda_l)^*\mathcal{P}_0$ used in Lemma 4.1; we re-derive $c_1(\lambda_{h,0}^* S_0)$ directly and do not conflate derived equivalence with sheaf-deformation equivalence. |
| **Huybrechts–Thomas (`0805.3527`, Cor. 3.4)** & **Toda (`math/0502571`)** | Square-zero obstruction $v \lrcorner A_E$ for lifting complexes; infinitesimal Fourier–Mukai deformations (including gerby/Poisson directions) | Grounds the first-order liftability check in Proposition 2.2(4); first-order vanishing does not prevent genuine second-order obstructions outside $\operatorname{im}(e_E)$. |
| **Pridham (`1208.3111v4`)**, **Bandiera–Lepri–Manetti (`2111.12985`, `2208.00694`)**, **Iacono–Manetti (`1112.0425`)**, **Fantechi–Manetti (1998)** | $L_\infty$ lift of semiregularity, Goodwillie/Hodge departure of Chern classes, Lie algebroid modules, embedded LCI deformations, Artin obstruction calculus | Confirms that vanishing of $\sigma(\mathrm{obs})$ measures Hodge preservation of $\operatorname{ch}(E)$ and does not force $\mathrm{obs} = 0$ when $\sigma$ fails to be injective on all of $\operatorname{Ext}^2(E, E)$. |
| **Yoshioka (`math/0009001`)** & **O'Grady (`math/0010187`)** | Moduli spaces of stable / semistable sheaves on abelian surfaces (e.g., $r = 2, c_1 = 0, c_2 = 2$) | Distinct regime: our $E$ has $c_2 = -[p]$ and is explicitly destabilized by $L$ ($\mu_h(L) = 3 > 0$). |
| **Perry (`2604.00511v2`, Thm. 1.1, Def. 2.6, Lem. 2.7)** | Weak $G$-semiregularity: existence of a genuinely semiregular lift in the $G$-invariant category | Different hypothesis from Markman's injectivity of $\sigma$ restricted to $\operatorname{im}(e_E)$. |
| **Bhattacharjee–Bhattacharya (`preprints.org/202611.0672/v1`, Thms. 29–30, Rem. 20)** | Non-peer-reviewed preprint examining local product obstructions in dimension $8$ showing a specific candidate fails the weak hypothesis | Fails the antecedent rather than satisfying weak semiregularity while failing extendability. |
| **Voisin (*Séminaire Bourbaki* 1248, §5)** | Expository survey of Markman's semiregularity strategy and Weil classes | Contextual survey; explains the role of true semiregularity and specific quotients. |

---

## 6. Scope of Mechanical Verification

The companion script [`verify_markman_q114_abelian_surface.py`](verify_markman_q114_abelian_surface.py) uses only the Python 3.9 standard library with exact integer and `Fraction` arithmetic (pure 7-bit ASCII, pure LF, maximum width $109 \le 115$ columns, zero floats, zero bare `assert`, no `/`, `\`, `**`, or `.bit_count()`). It independently checks four blocks:
1. `hkr_and_surface_bundle`: HKR and semiregularity dimensions for $g = 1, 2, 3, 4$, elliptic Künneth cohomology ranks and three-line Fourier–Mukai ranks $(1, 1, 1)$, Chern character additivity $\operatorname{ch}(E) = (2, 0, 0, 1)$, slope destabilization $\mu_h(L) = 3 > 0$, $\operatorname{Ext}^\bullet(E, E) = (5, 6, 5)$, and the mixed-component kernel vector $(1, 0, 0, 0, 0, -2) \in \ker(\sigma \circ e_E)$.
2. `polarized_disc_and_periods`: Exact symbolic arithmetic in $\mathbb{Q}[i, t, s]$ ($i^2 = -1, s = \bar{t}$) verifying alternating-form antisymmetry on all $256$ binary pairs, $c = 2i$, the first Riemann bilinear relation $h(u, w) = 0$, Hodge departure $(e_1 + 4 e_2)(u, w) = 4it$, the Hermitian matrix $i h(U_t, \bar{U}_t) = 2(1 - 2ts)\operatorname{diag}(1, 2)$, transversality $M\bar{M} = 2ts I_2$, the normalized period matrix $\tau(t)$ and weighted symmetry $D_h \tau = (D_h \tau)^T$, and the isogeny pullback $-(e_1 + 4 e_2)$.
3. `truncated_bockstein_and_duality`: Exact arithmetic in $\mathbb{Q}[t]/(t^3)$ verifying the finite binomial inverse square root $1 - \frac{1}{2}\eta + \frac{3}{8}\eta^2$ and its cocycle multiplicativity for $R_2$ determinant normalization, relative Serre duality cochain signs $(-tb^T, +ta^T)$ under shift $[2]$, universal second-order obstruction $d^1 d^0 = t^2 ab \neq 0$ across rational grids of $(a', b')$ while first-order passes modulo $t^2$, contractible-summand base-change elimination over $R_2$, and rank-$1$ freeness of $\mathcal{H}^0(C_1)$ when $a = 0$.
4. `high_dim_remark_invariants`: Exact arithmetic checks for Appendix A below (the $4$-fold spin/Mukai Gram pairing $(8q^2, 8q, 0)$, the integral symplectic graph matrix $S^T J S = -15 J$ and symmetry $S^T = S$ on all $8 \times 8$ basis pairs, the mod-$2$ cubic operator $S^2 + S + I = 0$ on all $255$ nonzero vectors in $\mathbb{F}_2^8$, the single-point Lagrangian incidence ratio $(2^8 - 1)/(2^{16} - 1) = 1/257$, and the shifted HM partner cohomology degrees $\{0, 4\} \mapsto \{-4, 0\}$).

Running the script executes all checks and kills **34/34** single-point physical source mutations in fresh subprocesses across both `python -B -S` and `python -B -S -O`, producing byte-identical $201$-byte `stdout` (`rc = 0`, `stderr = 0` bytes, `stdout` SHA-256 `8d86c9e6e8eff51f43b596dc843bd7176c9720586ca85d4d4008e7cc5b84b6dd`; script size `16,917` bytes, SHA-256 `c2d30e91cf6962c3fc1f4885317f7154759011d9d1c34f84058fb211e60c66bb`).

**Honest Verification Boundary**: Finite exact arithmetic regression tests certify explicit formulas, identities, and test sensitivity; they do not formalize Grothendieck–Serre duality, analytic family construction, or universal quantification over all first-order lifts $V_1$, which rest strictly on the mathematical proofs in Sections 1–4.

---

## Appendix A. Self-Contained Remarks on Eight-Dimensional Integral Transforms and Translated HM Partners

The main counterexample in Sections 1–4 is completely self-contained on an abelian surface and does **not** rely on any $8$-dimensional construction. For completeness and to clarify structural obstructions relevant to higher-dimensional proposals around Markman's long paper (`arXiv:2502.03415v2`), we record four precise mathematical observations.

### A.1 Translated HM Partners Cannot Be a Single Shift of a Vector Bundle

In Markman (`arXiv:2502.03415v2`, Eqs. (6.1.1)–(6.1.2)), on a $4$-dimensional abelian variety $X$ with $\mu(a, z) = (a + z, z)$, the forward transform involves $\mu_* \circ (\mathrm{id} \times \Phi_{\mathcal{P}})$ and the inverse kernel yields, for two objects $F_1, F_2 \in D^b(X)$, the derived fiber over $(a, P) \in X \times \widehat{X}$:
$$G(F_1, F_2)\big|_{(a, P)} \simeq \mathbf{R}\Gamma_X\bigl(t_a^* F_1 \otimes^{\mathbf{L}} F_2^\vee \otimes P^{-1}\bigr)[4]. \tag{A.1}$$

**Proposition A.1.** *Let $F_1$ be any nonzero vector bundle on a $4$-dimensional abelian variety $X$, and let $F_2 = t_b^* F_1$ be any translate of $F_1$. At the point $(a, P) = (b, \mathcal{O}_X)$, the unshifted complex $\mathbf{R}\Gamma_X(\mathcal{E}nd(F_2))$ has nonzero cohomology in degrees **$0$ and $4$** (containing $\mathrm{id}_{F_2} \in H^0$ and its Serre dual in $H^4$). Consequently, after the shift $[4]$ in (A.1), the derived fiber $G(F_1, F_2)|_{(b, \mathcal{O}_X)}$ has nonzero cohomology in degrees **$-4$ and $0$**.*

*In particular, $G(F_1, t_b^* F_1)$ cannot be a single shift of a **vector bundle** (regardless of how generic $b \in X$ is), nor can any finite étale base change concentrate this derived fiber into a single cohomological degree.*

(We restrict this conclusion strictly to vector bundles; it makes no claim about ruling out arbitrary shifts of non-locally-free coherent sheaves via abnormal fiber Tor groups.)

### A.2 Spin/Mukai Pairing Signs and Divisibility

For a $4$-dimensional abelian variety $X$ with primitive polarization $\theta$ of type $d_1 = 1 \mid d_2 \mid d_3 \mid d_4$, $\delta := d_2 d_3 d_4$, and $\int_X \theta^4 = 24\delta$, consider the secant classes
$$\alpha = 1 - \frac{q}{2}\theta^2 + \frac{q^2}{24}\theta^4, \qquad \beta = \theta - \frac{q}{6}\theta^3.$$
Under the Mukai/spin pairing $\langle u, v \rangle = \int_X \tau(u)\, v$ with $\tau(\theta^k) = (-1)^k \theta^k$, taking the degree-$4$ top coefficient gives
$$\langle \alpha, \alpha \rangle = 24\delta \cdot q^2\!\left(\frac{1}{24} + \frac{1}{4} + \frac{1}{24}\right) = 8 q^2 \delta, \qquad \langle \beta, \beta \rangle = 24\delta \cdot q\!\left(\frac{1}{6} + \frac{1}{6}\right) = 8 q \delta, \qquad \langle \alpha, \beta \rangle = 0.$$
Thus, for two bundles with $\operatorname{ch}(F_i) = a_i \alpha + b_i \beta$ ($a_i, b_i \in \mathbb{Z}$), the Euler characteristic / rank formula from (A.1) is $8\delta(a_1 a_2 q^2 + b_1 b_2 q)$—both diagonal Gram entries share the **same positive sign** (an overall odd cohomological shift changes only the global sign, never a single diagonal entry). In particular, pairing two objects with identical secant Chern classes yields a sum of squares rather than a difference. Moreover, integrality of $\operatorname{ch}_2 = \frac{1}{2} c_1^2 - c_2$ and $2\operatorname{ch}_3 = \frac{1}{3} c_1^3 - c_1 c_2 + c_3$ on the integral exterior algebra gives $a_i q d_2 \in \mathbb{Z}$ and $2 b_i q d_2 d_3 \in \mathbb{Z}$, so the two summands equal $8(a_1 q d_2)(a_2 q d_2) d_3 d_4 / d_2$ and $4(2 b_1 q d_2 d_3) b_2 d_4$, hence $4 \mid r$.

### A.3 Root Gerbes, Analytic Brauer Classes, and Étale Descent Hypotheses

1. **Discrete root gerbe vs. analytic Brauer class**: In Markman (`arXiv:2502.03415v2`, Prop. 9.1 & Cor. 9.2), writing $P_0 = c_1(\mathcal{P})$ and $\gamma = e^{-P_0/2}\operatorname{ch}(G)$ yields $c_1(G)/r = \gamma_1/r + P_0/2$. When $\gamma_1$ stays Hodge, the analytic Brauer class $[P_0^{0,2}/2]$ has order at most $2$, and equals $1$ if and only if $P_0 - 2D \in \operatorname{NS}(Y_b)$ for some $D \in H^2(Y_b, \mathbb{Z})$. One must distinguish the discrete root gerbe order in $H^2(\mu_r)$ from the analytic Brauer order (which vanishes on a central product fiber where $P_0$ is already a line-bundle class).
2. **Étale pullback and full HKR**: For a finite étale isogeny $f : \widetilde{Y} \to Y$ with kernel $G$ trivializing a discrete gerbe over a local contractible base, writing $f_* \mathcal{O}_{\widetilde{Y}} = \bigoplus_\chi L_\chi$ gives $\operatorname{Ext}^j(f^* \mathcal{B}, f^* \mathcal{B}) = \bigoplus_\chi \operatorname{Ext}^j(\mathcal{B}, \mathcal{B} \otimes L_\chi)$. Since $H^j(L_\chi) = 0$ for $\chi \neq 1$ and $T_Y$ is trivial, $f^*$ is an isomorphism on $HH^2$ and on the Hodge targets, so weak injectivity of $\sigma$ on $\operatorname{im}(e)$ is equivalent upstairs and downstairs. However, transferring non-existence of *all* higher-order lifts from $Y$ to $\widetilde{Y}$ requires the **stronger** assumption $\operatorname{Ext}^1(\mathcal{B}, \mathcal{B} \otimes L_\chi) = 0$ for all $\chi \neq 1$ (allowing order-by-order gauge reduction to $G$-invariant solutions); vanishing of $H^\bullet(L_\chi)$ alone does not prevent conjugate-character first-order terms from bracketing into the trivial character.

### A.4 Symplectic Graph Sublattice and Mod-$2$ Lagrangian Incidence

Let $J = \bigl(\begin{smallmatrix} 0 & I_4 \\ -I_4 & 0 \end{smallmatrix}\bigr)$ and $S = \bigl(\begin{smallmatrix} -7 I_4 & I_4 \\ I_4 & 2 I_4 \end{smallmatrix}\bigr)$ on $\mathbb{Z}^8$. Then $S^T = S$ and $S^T J S = -15 J$, so on the graph sublattice $\{(x, Sx)\}$ both $P_0$ and $\Xi = 15 J \oplus J$ vanish integrally; on $\{(x, Sx + r y)\}$ (index $|r|^8$), every integral form $m \Xi + \frac{r}{2} P_0$ ($r$ even) vanishes modulo $r$. Reducing modulo $2$, $S(a, b) = (a + b, a)$ satisfies $S^2 + S + I = 0$ on $\mathbb{F}_2^8$, so on all $255$ nonzero vectors $w \in \mathbb{F}_2^8 \setminus \{0\}$ one has $S w \neq 0$, $S w \neq w$, and $S(a, 0) = (a, a) \neq (0, a) = J(a, 0)$. For a uniformly random Lagrangian $8$-plane in $\mathbb{F}_2^{16}$, transitivity of $\mathrm{Sp}_{16}(\mathbb{F}_2)$ on nonzero vectors gives exact single-point hitting probability $(2^8 - 1)/(2^{16} - 1) = 1/257$; for a bad subset $\Sigma$, $|\Sigma|/257$ is the **expected number** of hits (not a probability equality for hitting at least one point), guaranteeing a disjoint Lagrangian plane automatically whenever $|\Sigma| \le 256$. These lattice identities kill a discrete root gerbe; they do not by themselves establish existence of a central vector bundle with uniform fiber cohomology.

---

## References

1. E. Markman, *Secant sheaves and Weil classes on abelian varieties*, Proc. ICM 2026, Vol. 3, SIAM, pp. 586–602, `doi:10.1137/25M1803796`, `arXiv:2509.23403v2` (§2, Thm. 2.1, §§11.1–11.4, Lemmas 11.2–11.3, Question 11.4, Prop. 11.5, §12).
2. E. Markman, *Cycles on abelian 2n-folds of Weil type from secant sheaves on abelian n-folds*, `arXiv:2502.03415v2` (Eqs. (6.1.1)–(6.1.2), §§7–8, Eq. (8.3.4), Lemma 8.3.4, Rem. 8.3.5, Lemma 8.3.10, Prop. 9.1, Cor. 9.2).
3. R.-O. Buchweitz and H. Flenner, *A semiregularity map for modules and applications to deformations*, Compos. Math. **137** (2003), `doi:10.1023/A:1023999012081` (`arXiv:math/9912245`, Intro, §§4–5, §7).
4. R.-O. Buchweitz and H. Flenner, *The global decomposition theorem for Hochschild (co-)homology of singular spaces via the Atiyah-Chern character*, `arXiv:math/0606730v1` (Prop. 6.2.1, Cor. 6.3.2).
5. S. Mukai, *Duality between $D(X)$ and $D(\hat{X})$ with its application to Picard sheaves*, Nagoya Math. J. **81** (1981), `doi:10.1017/S002776300001922X` (Thm. 2.2, §3).
6. D. Huybrechts and R. P. Thomas, *Deformation-obstruction theory for complexes via Atiyah and Kodaira–Spencer classes*, `arXiv:0805.3527` (Cor. 3.4).
7. Y. Toda, *Deformations and Fourier–Mukai transforms*, `arXiv:math/0502571`.
8. J. P. Pridham, *Semiregularity as a consequence of Goodwillie's theorem*, `arXiv:1208.3111v4`.
9. R. Bandiera, E. Lepri, and M. Manetti, *$L_\infty$ liftings of semiregularity maps via Chern-Simons classes*, `arXiv:2111.12985v3`.
10. R. Bandiera, E. Lepri, and M. Manetti, *Semiregularity maps and deformations of modules over Lie algebroids*, `arXiv:2208.00694v2`.
11. D. Iacono and M. Manetti, *Semiregularity and obstructions of complete intersections*, `arXiv:1112.0425`.
12. B. Fantechi and M. Manetti, *Obstruction calculus for functors of Artin rings, I*, J. Algebra **202** (1998), no. 2, 541–576, `doi:10.1006/jabr.1997.7239`.
13. G. Elencwajg and O. Forster, *Vector bundles on manifolds without divisors and a theorem on deformations*, Ann. Inst. Fourier **32**(4) (1982), 25–51, `https://www.numdam.org/item/AIF_1982__32_4_25_0.pdf` (Intro, §§1.1–1.3, §3, Prop. 4.9).
14. K. Yoshioka, *Moduli spaces of stable sheaves on abelian surfaces*, `arXiv:math/0009001`.
15. K. G. O'Grady, *A new six dimensional irreducible symplectic variety*, `arXiv:math/0010187`.
16. A. Perry, *The semiregularity theorem for equivariant noncommutative varieties*, `arXiv:2604.00511v2` (Thm. 1.1, Def. 2.6, Lemma 2.7).
17. D. Bhattacharjee and U. Bhattacharya, *Secant Objects for Weil Classes on Abelian Varieties*, Preprints.org (2026-11-06), `doi:10.20944/preprints202611.0672.v1` (Thms. 29–30, Rem. 20; non-peer-reviewed preprint).
18. rStation Paper 51 (v3), `https://rstation.ai/problems/hodge_conjecture/papers/51` (Thms. A–B, §§4, 6–8; high-dimensional negative claim on $8$-dimensional abelian varieties and Brauer–Severi spaces, not independently verified here).
19. C. Voisin, *Séminaire Bourbaki*, Exposé 1248, `https://www.bourbaki.fr/TEXTES/Exp1248-Voisin.pdf` (§5).
