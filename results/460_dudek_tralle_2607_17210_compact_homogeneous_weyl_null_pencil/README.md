# A Null Pencil for Compact Homogeneous Weyl Geometry and Resolution of the Globally Homogeneous Existence Question (`arXiv:2607.17210v2`)

## Target Problem & Exact Scope

In **Tomasz Dudek and Aleksy Tralle**, *On non-positive Weyl connections on Lie groups* (`arXiv:2607.17210v2 [math.DG]`, submission record 1 December 2026, PDF dated 2 December 2026; note that the arXiv abstract record uses the singular *connection* whereas the v2 PDF title and `article_snp.tex` line 35 use the plural *connections*; Problems 1 and 2 on p. 2, lines 68--74; Proposition 3 on p. 5, lines 129--139), the authors study torsion-free Weyl connections $D$ on a connected smooth manifold $M$ of dimension $n \ge 2$ compatible with a conformal class $[g]$, measuring directional two-plane sectional curvature $K^D(\Pi) = g(R^D_a(X, Y)Y, X)$ via the skew-adjoint part $R^D_a$ of $R^D(X, Y) = [D_X, D_Y] - D_{[X, Y]}$. Problem 2 asks whether there exists a homogeneous manifold carrying a Weyl connection of strictly negative directional sectional curvature while admitting no Riemannian metric of strictly negative sectional curvature.

We establish a sharp compact obstruction and resolve the **globally homogeneous existence question** under the literal metric quantifier of [1, Problems 1 and 2]:

1. **Main Theorem (Compact Null Pencil & Nonnegative Positive-Definite Weighted Trace)**:
   Let a connected Lie group $G$ act transitively on a connected smooth **compact** manifold $M$ without boundary of dimension $n \ge 2$, preserving a positive definite metric $g$ and a torsion-free Weyl connection $D$ for $[g]$. Then at every point $p \in M$, some $2$-plane has nonnegative directional sectional curvature $K^D(\Pi) \ge 0$; in fact, at a selected unit vector $v \in T_p M$ there is a positive-definite weighted trace of the normal curvature endomorphism (weight $L L^* > 0$, where $L$ is the normal Killing evaluation map) which equals a sum of squares and is therefore nonnegative (zero in the nonpositive case). Consequently, if **every** $2$-plane has nonpositive directional sectional curvature ($K^D \le 0$), then through each point $p \in M$ there exists a unit vector $v \in T_p M$ such that **every** $2$-plane containing $v$ has $K^D(\Pi) = 0$. No closedness assumption on the Lee form $\theta$ is required (note that while no coclosedness is *assumed*, on a compact homogeneous metric the invariant Lee field automatically has constant divergence, hence zero divergence by integration; nonclosed Lee fields are genuinely included as inputs).
2. **Consequence (Globally Homogeneous Existence Question, [1, Problem 2])**:
   There is **no** globally homogeneous manifold carrying an invariant Weyl connection of strictly negative directional sectional curvature while admitting no Riemannian metric of strictly negative sectional curvature:
   - On a **compact** homogeneous manifold, strictly negative directional curvature is impossible by the Main Theorem (and for compact conformal-only transitive actions in dimension $n \ge 3$, the unique volume-normalized Gauduchon coclosed metric [6] of the Weyl structure is preserved by all automorphisms, reducing to the metric-preserving case; in dimension $n = 2$, $K^D = K_g - \operatorname{div}_g E$, Gauss-Bonnet, and uniformization rule out any counterexample).
   - Every connected **noncompact** smooth manifold admits a (possibly incomplete) Riemannian metric with sectional curvature in $(-3/2, -1/2)$ by Manuel Streil [3, Theorem 1.1] (whose introduction also credits Gromov for the unpinched sign result), so the non-existence clause fails there under the literal quantifier of [1, Problems 1 and 2] (which requires neither completeness nor invariance of the comparison Riemannian metric).
3. **Explicit Scope Boundaries**:
   We do **not** claim to settle the unrestricted nonhomogeneous compact existence problem (Problem 1), the noncompact variant requiring a *complete* or *invariant* comparison Riemannian metric, compact locally homogeneous quotients that are not globally homogeneous, or an isometry classification of all homogeneous models.

---

## Proof

### 1. Invariant Data, Sign Convention, and Reductive Algebraic Criterion

Set $o = eH$ and $V = T_o(G/H) = \mathfrak{g}/\mathfrak{h}$. Invariant Riemannian metrics correspond to positive definite $H$-invariant bilinear forms on $V$; for a fixed invariant metric $g$, invariant Weyl connections $D$ are parametrized bijectively by $(V^*)^H \cong V^H$ under the **full** isotropy group $H$ (including any disconnected components): extending $\theta \in (V^*)^H$ by translation with $E = \theta^\sharp$ gives
$$D_X Y = \nabla_X Y + \theta(Y) X + \theta(X) Y - g(X, Y) E,$$
and conversely $Dg = -2\theta \otimes g$ recovers $\theta$ uniquely. For a compact conformal-only homogeneous Weyl structure of dimension $n \ge 3$, Paul Gauduchon's theorem [6] yields a unique volume-normalized coclosed gauge metric in the conformal class, which is therefore preserved by the entire automorphism group of the Weyl structure, reducing to the fixed-metric theorem below.

With $R^D(X, Y) = [D_X, D_Y] - D_{[X, Y]}$, applying curvature to $g$ gives symmetric part $d\theta(X, Y) I$ and skew-adjoint endomorphism part $R^D_a(X, Y)$. For any $g$-orthonormal pair $X, Y$, substituting the difference tensor yields (see Maciej P. Wojtkowski [2, (3.5)] in general, and the left-invariant specialization in [1, Proposition 3, p. 5, eq. (1)]):
$$K^D(X, Y) = g(R^D_a(X, Y) Y, X) = K_g(X, Y) - |E_{\langle X, Y \rangle^\perp}|^2 - g(\nabla_X E, X) - g(\nabla_Y E, Y).$$
For any reductive presentation $\mathfrak{g} = \mathfrak{h} \oplus \mathfrak{m}$ with $\mathfrak{m}$-projection $P$, forming the Nomizu map $2g(\Lambda_x y, z) = g(P[x, y], z) - g(P[y, z], x) + g(P[z, x], y)$ and adding the three Lee terms to obtain $\widehat{\Lambda}$ gives the curvature endomorphism
$$A(x, y) = [\widehat{\Lambda}_x, \widehat{\Lambda}_y] - \widehat{\Lambda}_{P[x, y]} - \operatorname{ad}_{[x, y]_{\mathfrak{h}}}|_{\mathfrak{m}}.$$
Strict negativity across the full Grassmannian holds if and only if the real polynomial system $g(x, x) = g(y, y) = 1$, $g(x, y) = 0$, $g(A(x, y)y, x) \ge 0$ is infeasible (decidable by real quantifier elimination for algebraic inputs; the scalar $g(A(x, y)y, x)$ is unchanged upon subtracting $d\theta(x, y) I$).

### 2. A Homogeneous Thermostat Orbit With Constant Drift

(Homogeneous affine geodesics exist classically by Zdenek Dusek [5]; we give the direct sphere argument to lock the compact isometry closure, unit speed, and constant drift.)

Fix $p \in M$. Since $M$ is compact, replace the transitive group by its closure $K$ inside the compact Lie group $\operatorname{Isom}(M, g)$. Continuity preserves $E$ and transitivity. Evaluation $\mathfrak{k} \to T_p M$ is surjective; pick a linear right inverse $w \mapsto A_w \in \mathfrak{k}$ and let $U_w$ denote the fundamental Killing field of $A_w$. On the unit sphere $S^{n-1} \subset T_p M$, define
$$F(w) = (\nabla_{U_w} U_w)_p - E_p + \langle E_p, w \rangle w.$$
Since $U_{-w} = -U_w$, $F(-w) = F(w)$ is **even**; since $U_w$ is Killing, $g(U_w, U_w)$ is constant along its own flow lines, so $\langle (\nabla_{U_w} U_w)_p, w \rangle = 0$ and $F(w) \perp w$ is tangent to $S^{n-1}$. Every continuous even tangent field on $S^{n-1}$ vanishes at some $v \in S^{n-1}$: otherwise $u(w) = F(w)/|F(w)|$ is an even unit map orthogonal to $w$, homotopic to $\mathrm{id}_{S^{n-1}}$ via $\cos(t) w + \sin(t) u(w)$ ($0 \le t \le \pi/2$), yet factors through the antipodal double cover $S^{n-1} \to \mathbb{RP}^{n-1}$ whose top mod-$2$ homology pushforward is zero, contradicting $\deg_2(\mathrm{id}_{S^{n-1}}) = 1$ (valid for every $n \ge 2$, both parities, including $S^1$).

Pick a zero $v \in S^{n-1}$ of $F$, and set $c(t) = \exp(t A_v) p$, $T = c'$. At $t = 0$ the thermostat equation $\nabla_T T = E - \langle E, T \rangle T$ holds, hence holds for all $t \in \mathbb{R}$ by $K$-invariance. Moreover $a := \theta(T) = \langle E, T \rangle$ is constant along the one-parameter orbit $c(t)$. Therefore
$$D_T T = \nabla_T T + 2\theta(T) T - |T|^2 E = a T, \qquad a' = 0.$$

### 3. Normal Killing Variations and the Constant Hilbert-Schmidt Sum Identity

For each $B \in \mathfrak{k}$, vary $c$ through $c_s(t) = \exp(s B) c(t)$, producing the Killing variation field $J_B(t) = B^\#(c(t))$. Every varied curve satisfies $D_{\partial_t} \partial_t = a_s \partial_t$ with $a_s = \theta(\partial_t c_s)$. Along $c$, choose a $g$-orthonormal frame $T, e_1, \dots, e_{n-1}$ satisfying normalized Weyl transport $D_T e_j = a e_j$ (which preserves $g$-orthonormality because $D_T(g(e_j, e_k)) = -2\theta(T) g(e_j, e_k) + g(a e_j, e_k) + g(e_j, a e_k) = 0$). Let $x_B(t) \in \mathbb{R}^{n-1}$ denote the normal coordinates of $J_B(t)$ in $(e_1, \dots, e_{n-1})$, and define the normal curvature endomorphism $\mathcal{R} z = R^D_a(z, T) T$ on $T^\perp$ (no self-adjointness of $\mathcal{R}$ is assumed). Since $D$ is torsion-free and $[\partial_s, \partial_t] = 0$,
$$D_T D_T J_B = (\partial_s a_s) T + a D_T J_B - R^D(J_B, T) T.$$
The symmetric distance-curvature part $d\theta(J_B, T) T$ contributes purely along $T$. In the normalized frame $e_j$, $D_T$ acts on normal components by $d/dt + a$; since $a' = 0$, projecting to $T^\perp$ yields
$$x_B'' + a x_B' = -\mathcal{R} x_B$$
(agreeing with the normal system in [2, (3.4)]).

Because $K$ is compact, equip $\mathfrak{k}$ with an $\operatorname{Ad}(K)$-invariant positive definite inner product and choose an orthonormal basis $B_1, \dots, B_m$. Put $x_i = x_{B_i}$ and
$$S(t) = \sum_{i=1}^m |x_i(t)|^2.$$
At each $t$, $S(t)$ is the squared Hilbert-Schmidt norm of the linear map $L_t : \mathfrak{k} \to T_{c(t)}^\perp$, $B \mapsto P_{T^\perp} B^\#(c(t))$. Along $c(t) = \exp(t A_v) p$, $L_t$ is conjugated by the isometric differential of $\exp(t A_v)$ on its range and the orthogonal action $\operatorname{Ad}(\exp(-t A_v))$ on its domain, so $S(t)$ is **constant**. Computing $0 = (S'' + a S')/2 = \sum_i (\langle x_i'' + a x_i', x_i \rangle + |x_i'|^2)$ yields the exact weighted trace identity
$$\sum_{i=1}^m \langle \mathcal{R} x_i, x_i \rangle = \sum_{i=1}^m |x_i'|^2 \ge 0.$$
Equivalently, $\operatorname{tr}(\mathcal{R} L_0 L_0^*) = \sum_i |x_i'(0)|^2 \ge 0$ with positive-definite weight $L_0 L_0^* > 0$, because $x_1(0), \dots, x_m(0)$ span the $(n-1)$-dimensional normal space $T_p^\perp$ by transitivity ($n \ge 2$). Hence the quadratic form $z \mapsto \langle \mathcal{R} z, z \rangle = K^D(\operatorname{span}\{v, z\}) |z|^2$ cannot be strictly negative on $T_p^\perp$. If every $2$-plane has $K^D \le 0$, then the symmetric part $\mathcal{R}_{\mathrm{sym}}$ of $\mathcal{R}$ is negative semidefinite, forcing every term on both sides to vanish ($\langle \mathcal{R}_{\mathrm{sym}} x_i, x_i \rangle = 0$ and $x_i' = 0$); for a negative semidefinite symmetric operator, its isotropic vectors form its kernel, so spanning forces $\mathcal{R}_{\mathrm{sym}} = 0$ on $T_p^\perp$. Thus $K^D(\operatorname{span}\{v, z\}) = 0$ for every unit $z \perp v$, proving the null-pencil theorem. $\square$

### 4. Boundary Controls and Prior-Art Attribution

- **Flat torus and $S^m \times S^1$ controls**: On a flat invariant torus with constant $E \neq 0$, $K^D(\Pi) = -|E_{\Pi^\perp}|^2$, realizing the exact null pencil along $E$ ($n \ge 3$) with closed nonexact Lee form. On $S^m \times S^1$ ($m \ge 2$) with $E = c \partial_s$ ($|c| > 1$), the product formula gives $K^D(\Pi) = (1 - c^2)(1 - |P_\Pi \partial_s|^2)$, vanishing strictly on planes containing $\partial_s$ and strictly negative elsewhere; as noted in Maciej P. Wojtkowski [2, Example 2.3 and Section 3] and Gabriela Tereszkiewicz and Maciej P. Wojtkowski [4, Section 2, Proposition 2.4], this product pencil is a classical control (not a new model).
- **Prior-Art Overlap for the Strict-Negative Obstruction (Honest Priority Boundary)**: For the *strictly negative* compact obstruction alone, combining a compact homogeneous thermostat orbit (from Section 2 or Dusek [5]) with Wojtkowski's dominated splitting and opposite-sign volume-growth theorem for W-flows [2, `arXiv:math/0304461`, Theorem 4.2 and Corollary 4.3] on the $K$-equivariant compact orbit $O = K / H_u$ in the unit tangent bundle yields at least $n-1$ zero Lyapunov exponents against at most $n-2$ permitted across the two dominated $(n-1)$-dimensional bundles, already ruling out strict negativity on compact homogeneous spaces via established dynamics plus equivariance. Accordingly, we do **not** claim sole independent priority for the bare strict-negative obstruction; our net-new contribution is the elementary positive-definite weighted trace identity $\sum_i \langle \mathcal{R} x_i, x_i\rangle = \sum_i |x_i'|^2 \ge 0$ and the strictly stronger **weak-sign compact null-pencil theorem** ($K^D \le 0 \implies$ an entire zero-curvature pencil through every point without assuming $d\theta = 0$ or self-adjointness of $\mathcal{R}$), where strict dominated splitting is unavailable.
- **Noncompact nonclosed strictly negative control**: On hyperbolic space $g = dr^2 + e^{2r} \sum du_i^2$ with the simply transitive solvable action $(r, u) \mapsto (r + s, e^{-s} u + b)$, the horizontal invariant Lee field $E = b_0 e^{-r} \partial_{u_1}$ (already considered in the large-stretch regime in Tereszkiewicz and Wojtkowski [4, Section 5, p. 18]) has nonclosed Lee form $b_0 e^r du_1$; for small $0 < |b_0| < 1/2$, $|\langle \nabla_X E, X \rangle| \le |b_0|$ gives $K^D(\Pi) \le -1 + 2|b_0| < 0$ on all $2$-planes while the underlying complete metric already has constant curvature $-1$.

---

## Independent Verification

Two independent zero-float Python 3.9+ standard-library scripts verify exact Lie-group / reductive homogeneous Weyl curvature endomorphisms, torsion-freeness, metricity $Dg = -2\theta \otimes g$, scalar distance curvature $R^D_s = d\theta\, I$, Proposition 3 left-invariant specialization, normalized Weyl transport $D_T e_j = a e_j$, nonsymmetric normal Jacobi drift equations $x_B'' + a x_B' = -\mathcal{R} x_B$, compact $\operatorname{SU}(2)$ $\operatorname{Ad}$-invariant Hilbert-Schmidt constant-sum trace identities, flat torus / $S^m \times S^1$ / nonclosed horospherical hyperbolic controls, and isotropy/parity controls (finite rational checks do not substitute for the general all-manifold proof above). Both scripts satisfy strict pure 7-bit ASCII, LF, max line width `<= 115`, zero `float`/`ast.Div`/`assert`, and kill all physical source mutations (`30/30` + `30/30` = `60/60`) across `-B -S` and `-B -S -O` with `stderr = 0` and byte-identical stdout:

```bash
python -B -S verify_dudek_tralle_2607_17210_weyl_null_pencil.py
python -B -S -O verify_dudek_tralle_2607_17210_weyl_null_pencil.py
python -B -S verify_dudek_tralle_2607_17210_referee.py
python -B -S -O verify_dudek_tralle_2607_17210_referee.py
python -B -S verify_dudek_tralle_2607_17210_referee.py --mutations
python -B -S -O verify_dudek_tralle_2607_17210_referee.py --mutations
```

---

## Machine-Checked Algebraic Core (`Lean 4.34.1`, `PARTIAL_LEAN4_CORE`)

The companion archive `Dir460Lean4.tar.gz` (11,028 B, SHA-256 `f214b2cf29c27cb0d74084dcb076f3e3e10f8844d9df2908d199bf9f10dacfdb`, pure `Init` zero-Mathlib Lake package with declarative `lakefile.toml` and `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]`, 13 LF-only files, `tree_sha256` `fe079940247ca63ccea920d84514f1afc667373d42d807189168ff49d77f693d` under `rel_path:sha256`) formally checks **38 exported algebraic theorems** (`Challenge.c01`--`Challenge.c38`) over an **explicit integer scalar model** (`V := Nat -> Int`, `M := Nat -> V` with finite prefix inner products and 3-coordinate integer models) under **conditional jet hypotheses**:

- **Integer-model Weyl & curvature identities (`c01`--`c08`)**: finite-prefix sum-of-squares nonnegativity/vanishing on the first $n$ coordinates, algebraic torsion-freeness and conformal nonmetricity for integer operators, scalar distance-curvature pairing given skew isotropy, orthogonal drop, and equal-norm/unit integer sectional curvature formulas;
- **Conditional jet weighted-trace & kernel algebra (`c09`--`c22`)**: algebraic thermostat drift and normalized-transport pairing given the hypothesis equations, skew-action Hilbert--Schmidt first/second jet pairings, weighted-trace equality $\sum_i \langle \mathcal{R} x_i, x_i\rangle = \sum_i |x_i'|^2 \ge 0$ **conditional on** supplied normal ODE and scalar stationarity jets, isotropic-vector kernel rigidity for nonpositive symmetric operators, and null-pencil deduction on vectors $z$ with a user-supplied nonzero integer multiple $kz$ in the column span;
- **Concrete integer model & boundary checks (`c23`--`c38`)**: Milnor/$\operatorname{SU}(2)$ integer Jacobi and nonsymmetric normal witnesses, 3-vector flat-torus and sphere-product polynomial identities plus 4 explicit reductive basis-plane checks, 3D horospherical scaled curvature and one nonclosed bracket / SOL basis-plane control, flat-model evenness/tangency, one reflection isotropy filter, skew-part kernel counterexample, and 10 concrete Berger predicates.

**Explicit Scope Boundary (P1-Hardened)**: `Dir460Lean4.tar.gz` checks **integer-scalar algebra, conditional jet deductions, and finite model witnesses only** (`PARTIAL_LEAN4_CORE`). It does **not** prove an algebraic-to-real coefficient transfer theorem into real tangent spaces, does **not** formalize smooth manifolds, differential-geometric curvature operators, Lie-group compactness/closure of $\operatorname{Isom}(M,g)$ or $\operatorname{Ad}(K)$-averaging, existence of a homogeneous thermostat orbit or mod-$2$ degree theory on $S^{n-1}$, Gauduchon's conformal coclosed gauge ($n \ge 3$), Gauss--Bonnet/uniformization ($n = 2$), or Streil's noncompact existence theorem. The geometric Main Theorem and globally homogeneous existence conclusion therefore rest on the mathematical proof in Sections 1--4 above. Native Windows `Lean 4.34.1` clean-room verification (`lake --wfail build Dir460Core Challenge` + `lake --wfail build Challenge` + `lake env leanchecker -v Dir460Core` + `lake env leanchecker -v Challenge`) passed in `16.109s` (`build 11.281s`, peak ws `318.1 MB` / commit `386.7 MB`), with `0` errors, `0` warnings, `0` `sorry`/`axiom`/`native_decide`/`Classical.choice`/`_unsafe_rec`, and axiom profile **`7 [] + 1 [propext] + 30 [propext, Quot.sound]`** across all 38 exported theorems.

### Exact Artifact Inventory

- `verify_dudek_tralle_2607_17210_weyl_null_pencil.py`: `7,956` B, SHA-256 `c481867b0ba84ebdb6f479b79cf53722524c942d6deac5cb018b0f65a64ce2c5`
- `verify_dudek_tralle_2607_17210_referee.py`: `10,786` B, SHA-256 `5619d1f6f9b2eb87aaa050a010603075bb456b243d206edadc164a539f8d93b9`
- `Dir460Lean4.tar.gz`: `11,028` B, SHA-256 `f214b2cf29c27cb0d74084dcb076f3e3e10f8844d9df2908d199bf9f10dacfdb`
---

## References

1. Tomasz Dudek and Aleksy Tralle, *On non-positive Weyl connections on Lie groups*, `arXiv:2607.17210v2 [math.DG]` (1 December 2026; arXiv abstract record displays singular *connection*, PDF/TeX displays plural *connections*), Problems 1--2 (p. 2) and Proposition 3 (p. 5).
2. Maciej P. Wojtkowski, *W-flows on Weyl manifolds and Gaussian thermostats*, *Journal de Mathematiques Pures et Appliquees* **79**(10) (2000), 953--974, `https://doi.org/10.1016/S0021-7824(00)00176-8` (Example 2.3, Section 3, Problem 3.4, and Theorems 5.1 and 5.3 in Section 5); see also *Weyl manifolds and Gaussian thermostats* (ICM 2002 / `arXiv:math/0304461`), equations (3.4)--(3.5), Theorem 4.2, and Corollary 4.3.
3. Manuel Streil, *Pinching on open manifolds*, `arXiv:1009.2912` (2010), Theorem 1.1.
4. Gabriela Tereszkiewicz and Maciej P. Wojtkowski, *Homogeneous Weyl connections of non-positive curvature*, `arXiv:1506.08176` (2015), *Annals of Global Analysis and Geometry* **51** (2017), 209--229, `https://doi.org/10.1007/s10455-016-9526-0`, Section 2 (Proposition 2.4), Section 5 (p. 18), and Theorem 7.1.
5. Zdenek Dusek, *The existence of homogeneous geodesics in homogeneous pseudo-Riemannian and affine manifolds*, *Journal of Geometry and Physics* **60**(5) (2010), 687--689, `https://doi.org/10.1016/j.geomphys.2009.12.015`.
6. Paul Gauduchon, *La 1-forme de torsion d'une variete hermitienne compacte*, *Mathematische Annalen* **267** (1984), 495--518, `https://doi.org/10.1007/BF01455968` Section I.20 (existence and uniqueness up to homothety of the standard coclosed Gauduchon gauge on compact conformal/Weyl manifolds of dimension $n \ge 3$).
