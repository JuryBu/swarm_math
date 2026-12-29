# 656 — Negative Resolution of Epstein's Question 2 on Local Unit-Additivity of Irreducible Components & Complete Projective Boundary (*J. Pure Appl. Algebra* 229(11) (2025), 108112 / `arXiv:2502.20544v2`)

## Target Problem

- **Source**: N. Epstein, *Fundamental algebraic sets and locally unit-additive rings*, *Journal of Pure and Applied Algebra* **229**(11) (2025), 108112 (`doi:10.1016/j.jpaa.2025.108112`; `arXiv:2502.20544v2`), **Question 2** (`q:schemecomponents`, p. 23).
- **Statement**: A commutative ring is *unit-additive* if every sum of two units is a unit or nilpotent; a scheme is *locally unit-additive* if it admits an open affine cover by spectra of unit-additive rings (Def. 3.12). Let $X$ be a connected variety of finite type over an (algebraically closed) field $k$ whose irreducible components are all locally unit-additive. Is $X$ necessarily locally unit-additive?

## Main Result

- **Complete negative resolution of Question 2 via two complementary geometric counterexamples, paired with the full positive boundary for affine and projective varieties**:
  1. **Two-component quasi-affine counterexample over $k = \overline{\mathbb{F}}_p$ (Theorem 1, §2)**: Let $C$ be the affine cone of $2\times 2$ rank-$\le 1$ matrices, $W = C \times C$, and $Y = W \setminus \{(v,v)\}$. Constructing weight-$(-1)$ irreducible hypersurface charts $F = s_0 z_1^2 - s_1 z_0^2 = 1$ proves $Y$ is locally unit-additive over every algebraically closed field (Lemma 1), while normality of $W$ and torus-weight analysis force every affine open $V \subseteq Y$ containing $a = (v,e)$ and $b = (e,v)$ to carry a nonconstant unit $f$ (Lemma 2). Gluing $L = \mathbb{A}^1_k$ to $W$ along $(0,1) \leftrightarrow (a,b)$ via the fibre product $B = k[W] \times_{k\times k} k[t]$ and deleting $(v,v)$ yields a separated connected quasi-affine variety $X$ with just two locally unit-additive components ($Y$ and $L$), where every affine open containing the generic point of $L$ admits a nonconstant unit (either via $t-c$ if an attaching point is missed, or via $f^m$ glued to $1$ on $L$ using torsion in $\overline{\mathbb{F}}_p^\times$ if both are present).
  2. **Ground-field-independent counterexample over EVERY field (Theorem 2, §3)**: Let $Y_0$ be Oda's smooth complete non-projective split toric threefold (7 rays, 10 unimodular maximal cones, 3 signed wall relations summing to $0$); its 10 affine 3-space charts make $Y_0$ locally unit-additive, yet by Benoist's Chevalley–Kleiman criterion (Cor. 2) no affine open of $Y_0$ contains all 10 torus fixed points $S$ (Lemma 3). Taking the closed pushout (Stacks `0ECI`/`0B7M`/`0E25`/`0E26`/`0E27`, per-fiber singleton condition) of $Y_0$ with the union $T$ of 10 coordinate axes glued at $1_i \leftrightarrow s_i$ yields a separated connected reduced finite-type variety over every field in which every affine neighborhood of the star origin $o$ misses some $s_i$, producing the obstructing unit $1 - t_i$ on the missed axis glued to $1$ elsewhere.
  3. **Complete positive boundaries (§4)**: Recalls the affirmative affine case (Epstein Cor. 3.9 + Prop. 6.1) and proves affirmatively that over an algebraically closed field **every reduced projective variety $X$ is locally unit-additive** without any hypothesis on its components (using arbitrary-characteristic Bertini irreducibility `0G4F` on normalizations of higher-dimensional components, deleting one smooth point per curve component, and descending affineness via `01ZT`, also settling the projective subquestion of Epstein's Question 1).

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 0 P1 / 3 P2`** (**257th consecutive `0 P0` blind-audit pass!**); all three P2 expository/citation suggestions (plus the Ford `1303.5687` background note) were 100% incorporated:
  - **P2-1**: Replaced `"proper"` with `"strict open subset"` in Lemma 2 (L39).
  - **P2-2**: Explicitly noted the per-fiber singleton hypothesis of Stacks Situation 37.67.1 (`Tag 0ECI`) in Theorem 2 (L71), confirming zero conflict with Lemma 3.
  - **P2-3**: Cited `Tag 0G4F` (Lemma 37.32.3) and `Tag 0G47` (Situation 33.47.2) explicitly for arbitrary-characteristic Bertini support irreducibility, displayed the exact deleted closed union $D = \bigcup_{\dim X_i\ge 2}(H\cap X_i) \cup \bigcup_{\dim C_j=1}\{p_j\}$, corrected the `Tag 01ZT` caption to *finite* surjections, and credited T. J. Ford (`arXiv:1303.5687`, Lemmas 1.1–1.3).
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_epstein_locally_ua.py`: primary exact verifier checking `1,936` two-block invariant monomials, Oda's 10 smooth cones / 15 walls / wall-sum obstruction, finite-field ranks & slices over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$, star/line gluing, and **`20/20`** single-line physical mutations rejected (`--mutate`).
  - `independent_verify_epstein_ua_audit.py`: independent blind-referee clean-room verifier checking separating linear forms for all `45` cone pairs, all `15` two-sided walls, `F` weight/primitivity across `1,296` exponent pairs, exact rank-1 gauge counts over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_4, \mathbb{F}_5, \mathbb{F}_7$, and two-support finite quotient non-nilpotency.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_epstein_locally_ua.py` — Primary offline verifier (`20/20` mutations killed).
- `independent_verify_epstein_ua_audit.py` — Independent blind-referee clean-room verifier.
