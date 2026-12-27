# Negative Resolution of Liu–Xin Problem 5.4: Representation-Infinite Ordinary Endomorphism Algebras of Basic Gorenstein-Projective $\tau$-Tilting Modules over Representation-Finite String Algebras (`arXiv:2610.00937v1`)

## Target Problem
- **Source**: Yu-Zhe Liu and Zheng Xin, *Endomorphism algebras of Gorenstein-projective modules over string algebras*, `arXiv:2610.00937v1 [math.RT; math.RA]` (1 October 2026, PDF p. 34, `LX2026_StringGproj.tex` lines 2658–2661, `\label{prob:unrestricted}`).
- **Problem 5.4**: *Let $A$ be a representation-finite string algebra (without assuming the $G$-condition). Is the ordinary endomorphism algebra $\operatorname{End}_A(T)$ representation-finite for every basic Gorenstein-projective support $\tau$-tilting $A$-module $T$?*

## Main Result
**Theorem (Unconditional Characteristic-Free Negative Resolution via Two Infinite Families).**
*Over any algebraically closed field $k$ of arbitrary characteristic, each of the following self-injective cyclic Nakayama string algebras $\Lambda(n,L) = kC_n/J^L$ (which are representation-finite and violate the $G$-condition) admits a basic, full-support ($Q = 0$), Gorenstein-projective $\tau$-tilting right module $T$ whose ordinary endomorphism algebra $B = \operatorname{End}_A(T)$ is representation-infinite:*
1. *$\Lambda(n,7)$ for every $n \ge 10$ (at $n = 10$: $\dim_k A = 70$, $\dim_k B = 34$, containing a 5-summand corner $E = eBe$ isomorphic to the 9-dimensional hereditary four-subspace path algebra of type $\widetilde{D}_4$, yielding a 1-parameter infinite family of bricks).*
2. *$\Lambda(6, 6q+3)$ for every $q \ge 2$ (at $q = 2$: $\dim_k A = 90$, $\dim_k B = 19$ with explicit quiver and relations; a 4-summand corner $E = eBe$ of dimension $q+8$ admits an 8-dimensional quotient $D = E/(a, x^2)$ with one square-zero loop $x$ and three incoming arrows $b_1, b_2, b_3$, where $\operatorname{im}(x)$ supplies the fourth distinguished line on $k^3$, yielding an infinite family of pairwise nonisomorphic indecomposables with local endomorphism rings).*

*In both families, full faithfulness of corner induction $Be \otimes_{eBe} -$ (without requiring flatness or exactness) and $k$-duality transfer the infinite indecomposable families to the full ordinary endomorphism algebra $B$. No minimality among all string algebras is claimed (an immediate specialization of Adachi–Iyama–Reiten [3, Example 6.1] rules out $n = 1$, leaving the minimum number of simples in $[2,6]$).*

### Scope, Prior-Art Boundaries & Net-New Contribution
- **Prior art explicitly credited**:
  - Under the $G$-condition, Liu–Xin [1, Theorem 5.3] proved the positive equivalence. Outside the $G$-condition, Liu–Xin [1, Example 6.3] already used self-injective cyclic Nakayama algebras, complementary perfect paths, a full GP $\tau$-tilting module, and a mixed-length binomial relation in ordinary $\operatorname{End}_A(T)$ to establish nonmonomiality (leaving representation type open).
  - Liu–Zhang [4, Remark 4.4] gave representation-infinite Cohen–Macaulay Auslander algebras $A^{\mathrm{CMA}}$ for representation-finite string algebras, but the additive generator $G_A$ is not support $\tau$-tilting.
  - The classical one-parameter four-line family over the four-subspace quiver originates in Bernstein–Gel'fand–Ponomarev [6, p. 18].
  - The $n \ge 2$ lower bound for basic local algebras follows directly from Adachi–Iyama–Reiten [3, Example 6.1].
- **Net-new mathematical increments**: Constructing explicit $\tau$-compatible nested short-interval + projective completions inside $\Lambda(n,7)$ ($n \ge 10$) and $\Lambda(6,6q+3)$ ($q \ge 2$) whose **ordinary** endomorphism corners $eBe$ realize the hereditary four-subspace quiver and the 8-dimensional loop-supplied four-line quotient ($q \ge 2$ critical so killing $a$ does not kill $x$ via $b_3 a = x^q$), settling Liu–Xin Problem 5.4 negatively in all characteristics.

## Files
- [`proof.md`](proof.md): Complete self-contained English proof incorporating all four minor-revision refinements from independent zero-code blind referee audit (`P0=0, P1=0, P2=4`: crediting Bernstein–Gel'fand–Ponomarev [6] for the classical four-line family and moving Liu–Xin Example 6.3 into the main discussion, attributing the local $n \ge 2$ lower bound to Adachi–Iyama–Reiten [3, Example 6.1], clarifying handedness/editions including [3, Prop. 2.4(b)] over $A^{\mathrm{op}}$, [2, Prop. 2.2] vs. [2, Lem. 2.4], journal editions/DOIs of [2–5], and clarifying zero-shift arrows $a,d,h$ and non-minimality of the generating relation $xxx=(ahg)x=ah(gx)=0$ in §4).
- [`verify_liu_xin_2610_00937_gp_tau_tilting_end.py`](verify_liu_xin_2610_00937_gp_tau_tilting_end.py): Standalone pure Python 3.9+ standard-library exact verifier (zero floats, zero `ast.Div`, zero bare `assert`, pure 7-bit ASCII / LF). Independently checks Hom dimensions via both shift counting and arrow-intertwining linear systems, $\tau$-rigidity via AR translates and minimal projective presentation surjectivity, radical/radical-square presentations, parameter-module Hom spaces, `45` finite-window star searches, and `38/38` true-source physical semantic mutants (`survivors=0`), cross-validated against a second independent blind referee verifier over $\mathbb{Q}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_4$ (`35/35` physical mutants killed).

## Verification
```sh
python -B -S verify_liu_xin_2610_00937_gp_tau_tilting_end.py
python -B -S -O verify_liu_xin_2610_00937_gp_tau_tilting_end.py
python -B -S verify_liu_xin_2610_00937_gp_tau_tilting_end.py --mutate
```
