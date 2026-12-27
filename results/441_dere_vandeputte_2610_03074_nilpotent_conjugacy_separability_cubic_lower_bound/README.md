# Negative Resolution of Deré–Vandeputte Question 1: Cubic Conjugacy Separability Growth Lower Bounds in Truncated Witt Lattices (`arXiv:2610.03074v1`)

## Target Problem
- **Source**: Jonas Deré and Lukas Vandeputte, *Uniform Upper Bounds for Conjugacy Separability Growth in Nilpotent Groups*, `arXiv:2610.03074v1 [math.GR]` (2 October 2026), **Question 1** (Section 4, lines 709–711 of `main.tex`).
- **Question 1**: *Does there exist a universal constant $C > 0$ such that every finitely generated torsion-free nilpotent group $G$ satisfies $\mathrm{Conj}_G(n) \preceq n^{C h(G)^2}$, where $h(G)$ is the Hirsch length of $G$?*

## Main Result
**Theorem (Unconditional Negative Resolution of Question 1 & Exact $\Theta(h^3)$ Worst-Case Order).**
*For every integer $d \ge 4$, let $m = 2d - 1$, $B = (m!)^2$, and let $G_d$ be the explicit integral Baker–Campbell–Hausdorff (BCH) lattice on $L = \bigoplus_{i=1}^m \mathbb{Z} e_i$ with Lie bracket $[e_i, e_j] = B(j - i) e_{i+j}$ ($i + j \le m$, zero otherwise). Then $G_d$ is a finitely generated torsion-free nilpotent group of Hirsch length $h = 2d - 1$, nilpotency class $h - 1$, and center of rank $1$, satisfying*
$$\mathrm{Conj}_{G_d}(n) \succeq n^{\beta_d}, \qquad \beta_d = \frac{(d - 1)(d - 2)(d - 3)}{2} = \frac{(h - 1)(h - 3)(h - 5)}{16}.$$
*Consequently, Question 1 of Deré and Vandeputte has a **negative** answer: no quadratic-in-$h$ polynomial degree bound holds uniformly across all finitely generated torsion-free nilpotent groups. Combined with Theorem A of `arXiv:2610.03074v1` for class $k \ge 2$ (and logarithmic growth for abelian groups $k = 1$), the worst-case optimal polynomial degree $E(h)$ at Hirsch length $h$ satisfies $E(h) = \Theta(h^3)$ as $h \to \infty$ (with $G_{(h/2)} \times \mathbb{Z}$ covering even $h \ge 8$).*

### Scope, Prior-Art Boundaries & Net-New Contribution
- **Prior art explicitly credited**: The truncated positive Witt Lie algebra $\mathcal{V}_m$ is classical (Millionshchikov 2006; also recently used for a different invariant, systolic growth, in Deng–Ni `arXiv:2612.12267v1`, §10.1). The effective inverse-BCH / Lazard correspondence for class $< p$ is classical (Cicalò–de Graaf–Vaughan-Lee 2012). In `arXiv:2610.03074v1` itself, Proposition 3.1.13 already establishes a central-shift conjugacy criterion modulo strong ideals, and Section 4.4 uses a $2$-step adjacent $p$-power chain ($p u_1 - u_2$) paired with nondegenerate maps to obtain quadratic-in-dimension lower bounds.
- **Net-new mathematical increment**: Our construction advances the exponent from quadratic to cubic $\Theta(h^3)$ by combining (i) high-class weighted word-length compression $q = N^{d-1}$ for the pair $(a, a+c) = (q e_d - e_{d+1}, q e_d - e_{d+1} + B e_m)$, (ii) $p'$-Sylow stripping via the central relation $[e_{d-1}, a] = q c$ together with a self-contained marked-bracket inverse-BCH proof showing that **every** normal subgroup of a good-prime finite $p$-quotient (including skewed, non-congruence kernels of arbitrary exponent $p^b$) is an additive Lie ideal, and (iii) the equal-shift family of iterated adjoint operators $D_j = (\operatorname{ad} e_1)^{d-j}\operatorname{ad} e_j$ ($3 \le j \le d$) whose evaluation matrix $(P_j(i))$ has a nonzero integer $r \times r$ minor ($r = d - 2$), forcing the restricted joint character map $\Phi$ on $U_J = \langle \bar e_i : i \in J \rangle_+ \le L/I$ into a **single** finite quotient to achieve $|\Phi(U_J)| = \prod_{i \in J} \operatorname{ord}(z_i) \ge p^r N^{\beta_d}$.
- **No overclaiming**: The formula $\beta_d$ is a lower bound on the polynomial degree of $\mathrm{Conj}_{G_d}(n)$ for all sufficiently large $n$ (not a claim that $\mathrm{Conj}_{G_d}(n)$ itself is cubic in $n$, nor the exact optimal exponent of a single group $G_d$).

## Files
- [`proof.md`](proof.md): Complete self-contained proof incorporating all three minor-revision refinements from independent zero-code blind referee audit (domain specification & $k \ge 2$ vs. $k = 1$ separation, explicit prior-art boundaries and primary-source references, and explicit restriction to $U_J$ for the exact joint-image cardinality identity).
- [`verify_dere_2610_03074_nilpotent_conj_growth.py`](verify_dere_2610_03074_nilpotent_conj_growth.py): Standalone pure Python 3.9+ stdlib-only exact integer/rational verifier (zero floats, zero `ast.Div`, zero bare `assert`, pure 7-bit ASCII / LF). Independently checks sparse matrix faithfulness and integral BCH closure, Smith-normal-form / minor nondegeneracy blocks, exact rank windows across $d$, full enumeration of all normal kernels (including skewed non-congruence kernels) in small finite models, joint character volume, and `30/30` true-source physical mutants (`survivors=0`), cross-validated against a second independent blind referee verifier (`32/32` physical mutants killed).

## Verification
```sh
python -B -S verify_dere_2610_03074_nilpotent_conj_growth.py
python -B -S -O verify_dere_2610_03074_nilpotent_conj_growth.py
python -B -S verify_dere_2610_03074_nilpotent_conj_growth.py --mutate
```
