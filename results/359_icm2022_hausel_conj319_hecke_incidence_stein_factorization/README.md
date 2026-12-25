# Scheme-Theoretic vs. Reduced Hecke Incidence Stein Factorizations for Hausel's ICM 2022 Conjecture 3.19(3)

## Target Problem, Four-Object Comparison, Attribution, and Scope

- **Target Problem**: **T. Hausel**, *Enhanced mirror symmetry for Langlands dual Hitchin systems* (ICM 2022 Lecture; *Proc. ICM 2022*, Vol. 3, p. 2246; `arXiv:2112.09455v2`), **§§3.3–3.4, Conjecture 3.19(3)** (with Defs. 3.7, 3.17, Thms. 3.12, 3.18, Rems. 3.14, 3.20). For a reductive group $G$ and a fixed point $E$ in the $G$-Higgs moduli space whose dual dominant weight $\mu$ yields a weight-multiplicity-free representation $V^\mu$ of $G^\vee$, Conjecture 3.19(3) links the restriction of the Hitchin map to the Białynicki–Birula (BB) saturated closure $\overline{\overline{W_E^+}}$ with the ordinary cohomology ring $H^*(\overline{\mathrm{Gr}^\mu}; \mathbb{C})$.
- **Four Distinct Algebro-Geometric Objects Separated**:

```text
  W_E^+ (open upward flow) ~~~> \overline{\overline{W_E^+}} (BB saturated closure; scheme structure NOT claimed here)
                                              ^
                                              |  (closed immersion on central fiber & neighborhood)
  X_red (reduced total space) ------------->  X  \subset  \overline{Gr^\mu} x B  (equation-cut Hecke incidence)
      |                                       |
      v  Stein                                v  Stein
   Spec S  <-------------------------------  Spec D   (finite over Hitchin / jet base B, origin 0 \in B)
```

| Object at $0 \in B$ | Minimal witness $\mathrm{GL}_2, 2\omega_1$ ($n=m=2$) | Family I: $\mathrm{GL}_n, m\omega_1$ ($n, m \ge 2$) | Family II: $\mathrm{Sp}_{2n}, \theta^\vee$ | Family III: $\mathrm{G}_2, \theta^\vee$ |
|---|---|---|---|---|
| **(1) Open upward flow local ring** (Rem. 3.14 (3.10)) | $\mathbb{C}[a_0, a_1]/(a_0^2, a_0 a_1)$ ($\infty$-dim) | Non-affine wobbly flow | Non-affine wobbly flow | Non-affine wobbly flow |
| **(2) Geometric central fiber** $(X_0)_{\mathrm{red}}$ | $\mathbb{P}^1$ ($\dim = 1$) | $\operatorname{Hilb}^m(\mathbb{C}[[z]][x]/(x^n))$, $\max\dim = m - \lceil m/n \rceil$ | Contains $\mathbb{P}^1$ ($\dim \ge 1$) | Contains $\mathbb{P}^1$ ($\dim \ge 1$) |
| **(3) Equation-cut Stein central fiber** $D_0 = \Gamma(X, \mathcal{O}_X)/\mathfrak{m}_0$ | $\mathbb{C}[U, W]/(U^3, UW, W^2)$ ($\dim 4 = 1+2+1$, **non-Gorenstein**, socle $\dim 2$) | $(\mathbb{C}[\mathbf{z}, \mathbf{x}]/(e_j(\mathbf{z}), x_i^n))^{S_m}$ ($\dim = n^m$) | Generic Stein rank $3n+1$; $\dim D_0 \ge 3n+1 > 2n+1$ (full $0$-param mult. open) | Generic Stein rank $9$; $\dim D_0 \ge 9 > 7$ (full $0$-param mult. open) |
| **(4) Reduced total-space Stein central fiber** $S_0 = \Gamma(X_{\mathrm{red}}, \mathcal{O})/\mathfrak{m}_0$ | $\mathbb{C}[U]/(U^3)$ ($\dim 3 \simeq H^{2*}(\overline{\mathrm{Gr}^{2\omega_1}})$) | $(\mathbb{C}[\mathbf{x}]/(x_i^n))^{S_m}$ ($\dim = \binom{n+m-1}{m} \simeq H^{2*}$) | $\mathbb{C}[U]/(U^{2n+1})$ ($\dim 2n+1 \simeq H^{2*}$) | $\mathbb{C}[U]/(U^7)$ ($\dim 7 \simeq H^{2*}$) |
| **Naive central reduction** $(D_0)_{\mathrm{red}}$ | $\mathbb{C}$ ($\dim 1 \neq S_0$) | $\mathbb{C}$ ($\dim 1$) | $\mathbb{C}$ ($\dim 1$) | $\mathbb{C}$ ($\dim 1$) |

- **Delimited Prior-Art Attribution**:
  - *Wobbly fibers & fat-line cells*: **Hausel–Hitchin** (*Invent. Math.* **228**, 2022, §8.2), **González** (`arXiv:2503.01289`, Thm. 5.9), and **Bejleri** (2023-09-13, Prop. 1.3; credited in **Huang–Jiang–Oblomkov** `arXiv:2610.34676`, §4).
  - *Representation-theoretic polynomials, centers, & type $A$ torus-fixed lengths*: **Hausel–Rychlewicz** (`arXiv:2212.11836`, Ex. 3.20, 4.6), **Hausel** (*PNAS* **121**, 2024, `arXiv:2311.02711`, Thms. 2.1, 3.1.2, (4.3), §4.2.1), **N. T. S. Ngô** (`big_operators_type_a.pdf`, Thms. 8.9, 8.11, Ex. 8.1–8.2), **Panyushev** (`arXiv:math/0112314`, pp. 17–18), and **Zhu** (`arXiv:0710.5247`, Thms. 0.2.2, 1.2.2).
  - *Minimal-orbit slice & Cartan intersection*: **Malkin–Ostrik–Vybornov** (`arXiv:math/0305095`, §2.3.3 Lemma) for $(L^{<0} G \cdot 0) \cap \overline{\mathrm{Gr}^{\check{\alpha}_{\max}}} \cong \overline{\mathcal{O}_{\min}}$, and **Shlykov** (`arXiv:1903.12205`, *Proc. AMS*, Thm. 2.2) for $\overline{\mathcal{O}_{\min}} \cap \mathfrak{t} = \operatorname{Spec} k[\mathfrak{t}]/\mathfrak{m}^2$ (length $1 + \operatorname{rk} G$, arbitrary simple Lie algebra).
  - *Contribution of this entry*: The full-family comparison of the two Hecke incidence pushforwards $\Gamma(X, \mathcal{O}_X)$ vs. $\Gamma(X_{\mathrm{red}}, \mathcal{O}_{X_{\mathrm{red}}})$ across Families I–III over the full jet / high-genus Hitchin base, establishing exact coinvariant-thickened vs. reduced Stein presentations, the non-Gorenstein witness $D_{2,2;0}$, the exact reduced two-branch gluing for $\mathrm{Sp}_{2n}$ and $\mathrm{G}_2$, and the Artin-test-ring bridge to Shlykov's Cartan intersection giving exact generic Stein rank obstructions $3n+1$ and $9$.
- **Honest Scope Boundaries**:
  - Does **not** identify the scheme structure of the BB saturated closure $\overline{\overline{W_E^+}}$ in Conjecture 3.19(3).
  - Does **not** claim that positive-dimensional central fibers refute the global-functions/mirror-algebra formulation of Conjecture 3.19(3) or parts (1)–(2).
  - Does **not** compute all higher-order multiplications at the **zero Hitchin parameter** for the unreduced Families II and III (establishes the exact generic vertex Cartan intersection and generic Stein rank lower bounds $3n+1$ and $9$ ruling out $2n+1$ and $7$).

## Main Result Summary

1. **Regular Stability and Closed Immersion (`proof.md`, §3)**:
   - For $2g - 2 > m$ (Family I; $\mathrm{SL}_n$ descent requiring $n \mid m$) and $g \ge 3$ (Families II/III), every central Hecke modification is regularly stable (verified both via vector slope bounds and directly on all maximal parabolic reductions).
   - Fixed determinant in arbitrary Artin families follows from $\operatorname{Fitt}_0(A[[z]]^m/(zI - Z)) = (z^m)$. Point separation and tangent-kernel vanishing (via $H^1_{\text{ét}}(\operatorname{Spec} A, \mathbb{G}_m) = H^1_{\text{ét}}(\operatorname{Spec} A, \mu_k) = 0$ on the central $Z$-gerbe $\operatorname{Isom}$ torsor over $A = \mathbb{C}[\epsilon]/(\epsilon^2)$) yield a proper, quasi-finite, unramified, radicial morphism—hence a **finite monomorphism**, which is a **closed immersion** (Stacks Project, Tag `06ND`, §41.7), extending to an open neighborhood $W \ni 0$ in $B$.

2. **Family I ($\mathrm{GL}_n, \mu = m\omega_1$) Full-Family Stein Factorizations (`proof.md`, §§4–5)**:
   - Over the universal $m$-jet base $B = \operatorname{Spec} R$ (and global Hitchin base for $2g - 2 > m$),
     $$D = \Gamma(X, \mathcal{O}_X) = \Bigl[R[\mathbf{z}, \mathbf{x}]/(e_j(\mathbf{z}),\, P(z_i, x_i))\Bigr]^{S_m}, \qquad S = \Gamma(X_{\mathrm{red}}, \mathcal{O}_{X_{\mathrm{red}}}) = \Bigl[R[\mathbf{x}]/(P(0, x_i))\Bigr]^{S_m},$$
     of constant ranks $n^m$ and $\binom{n+m-1}{m}$ respectively ($D_{\mathrm{red}} = S$).
   - The five-step codimension-$\ge 2$ Hilbert–Chow extension applies to **$n, m \ge 2$** (with dominance of every irreducible component $Z$ proved via finiteness of Hilbert–Chow over $U$); the boundary regimes **$m = 1$** (where the discriminant locus has codimension $1$ yet $X = X_{\mathrm{red}} = \operatorname{Spec} R[x]/(P(0, x))$ directly) and **$n = 1$** ($X = X_{\mathrm{red}} = B$) are proved separately and satisfy the same formula with $D = S$.
   - For $n = m = 2$, $D_{2,2;0} = \mathbb{C}[U, W]/(U^3, UW, W^2)$ has basis $\{1, U, U^2, W\}$ and $2$-dimensional socle $\langle U^2, W \rangle$ (non-Gorenstein), whereas $S_{2,2;0} = \mathbb{C}[U]/(U^3)$ has length $3$ and $(D_{2,2;0})_{\mathrm{red}} = \mathbb{C}$ has length $1$.
   - For traceless rank-$2$ ($P(0, x) = x^2 - d$), $S \cong R[u]/(\prod_{k=0}^m (u - (m-2k)a))$ ($a^2 = d$). Over the **unsplit base $d$**, distinct nonzero branches meet in $(d, u^2)$ (length $2$) and meet the zero branch in $(d, u)$ (length $1$); over the **split base $a$**, all distinct linear branches meet in $(a, u)$ (length $1$).

3. **Quasi-Minuscule Families II ($\mathrm{Sp}_{2n}, \theta^\vee$) and III ($\mathrm{G}_2, \theta^\vee$) (`proof.md`, §6)**:
   - For the reduced total space ($g \ge 3$), exact two-branch gluing gives $\Gamma(X_{\mathrm{red}}, \mathcal{O}_{X_{\mathrm{red}}}) = R[U]/(P_\mu(U)) \times_{R/(P_\mu(0))} R \cong R[U]/(U P_\mu(U))$ (with $P_\mu(U) = \prod_{i=1}^n (U^2 - t_i^2)$ for $C_n$ and $U^6 - 6a U^4 + 9a^2 U^2 - 2a^3 - b_6$ for $\mathrm{G}_2$), specializing at $0 \in B$ to $\mathbb{C}[U]/(U^{L+1}) \simeq H^{2*}(\overline{\mathrm{Gr}^{\theta^\vee}}; \mathbb{C})$ ($L = 2n, 6$).
   - For the equation-cut scheme $X$, reducing the generic vertex over arbitrary Artin test rings to $\overline{\mathcal{O}_{\min}} \cap \mathfrak{t} = \operatorname{Spec} k[\mathfrak{t}]/\mathfrak{m}^2$ (Malkin–Ostrik–Vybornov §2.3.3; Shlykov Thm. 2.2) yields generic vertex length $1 + r$ and exact generic Stein ranks $3n + 1$ ($\mathrm{Sp}_{2n}$) and $9$ ($\mathrm{G}_2$). By Nakayama's lemma, $\dim_{\mathbb{C}} D_0 \ge 3n + 1 > 2n + 1$ and $\ge 9 > 7$, obstructing the proposed lengths for the unreduced model.

## Files & Reproducible Verification

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained research monograph (Sections 1–8), four-object diagram and comparison table, full-family proofs including boundary cases, literature comparison table, and 18-entry primary bibliography |
| [`verify_hausel_conj319_stein_factorization.py`](verify_hausel_conj319_stein_factorization.py) | Standalone Python 3.9+ stdlib-only exact integer/`Fraction` algebraic verifier (pure 7-bit ASCII, pure LF, $\le 115$ cols, no shebang, zero floats, zero bare `assert`, zero `ast.Div`, zero `Path.write_text`) with 34 physical source-mutation tests |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_hausel_conj319_stein_factorization.py
PYTHONUTF8=0 python -B -S -O verify_hausel_conj319_stein_factorization.py
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13 and CPython 3.12, `PYTHONUTF8=0` and `PYTHONUTF8=1`)**:
- Source file `verify_hausel_conj319_stein_factorization.py`: `19,916` bytes, SHA-256 `75d4415526f5d3ee64a1b3d7d12ffd2fda9b138ffa1a83297a84951b551eea2c`.
- Across all $8$ interpreter/flag/encoding combinations (`-B -S` and `-B -S -O`, `PYTHONUTF8=0` and `1`, Python 3.9.13 and 3.12): exit code `0`, `0` bytes on `stderr`, `34/34` physical source mutants killed cleanly in both modes (`68` child process rejections with exit code `23` and exact `FAIL <tag>` diagnostics), and byte-identical `203`-byte ASCII/LF `stdout`:
  - `stdout` SHA-256: `268c4dbe26ffaac5341d374125736231c3a47378718477e82acb0d537fe8d39f`.
