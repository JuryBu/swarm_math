# Conjecture 1.3 (`C1`) of Dimca–Sticlaru (`arXiv:2602.09966v5`): The Fourth Jacobian Exponent of a Non-Free Reduced Surface in $\mathbb{P}^3$

## Result Summary

This directory contains a complete, self-contained proof of **Conjecture 1.3** (TeX label `C1`) of Alexandru Dimca and Gabriel Sticlaru, *Graded Betti numbers of the Jacobian algebra of surfaces in $\mathbb{P}^3$* (`arXiv:2602.09966v5`, *Int. J. Math.* DOI `10.1142/S0129167X2650076X`), together with its arbitrary-dimension / arbitrary-row-length generalization and explicit sharpness families:

- **General Primitive-Row Dichotomy (Theorem):** Let $S = k[x_0, \dots, x_N]$ and let $g = (g_1, \dots, g_m)$ ($m \ge 2$) be any primitive nonzero row of homogeneous forms of equal degree $D$ (zero entries permitted). Letting $b = \sum_{q=0}^D \dim_k(Z/\mathfrak{m}Z)_q$ count the minimal homogeneous syzygies of $Z = \ker g$ of degree at most $D$, we prove **$b \ge m - 1$**, with **equality $b = m - 1$ if and only if $Z$ is a free $S$-module** (and in that case the $m-1$ low-degree generators form a free basis of $Z$). The key mechanism is the universal Koszul annihilation identity $g_i a = \sum_j a_j k_{ij} \in F = S Z_{\le D}$ for all $a \in Z$, which clears all denominators in a putative basis of $F$ simultaneously by primitivity of $g$ in the UFD $S$.
- **Resolution of Conjecture 1.3 and Higher-Dimensional Corollary:** Over any field of characteristic zero, the gradient of any reduced homogeneous polynomial $f \in k[x_0, \dots, x_n]$ of degree $d \ge 2$ is primitive by Euler's identity. Hence every non-free reduced hypersurface $X \subset \mathbb{P}^n$ satisfies **$d_{n+1} \le d - 1$**; in particular, every non-free reduced surface $X \subset \mathbb{P}^3_{\mathbb{C}}$ satisfies **$d_1 \le d_2 \le d_3 \le d_4 \le d - 1$**.
- **Sharpness & Unbounded Fifth Exponent:** The smooth Fermat surface attains $d_4 = d - 1$ with six degree-$(d-1)$ generators. Conversely, the cone in $\mathbb{P}^3$ over the one-nodal plane curve $x^d + y^d + x y z^{d-2} = 0$ ($d \ge 4$) has complete minimal generator-degree sequence $(0, d-1, d-1, d-1, 2d-4)$ (proved in all degrees via the exact colon ideal $(A, B) : C = (A, B, H)$), proving that $d_5$ cannot be bounded by $d - 1$ even at $d = 4$ (where the sequence is $(0,3,3,3,4)$). Complete closed-form exponent multisets are also proved for transverse Fermat plane unions and disjoint-support monomial-derivative surfaces.

**Attribution:** For plane curves ($m = 3$), $d_3 \le d - 1$ is Dimca--Sticlaru (*Geom. Dedicata* **207**, 2020, Theorem 2.4, crediting Philippe Ellia; one-nodal curve sequence in Remark 2.5); for three equal-degree generators of height-two non-perfect ideals in $\ge 3$ variables, $\delta_3 \le D$ was proved by Burity--Fiel--Ramos--Simis (`arXiv:2603.19175`, Theorem 2.2; see also Jardim--Monteiro--Nasrollah Nejad--Ramos `arXiv:2609.12253`). For surfaces and $\mathbb{P}^n$, Dimca--Sticlaru (`2602.09966v5`, Prop. 4.11 & Rem. 4.12) established the first $n$ exponents $d_1 \le \cdots \le d_n \le d - 1$. The contribution here is extending the dichotomy to **arbitrary row length $m \ge 2$** (and hence $d_{n+1} \le d - 1$ for all non-free reduced hypersurfaces in $\mathbb{P}^n$, settling Conjecture 1.3) via global saturation of $F = S Z_{\le D}$ without degree-sum or tameness hypotheses.

## Contents

- [`proof.md`](proof.md): Self-contained algebraic proof covering arbitrary primitive rows, boundary cases, Conjecture 1.3, exact nodal-cone colon ideal, transverse plane union, disjoint-support monomial family, and complete attributions.
- [`verify_dimca_jacobian_betti.py`](verify_dimca_jacobian_betti.py): Primary zero-dependency pure Python 3.9 exact verifier (`157` disjoint-support monomial surfaces across $d=4,5,6$, `3` nodal cones, transverse Fermat plane unions, nearly free sextic control, and `47` single-line mathematical mutation tests).
- [`verify_dimca_jacobian_referee.py`](verify_dimca_jacobian_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (exact integer column elimination with syzygy tracking, nodal cones $d=4,5$ and colon ideals through degree $2D+1$, transverse planes $d=2,3,4,5$, `72` monomial-block multidegree LCM tests, `7` boundary-row tests including zero entries / $D=0$ / non-primitive gcd division, and `38` single-line mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_dimca_jacobian_betti.py
python -B -S -O verify_dimca_jacobian_betti.py

python -B -S verify_dimca_jacobian_referee.py
python -B -S -O verify_dimca_jacobian_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_dimca_jacobian_betti.py` | `655ff5304734628b9043ad3ff57d13325d5122035e8ede160ddd89f592b72703` | `2966b32e8d2fcc50` | `47/47` |
| `verify_dimca_jacobian_referee.py` | `21868c38a603434d278d6f86e13d6e169ff200b42f7afe285cd4c746d93350b2` | `5213fb69b526ccbe` | `38/38` |

Total single-line physical mutations killed across both independent verifiers: **`85/85`**.
