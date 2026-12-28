# Conjecture 12.6 of Cueto–Len–Markwig–Ren (`arXiv:2512.24277v2`): Arithmetic Descent and `{0, 8}` Dichotomy for Tropical Tritangent Classes over Henselian Valued Fields

## Result Summary

This directory contains a complete proof of **Conjecture 12.6** of María Angélica Cueto, Yoav Len, Hannah Markwig, and Yue Ren, *Tropical methods for building real space sextics with totally real tritangent planes* (`arXiv:2512.24277v2`, Section 12, PDF p. 71; numbered 12.5 in the experimental HTML):

- **Classwise `{0, 8}` Dichotomy & Common Elementary Multiquadratic Field (Theorem 1):** Let $K$ be a Henselian valued field of residue characteristic $\neq 2, 3$ with a nontrivial $2$-divisible real-valued valuation admitting a section, and let $C \subset \mathbb{P}^1_K \times \mathbb{P}^1_K$ be a smooth $(3,3)$-curve on the split smooth quadric with smooth full-genus-$4$ tropicalization $\Gamma = \operatorname{Trop}(C)$. Every tropical tritangent class of $\Gamma$ lifts to either **$0$ or $8$** $K$-rational tritangent planes. Moreover, inside $K^{\mathrm{sep}}$, all eight geometric planes in a given class share the exact same minimal field of definition $E_L/K$, which is an elementary abelian $2$-extension of rank at most $3$ (degree dividing $8$).
- **Symplectic Lagrangian Duality Mechanism (Section 2):** Every element of $V = J_C[2](\overline{K}) \cong \mathbb{F}_2^8$ is a difference of two odd theta characteristics (Lemma 2). Henselian uniqueness of valuation extensions preserves normalized Segre plane valuations under $\operatorname{Gal}(K^{\mathrm{sep}}/K)$, fixing tropical tritangent classes and forcing $\operatorname{Gal}(K^{\mathrm{sep}}/K)$ to act trivially on the tropical Jacobian quotient $V / W \cong J_\Gamma[2]$. Since $W = \ker(s)$ is Lagrangian for the Weil pairing, symplectic orthogonality forces $\operatorname{Gal}(K^{\mathrm{sep}}/K)$ to fix $W$ **pointwise**, turning the action on the $8$ odd elements $L + H_L$ of any effective fiber into a single translation homomorphism $\chi_L : G_K \to H_L \cong \mathbb{F}_2^3$. Étale descent in characteristic $\neq 2$ yields the common minimal field of definition without perfection or period-lattice-splitting hypotheses.
- **Explicit Same-Sign Arithmetic Transition (`120 -> 64` vs. `120 -> 120`, Section 3):** Extending the four-positive-coefficient honeycomb sign pattern of Cueto–Len–Markwig–Ren (Example 11.2, Figure 21), we construct explicit integral one-parameter $(3,3)$-curves $f_1, f_2$ over $k\{\!\{t\}\!\}$ ($k \in \{\mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7\}$) with unit multivariate Hensel determinants ($8, 16, 32$) across nine distinct classes ($72$ explicit lifts): multiplying a single coefficient by the positive non-square unit $\delta = 2$ preserves all real signs yet shifts the global $K$-rational plane count from `120` to `64` over $\mathbb{Q}$ and $\mathbb{F}_5$ while keeping `120` over $\mathbb{F}_7$.

**Scope & Attribution:** The geometric fiber bijection and Lagrangian kernel $W$ are due to Jensen–Len (`arXiv:1606.02282`, Thm. 3.1, Prop. 4.3, Thm. 4.5), Harris–Len (`arXiv:1701.02353`, Thms. 2.2, 5.2), and Cueto–Len–Markwig–Ren (`arXiv:2512.24277v2`, Thm. 2.6); the genus-$3$ bitangent analogue is due to Markwig–Payne–Shaw (`arXiv:2207.01305`, Thm. 3.14); the real-closed and comparable finite-residue cases are due to Cueto–Len–Markwig–Ren (Cor. 12.12), who also introduced the four-positive-coefficient honeycomb sign pattern and real `72 > 64 => 120` / `64` examples (Examples 11.1–11.2, Fig. 21). The theorem governs plane rationality on the split smooth quadric (not total rationality of individual contact points, cf. Cor. 12.3, and not singular quadric cones or nonsplit quadrics). The contribution here is the general Henselian classwise arithmetic descent theorem (Theorem 1) across arbitrary residue fields of characteristic $\neq 2, 3$ and the explicit integer-height, unit-determinant, same-sign arithmetic `120 -> 64` / `120 -> 120` family.

## Contents

- [`proof.md`](proof.md): Self-contained proof of Lemma 2, Theorem 1, scope/attribution clarifications, and the explicit $72$-witness / global `120 -> 64` family over $\mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7$.
- [`verify_cueto_tritangent_lift.py`](verify_cueto_tritangent_lift.py): Primary zero-dependency pure Python 3.9 exact verifier (symplectic $\mathbb{F}_2^8$ Arf/Lagrangian/shear checks, full $18$-triangle lower convex hull verification, $9$-row $72$-lift exact Wronskian/Jacobian/Hensel certification for $\delta = 1, 2$ over $\mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7$, global `120 -> 64` vs `120 -> 120` counts, and `30/30` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_cueto_tritangent.py`](verify_blind_referee_cueto_tritangent.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (all `2,295` Lagrangian subspaces of $\mathbb{F}_2^8$, `20,160` Levi blocks, `1,024` symmetric shears census, all `16` subgroup images per effective fiber and `1,344` elements of $\mathrm{AGL}(3,2)$ boundary controls, independent scratch reconstruction of all `27` contact charts, radicands, determinants `8/16/32`, and `44/44` physical mutation kills via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_cueto_tritangent_lift.py
python -B -S -O verify_cueto_tritangent_lift.py
python -B -S verify_cueto_tritangent_lift.py --mutate
python -B -S -O verify_cueto_tritangent_lift.py --mutate

python -B -S verify_blind_referee_cueto_tritangent.py
python -B -S -O verify_blind_referee_cueto_tritangent.py
python -B -S verify_blind_referee_cueto_tritangent.py --mutate
python -B -S -O verify_blind_referee_cueto_tritangent.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_cueto_tritangent_lift.py` | `1a1f22ee29c18a2401e76f85865a35c227b525dda25f09357b127b3eaba238f9` | `9dd89992b2e2d906` (`--mutate`: `c621d08d3eaa4388`) | `30/30` |
| `verify_blind_referee_cueto_tritangent.py` | `aa0aaa4e2d0becae9f190753a9cae76a993753e8edbea4be556179a755d93468` | `fbd296757e0435d7` (`--mutate`: `cf8e3fdaaa916b93`) | `44/44` |

Total single-line physical mutations killed across both independent verifiers: **`74/74`**.
