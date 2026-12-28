# Questions 4.5 & 4.12 and Counterexamples to Lemma 4.4, Proposition 4.8, and Corollary 4.11 of Caprace–Janssens–Thilmany (`arXiv:2601.15266v2`)

## Result Summary

This directory contains a complete resolution of **Questions 4.5 & 4.12** over arbitrary nonmodular ground fields together with explicit refutations of three printed assertions (**Lemma 4.4 second sentence**, **Proposition 4.8 (ii)$\Rightarrow$(i)**, and **Corollary 4.11**) in Pierre-Emmanuel Caprace, Geoffrey Janssens, and François Thilmany, *Center-preserving irreducible representations of finite groups* (`arXiv:2601.15266v2`):

- **Nonmodular Regular-Module Mass Formula & Split Common Kernel (Questions 4.5 & 4.12):** Over any field $F$ with $|G| \in F^\times$ and any multiplier $c \in H^2(G, F^\times)$, the normal-lattice Möbius recursion
  $$
  D_c(N) = [G : N]\, |\operatorname{Hom}(N/[G, N], F^\times)| \mathbf{1}_{c \in I_N} - \sum_{L \supsetneq N} D_c(L)
  $$
  computes the exact $F$-dimension sum of simple two-sided components of $F^z[G]$ with projective kernel $N$, without computing any irreducible representations or assuming $F$ is algebraically closed or split. The exact common kernel is $K_c = \{x \in Z_c : X^{\operatorname{ord}(x)} - u_x^{\operatorname{ord}(x)} \text{ splits linearly over } F\}$. This refutes **v2 Lemma 4.4 (second sentence)**: for $F = \mathbb{Q}, G = C_3, c = 1$, $\mu_{\mathbb{Q}} = \{\pm 1\}$ is $3$-divisible (and cubing is even surjective on $\mathbb{R}^\times$), yet $K_1 = 1 \ne C_3 = Z_1$ since $\mathbb{Q}[C_3] \cong \mathbb{Q} \oplus \mathbb{Q}(\zeta_3)$. For the relative lifting question over possibly infinite $H^2(G, F^\times)$, slicing by the finite subgroup family $\{I_N, J_h\}$ and applying B. H. Neumann's finite coset-cover principle yields an exact finite-quotient criterion in $D/D_0$.
- **Order-32 / Cover-64 Complex Counterexample Refuting v2 Proposition 4.8 (ii)$\Rightarrow$(i) & Corollary 4.11:** For $E_0 = D_8 \times D_8$, $T = \langle (z, z) \rangle \le E_0'$, $G = E_0/T$ (order 32), and $c$ induced by the nontrivial character of $T$, the unique center-preserving irreducible $\pi \otimes \pi$ of $E_0$ lies in the $+1$ sector (and cannot be repaired by any linear twist since $T \le E_0'$), whereas all eight irreducibles in the prescribed $-1$ sector have projective kernel of order $8 \ne 2 = |Z_c|$, refuting **Proposition 4.8 (ii)$\Rightarrow$(i)**. On the order-16 subgroup $H = (D_8 \times C_4)/T$, the finite double cover is nonsplit in $H^2(H, \{\pm 1\})$ while its pushout $c|_H$ vanishes already in $H^2(H, \mu_{\mathbb{C}})$, and $H$ admits a faithful irreducible linear representation $(x, r^j) \mapsto \mathrm{i}^j \pi(x)$, yet no $-1$-sector irreducible of $G$ satisfies $P(V) \cap H \le Z_c$, refuting **Corollary 4.11** (while the trivial lift $c' = 1$ succeeds via $\pi \otimes \pi$). Order 64 is proved minimal among complex class-$\le 2$ $2$-group central double covers with this defect.
- **Odd Generalized Dihedral Relative Defect:** For $G = A_0 \rtimes C_2$ ($|A_0|$ odd, inversion action), every $d \in H^2(A_0, \mathbb{C}^\times)$ has a unique lift $c$, the attainable subgroups $P(V) \cap A_0$ are precisely $\{\ker \theta : \theta \in \widehat{R}\}$ where $R = \operatorname{rad}(\beta)$, and the sharp minimum defect is $|R| / \exp R$ (yielding an order-18 all-lifts-fail example at $A_0 = C_3^2, d = 1$).

**Attribution:** Qualitative complex existence reduces via quotienting to Bekka–de la Harpe (`arXiv:1009.4379`, Thm. 4); the complex degree-one inflation test is Higgs (*J. Austral. Math. Soc.* **46** (1989), Prop. 1.5); the finite-coset-cover principle is B. H. Neumann (*Publ. Math. Debrecen* **3** (1954)); complex extraspecial/diagonal representation data appear in Opolka (*Glasgow Math. J.* **19** (1978), Lem. 1.1–1.2, Thm. 2.1), Kaur–Kulshrestha (`arXiv:1510.06583`, Prop. 3.5), Caprace–Janssens–Thilmany (`2601.15266v2`, Ex. 3.10–3.11), and Hatui–Nayak (`arXiv:2605.27280`, Thm. 3.1). The contribution here is the nonmodular ground-field mass formula and split-polynomial common kernel, the general infinite-cohomology relative coset criterion, the prescribed-weight refutations of v2 Lemma 4.4 / Proposition 4.8 / Corollary 4.11 with cover-order minimality, and the exact odd generalized-dihedral relative defect formula.

## Contents

- [`proof.md`](proof.md): Self-contained proofs of the mass formula, split common kernel, Lemma 4.4 / Proposition 4.8 / Corollary 4.11 counterexamples, infinite-cohomology relative coset criterion, order-64 minimality, and odd generalized-dihedral relative defect.
- [`verify_caprace_proj_irrep.py`](verify_caprace_proj_irrep.py): Primary zero-dependency pure Python 3.9 exact verifier (two independent paths on $D_8^2 / T$: all `25` tensor rows vs all `68` normal subgroups Möbius inversion, order-16 subgroup splitting and relative kernels, all `27` alternating forms on $C_3^3$, and `37/37` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_caprace_proj_irrep.py`](verify_blind_referee_caprace_proj_irrep.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (full multiplication-table construction of $D_8 \times D_8$, orthogonality of all `25` rows, all `68` normal subgroups via conjugacy joins, explicit $\mu_4$-coboundary on all $16 \times 16$ pairs of $H$ and verification that all `8` $C_2$-homomorphisms kill $(z, z)$, rational ground-field tests on $C_3, Q_8, D_8$, explicit induced monomial matrix representations across all `3 + 27 + 5 = 35` alternating forms on $C_3^2, C_3^3, C_5^2$, and `30/30` single-line physical mathematical mutation kills across both modes = `60` child refusals via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_caprace_proj_irrep.py
python -B -S -O verify_caprace_proj_irrep.py
python -B -S verify_caprace_proj_irrep.py --mutate
python -B -S -O verify_caprace_proj_irrep.py --mutate

python -B -S verify_blind_referee_caprace_proj_irrep.py
python -B -S -O verify_blind_referee_caprace_proj_irrep.py
python -B -S verify_blind_referee_caprace_proj_irrep.py --mutate
python -B -S -O verify_blind_referee_caprace_proj_irrep.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_caprace_proj_irrep.py` | `5c32c4f67c6b640d0e8f04c10135ea7e60d7f5707886232dc66741db4f3daba1` | `eb3240f3dd483e1f` (`--mutate`: `c1d81bbe2abb10eb`) | `37/37` |
| `verify_blind_referee_caprace_proj_irrep.py` | `4970be1d800b6c2dd6b4d373faa06dd4dd1a3254b1816bfcd4578e54edf0be39` | `976d455c3e067c57` (`--mutate`: `21b9b211a6796dc0`) | `30/30` |

Total single-line physical mutations killed across both independent verifiers: **`67/67`**.
