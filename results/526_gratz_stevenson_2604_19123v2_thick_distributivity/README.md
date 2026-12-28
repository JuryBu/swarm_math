# A Centralizer Obstruction to Distributivity in Stable Module Categories and Retraction Obstructions for Artin Gorenstein Algebras

## Target Problem

- **Source**: S. Gratz and G. Stevenson, *Ore's Theorem for Thick Subcategories*, [arXiv:2604.19123v2](https://arxiv.org/abs/2604.19123v2) (2026), §8 Questions 8.1, 8.4, and 8.5:
  1. (**Questions 8.1 & 8.5**): For a finite group $G$ over an algebraically closed field $k$ of characteristic $p > 0$, when is the lattice of ordinary thick subcategories $\mathrm{Thick}(\mathrm{st}(kG))$ (and in particular the principal block $\mathrm{Thick}(\mathrm{st}(B_0(G)))$) distributive?
  2. (**Question 8.4**): For which rings does distributivity of $\mathrm{Thick}(\mathrm{perf}(A))$ imply distributivity of $\mathrm{Thick}(D^b(A))$, and how far does the obstruction extend into commutative Artin local Gorenstein rings?

## Result Summary

We establish the **exact principal-block distributivity criterion**, **complete symmetric and alternating group ranges**, **tame and wild block contrasts**, and **retraction obstructions excluding an infinite Gorenstein family** (`proof.md`):

- **Principal-Block Distributivity Criterion (Theorem 1, §§1--4)**: Over an algebraically closed field $k$ of characteristic $p > 0$, $\mathrm{Thick}(\mathrm{st}(B_0(G)))$ is distributive **if and only if** every element $z \in G$ of order $p$ has $p$-nilpotent centralizer $C_G(z)$.
  - Sufficiency follows directly from the Benson--Carlson--Rickard ordinary thick subcategory classification ([BCR, Prop. 4.1, Cor. 5.6]) in the specialization-closed point-subset parametrization of $\operatorname{Proj} H^*(G,k)$.
  - Necessity (the new direction) builds a genuine five-element diamond sublattice $M_3$ inside $\langle k[G/Z]\rangle \cap \mathrm{st}(B_0(G))$ via a twisted 2-periodic complete resolution of $K$-projective covers over $N_G(Z)$, a folded orbit-matrix morphism $f_*: F_D \to F_E$ accommodating unequal $\chi$-orbit lengths, and fully faithful induction into $B_0(G)$ (explicitly crediting Benson *NYJM* 1 Thm. 4.2 and BCR §6 Ex. 3 for the stronger line-supported equivalence and providing a self-contained elementary generator-level Mackey proof).
  - A central-element variant without transport proves that whenever $Z \le Z(G)$ has order $p$, *every* block $B$ with at least two simples has nondistributive $\mathrm{Thick}(\mathrm{st}(B))$.
- **Complete Symmetric & Alternating Group Ranges and Block Families (Corollary 4, §5)**:
  - For the **whole** stable module category $\mathrm{st}(kG)$, $\mathrm{Thick}(\mathrm{st}(kS_n))$ is distributive iff $n \le 5$ ($p=2$) or $n < 2p$ ($p$ odd), and $\mathrm{Thick}(\mathrm{st}(kA_n))$ is distributive iff $n \le 7$ ($p=2,3$) or $n < 2p$ ($p \ge 5$). For the exceptional cases $A_6, A_7$ at $p=3$, the Brauer map at $P = C_3^2$ forces a unique full-defect block (the principal block; explicit central idempotents show exactly one nonprincipal 3-block, of defect-group order $1$ in $A_6$ and $3$ in $A_7$).
  - Every dihedral-defect block in characteristic $2$ (principal or not) has distributive stable thick lattice via Erdmann/CEKL/Macgregor Thm. 2.1, whereas every three-simple generalized-quaternion-defect block has nondistributive stable thick lattice via Macgregor Cor. 2.4 (`arXiv:2106.13056` Cor. 2.2).
  - Explicit wild-block pairs share identical abstract defect group $D = C_2^4$, inertial quotient $E = C_3$, and simple count $\ell = 3$ while having opposite distributivity outcomes (demonstrating that abstract $(D,E,\ell)$ without the action does not determine distributivity).
- **Retraction Descent and Artin Gorenstein Obstruction (Proposition 5 & Corollary 6, §6)**:
  - Distributivity descends along exact retractions $HF \simeq 1$ without requiring meet preservation.
  - Every commutative Artin local Gorenstein $k$-algebra $A$ with $\mathfrak{m}^3 = 0$, $\dim \mathfrak{m}^2 = 1$, and $\dim \mathfrak{m}/\mathfrak{m}^2 = e \ge 4$ retracts onto $k[x,y]/(x,y)^2$ via a totally isotropic 2-plane for the nondegenerate socle pairing (characteristic-free, including characteristic $2$), hence has two-element $\mathrm{Thick}(\mathrm{perf}(A))$ but nondistributive $\mathrm{Thick}(D^b(A))$.
- **Explicit Scope Honesty (§7)**: General nonprincipal blocks (including arbitrary semidihedral blocks), $e=3$ nondegenerate Gorenstein rings, general noncommutative local perfect categories, and full classification of GS Question 8.4 remain open.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript directly against `arXiv:2604.19123v2` (PDF + TeX source), Benson *NYJM* 1 (1994/95), BCR (1997), Macgregor (*J. Algebra* 608 (2022) and `arXiv:2106.13056`), Erdmann (1982), CEKL (2011), Puig (1988), Elagin--Lunts (2022), Stevenson (2014), OpenAlex citing works (Verasdanis `arXiv:2606.18217` and Kleven's NTNU thesis), DataCite, Zenodo, zbMATH, and arXiv, together with an independent pure-Python verifier, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 3 P2 (attribution/locator/exposition)** findings. All three P2 findings have been incorporated into `proof.md`:

1. **P2-1 (Macgregor published vs. preprint locator, §5 & References)**: Corrected the published *J. Algebra* 608 (2022) p. 724 citation to **Corollary 2.4** and explicitly noted **Corollary 2.2** as the numbering in the earlier `arXiv:2106.13056` preprint.
2. **P2-2 (Sharpened transport attribution, §1, §4 & References)**: Explicitly credited Benson, *New York J. Math.* 1 (1994/95), Theorem 4.2 (p. 202) as a direct, stronger line-supported induction and principal-block equivalence (with stabilizer $N_G(Z)$ for rank-one $E=Z$) and noted its prior use in [BCR, §6, Example 3] for $B_0(J_1)$, clarifying that §4 provides an elementary generator-level Mackey proof of the special case while neither antecedent constructs the general equal-join diamond $M_3$.
3. **P2-3 (Specialization-closed point-subset vs. family join, §1)**: Specified that literal intersection and union hold in the specialization-closed point-subset parametrization of $\operatorname{Proj} H^*(G,k)$, distinguishing it from BCR's family-of-closed-subvarieties join which takes closure under finite unions.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) cross-verify twisted 2-periodic resolutions, unequal-orbit Hom matrix ranks (including a concrete $\mathbb{F}_5^2 \rtimes S_3$ realization), full order-$p$ centralizer profiles across symmetric, alternating, projective linear, and wild affine groups, explicit $\mathbb{F}_3$-center block idempotents and Brauer maps for $A_6, A_7$, Nakayama AR-mesh closures, and characteristic-free totally isotropic 2-planes and algebra retractions (including all 448 nonsingular symmetric $4 \times 4$ matrices over $\mathbb{F}_2$), killing **71/71** physical single-line mathematical mutations (**142/142** dual-mode child executions across `-B -S` and `-B -S -O`, byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_gratz_stevenson_2604_19123v2_thick.py
python -B -S -O verify_gratz_stevenson_2604_19123v2_thick.py
python -B -S verify_gratz_stevenson_2604_19123v2_thick.py --mutations
python -B -S -O verify_gratz_stevenson_2604_19123v2_thick.py --mutations
python -B -S verify_gratz_stevenson_2604_19123v2_referee.py
python -B -S -O verify_gratz_stevenson_2604_19123v2_referee.py
python -B -S verify_gratz_stevenson_2604_19123v2_referee.py --mutants
python -B -S -O verify_gratz_stevenson_2604_19123v2_referee.py --mutants
```

- `verify_gratz_stevenson_2604_19123v2_thick.py`: Author exact-arithmetic certificate (`40/40` physical single-line mutations killed across `-B -S` and `-B -S -O` = `80/80` dual-mode rejections via `--mutations`).
- `verify_gratz_stevenson_2604_19123v2_referee.py`: Independent blind-referee certificate (`11,604` orbit-projected Hom matrices, `68` concrete $\mathbb{F}_5^2 \rtimes S_3$ unequal-orbit tests, `18` permutation-group class profiles, full $A_6/A_7$ central-idempotent Brauer defect checks, `330` AR-mesh starts, `448` binary nonsingular forms + `32` higher/prime/extension controls, `31/31` physical single-line mutations killed across `-B -S` and `-B -S -O` = `62/62` dual-mode rejections via `--mutants`).
