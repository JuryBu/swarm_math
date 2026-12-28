# Complete Curve Classification of Hopf Algebroid Structures on Rings of Grothendieck Differential Operators and Counterexample to $R(A)$-Local Projectivity Necessity

## Target Problem

- **Source**: M. Mahaman, *The Ring of Differential Operators on a Nodal Curve is not a Bialgebroid*, [arXiv:2605.18568v2](https://arxiv.org/abs/2605.18568v2) (2026), Question (p. 2), Theorems 3.3 & 4.2, and Remark 4.3:
  1. For which commutative algebras $A$ (in particular, which singular affine curves, extending smooth curves and monomial curves of Krähmer--Mahaman `arXiv:2405.08490v3` vs. the nodal curve obstruction) does the ring of Grothendieck differential operators $D_k(A)$ carry a canonical left bialgebroid / left Hopf algebroid / full two-sided Hopf algebroid structure?
  2. (**Remark 4.3**): Is evaluation-local projectivity ($R(A)$-local projectivity, $P \in J_P D$ for all $P \in D$) necessary in general for the existence of a bialgebroid structure on $D_k(A)$?

## Result Summary

We establish the **complete bidirectional curve classification** (for both left Hopf algebroids and full two-sided Hopf algebroids with antipode) and **refute the general necessity of $R(A)$-local projectivity** (`proof.md`):

- **Complete Classification for Affine Curves (Theorem 1, §§2--4, §6)**: For an integral (and more generally reduced equidimensional) affine curve $A$ over an algebraically closed field $k$ of characteristic $0$, the following four conditions are equivalent:
  1. Normalization is bijective on closed points (every closed point is unibranch);
  2. Evaluation-local projectivity $P \in J_P D$ holds for all $P \in D$;
  3. $D_k(A)$ carries the canonical cocommutative left Hopf algebroid structure over $A$;
  4. $D_k(A)$ carries any left bialgebroid structure with its natural anchor (and changing the counit while fixing the base inclusions cannot enlarge this locus).
  - **Two-Sided Antipode / Full Hopf Algebroid Criterion (§4)**: On this unibranch locus, the canonical left Hopf algebroid structure admits a compatible antipode **if and only if $A$ is Gorenstein**—proved in necessity via the Rosenlicht residue lattice $W$, a completed stable-lattice uniqueness lemma, and formal-adjoint residue integrality $r \in \{0, 1, \ldots, c\}$, and in sufficiency by patching a rational $1$-form $\beta$ on the smooth affine normalization without assuming global triviality of $\omega_A$ (strictly extending Krähmer--Mahaman Cor. 6.15 & Th. 7.26(3) and explaining why $\langle 2,3\rangle$ is full while $\langle 3,4,5\rangle$ is left-only).
  - **Arbitrary-Characteristic Left-Hand Equivalence (§6)**: The four-way left-hand equivalence (1)--(4) holds over an algebraically closed field of *any* characteristic via integral Hasse jet extractors and Krähmer--Mahaman Th. 6.13 descent (explicitly crediting Ben-Zvi--Nevins Conv. 2.1 / Th. 2.15 and Krähmer--Mahaman v3 Rem. 7.43 for their positive-characteristic antecedents).
- **Explicit Nonreduced Counterexample to Remark 4.3 (Theorem 2, §5)**: For the line with a square-zero embedded point $A = k[x,z]/(xz, z^2)$ in characteristic $0$, $D_k(A)$ is the exact triangular ring $\begin{pmatrix}W_1 & 0 \\ \bigoplus_{j\ge0} k\,\mathrm{ev}_0\partial^j & k\end{pmatrix}$ and carries an explicit cocommutative left bialgebroid structure with evaluation counit ($\Delta(e)=e\otimes e$, $\Delta(H)=H\otimes e + e\otimes H$, $\Delta(X)=X\otimes 1$, $\Delta(Z)=Z\otimes 1$), yet **fails evaluation-local projectivity** ($p = 1 - e$ has $J_p = (z)$ while $zD$ kills $z$ and $p(z) = z$). Moreover, its left Galois/translation map is not surjective ($e \otimes 1$ misses the image in $D/\mathfrak{m}D$) and $D_k(A)$ admits no function-fixing anti-automorphism, cleanly separating bialgebroids from left Hopf algebroids.
- **Explicit Scope Honesty (§7)**: Higher-dimensional reduced schemes, arbitrary nonreduced schemes, inseparable ground fields, unrelated base embeddings, and general left-Hopf necessity remain open.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript directly against `arXiv:2605.18568v2`, Krähmer--Mahaman `arXiv:2405.08490v3`, Ben-Zvi--Nevins (`math/0212094`), Smith--Stafford (1988), Yekutieli (`alg-geom/9602011`), Quinlan-Gallego (`2005.08236`), Böhm--Szlachányi, Sweedler, OpenAlex / DataCite / zbMATH / arXiv records, and an independent symbolic PBW/tensor verifier, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 4 P2 (attribution/exposition)** findings. All four P2 findings have been incorporated into `proof.md`:

1. **P2-1 (Exact attributions, §1, References)**: Cited Krähmer--Mahaman Prop. 5.6(1)--(3) for the equivalence between $P \in J_P D$ and simultaneous finite evaluation dual bases (alongside Cor. 5.8 for lifting), credited smooth and semigroup positives directly to Krähmer--Mahaman rather than [M], and listed Ben-Zvi--Nevins Conv. 2.1, Prop. 2.11, Th. 2.15, Cor. 2.16 explicitly.
2. **P2-2 (Prior antipode literature boundaries, §2, §4, References)**: Explicitly stated the last sentence of Krähmer--Mahaman Cor. 6.15 (trivial canonical module sufficiency), Th. 7.26(3), and Cor. 7.30 (cusp), and cited Yekutieli Th. 4.8 / Cor. 4.9 / Rem. 4.10 and Quinlan-Gallego Th. 4.4(3),(4) directly.
3. **P2-3 (Positive-characteristic antecedents, §6)**: Explicitly noted Ben-Zvi--Nevins Conv. 2.1 / Th. 2.15, Krähmer--Mahaman v3 Rem. 7.43 (characteristic-two cusp), and Sweedler Th. 8.7 alongside our self-contained Hasse descent proof.
4. **P2-4 (Explicit precision and residue bounds, §4)**: Spelled out the shifted extractor precision bound $N + v_t(y) \ge c$ on $t^q R, t^q V \subset B$ in the Lattice Lemma and the exact residue bound $r \in \{0, 1, \ldots, c\}$ forced at $n = c + 1$.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) cross-verify Hasse/Taylor jet extractors over $\mathbb{Q}$ and $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$, multibranch valuation obstructions, Rosenlicht residue lattices and formal-adjoint pole recursions on $\langle 2,3\rangle$ and $\langle 3,4,5\rangle$, and full symbolic PBW multiplication, left-balanced tensor normal forms, Takeuchi conditions, multiplicativity, coassociativity, counitality, Leibniz rule, Galois cokernel witness, and anti-automorphism obstruction for $D(k[x,z]/(xz,z^2))$, with **60/60** physical single-line mathematical mutations (**120/120** child executions across `-B -S` and `-B -S -O`) killed (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_mahaman_2605_18568v2_diffop.py
python -B -S -O verify_mahaman_2605_18568v2_diffop.py
python -B -S verify_mahaman_2605_18568v2_referee.py
python -B -S -O verify_mahaman_2605_18568v2_referee.py
```

- `verify_mahaman_2605_18568v2_diffop.py`: Author exact-arithmetic certificate (`4,147` jet coefficients, `676` operator pairs, cusp/non-Gorenstein $\langle 3,4,5\rangle$ residue tests, embedded-point character/target rank witnesses, `35/35` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
- `verify_mahaman_2605_18568v2_referee.py`: Independent blind-referee certificate (exact jets/Hasse/branch/residue checks over $\mathbb{Q}, \mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5$, full symbolic PBW and balanced-tensor axiom verification on `21` PBW representatives of $D(k[x,z]/(xz,z^2))$, `25/25` physical single-line mutations killed in both `-B -S` and `-B -S -O` = `50/50` semantic rejections).
