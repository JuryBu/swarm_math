# Disproof of Kumashiro--Miyashita Conjecture 3.14 and Exact Branchwise Rank Criterion for Canonical Traces of One-Dimensional Graded Fiber Products

## Target Problem

- **Source**: S. Kumashiro and S. Miyashita, *Canonical Traces of Graded Fiber Products: Applications to Disconnected Stanley--Reisner Rings*, [arXiv:2506.04899v5](https://arxiv.org/abs/2506.04899v5) (2026), **Conjecture 3.14** (`conjX`), Theorem 3.11, and Remark 3.18:
  - Does the canonical trace direct-sum decomposition of Theorem 3.11 remain valid in dimension $\dim(A \times_k B) = 1$ whenever neither factor $A$ nor $B$ is a one-dimensional regular graded algebra?

## Result Summary

We **disprove Conjecture 3.14 over every field** and establish the **complete replacement theorem and single-branch finite-dimensional rank criterion** across all one-dimensional dimension pairs (`proof.md`):

- **Minimal Arbitrary-Field Counterexample (§4)**: Over *any* field $k$ (arbitrary characteristic), let $A = k[z,x]/(x^3, zx^2)$ (embedding dimension $2$, embedded torsion $H^0_{\mathfrak{m}_A}(A) = k x^2$ of length $1$) and $B = k[w,y]/(y^2)$ (nonreduced Cohen--Macaulay Gorenstein double line of embedding dimension $2$). Neither factor is regular, and both modified canonical traces equal their full maximal ideals ($I_A = \mathfrak{m}_A$, $I_B = \mathfrak{m}_B$), yet the canonical trace of $R = A \times_k B$ strictly drops by two dimensions:
  $$\operatorname{tr}_R(\omega_R) = (z^2, zx, x^2)A \oplus (w, y)B = \mathfrak{m}_A^2 \oplus \mathfrak{m}_B.$$
  We give the explicit parameterization of the entire ordinary $\operatorname{Hom}_R(\omega_R, R)$ module in all degrees and show that both $z$ and $x$ vanish on the first axis for *every* nonexceptional one-dimensional partner $B$.
- **Exact Branchwise Rank Criterion and Replacement Theorem (Theorem 1, §§1--3)**: For any one-dimensional branch $X$ with $T = H^0_{\mathfrak{m}_X}(X)$, $S = X/T$, $\mathfrak{n} = \mathfrak{m}_S$, $C = \omega_S$, $N = (0:_X T) \cap \mathfrak{m}_X$, $U = \operatorname{Hom}_S(\mathfrak{n}, C)$, and $H = \operatorname{Hom}_S(C, N)$:
  1. **Mixed Dimensions $(\dim A, \dim B) = (1, 0)$ or $(0, 1)$**: Unconditionally $\operatorname{tr}_R(\omega_R) = I_A \oplus \operatorname{Soc}(B)$ (recovering [KM, Prop. 3.6(2),(3)] once the finite-length kernel identifies $\omega_R = \omega_A$), even when $A$ is obstructed; pairing with an Artinian partner always repairs the lost generators.
  2. **Two Regular One-Dimensional Branches**: $\operatorname{tr}_R(\omega_R) = R$ (retaining [KM, Ex. 3.12(2)]).
  3. **All Other Equal-Dimensional Cases**: $\operatorname{tr}_R(\omega_R) = J_A \oplus J_B$ with $\mathfrak{m}_X I_X \subseteq J_X \subseteq I_X$ and $\dim_k(I_X / J_X) = d(X)$, where $d(X) = 0$ if $S$ is regular and otherwise $d(X) = \dim_k \operatorname{coker}(\epsilon_X: (C/\mathfrak{n}C) \otimes_k ((\ker\delta)/\mathfrak{n}H) \to I/\mathfrak{n}I)$ is computed purely on the single branch $X$ via the finite linear system (2) without forming $R$ or $\omega_R$.
  - **Removal of Generic Gorensteinness**: While [KM, Remark 3.18] already proves the graded decomposition for Cohen--Macaulay generically Gorenstein branches not both regular, Lemma 2 proves $U = EC$ ($E = \mathfrak{n}:\mathfrak{n}$) via canonical biduality without assuming $C_Q \cong Q$, proving $d(X) = 0$ for *every* Cohen--Macaulay branch (arbitrary generic type) and for every non-CM branch with regular saturation $S$.
  - **Double-Line Formula (Corollary 3)**: When $S = k[z,x]/(x^2)$ with standard grading, $d(X) = \dim_k \bigl(xN / (xN \cap z(0:_N x))\bigr)$.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript directly against `arXiv:2506.04899v5` (PDF + TeX source), Endo--Goto--Isobe (`arXiv:1904.07051`), Herzog--Hibi--Stamate (`arXiv:1612.02723`), Miyashita--Varbaro (`arXiv:2412.12860`), Miyashita--Ozaki (`arXiv:2512.06761v2`), arXiv / DataCite / zbMATH / Zenodo / Crossref records, and a completely independent $P$-duality linear-algebra verifier across $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{Q}$, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 1 P1 (literature positioning), and 2 P2 (terminology/exposition)** findings. All three findings have been incorporated into `proof.md`:

1. **P1 (Precise positioning relative to [KM, Remark 3.18, Prop. 3.6(2),(3), Prop. 2.18(2)] and [EGI, Thm. 5.2], §1, §3 & References)**: Explicitly stated that [KM, Remark 3.18] already proves the graded decomposition for two one-dimensional CM generically Gorenstein branches not both regular, pinpointed our new advances (removing generic Gorensteinness in the CM case and completely resolving the embedded-torsion obstruction and counterexample), cross-referenced [KM, Prop. 3.6(2),(3)] and [KM, Prop. 2.18(2)], and distinguished the statement of [EGI, Thm. 5.2] from the fractional-ideal trace calculation inside its proof.
2. **P2-1 (Terminology, §5)**: Replaced "normalized branches/product" with "saturated branches/product (quotients by zeroth local cohomology)" to avoid confusion with integral normalization.
3. **P2-2 (Arbitrary-field graded Noether parameter, §2)**: Added the explicit characteristic-free, arbitrary-field (including finite fields and nonstandard positive weights) construction of a homogeneous regular parameter $t$ avoiding all homogeneous minimal primes without enlarging the residue field $k$.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) cross-verify graded fiber-product canonical modules, exact $\operatorname{Hom}_R(\omega_R, R)$ row spaces, single-branch rank defects $d(X)$, double-line intersection formulas, non-generically-Gorenstein controls, nonstandard positive weights, and mixed-dimension Artinian socles over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{Q}$, killing **117/117** physical single-line mathematical mutations (**234/234** dual-mode child executions across `-B -S` and `-B -S -O`, byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_kumashiro_2506_04899v5_fiber_trace.py
python -B -S -O verify_kumashiro_2506_04899v5_fiber_trace.py
python -B -S verify_kumashiro_2506_04899v5_referee.py
python -B -S -O verify_kumashiro_2506_04899v5_referee.py
python -B -S verify_kumashiro_2506_04899v5_referee.py --mutations
python -B -S -O verify_kumashiro_2506_04899v5_referee.py --mutations
```

- `verify_kumashiro_2506_04899v5_fiber_trace.py`: Author exact-arithmetic certificate (embedded-torsion, double-line, cusp, non-generically-Gorenstein, and mixed-dimension tests, `71/71` physical single-line mutations killed across `-B -S` and `-B -S -O` = `142/142` semantic rejections).
- `verify_kumashiro_2506_04899v5_referee.py`: Independent blind-referee $P$-duality certificate (`15` product controls + `7` branches across each of $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{Q}$ in degrees `0..7`, `46/46` physical single-line mutations killed across `-B -S` and `-B -S -O` = `92/92` semantic rejections via `--mutations`; adapted only to replace `Path.write_text` with binary `open(..., "wb")` for strict Python 3.9 repository hygiene).
