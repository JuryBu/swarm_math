# A Mixing Subshift Conjugate to a Proper Subshift of Itself (Walton Q4.24 & Ceccherini-Silberstein–Coornaert 2012 Q3)

## Target Problems

- **Source 1**: J. J. Walton, *Recognisability for generalised hierarchical pattern spaces of finite local complexity*, [arXiv:2509.21001v2](https://arxiv.org/abs/2509.21001v2), Section 4, Question 4.24 (`non_minimal_recog.tex`, lines 1448–1450, PDF p. 38; byte-identical to Question 6.47 in v1):
  > Is there a transitive subshift $X \subseteq A^{\mathbb{Z}}$, for a finite set $A$, that contains a proper transitive subshift $Y \subset X$ admitting a surjective factor map $f : Y \to X$?
- **Source 2**: T. Ceccherini-Silberstein and M. Coornaert, *On the density of periodic configurations in strongly irreducible subshifts*, Nonlinearity **25** (2012), 2119–2131 ([arXiv:1110.4921v3](https://arxiv.org/abs/1110.4921v3), Section 6, Question 3, PDF p. 14):
  > Is every topologically mixing subshift over $\mathbb{Z}$ surjunctive?

## Result Summary

We settle **both** questions simultaneously in a sharp form (`proof.md`):

- **Main Theorem (Affirmative for Walton Q4.24; Negative for CSC 2012 Q3)**: Over the 8-letter three-track alphabet $A = \{0,1\}^3$, writing $x_i = (L_i, C_i, R_i)$ and $D(x) = \{d \in \mathbb{Z} : \exists i,\, L_{i-d} = C_i = R_{i+d} = 1\}$, set $X = \{x : D(x) \cap [1,\infty) = \varnothing\}$ and $Y = \{x : D(x) \cap [0,\infty) = \varnothing\} \subsetneq X$ (separated by the isolated letter $(1,1,1)$). The radius-one track-shearing map $(Tx)_i = (L_{i-1}, C_i, R_{i+1})$ and its inverse $(Fy)_i = (L^y_{i+1}, C^y_i, R^y_{i-1})$ satisfy $D(Tx) = D(x) - 1$, giving a **radius-one conjugacy** $F|_Y : Y \to X$ (hence $T|_X : X \to X$ is an injective nonsurjective endomorphism). Both $X$ and $Y$ are **topologically mixing** (any two legal words join across every gap $g \ge \max(|u|,|v|)$ of zeros, since any crossing positive arithmetic progression would force two adjacent sites inside one cluster to match a gap exceeding its diameter) and non-sofic (distinguished by infinitely many follower sets of $\ell o^{k-1} c$).
- **Zero-Entropy Mixing Variant**: Intersecting with the per-track bounded-density subshift $H$ (at most $\lfloor\sqrt{n}\rfloor$ ones in every length-$n$ window on each track separately) preserves both $T, F$ and mixing (with gap $g \ge (|u|+|v|)^2$), yielding mixing proper self-conjugate subshifts $Y \cap H \subsetneq X \cap H$ of **zero topological entropy**.
- **Identity-Inflation Pattern Counterexample & Full-Hull Retraction**: Lattice-colouring suspensions $P = P_x$, $P' = P_y$ of forward-dense orbits are FLC and well-separated with $P' \xrightarrow{\mathrm{LD}} P$, $P' \xrightarrow{\mathrm{LI}} P$, and $P \not\xrightarrow{\mathrm{LI}} P'$, disproving the expansivity-free converse of Walton Theorem 4.23 at $L = \mathrm{id}$. Furthermore, composing $F$ with the one-block retraction $r : X \to Y$ replacing $(1,1,1) \mapsto (0,0,0)$ produces a surjective non-injective endomorphism $S = F \circ r : X \to X$ ($S \circ T = \mathrm{id}_X$) extending to the full hull $\Omega_P$ (also refuting the expansivity-free forward whole-hull implication and showing $X, X \cap H$ are non-injunctive).

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against official arXiv v1/v2 TeX sources of Walton (`2509.21001v2`, `non_minimal_recog.tex`, 245,795 bytes, SHA-256 `84401d034484187fe7d1da28af966f5945f3767f18d3f953c9884fd719fd581a`; v3 confirmed HTTP 404), Ceccherini-Silberstein–Coornaert (`1110.4921v3`), Ceccherini-Silberstein–Coornaert–Salo (`2606.17757v2`), and public literature indexes, reporting **0 P0 (fatal), 0 P1 (major), and 3 P2 (minor)** items (priority classification: **`CLEAN`** within the documented search). All three minor revisions—plus the referee's two-sentence full-hull retraction strengthening—are incorporated in `proof.md`:

1. **P2.1 (Distinction of adjacent questions & near misses, Section 1)**: Explicitly separated CSC 2012 §6 Q3 (mixing $\Rightarrow$ surjunctive) from CSC–Salo 2026 §9 Q3 (injunctive but not surjunctive), Weiss's 1D non-transitive vs. 2D mixing examples, and Zixuan He's 2026 non-recurrent single-marker example (`doi:10.5281/zenodo.25029141/.25029142`).
2. **P2.2 (Bounded-density & spacer attribution, Section 3)**: Cited Stanley (2013), Kwietniak (MO 26810), and García-Ramos–Pavlov–Reyes (2024, Lemma 4.4 & Cor. 4.5), attributing novelty to preserving the directed-defect proper self-embedding under per-track density constraints rather than the spacer device itself.
3. **P2.3 (Walton notation, converse/forward distinction & retraction, Section 4)**: Replaced ambiguous $\prec$ glyphs with Walton's separate arrows $P' \xrightarrow{\mathrm{LD}} P$ and $P' \xrightarrow{\mathrm{LI}} P$, specified the converse of Theorem 4.23, and included the one-block retraction $r : X \to Y$ and full-hull map $S = F \circ r$.

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library exact-arithmetic scripts (zero shared code, zero floating point, zero assertions, zero true division, exact finite-support symbolic dynamics and physical single-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_walton_2509_21001v2_mixing_subshift.py` | 7,300 | `6bb8c5313810a7e5dfcf73211562b2b27d650d992238fa11a2cafe6f346fb02d` | Exhaustive length 1–4 word audit (4,680 words: 3,656 legal in $X$, 2,404 legal in $Y$), independent midpoint vs. endpoint triple oracles, shift-conjugacy & finite lifting, non-sofic follower separation, 7,851 ordered two-cluster joins in unrestricted and zero-entropy variants; **`--mutations` kills 31/31** physical single-line mathematical mutants across both modes |
| `verify_walton_2509_21001v2_referee.py` | 14,613 | `822a9c9bc30abf6bd0adf0d51e78fe22c11407aa02ee8184bde59ccb25bbaebd` | Independent finite-support audit of 2,560 threshold comparisons across 5 signed thresholds, 256 binary window masks, 8,320 ordered joins, 361 follower pairs, 2,072 rational-phase well-separatedness checks, and 448 retraction-domain words for $S = F \circ r$; **32/32** physical single-line mathematical mutants killed in each of normal and optimized modes |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`63/63` combined physical one-line mathematical mutants killed across both modes):

```bash
python -B -S verify_walton_2509_21001v2_mixing_subshift.py
python -B -S -O verify_walton_2509_21001v2_mixing_subshift.py
python -B -S verify_walton_2509_21001v2_mixing_subshift.py --mutations
python -B -S -O verify_walton_2509_21001v2_mixing_subshift.py --mutations
python -B -S verify_walton_2509_21001v2_referee.py
python -B -S -O verify_walton_2509_21001v2_referee.py
```
