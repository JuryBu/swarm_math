# Companion-Matrix Obstruction, Rank-Dependent Sharp Universal Moduli, and Pointwise Mod-4 Classification for the Second Huang-Ma Invariant (On Neville-Thomas `arXiv:2612.37821v1`, Remark 3.19)

## Target Problem
- **Source**: Scott Neville and Hugh Thomas, *A skew-symmetrizable extension of the theory of cyclically ordered quivers*, `arXiv:2612.37821v1 [math.RT]` (posted 22 December 2026, 36 pages; Remark 3.19 on p. 17; referencing Huang-Ma, `arXiv:2602.03194v1` / *J. Algebra* **712** (2027), 546-558, Remark 1.5).
- **Remark 3.19**: Asks how the second Huang-Ma mutation invariant $\delta'(B) = \det(\mathfrak{S}'(B)) \bmod 4\det D$ (for pairwise coprime skew-symmetrizer $D$) fits into or generalizes via the cyclically ordered quiver / companion-matrix Alexander polynomial framework of Neville and Thomas.

## Main Results
For pairwise coprime $D = \operatorname{diag}(d_1, \dots, d_n)$ and $D$-skew-symmetrizable $B = C D$ ($C \in M_n(\mathbb{Z})$ skew-symmetric), let $U_C$ be the unipotent companion ($U_C^T - U_C = C$), $U'_B := D^{1/2} U_C D^{1/2}$, and $\Delta_C(t) := \det(t U_C - U_C^T)$:
1. **Quotient Factorization & Self-Contained Mod-4 Stability (Theorem 1)**: Integral quotient $C = B D^{-1}$ exists for all $B$ iff $D$ is pairwise coprime; gives a self-contained mod-$4$ proof of $\det\mathfrak{S}(C') \equiv \det\mathfrak{S}(C) \pmod 4$ via a determinant-$-1$ integral matrix $M$ (and notes the non-integral failure $7 \to 27/4$ at $D = 2I_3$).
2. **Exact Rank-3 Defect & Real-Congruence No-Go (Theorem 2)**: Proves the exact rank-3 proper mutation defect $M' - M = (d_k - 1)h(d_k h + 2z)$, and rules out any proper-mutation-invariant real (hence rational or integral) congruence class or Alexander polynomial for $U_C$ or $U'_B$ for every $n \ge 3$ and every non-identity pairwise coprime $D$ (even allowing arbitrary permutations and diagonal sign flips).
3. **Exact Rank-Dependent Sharp Universal Moduli (Theorem 3)**:
   - For all $n \ge 1$ and $m \mid g_D := \gcd_k(d_k - 1)$, reducing Neville-Thomas's integral signed braid congruence modulo $m$ makes the signed braid orbit, $(\mathbb{Z}/m\mathbb{Z})$-congruence class, and $\Delta_C(t) \bmod m$ proper-mutation invariants (recovering $\delta'(B)$ when all $d_i$ are odd).
   - Sharp universal modulus is **$g_D$ for every $n \ge 4$** (via $A_3$ plus the $4$-vertex diamond with $\mu_2^+$ order `(1,3,4,2)` and $\mu_2^-$ order `(2,1,3,4)`) and **$G_3(D) := \gcd_k((d_k - 1)\gcd(d_k, 2))$ for $n = 3$** (so $\Delta_C(t) \bmod 2$ is unconditionally proper-mutation invariant at $n = 3$ even when $g_D = 1$).
4. **Complete Pointwise Mod-4 Classification (Theorem 4)**: $\Delta_C(t) \bmod 4$ is invariant under arbitrary FZ mutations and reorderings at $t \equiv 0, 1, 3 \pmod 4$ (all $n$) and at $t \equiv 2 \pmod 4$ for $n \le 3$; for $n \ge 4$ and fixed pairwise coprime $D$, proper-mutation invariance of $\Delta_C(2) \bmod 4$ holds **iff every $d_i$ is odd**.

## Files
- `proof.md`: Complete proof incorporating exact Neville-Thomas Def. 1.19 sign conventions, determinant-$-1$ $L B R$ proof for $\det B$, integral-quotient domain bounds, rank-3 vs. rank-$\ge 4$ sharp moduli, and prior-art boundaries.
- `verify_neville_thomas_r319.py`: Self-contained pure Python 3.9+ stdlib-only exact integer/Fraction verifier (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols, zero `/`, `\`, `**`). Verifies all witnesses across weights `1..21`, `280 + 925` heterogeneous coprime $D$-tuples, exhaustive boxes `125` ($n=3$) + `729` ($n=4$) initial matrices (`19,746` FZ mutations, `29,160` proper endpoints, `19,440` modular braid words), non-integral $7 \to 27/4$ and non-congruence $0 \to 8$ controls, and `14/14` directed true-source physical mutants rejected at their intended check gates under both normal and `-O` modes.

## Verification
```sh
python -B -S verify_neville_thomas_r319.py
python -B -S -O verify_neville_thomas_r319.py
```
Both runs exit `0` with identical byte-for-byte stdout and `14/14` physical mutants killed at their intended check gates.

## Priority & Attribution Note

- **Exact Target Numbering (`Remark 3.20` following `Example 3.19`)**: In the TeX source `spth.tex` of S. Neville and H. Thomas, `arXiv:2612.37821v1` (`2026-12-22T19:08:00Z`), all theorem-like environments in Section 3 share a single counter: **3.19** is `Example 3.19` (`\label{eg: HM eg}`, treating the first Huang–Ma invariant), and the open question on generalizing the second Huang–Ma invariant (`[HM, Definition 1.3 / Remark 1.5]`) is the immediately following **`Remark 3.20`** (p. 17). All occurrences of "Remark 3.19" in legacy filenames and headings of this directory refer to **`Remark 3.20`** of `arXiv:2612.37821v1`.
- **External Priority & Classical Attribution (verified 2026-12-27 UTC)**: Across all 14 audited preprint, DOI, and AI-math registries, no external resolution of Neville–Thomas Remark 3.20 was found prior to or after commit `ec2c747d34a2` (`2026-12-25T17:03:50Z`). Related records (`arXiv:2612.09602v1` by G. Zhang on radical pairings, `2026-12-06`; `the-omega-institute/trureturing#18784` preregistering Huang–Ma Remark 2.7 on the binary $\delta$-invariant, `2026-10-18`) treat distinct problems. Classical quasi-Cartan companion-matrix constructions for skew-symmetrizable matrices originate in M. Barot, C. Geiss, and A. Zelevinsky, *Proc. Amer. Math. Soc.* **134** (2006), 3015–3024, DOI `10.1090/S0002-9939-06-08314-6`, and A. Seven, *Proc. Amer. Math. Soc.* **139** (2011), 3443–3454, DOI `10.1090/S0002-9939-2011-10779-2`; the pairwise-coprime quotient parameterization follows D. Labardini-Fragoso and A. Zelevinsky, *Bol. Soc. Mat. Mex.* (3) **22** (2016), 47–115, DOI `10.1007/s40590-015-0063-9` (`arXiv:1306.3495v1`).
