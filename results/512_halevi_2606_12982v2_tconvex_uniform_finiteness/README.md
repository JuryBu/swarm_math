# Uniform Finiteness in $\mathcal{K}^{\mathrm{eq}}$ for General $T$-Convex Valued Fields (Halevi–Hasson–Peterzil Question 3.12)

## Target Problem

- **Source**: Y. Halevi, A. Hasson, and Y. Peterzil, *A note on uniform finiteness in weakly o-minimal expansions of groups*, [arXiv:2606.12982v2](https://arxiv.org/abs/2606.12982v2), Section 3.2, Question 3.12 (`main.tex`, lines 574–576, PDF p. 9).
- **Question**: Let $\mathcal{K} = (K, V)$ be a $T$-convex valued field, where $T$ is an arbitrary complete o-minimal expansion of the theory of real closed ordered fields (**not necessarily power-bounded**). Does $\mathcal{K}^{\mathrm{eq}}$ have uniform finiteness (elimination of $\exists^\infty$ in all imaginary sorts)?

## Result Summary

We answer Question 3.12 **affirmatively in full generality** (`proof.md`), requiring neither power boundedness nor any classification of the value group:

- **Two Extremal Prolongations on One Field (Lemma 1)**: Choosing a single realization $b$ in the gap $V_{\ge 0} < b < K_{>0} \setminus V$ inside an underlying elementary extension $L \succeq K$, both the convex hull $V_0$ of $V$ in $L$ and the outer ring $V_1 = \{z \in L : |z| < c \ \forall c \in K_{>0}\setminus V\}$ are proper $T$-convex valuation rings extending $(K,V)$ elementarily (proved for all finite arities via a definable continuous monotone cube-envelope $g(s) = s + \max_{\|u\|_\infty \le s} |f(u)|$ and relative QE of van den Dries–Lewenberg), while the joint two-predicate structure $(L, V_0, V_1)$ is externally definable in o-minimal $L$ and hence admits uniform unary component bounds (Baisalov–Poizat / Chernikov–Simon).
- **Simultaneous Splitting of All Nonprincipal Cuts (Lemma 2)**: By relative QE and o-minimal monotonicity, every definable nonprincipal cut $C$ in $(K,V)$ satisfies a first-order quantified local equivalence with a single ring literal $h(x) \in V$ (or its negation) on an interval $I \subset K$ straddling $C$. Transferring this single-predicate sentence separately to $(L,V_0)$ and $(L,V_1)$ and applying definable IVT in $L$ to solve $h(w)=b$ forces $C_0 \ne C_1$ simultaneously for *every* nonprincipal cut $C$, even when multiple atoms switch together.
- **Uniform Boundary Flip Bound Without Matching Parameters (Lemma 3)**: For any uniformly definable family $F_t$ of sets of distinct nonprincipal cut codes, letting $E_t^i$ be the interpretations of the membership-profile equivalence relation in $(L,V_i)$ and $U_i(x,t) = \{z : z \le x \lor E_t^i(z,x)\}$, the single unary predicate $S_t = \{x : U_0(x,t) \subsetneq U_1(x,t)\}$ in $(L,V_0,V_1)$ has a uniform component bound $N$ independent of $t$. On any finite fiber of size $n$, interleaving $n+1$ old class representatives with $n$ split witnesses forces at least $n$ truth-value flips of $1_{S_t}$ regardless of individual split orientations, yielding $n \le 2N$.
- **All Imaginaries & Exponential Spine Contrast (Section 4)**: Combining Lemma 3 with Halevi–Hasson–Peterzil Theorem 3.9 (or with their Lemma 3.2 cut-pooling reduction + Johnson Theorem 2.3) gives uniform finiteness in $(K,V)^{\mathrm{eq}}$ for arbitrary $T$-convex valued fields. We also exhibit a definable ordered family of convex value-group subgroups $H_\delta^-, H_\delta^+$ in the exponential case containing a definable subset with infinitely many convex components—showing why uniform finiteness cannot be deduced from naive o-minimality of an imaginary spine.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against the official arXiv v2 TeX source (`main.tex`, 61,698 bytes, SHA-256 `dc47f1983f7c77308a259c424ea15f5bdeed4c74e76e8fa6e74f78136ab5d734`; v3 abs/pdf/src all confirmed HTTP 404), the earlier Forum Math. Sigma 2025 source (`arXiv:2309.02727v3`), and public literature indexes, reporting **0 P0 (fatal), 1 P1 (attribution), and 2 P2 (minor)** items (priority classification: `OVERLAP_SUBSTANTIAL`, no prior general proof located). All three revisions are incorporated in `proof.md`:

1. **P1 (Attribution & positioning, Section 1, Section 3 & Section 4)**: Explicitly credited Halevi–Hasson–Peterzil (Forum Math. Sigma 13, 2025, e127 / `arXiv:2309.02727v3`, Prop. A.5 for the power-bounded proof and the unproved parenthetical after Ex. A.6 at line 2398 stating the general conclusion) as well as `arXiv:2606.12982v2` Lemmas 3.2 and 3.3 (for the cut-pooling reduction and membership-profile equivalence relation), together with Tressl, Ealy–Maříková, and F.-V. & S. Kuhlmann.
2. **P2.1 (Arity & cube-envelope continuity, Section 2)**: Marked unary closure as the official convention (`[1, (2.7)]`, `[5, §3.2]`) while writing out the multivariable cube-envelope $m(s) = \max_{\|u\|_\infty \le s}|f(u)|$ and its continuity proof via definable Heine–Cantor uniform continuity and coordinatewise clipping.
3. **P2.2 (Single-predicate transfer vs. joint external trace, Section 2 & Section 3)**: Explicitly juxtaposed the quantified local equivalence transferred separately to $(L,V_0)$ and $(L,V_1)$ against the single external trace $\theta(x,t;d)$ living over $(L,V_0,V_1)$ with all coordinates of $t$ free.

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library exact-arithmetic scripts (zero shared code, zero floating point, zero assertions, zero true division, exact integer/Fraction arithmetic and physical single-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_halevi_2606_12982v2_tconvex_uf.py` | 7,833 | `1d99fc6993bbcde9ec0f4bbaa7d34964a41f61042eaa37194a58553def492d6a` | Independent binary-search vs. membership-vector equivalence-class bitmask audit across all 1,093 ternary orientation words of lengths $0..6$ (15,859 positive sample points, 3,463 runs, 6,562 sampled flips, 4,010 split boundaries) and 470 exact Fraction endpoint probes; **33/33** physical single-line mathematical mutants killed across both modes |
| `verify_halevi_2606_12982v2_referee.py` | 15,896 | `a6c4a77453bc9cc4559e27823eb9bfb5b2659056901d3ec9fb325f10f3e4e76c` | Independent exact verification of 7,168 three-input Boolean truth-table cut switches, 671 dual-split partition orientation layouts (48 sharp attainment layouts), 511 binary words and 256 set collections, box extrema, and 6 exponential-spine subgroup codes; **28/28** physical single-line mathematical mutants killed in each of two isolated modes |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`61/61` combined physical one-line mathematical mutants killed across both modes):

```bash
python -B -S verify_halevi_2606_12982v2_tconvex_uf.py
python -B -S -O verify_halevi_2606_12982v2_tconvex_uf.py
python -B -S verify_halevi_2606_12982v2_referee.py
python -B -S -O verify_halevi_2606_12982v2_referee.py
```
