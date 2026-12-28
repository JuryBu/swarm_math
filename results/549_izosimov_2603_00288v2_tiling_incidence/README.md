# Conjecture 6.3 of Izosimov (`arXiv:2603.00288v2`): Uniform Dimension Thresholds and Sharp Torus Value $n_1 = 3$ for Strong Quadrilateral Incidence Theorems

## Result Summary

This directory contains a complete proof of **Conjecture 6.3** (strong version) of Anton Izosimov, *Surface topology and incidence theorems over division rings* (`arXiv:2603.00288v2`), together with critical-rank ($n=2$) noncommutative realizations and an explicit interpolation obstruction:

- **Sharp Torus Threshold ($g=1$):** Over division rings $D$, the least uniform projective dimension in which the strong quadrilateral incidence theorem characterizes commutativity for every finite simple bipartite toroidal quadrangulation is **$n_1 = 3$**. The upper bound $n_1 \le 3$ combines admissible face-contraction specialization with Nakamoto's classification of the five irreducible bipartite toroidal quadrangulations ($T_1,\dots,T_5$, each having a color class of maximum degree $\le 4$); the lower bound $n_1 \ge 3$ is Izosimov Example 6.4.
- **Quantitative Uniform Bound in Arbitrary Genus ($g\ge 1$):** Every finite simple bipartite graph embedded in $\Sigma_g$ has degeneracy $k_g \le \lfloor 2 + 2\sqrt{g}\rfloor$. By two-sided affine avoidance over infinite division rings (refining Jiang--Liu--Liu `arXiv:2611.16862v2`, Theorem 6.10 and Remark 6.11(4)), every nonzero edge-pairing assignment factors in $D^N$ for $N \ge 2k_g - 1$, yielding the quantitative uniform projective dimension bound **$n_g \le 2\lfloor 2 + 2\sqrt{g}\rfloor - 2$** with arbitrarily prescribed defective face.
- **Critical Plane ($n=2$) Balanced Splits & Precise Comparison with Example 6.1:** For both toroidal embeddings $U, V$ of $K_{4,4}$ (Izosimov Figures 10a and 10b) and any noncommuting pair $ab \neq ba$ in any division ring, splitting a black vertex into two trivalent vertices yields an explicit rank-$3$ completion keeping the newly inserted central face flat and the original punctured face defective. Exhaustive enumeration over all $288$ color- and degree-preserving bijections verifies `(4, 4, 0, 0)` oriented facial isomorphisms against the dual of Izosimov Figure 9 / Example 6.1 for `(U0, U1, V0, V1)`: thus the *unmarked* planar commutativity test for $U_0, U_1$ is attributed to Example 6.1 (where the newly inserted central face is defective), whereas our marked-face realizations and both splits of Figure 10b ($V_0, V_1$) are distinct.
- **Critical-Interpolation Obstruction ($K_{4,4}-e$):** Over $\mathbb{H}_{\mathbb{Q}}$, an explicit $3$-degenerate nonzero partial matrix on $K_{4,4}-e$ forces rank $4$ for every completion (residual $-1$), showing unrestricted $N=k$ interpolation fails without refuting Conjecture 6.2. Conjecture 6.2 and Problem 6.6 remain open.

## Contents

- [`proof.md`](proof.md): Self-contained mathematical proof with complete attributions to Izosimov (`2603.00288v2`), Fomin--Pylyavskyy (`2305.07728v2`), Jiang--Liu--Liu (`2611.16862v2`), Nakamoto (1996), Fijavž--Kawamura--Matsumoto--Nakamoto--Takahashi (2026), and Nakamoto--Ota (1995).
- [`verify_izosimov_tiling_incidence.py`](verify_izosimov_tiling_incidence.py): Primary zero-dependency pure Python 3.9 exact verifier (exact rational quaternion algebra, both torus maps $U,V$, genus-$2$ connected sums, all four balanced rank-$3$ splits, singular controls, and $35$ single-line mathematical mutation tests).
- [`verify_izosimov_referee.py`](verify_izosimov_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (dual arithmetic routes via exact rational quaternions and $4\times 4$ rational left-regular matrices, independent cellular reconstruction of all five irreducible torus bases $T_1,\dots,T_5$, exhaustive $288$-bijection facial isomorphism audit `(4, 4, 0, 0)` against Figure 9, free-group facial word reduction, $K_{4,4}-e$ obstruction, integer genus bounds $g=1\dots 20$, and $42$ single-line mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_izosimov_tiling_incidence.py
python -B -S -O verify_izosimov_tiling_incidence.py

python -B -S verify_izosimov_referee.py
python -B -S -O verify_izosimov_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_izosimov_tiling_incidence.py` | `4ed558564ff1ba11f9b54764fd3e14eb289217780ae069d1333164823d1a0c1a` | `48e05815bda152b6` | `35/35` |
| `verify_izosimov_referee.py` | `26fa23e3dc86aade21a2bb703bd76ea001f2476b2170fce778f503e63f1f85de` | `513c27ba014dba76` | `42/42` |

Total single-line physical mutations killed across both independent verifiers: **`77/77`**.
