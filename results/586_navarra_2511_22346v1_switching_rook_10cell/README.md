# Navarra–Qureshi–Rinaldo (2511.22346v1) Conjecture 2.4 & Theorem 2.3: Minimal 10-Cell Counterexample, Unbounded Edge-Connected Polyomino Family, and Disproof of Dinu–Navarra Conj. 3.7 & Jahangir–Navarra Conj. 4.9

- **Target papers:**
  1. F. Navarra, A. A. Qureshi, and G. Rinaldo, *Switching rook polynomial of collections of cells*, `arXiv:2511.22346v1`, **Conjecture 2.4** and **Theorem 2.3 (rank $\le 10$ collections)**;
  2. R. Dinu and F. Navarra, *Non-simple polyominoes of Kőnig type and their canonical module*, `arXiv:2210.12665v4` (*J. Algebra* 2025), **Conjecture 3.7**;
  3. R. Jahangir and F. Navarra, *Shellable simplicial complex and switching rook polynomial of frame polyominoes*, `arXiv:2306.11467` (*JPAA* 2023), **Conjecture 4.9**.
- **Verdict:** **DISPROVED OVER EVERY FIELD (WITH EXACT MINIMUM CARDINALITY $10$ AND ARCHIVE FORENSICS).** A minimal 10-cell board refutes both the polynomial identity of Conjecture 2.4 and the published rank-$\le 10$ computational claim of Theorem 2.3 via a 3-line pure linear-coefficient boundary quotient ($\operatorname{ht} I_{\mathcal{P}_{10}} = 9 < 10 = |\mathcal{P}_{10}|$, $\dim = 12$, $\operatorname{reg} = 6 = r(\mathcal{P}_{10})$—so the isolated regularity conjecture is **not** refuted). An explicit $n \times n$ ($n \ge 6$) edge-connected non-simple polyomino family achieves unbounded linear-coefficient defect $\ge n - 3$, simultaneously refuting Conjecture 2.4 for polyominoes, Jahangir--Navarra Conjecture 4.9, and Dinu--Navarra Conjecture 3.7.
- **Independent blind-referee audit:** `0 P0` (`MINOR_REVISION`, `P0/P1/P2 = 0/1/2`—all 3 items 100% absorbed into `proof.md`: strict purity & proper link-facet extension in the vertex-decomposability protocol verified across all $3{,}090$ residuals, explicit credit to Jahangir--Navarra Conj. 4.9 / CJN / CNV, and pinned GitHub commit/SHA-256/line forensics).

## Key Contributions

1. **Boundary Quotient Lemma & 10-Cell Counterexample (Theorem 1):** Deleting the 4 corners and $(1,1),(2,2)$ from a $4 \times 4$ grid leaves $10$ cells, $21$ vertices, and $9$ strictly interior vertices; every inner rectangle hits at least one interior vertex on both diagonals, so $I_{\mathcal{P}_{10}} \subseteq (x_v : v \in C)$ gives $\dim \ge 12$, $[t]h \le 9 < 10 = [t]R$ over every field.
2. **Unbounded Edge-Connected Non-Simple Family (Theorem 2):** Deleting the 4 corners and the shifted interior permutation $j \equiv i + \lfloor (n-2)/2 \rfloor \pmod{n-2}$ from an $n \times n$ grid ($n \ge 6$) yields an edge-connected non-simple polyomino with $|\mathcal{P}_n| = n^2 - n - 2$ and $|\mathcal{P}_n| - \operatorname{ht}(I_{\mathcal{P}_n}) \ge n - 3$, refuting Dinu--Navarra Conj. 3.7 and Jahangir--Navarra Conj. 4.9 as well.
3. **Exact Invariants, Minimum Cardinality, & Macaulay2 Semicolon Forensics (Sections 2–3):** Exact 37-element monic integer lex Gröbner basis (`666/666` S-pairs), $H(t) = (1 + 9t + 27t^2 + 25t^3 - 16t^4 - 33t^5 - 11t^6 - t^7)/(1-t)^{12}$, $\operatorname{reg} = 6$ via $+t^{16}$ in $(1-t)^9 h(t)$ with $\operatorname{pd} \le 11$, full rank $1 \dots 9$ minimality ($140{,}582$ shapes $\to 3{,}090$ residuals passing strict pure-VD), and verified archive root-cause (`weak_polyplets_n10_16.txt:17841` + `time TestConj(L);` semicolon suppression in `process_file.m2`).

## Files

| File | Description |
|---|---|
| `proof.md` | Full self-contained proof, exact 37-element Gröbner/Hilbert/regularity derivation, strict pure-VD minimality protocol, and verified rank-10 archive forensics |
| `verify_navarra_switching_rook_h_poly.py` | Primary exact pure-Python 3.9 standard-library verifier (`37/37` physical single-line mutation kills in `-B -S` and `-B -S -O`) |
| `verify_blind_referee_navarra_10cell.py` | Independent zero-shared blind-referee exact verifier (`666` S-pairs, $n=6\dots 15$ family, `--full` all $140{,}582$ shapes / $3{,}090$ residuals with strict pure-VD, `--box` all $65{,}536$ $4\times 4$ subsets, `32/32` physical mutation kills; **`69/69` combined**) |

## Quick Verification

```bash
python -B -S verify_navarra_switching_rook_h_poly.py
python -B -S -O verify_navarra_switching_rook_h_poly.py --mutate
python -B -S verify_blind_referee_navarra_10cell.py
python -B -S -O verify_blind_referee_navarra_10cell.py --mutate
```
