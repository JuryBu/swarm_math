# Conjecture 6.2 / 22 of Antoniuk–Dudek–Ruciński (`arXiv:2512.23886v1` / *EJC* 33(4) P4.26): Disproof of the Deterministic Path-Power Monochromatic Edge Conjecture, Exact Extremal Constant $\gamma_{k,m}$, and Infinite Pell Families

## Result Summary

This directory contains a complete disproof and sharp replacement of the deterministic path-power monochromatic edge conjecture (**Conjecture 6.2** of `arXiv:2512.23886v1`, published as **Conjecture 22** in *Electronic Journal of Combinatorics* **33**(4) (2026), Paper P4.26, DOI `10.37236/15044`) by Sylwia Antoniuk, Andrzej Dudek, and Andrzej Ruciński:

- **Minimal Explicit Disproof (`k = 2, m = 3`, Section 1):** Repeating the $9$-letter periodic word `011200122` (runs of alternating lengths $1, 2$ with cyclic colours $0, 1, 2$) separates consecutive runs of each colour by exactly $3$ positions, producing zero cross-run edges. On $N$ periods ($L = 9N$), every colour class has $(v_j, e_j) = (3N, N)$—density $1/3$ instead of the conjectured $f(\ell_{2,3}) = f(2) = 1/2$, with simultaneous linear deficit $-N/2$ in all three colours, refuting Conjecture 22 for every constant $c(3)$.
- **Exact All-Parameter Constant $\gamma_{k,m}$ & Coprime Balanced Realization (Theorem 1):** For all $k \ge 2$ and $m \ge k + 1$, applying piecewise-linear Jensen convexity separately to monochromatic run lengths $D$ and inter-run gaps $B$ after binary normalization proves that the exact extremal constant is
  $$
  \gamma_{k,m} = \min_{k \le t \le m} \frac{k D(t/k) + k \binom{m - t + 1}{2}}{t},
  $$
  where the optimal average run length lies on the $1/k$-grid rather than the integers. Coupling a $k$-periodic length pattern ($k - b$ copies of $a$, $b$ copies of $a + 1$ with $t = ka + b$) with a coprime $(k + 1)$-periodic colour rotation realizes $\gamma_{k,m}$ simultaneously in every colour class. This gives the exact asymptotic limit for both the minimax nonempty-class density and the minimax largest-by-cardinality class density, the exact total edge count $\gamma_{k,m} L + O_{k,m}(1)$, and the exact iff criterion $f(\ell_{k,m}) \le \gamma_{k,m}$ for Conjecture 22.
- **Unbounded-Radius Failure Family & Sharpened Random-Augmentation Bounds (Propositions 2 & 3):** For $k = 2$, the Pell family $m(m+1) = 5a(a+1)$ proves strict failure $\gamma_{2,m} = f(a) - 1/(2a+1) < f(\ell_{2,m})$ for arbitrarily large radii $m$. For the distinct random-augmentation Conjecture 6.1 / 21 (not refuted by the deterministic counterexample), we tighten the upper bound to $1/f(\ell_{k,m}) \le \bar{\eta}_{k,m} \le 1/\gamma_{k,m}$ and prove exact equality $\bar{\eta}_{2,m} = 1/f(\ell_{2,m})$ along a new infinite family $m(m+1) = 5a^2 + 1$ with nonintegral real minimizers $\lambda_{2,m} = \sqrt{a^2 + 1/5}$.

**Attribution:** The binary normalization technique (`REWIRE`) and the exceptional-part dense host originate in Antoniuk–Dudek–Ruciński (`arXiv:2512.23886v1`, Lem. 4.1 / EJC Lem. 17; *JGT* 104 (2023), `arXiv:2204.10738`, Lem. 2.2); the discrete total-edge objective and its continuum $m \to \infty$ limit are due to Antoniuk–Reiher (`arXiv:2410.23868`, Thm. 4.1); distinct optimization variants on path powers are studied in Alcon et al. (`DOI:10.55016/ojs/cdm.v19i3.72392`) and Ellumkalayil–Naduvath (`DOI:10.20429/tag.2021.080203`). The contribution here is the disproof of Conjecture 22, the exact all-parameter fixed-radius constant $\gamma_{k,m}$ and coprime balanced attainment (Theorem 1), the unbounded-radius failure family (Proposition 2), and the sharpened random upper bound and exact nonintegral-$\lambda$ subfamily (Proposition 3).

## Contents

- [`proof.md`](proof.md): Self-contained proofs of the `011200122` counterexample, binary normalization (with full processed-prefix, terminal-split, and suffix-merge invariants), Theorem 1, Proposition 2, Proposition 3, and literature distinctions.
- [`verify_antoniuk_path_power_ramsey.py`](verify_antoniuk_path_power_ramsey.py): Primary zero-dependency pure Python 3.9 exact verifier (finite-path edge verification, exact discrete differences over $2 \le k \le 7, k+1 \le m \le 52$, exact Karp DP for $m = 3..6$, exact integer dual-potential certificates on colour-quotient de Bruijn graphs up to $m = 12$ with $88,574$ states / $265,722$ arcs, Pell families, and `26/26` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_antoniuk_path_power.py`](verify_blind_referee_antoniuk_path_power.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (`25,468` binary-normalization trials including `116` oversized suffix merges, `248` general $(k,m)$ periodic checks, `78,658` exhaustive length-8 colourings, `482` exact Pell pairs up to 2,005 bits, `9` independent Karp + dual-potential tight-cycle certificates across $k=2, m=3..8$ and $k=3, m=4..6$, `12` random-obstruction controls, and `30/30` single-line physical mathematical mutation kills via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_antoniuk_path_power_ramsey.py
python -B -S -O verify_antoniuk_path_power_ramsey.py
python -B -S verify_antoniuk_path_power_ramsey.py --mutate
python -B -S -O verify_antoniuk_path_power_ramsey.py --mutate

python -B -S verify_blind_referee_antoniuk_path_power.py
python -B -S -O verify_blind_referee_antoniuk_path_power.py
python -B -S verify_blind_referee_antoniuk_path_power.py --mutate
python -B -S -O verify_blind_referee_antoniuk_path_power.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_antoniuk_path_power_ramsey.py` | `23f376893330bc31cf6a4f518f94dcec306006564fa4b227cf98e399a782cd51` | `a72fa7d43c303523` (`--mutate`: `2b03052811a4adf6`) | `26/26` |
| `verify_blind_referee_antoniuk_path_power.py` | `3bea96933a0a5dc2876b7d18122f2bca1d4b6baf386ea0e1d4f47a5c366aeeed` | `925107a0eeca1a1e` (`--mutate`: `bf0565c9b096c9cb`) | `30/30` |

Total single-line physical mutations killed across both independent verifiers: **`56/56`**.
