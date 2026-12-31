# Limiting Spectral Gap of Generalised Pancake Graphs for Every Fixed Modulus (Conjecture 1)

Complete proof of the fixed-colour spectral gap limit conjecture formulated in the undirected setting by Blanco and Buehrle ([arXiv:2408.05349v3](https://arxiv.org/abs/2408.05349v3), Conj. 9(ii); [arXiv:2506.08345v1](https://arxiv.org/abs/2506.08345v1), undirected Conj. 6.2) and restated by Gary R.W. Greaves and Haoran Zhu, *A note on some spectral properties of generalised pancake graphs*, Discrete Math. **349**(9) (2026), 115102 ([arXiv:2509.09425v2](https://arxiv.org/abs/2509.09425v2), §2.3 Conjecture 1).

## Main Results & Scope Attribution (`proof.md`)

1. **Uniform Fixed-Modulus Limit for All $m \ge 2$ (Theorem).** For the simple undirected $m$-coloured pancake graph $P_m(n)$ ($m, n \ge 2$) of degree $d = q_m n$ ($q_2 = 1$, $q_m = 2$ for $m \ge 3$) with $d I - A = q_m L_{m,n}$ and $g_{m,n} = \min_{f \perp \mathbf{1}} \langle f, L_{m,n} f\rangle / \|f\|^2$, we prove
   $$\lim_{n \to \infty} g_{m,n} = 1 \qquad \text{for every fixed } m \ge 2,$$
   so the unnormalized adjacency spectral gap tends to $1$ for $m = 2$ and to $2$ for every fixed $m \ge 3$ (without claiming a uniform rate in $m$ or addressing directed variants).
2. **Transparent Priority Positioning vs. Prior Finite-Size Results.**
   - **Conjecture 2 (finite-size equality with the one-letter quotient) is already disproved:** Qiyuan (Alex) Gu's counterexample $(m, n) = (6, 2)$ (full gap $1 < 4 - 2\sqrt{2}$ quotient gap) is recorded in S. A. Blanco ([arXiv:2608.15398v2](https://arxiv.org/abs/2608.15398v2), §5), and J. Nistal ([commit `aa2f3fa`](https://github.com/n1stal/conjecture-lab/commit/aa2f3fa455a9ba206861f2ddacb3fbac14c60e59), `PROOF.md` & `SCALAR_PROOF.md`) classifies exact finite-size equality ($2 \le m \le 5$, or $m = 6, n \ge 7$), which together with Nistal's scalar bounds already implies the limit for $2 \le m \le 6$.
   - **Why $m \ge 7$ remained open:** For every $m \ge 7$, equality fails at every $n \ge 2$, and strict finite-size inequalities below a sequence tending to $1$ give no lower bound on $\liminf_{n \to \infty} g_{m,n}$. Our proof settles all fixed $m \ge 2$ uniformly (including all $m \ge 7$) without relying on the finite-size equality classification.
3. **Proof Architecture (`proof.md` §§2–6):**
   - **Even-modulus bond compression (§3):** Encoding adjacent labels $(A < B)$ by colour difference $\Delta = s_B - s_A \pmod m$ and parity bit $\eta = \mathbf{1}_{B \prec A} + (s_A \bmod 2) \pmod 2$ yields $(n-1)\langle f, L_{m,n} f\rangle \ge n g_{m,n-1}\|f\|^2$ whenever $f$ has zero mean on every bond fibre (automatic for all sectors with $\ge 3$ nonzero charges).
   - **Opposite-pair localization lemma (Lemma 2, §5):** For any fixed $0 \le c < 1$, combining the crossing distance potential $E(x) \ge (1-c)\sum_{a,d} d |x_{a,d}|^2$ with fixed-distance dispersion under containing reversals $x_{a,d}^2 \le (4E(x)+2)/(n+1-a-d)$ and a row/column-$K$ Schur test on $U = \{d \le K\}$ proves $S_U \to 0$ and hence $\liminf_{n \to \infty} p_n(c) \ge 1$.
   - **Sector closure and odd-modulus reduction (§§4, 6):** Parity sectors $\{0, m/2\}$ reduce to $m = 2$, active single/non-cancelling pairs to $b_n(\rho) = 1 + O_\rho(n^{-1})$ (Lemma 1), active cancelling pairs to $p_n(\rho)$ (Lemma 2), and odd $m \ge 3$ to even $2m$ via the $2^n$-to-$1$ colour-reduction covering map ($g_{m,n} \ge g_{2m,n}$).

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof and literature attributions | (see root `SHA256SUMS`) |
| `verify_greaves_pancake_spectral_gap.py` | Primary exact integer/rational verifier (complete regular characteristic polynomials across 12 $(m, n)$ pairs up to dim `3,840`, exact rational bracketing & Sturm/Descartes root isolation certifying Gu's $(6,2)$ gap $1 < 4 - 2\sqrt{2}$, internal + bottom bond-compression incidence counts, signed intertwiners through $n=8$, `34` `MathFailure` `rc=73` physical mutations) | `27fa7e72283e084ffdddb4c1dea16b231bf881f425d08d877e9972fbd3e78e08` |
| `verify_greaves_pancake_referee.py` | Independent clean-room adversarial exact verifier (full Cayley-vs-Fourier characteristic polynomial equality up to dim `162`, 7 bond-compression models up to `15,552` directed incidences, filtration diagonals for $n=2..8$ and explicit high-block Schur eliminations at $n=13, 13, 13, 13, 21, 37$ ($c=-1, -1/2, 0, 1/2, 3/4, 7/8$), exact crossing row/column sums & Loewner bounds + rational bisection for $p_n(c)$, $2m \to m$ covering divisibility $P_3 \mid P_6$, `31` physical mutations) | `92fc8dc3c337a493449741d18b7156effada06e1aab00bae66cb19c8c2c2e30e` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_greaves_pancake_spectral_gap.py
python -B -S -O verify_greaves_pancake_spectral_gap.py
python -B -S verify_greaves_pancake_spectral_gap.py --mutate
python -B -S -O verify_greaves_pancake_spectral_gap.py --mutate

python -B -S verify_greaves_pancake_referee.py
python -B -S -O verify_greaves_pancake_referee.py
```

- Primary verifier: `34/34` physical mathematical mutations killed via `MATH-KILL:` (`rc=73`, `0` raw crashes; `--mutate` stdout SHA-256 prefix `74ebf834557e8243`; default stdout prefix `48ce4b1a3cc89125`).
- Independent adversarial verifier: `31/31` physical mathematical mutations killed (`stdout` SHA-256 prefix `e7c741e241d3a250`).
- Finite-size verifications serve purely as adversarial diagnostics; the asymptotic theorem for all fixed $m \ge 2$ as $n \to \infty$ rests on the analytic proofs in `proof.md`.

## Native Windows Lean 4.34.1 Machine Verification (`PARTIAL_LEAN4_CORE`)

- **Scope Boundary (strictly `PARTIAL_LEAN4_CORE`, not end-to-end `FULL`)**: `Dir541Lean4.tar.gz` (`21,434 B`, SHA-256 `83d1777e458e5daa33ebe9fd5960e2f755380bbe8804c2bbcb8953d430b8f15c`, `11` source files, ZERO Mathlib) formally certifies **127 public theorems** across **9 Lean modules** (`109` in seven topical `Dir541Core/*.lean` modules, `1` in root `Dir541Core.lean`, and `17` re-exports in `Challenge.lean`) covering arbitrary-dimension signed intertwiners, colored-prefix covering energy, rational single-letter spectral gap bounds, negative-end triple sum-of-squares certificates, Gu's `(6,2)` Fourier block lower bound and witness, and corrected quadratic/pair inequalities. The asymptotic limit $\lim_{n\to\infty} g_{m,n} = 1$ across all fixed $m \ge 2$ remains in the analytic proof `proof.md`.
- **Archive Configuration & Author-Submitted Windows `Lean 4.34.1` Receipt (`LEAN4_NATIVE_PASS`)**: The archive's `lakefile.toml` configures `moreLeanArgs = ["-j1", "-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true"]` (exact TOML order). The author-submitted Windows receipt `verify_receipt_Dir541Lean4.json` (`29,411 B`, SHA-256 `99ddbccffd7e77921056879ee133c9bf489cccaaa7922dca3cfb3e06bf1d8a86`) records `tree_sha256` `73646652f8ed57f4595759db140c32726cc01ac8c4a5566ab3e2ba28066f33c0` across `11` archive files, `errors=[]`, `warnings=[]`, `code_hits=[]`, `raw_comment_hits_count=0`, total elapsed `17.594s`, and peak commit `532.8 MB`: `lake --wfail build Dir541Core Challenge` (`rc=0`, `11.219s`; `stderr_tail` contains only Lake's two informational manifest/toolchain lines), `lake --wfail build Challenge` (`rc=0`, `0.156s`, `stderr_tail=""`), `lake env leanchecker -v Dir541Core` (`rc=0`, `5.0s`, `stderr_tail=""`), and `lake env leanchecker -v Challenge` (`rc=0`, `1.172s`, `stderr_tail=""`). All `127/127` reported theorems use strictly standard axioms with **zero `Classical.choice`** (`4` `[]`, `1` `[Quot.sound]`, `7` `[propext]`, `115` `[Quot.sound, propext]`).
