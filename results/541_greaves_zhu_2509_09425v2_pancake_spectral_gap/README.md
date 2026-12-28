# Limiting Spectral Gap of Generalised Pancake Graphs for Every Fixed Modulus (Conjecture 1)

Complete proof of the fixed-colour spectral gap limit conjecture formulated in the undirected setting by Blanco and Buehrle ([arXiv:2408.05349v3](https://arxiv.org/abs/2408.05349v3), Conj. 9(ii); [arXiv:2506.08345v1](https://arxiv.org/abs/2506.08345v1), undirected Conj. 6.2) and restated by Gary Greaves and Hao Zhu, *A note on some spectral properties of generalised pancake graphs*, Discrete Math. **349** (2026), 115102 ([arXiv:2509.09425v2](https://arxiv.org/abs/2509.09425v2), §2.3 Conjecture 1).

## Main Results & Scope Attribution (`proof.md`)

1. **Uniform Fixed-Modulus Limit for All $m \ge 2$ (Theorem).** For the simple undirected $m$-coloured pancake graph $P_m(n)$ ($m, n \ge 2$) of degree $d = q_m n$ ($q_2 = 1$, $q_m = 2$ for $m \ge 3$) with $d I - A = q_m L_{m,n}$ and $g_{m,n} = \min_{f \perp \mathbf{1}} \langle f, L_{m,n} f\rangle / \|f\|^2$, we prove
   $$\lim_{n \to \infty} g_{m,n} = 1 \qquad \text{for every fixed } m \ge 2,$$
   so the unnormalized adjacency spectral gap tends to $1$ for $m = 2$ and to $2$ for every fixed $m \ge 3$ (without claiming a uniform rate in $m$ or addressing directed variants).
2. **Transparent Priority Positioning vs. Prior Finite-Size Results.**
   - **Conjecture 2 (finite-size equality with the one-letter quotient) is already disproved:** Q. Gu's counterexample $(m, n) = (6, 2)$ (full gap $1 < 4 - 2\sqrt{2}$ quotient gap) is recorded in S. A. Blanco ([arXiv:2608.15398v2](https://arxiv.org/abs/2608.15398v2), §5), and J. Nistal ([commit `aa2f3fa`](https://github.com/n1stal/conjecture-lab/commit/aa2f3fa455a9ba206861f2ddacb3fbac14c60e59), `PROOF.md` & `SCALAR_PROOF.md`) classifies exact finite-size equality ($2 \le m \le 5$, or $m = 6, n \ge 7$), which together with Nistal's scalar bounds already implies the limit for $2 \le m \le 6$.
   - **Why $m \ge 7$ remained open:** For every $m \ge 7$, equality fails at every $n \ge 2$, and strict finite-size inequalities below a sequence tending to $1$ give no lower bound on $\liminf_{n \to \infty} g_{m,n}$. Our proof settles all fixed $m \ge 2$ uniformly (including all $m \ge 7$) without relying on the finite-size equality classification.
3. **Proof Architecture (`proof.md` §§2–6):**
   - **Even-modulus bond compression (§3):** Encoding adjacent labels $(A < B)$ by colour difference $\Delta = s_B - s_A \pmod m$ and parity bit $\eta = \mathbf{1}_{B \prec A} + (s_A \bmod 2) \pmod 2$ yields $(n-1)\langle f, L_{m,n} f\rangle \ge n g_{m,n-1}\|f\|^2$ whenever $f$ has zero mean on every bond fibre (automatic for all sectors with $\ge 3$ nonzero charges).
   - **Opposite-pair localization lemma (Lemma 2, §5):** For any fixed $0 \le c < 1$, combining the crossing distance potential $E(x) \ge (1-c)\sum_{a,d} d |x_{a,d}|^2$ with fixed-distance dispersion under containing reversals $x_{a,d}^2 \le (4E(x)+2)/(n+1-a-d)$ and a row/column-$K$ Schur test on $U = \{d \le K\}$ proves $S_U \to 0$ and hence $\liminf_{n \to \infty} p_n(c) \ge 1$.
   - **Sector closure and odd-modulus reduction (§§4, 6):** Parity sectors $\{0, m/2\}$ reduce to $m = 2$, active single/non-cancelling pairs to $b_n(\rho) = 1 + O_\rho(n^{-1})$ (Lemma 1), active cancelling pairs to $p_n(\rho)$ (Lemma 2), and odd $m \ge 3$ to even $2m$ via the $2^n$-to-$1$ colour-reduction covering map ($g_{m,n} \ge g_{2m,n}$).

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof and literature attributions | (see root `SHA256SUMS`) |
| `verify_greaves_pancake_spectral_gap.py` | Primary exact integer/rational verifier (complete regular characteristic polynomials across 12 $(m, n)$ pairs up to dim `3,840`, exact rational bracketing & Sturm/Descartes root isolation certifying Gu's $(6,2)$ gap $1 < 4 - 2\sqrt{2}$, bond-compression incidence counts, signed intertwiners through $n=8$, `34` physical mutations) | `c23045bea986ecaf21d4a9a09c858b4e114366bf3751af2af513ac3e5631dda0` |
| `verify_greaves_pancake_referee.py` | Independent clean-room adversarial exact verifier (full Cayley-vs-Fourier characteristic polynomial equality up to dim `162`, 7 bond-compression models up to `15,552` directed incidences, exact Schur complements & filtration diagonals for $n=2..8$, exact crossing row/column sums & Loewner bounds + rational bisection for $p_n(c)$, $2m \to m$ covering divisibility $P_3 \mid P_6$, `31` physical mutations) | `92fc8dc3c337a493449741d18b7156effada06e1aab00bae66cb19c8c2c2e30e` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_greaves_pancake_spectral_gap.py
python -B -S -O verify_greaves_pancake_spectral_gap.py
python -B -S verify_greaves_pancake_spectral_gap.py --mutate

python -B -S verify_greaves_pancake_referee.py
python -B -S -O verify_greaves_pancake_referee.py
```

- Primary verifier: `34/34` physical mathematical mutations killed (`--mutate` stdout SHA-256 prefix `8a1b0ae88fb1bc5e`; default stdout prefix `1a254c1d8d9568f3`).
- Independent adversarial verifier: `31/31` physical mathematical mutations killed (`stdout` SHA-256 prefix `e7c741e241d3a250`).
- Finite-size verifications serve purely as adversarial diagnostics; the asymptotic theorem for all fixed $m \ge 2$ as $n \to \infty$ rests on the analytic proofs in `proof.md`.
