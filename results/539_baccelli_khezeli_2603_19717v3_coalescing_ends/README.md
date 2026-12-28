# One-Ended Coalescing Walks on Infinite Unimodular Networks (Problem 11.6)

Complete negative resolution of both parts of Problem 11.6 (`prob:crw`) of François Baccelli and Ali Khezeli, *Indistinguishability in One-or-Two-Ended Forests on Unimodular Random Graphs* ([arXiv:2603.19717v3](https://arxiv.org/abs/2603.19717v3)), proved unconditionally for every countably infinite connected locally finite unimodular network and every almost surely irreducible spatial transition kernel—without reversibility, normalizable bias, bounded degrees, finite mean, or aperiodicity.

## Main Results (`proof.md`)

1. **Unconditional One-Endedness of Every Space-Time Component (Theorem 1).** Given a countably infinite connected locally finite unimodular random network $[G, o]$ and a measurable equivariant spatial transition kernel $p_G$ that is almost surely irreducible, choose independent outgoing arrows $A_t(x) \sim p_G(x, \cdot)$ for all $(x, t) \in V(G) \times \mathbb{Z}$. Then almost surely **every** component of the resulting space-time forest is one-ended (without claiming that all components coalesce into one tree).
   - **Direct Slicewise-MTP + Cyclic-Class Collision Proof (Section 2):** Spatial mass transport yields finite indegrees and bijectivity $A_t : S_t \xrightarrow{\sim} S_{t+1}$ on the surviving infinite-past set $S_t$ (Lemma 2, paralleling Eternal Family Trees Prop. 3.12/3.15). Conditional on the environment and past arrows, any two distinct members of $S_t$ in the same spatial cyclic class have strictly positive probability of merging in finite future time (adapting the bridge collision mechanism of Baccelli–Haji-Mirsadeghi–Khaniha [arXiv:2203.13585v2, Prop. 2.3 Eq. (22)] to full spatial slices without recurrence). Bijectivity forces $|S_t| \le d < \infty$, contradicting the nonexistence of nonempty finite equivariant subsets of an infinite unimodular network; hence $S_t = \varnothing$ for all $t$.
2. **Resolution of Problem 11.6 and Sharp Boundary Examples (Section 3).**
   - **Question 1 (Unbounded degrees):** Negative on infinite unimodular networks (removing the uniform degree bound of [arXiv:2603.19717v3, Lemma 3.11(iv)] never creates two-ended components, even with infinite expected root degree). By contrast, finite graphs with unbounded annealed degree (e.g., $K_N$ with $\mathbb{P}(N=n)=2^{2-n}$, $n \ge 3$) yield two-ended forests, demonstrating that infinitude of the network is indispensable.
   - **Question 2 (Stationary heavy-tailed trapping on $\mathbb{Z}$):** Negative for every shift-stationary holding field $1 < b(i) < \infty$ (and extending to $b(i) \ge 1$ with infinite mean), regardless of tail decay.
   - Explicit boundary examples certify that spatial irreducibility and conditional independence across vertices cannot be dropped, and on finite irreducible graphs of period $d$ the forest consists of exactly $d$ two-ended trees.
3. **Finite-Mean Reversible Heat-Kernel Decay and Theorem 1.8 Deduction (Section 4).** For equivariant reversible finite-mean weights $b$ (with an explicit root-dependent alternating-line counterexample showing equivariance cannot be dropped), self-adjoint contraction on $\ell^2(b)$ excludes $\pm 1$ spectral atoms and yields $p^{2n}(o, o) \to 0$; a double-truncation inequality establishes $Z_n = p^n(o, Y_n) \to 0$ in probability, verifying [arXiv:2603.19717v3, Theorem 1.12] on the root's weakly connected parity sheet. We also record how [arXiv:2603.19717v3, Theorem 1.8] combined with time-slice mass transport already covers both finite-mean reversible parts of Problem 11.6, whereas Section 2 removes integrability and reversibility completely.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof, sharpness boundaries, and literature attributions | (see root `SHA256SUMS`) |
| `verify_baccelli_khezeli_coalescing_ends.py` | Primary exact integer/rational verifier (detailed balance, tilted stationarity, return identity, double truncation, independent path sums, parity sheets, merger deficit, finite/periodic windows, infinite-degree law, half-line mass, 43 physical mutations) | `874237dab4a2470f477051509015bb8c83eda9e47874d1fbd4e42eaa8c061775` |
| `verify_baccelli_khezeli_referee.py` | Independent adversarial exact verifier (60 truncation grids, infinite-line exact light cones for bipartite 0..64 and unbounded dyadic Haar traps at 3 roots $n=0..16$, full-occupancy and stationary representative laws for periods $d=1,2,3$ horizons $0..4$, dependent-sign / reducible-translation / irreversible period-3 / geometric-jump diagnostics, 35 physical mutations) | `99ae004557db6f80e0f9d20903ff0f7396bc454f182dd851b7e053f64c0e7c19` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_baccelli_khezeli_coalescing_ends.py
python -B -S -O verify_baccelli_khezeli_coalescing_ends.py

python -B -S verify_baccelli_khezeli_referee.py
python -B -S -O verify_baccelli_khezeli_referee.py
```

- Primary verifier: `43/43` physical mathematical mutations killed (`stdout` SHA-256 prefix `43d73bab628f02a6`).
- Independent adversarial verifier: `35/35` physical mathematical mutations killed (`stdout` SHA-256 prefix `9be6b04207606370`).
- Finite-horizon and finite-state computations serve purely as adversarial diagnostics; all universal assertions over infinite unimodular networks rest on the proofs in `proof.md`.
