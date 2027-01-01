# Ji–Li–Wang Conjecture 5.1: Eventual Period Spectra of Parallel Chip-Firing on Digraphs

## Problem Statement

David Ji, Michael Li, and Daniel Wang (*Annals of Combinatorics* **29**(4), 1155–1175 (2025), DOI `10.1007/s00026-025-00760-3` via Crossref; verbatim wording audited from public `arXiv:2407.15889v1`–`v3`, Conjecture 5.1) asked whether, for every finite directed graph $D$, the minimum eventual period $T_c(D) = \min \bigcup_{N \ge c} S_N$ attainable by parallel chip-firing games with at least $c$ chips stabilizes for large $c$, and whether the limiting period occurs at large exact chip counts $N$. Three distinct symbolic readings arise across `v1`–`v3`: (i) eventual constancy of $T_c(D)$, (ii) exact-total existential realizability $\exists T\,\forall N\gg 0\,\exists x$ of total $N$ with $P(x)=T$, and (iii) universal high-density least-period collapse $\exists T\,\forall N\gg 0\,\forall x$ of total $N$, $P(x)=T$ (explicitly appended in `v1` p. 16, removed in `v2`/`v3`, though `v3` §5 retains the English wording "a possible period of any parallel chip-firing game"). We prove (i) and (ii) with $T = p_*$ (plus the useful-orientation cutoff equality of Corollary 4) and refute (iii) even under a literal universal reading of `v3`.

## Main Results

- **Exact one-jump formula for $T_c(D)$ (`manuscript.md`, Theorem 1 & Lemma 3)**: For each terminal strongly connected component $C$ with positive outdegrees, let $q_C$ be the primitive positive integral generator of $\ker(D_C - A_C^{\mathsf T})$ and $p_C = \max_v (q_C)_v$; set $p_C = 1$ for a singleton sink and $p_* = \min_C p_C$. If $D$ has a zero-outdegree vertex, $T_c = 1$ for all $c$; otherwise $T_c = 1$ for $0 \le c \le M := m - |V|$ and $T_c = p_*$ for all $c > M$. Starting from $x_v = p_C d_v$ on a minimizing terminal component and using monotonicity and $q_C$-translation equivariance of the cumulative firing map $F_x$ yields an explicit periodic orbit of exact least period $p_*$ where maximizing vertices fire every round, proving $p_* \in S_N$ for every sufficiently large exact count $N$ and resolving the additional useful-orientation cutoff equality (Corollary 4).
- **Full period-spectrum stabilization (`manuscript.md`, Theorem 2 & Lemmas 5–6)**: On each positive-outdegree strongly connected terminal component, by a maximum/minimum principle for the periodic drift $g(t) = h(t) - tr - w$, orbits without an always-firing vertex satisfy $N < 2m$ (Lemma 5), while on orbits with an always-firing set $R \neq \emptyset$ the chip counts on $U = V \setminus R$ are uniformly bounded by $2 d_v a_v$ where $a = (I - B_U)^{-1}\mathbf{1}$ (invertible by irreducibility on the component) depends only on that component (Lemma 6). Consequently all periods of $D$ lie in a finite graph-only universe $\{1,\dots,P_D\}$, and for $N \ge |V|(P_D+1)\max(1,\max_v d_v)$ the spectra form an increasing chain $S_N \subseteq S_{N+1}$ that stabilizes to a finite constant set $S_\infty$ with $\min S_\infty = p_*$, generalizing Prisner's Eulerian Theorem 6.1.
- **Refutation of high-density period uniqueness (`manuscript.md`, Section 4)**: An explicit 6-vertex simple strongly connected loopless digraph (a directed 4-cycle coupled to two 2-outdegree feeders) simultaneously realizes least periods $2$ and $4$ at every exact total $N \ge 16$, refuting reading (iii).

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check finite spectra, matrix potentials, parallel-multiarc transitions, and **63 physical single-line source mutations** (`33 + 30`, including 16 core algorithmic faults in `independent_verify_parallel_chip_firing.py`):

```bash
python -B -S verify_parallel_chip_firing.py
python -B -S -O verify_parallel_chip_firing.py
python -B -S verify_parallel_chip_firing.py --mutate
python -B -S independent_verify_parallel_chip_firing.py
python -B -S -O independent_verify_parallel_chip_firing.py
python -B -S independent_verify_parallel_chip_firing.py --mutate
```

## Files

- `manuscript.md`: Complete proof of Theorems 1–2, Lemmas 3, 5–6, Corollary 4, and the 6-vertex multi-period counterexample.
- `verify_parallel_chip_firing.py`: Primary exact replay verifier (476 labelled order-2/3 digraph-total pairs, 97 named spectra, `33/33` single-line physical mutants killed).
- `independent_verify_parallel_chip_firing.py`: Independent zero-shared-code verifier using sparse adjacency dictionaries, explicit parallel-multiarc transition fixture (`0->1` mult=2, `1->0` mult=1), Tarjan terminal SCC condensation, exact `Fraction` Gauss–Jordan nullspace/potential inversion, Lemma 3/5/6 direct checks, Prisner Eulerian check, and `30/30` single-line physical mutants killed (`16` core algorithm mutations across `fire_once`/Tarjan/RREF/Laplacian/odometer + `14` `SPEC` regressions).

## Machine-Checked Core (`Lean 4.34.1`, `PARTIAL_LEAN4_CORE`)

The companion archive `Dir717Lean4.tar.gz` (15,078 B, SHA-256 `76f7c60e23c743b13d0323d7d8b4142988dae12413cd05bc7d14cb017aaf291d`, pure `Init` zero-Mathlib Lake package with declarative `lakefile.toml` and `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]`, 16 LF-only files, `tree_sha256` `08821b0980b73f8177d67863bc871e8302df3a89739dd5cd28758fade622ac5a` under `rel_path:sha256`) formally proves **14 exported theorems** in `Challenge.lean` (`0` errors, `0` warnings, `0` `sorry`/`axiom`/`native_decide`/`Classical.choice`/`_unsafe_rec`; all 14 theorems depend only on `[propext, Quot.sound]`):

- **Exact dynamics & finite-orbit core**: `parallel_step_conserves_chips`, `balance_at_every_time`, `cumulative_odometer_properties`, `orbit_enters_least_cycle`, `surplus_padding_preserves_period`, `theorem1_combinatorial_core`, and the unbounded-quantifier 6-vertex coexistence theorem `section4_counterexample_all_N_ge_16` (all $N \ge 16$);
- **Conditional kernel / high-total lemmas & arithmetic cutoffs**: `strongly_connected_kernel_proportional`, `lemma3_primitive_block_exact`, and `flood_attains_primitive_period` (conditional on a supplied certified primitive kernel $q$); `theorem2_spectrum_monotone_chain` (conditional on $P \le P_D$ and the high-total threshold); `corollary4_useful_cutoffs` and `complete_graph_integer_cutoff` (exact integer arithmetic cutoff identities); plus `section5_certified_benchmarks`.

**Explicit Scope Boundary**: `Dir717Lean4.tar.gz` is strictly `PARTIAL_LEAN4_CORE`: general Perron--Frobenius existence of the primitive kernel $q_C$, Lemmas 5--6, the graph-only period universe bound $P_D$, and full spectrum stabilization remain proved in `manuscript.md`.

### Clean-Room Lean 4.34.1 Reproduction Commands (P1-Hardened)

Because the Lake package name (`Dir717Lean4`) is not itself a Lean module root (the module roots are `Dir717Core` and `Challenge`), pass explicit module names to `leanchecker` rather than invoking bare `lake env leanchecker -v`:

```bash
lake --wfail build Dir717Core Challenge
lake --wfail build Challenge
lake env leanchecker -v $(find Dir717Core -name '*.lean' | sort | sed -e 's/\.lean$//' -e 's@/@.@g') Dir717Core Challenge
```

Native Windows `Lean 4.34.1` clean-room verification (`lake --wfail build Dir717Core Challenge` + `lake --wfail build Challenge` + `lake env leanchecker -v Dir717Core` + `lake env leanchecker -v Challenge`) passed in `12.219s` (`build 7.093s`, peak ws `254.9 MB` / commit `484.5 MB`).

### Exact Artifact Inventory

- `manuscript.md`: `19,706` B, SHA-256 `f1fcc03996b764c3a4debf4cf9f8106b18a660a2973fd1a9e1e327c131e19c4d`
- `verify_parallel_chip_firing.py`: `10,252` B, SHA-256 `83986c88269264484263a642e99d0a2c41dc2e443ee199a416f9dca054667928`
- `independent_verify_parallel_chip_firing.py`: `22,378` B, SHA-256 `d4974606da1ca41776cd8f307326abff2485bef7e5827e1eacc4e2680cd564cc`
- `Dir717Lean4.tar.gz`: `15,078` B, SHA-256 `76f7c60e23c743b13d0323d7d8b4142988dae12413cd05bc7d14cb017aaf291d`
