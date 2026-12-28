# Hibi–Seyed Fakhari (arXiv:2607.18679v2) Conjecture 2.4: Characteristic-Independent Counterexamples of Orders 12 (Pentagon Face Lattice) and 11 to Linear Presentation of Nonmodular Join–Meet Ideals

## Problem Statement

In Takayuki Hibi and Seyed Amin Seyed Fakhari, *Regularity and depth of binomial ideals arising from combinatorics* (`arXiv:2607.18679v2`, Section 2, Conjecture 2.4), the authors conjecture that the join–meet ideal
$$I(P) = (x_a x_b - x_{a \wedge b} x_{a \vee b} : a \parallel b) \subseteq K[x_a : a \in P]$$
of any finite **nonmodular** lattice $P$ is **not linearly related** (i.e., not linearly presented: $\beta_{1,j}(I(P)) \ne 0$ for some $j \ge 4$). While their Theorem 2.13(2) establishes nonlinearity whenever the cover graph of the proper part is neither a cycle nor a path, Conjecture 2.4 imposes no such restriction.

## Main Results (`proof.md`)

We unconditionally refute Conjecture 2.4 over **every** field $K$ (arbitrary characteristic):

1. **The 12-Element Pentagon Face Lattice Counterexample (Sections 1–3, Theorem 1)**:
   - Let $P$ be the $12$-element face lattice of a convex pentagon (empty face $b$, $5$ vertices, $5$ edges, whole polygon $t$). It contains an explicit $N_5$ sublattice $\{b, v_0, e_0, v_3, t\}$ and is therefore nonmodular.
   - Via direct Buchberger completion ($35$ quadrics + $11$ cubics) and two monic integral Schreyer lifts ($F_3 \to F_2 \to F_1 \to S$) followed by **unimodular $\pm 1$ unit-pivot elimination** over $\mathbb{Z}$ (zero residual matrix at every shift $d = 2 \dots 7$), we prove that over **every** field $K$,
     $$\beta_{0,2}(I(P)) = 35, \qquad \beta_{1,3}(I(P)) = 149, \qquad \beta_{1,j}(I(P)) = 0 \quad (\forall j \ne 3),$$
     with exact universal ranks $r_2(3) = 11$, $r_3(4) = 96$, $r_3(5) = 40$ (also cross-checked over $\mathbb{Q}$ and $\mathbb{F}_p$ for $p \in \{2, 3, 5, 7, 11\}$).
   - **Independent Signed-Graph Integral Certificate**: Computing fundamental cycle bases of the monomial replacement graphs in degrees $3, 4, 5$ gives exact ranks $\dim Z_3 = 149$, $\dim Z_4 = 1{,}528$, $\dim Z_5 = 8{,}625$, with unimodular unit-pivot saturation $\dim(S_1 Z_{d-1}) = \dim Z_d$ at $d = 4, 5$ over $\mathbb{Z}$ (and $\mathbb{F}_2$), matching [1, Lemma 2.8]'s $\operatorname{reg}(I(P)) = 4$ bound.
   - **Singular Verification**: Direct execution of the incidence script in Debian Singular 4.4.1 confirms `149` minimal first syzygies and `0` nonlinear syzygies.
   - **Why $N_5$'s Quartic Syzygy Does Not Inherit**: Explained precisely via Dinu–Ene–Hibi [2, Proposition 2.1]—$\{b, v_0, e_0, v_3, t\}$ is an ordinary sublattice, not an induced sublattice, because outside vertices $v_1, v_4$ satisfy $v_1 \wedge v_4 = b$ and $v_1 \vee v_4 = t$.
2. **Sharp Minimum Order 11 (Section 4)**:
   - Adjoining a single element $u$ ($b < u < t$, incomparable with all proper faces) to the $10$-element face lattice of a square yields an **$11$-element nonmodular counterexample** $P_{11}$ with $\beta_{0,2}(I(P_{11})) = 28$, $\beta_{1,3}(I(P_{11})) = 102$, and $\beta_{1,j}(I(P_{11})) = 0$ ($\forall j \ne 3$) over **every** field $K$.
   - Exhaustive screening of all $7{,}367$ unlabeled finite lattices of orders $5$–$10$ (Malandro's catalog) shows no nonmodular lattice of order $\le 10$ is linearly presented over any field, proving $11$ is the exact minimum order.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `0 P1`, and `2 P2`** (`MINOR_REVISION`, `NOVELTY_STATUS: CLEAN` across all searched sources through `2026-12-28 UTC`), both P2 items fully resolved in `proof.md`:
- **P2-1**: Replaced "published-on-arXiv" with "`arXiv` v2", explicitly noted the scope of [1, Theorem 2.13(2)] (excluding cycles/paths) vs. Conjecture 2.4, and clarified that [1, Lemma 2.6] uses a different variable order.
- **P2-2**: Cited Dinu–Ene–Hibi [2, Proposition 2.1] explicitly in Section 3.2 and exhibited the outside pair $(v_1, v_4)$ showing that $\{b, v_0, e_0, v_3, t\}$ is not an induced sublattice.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_hibi_2607_18679v2_pentagon_lattice.py` | 22,007 | `05ccacee8825e1724e6cba89ba38094c7c3b252980d939843d623d67a0ba40fb` | Independent Gröbner–Schreyer complex ($F_1, F_2, F_3$) with integral unit-pivot elimination, universal $\beta_{0,2}=35, \beta_{1,3}=149, \beta_{1,\ge 4}=0$, and binary monomial-graph cycle saturation $d=3,4,5$ (`308 B`, SHA-256 `bcadb698496c25b2...`) + **`43/43`** physical single-line mutations killed byte-identically (`--mutate`, `2,712 B`, SHA-256 `5a41a1ddc06ae499...`) |
| `verify_hibi_2607_18679v2_referee.py` | 23,778 | `b5695054654b4b888037b6acb9d276bb4868025297fbbe5ad382a42172b0ca30` | Clean-room independent Gröbner–Schreyer over $\mathbb{Z}$, $\mathbb{Q}$, and $\mathbb{F}_p$ ($p=2,3,5,7,11$), signed integral graph cycle unit-pivot ranks ($149, 1528, 8625$), Singular incidence audit, $11$-element minimal counterexample ($28$ quadrics, $102$ cubic syzygies) + **`51/51`** physical single-line mutations killed byte-identically (`438 B`, SHA-256 `fb73746779b8fef2...`) |

Total independent dual-mode physical single-line mathematical mutations killed across both verifiers: **`94 / 94`** (`0` survivors).

```sh
python -B -S verify_hibi_2607_18679v2_pentagon_lattice.py
python -B -S -O verify_hibi_2607_18679v2_pentagon_lattice.py --mutate
python -B -S verify_hibi_2607_18679v2_referee.py
python -B -S -O verify_hibi_2607_18679v2_referee.py
```
