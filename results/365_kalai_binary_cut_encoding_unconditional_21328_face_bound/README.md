# Recursive Binary Cut-Chain Encoding in Polytope Face Lattices and Unconditional Exponential Face-Count Lower Bound $2.13284283 \le B_6 < 2.13284284$ for Centrally Symmetric Polytopes

## Target Problem, Main Results, and Volume-Input Boundary

- **Target Problem**: Let $P$ be a convex $d$-polytope ($d \ge 1$) with $N(P)$ nonempty faces (including $P$) and normalized complete flag count $\Phi(P) := \mathcal{F}(P)/d!$. In **G. Kalai** (*Graphs Combin.* **5**, 1989, 389–391; Jerusalem Combinatorics 2020, Problem #5), the weak centrally symmetric conjecture asks for a universal exponential lower bound $N(P) \ge (2 + \varepsilon)^d$ for every centrally symmetric convex $d$-polytope. **A. Bondarenko and D. Poliakova** (`arXiv:2612.40105v1`, Dec. 24, 2026) resolved the weak conjecture by proving $\Phi(P) \le N(P)^4 / (6\sqrt{3})^d$ (Theorem 1) and combining it with **G. Kuperberg** (*Geom. Funct. Anal.* **18**, 2008, 870–892, Cor. 1.6) and **M. Winter** (*A relation between Mahler volume and flag number for convex polytopes*, `arXiv:2610.09990v1`, Cor. 2) to obtain the unconditional lower bound $N(P) \ge (3\sqrt{3}\pi)^{d/4} > 2.01^d$.
- **Main Results (Strictly Using Classical Kuperberg 2008 + Winter 2026 Only)** (`proof.md`, §§2–5):
  1. **Rank-Controlled Lifting Without Modularity & Arbitrary-Depth Binary Cut-Chain Encoding (Lemma 1, Theorem 1, Proposition 1A)**: In any finite graded lattice whose every interval is atomistic, for any $X \le B \le D$ there exists $Y \le D$ with $Y \wedge B = X$, $Y \vee B = D$, and exact rank $\operatorname{rk}(Y) = \operatorname{rk}(X) + \operatorname{rk}(D) - \operatorname{rk}(B)$ (accompanied by a $7$-element graded globally atomistic counterexample showing interval atomisticity is essential). Iterating recursively compresses any $2^\ell - 1$ interior cuts into $\ell$ co-vertex faces of prescribed ranks $\mathbf{s}$ with deterministic meet/join decoding, giving the exact finite fixed-rank inequality
     $$
     \frac{\mathcal{F}(P)}{r!}\, D_r \;\le\; J_{\mathbf{s}}(P)\, f_{[s]}(P)^2 \;\le\; N(P)^{\ell + 2}, \qquad r := d + 1, \quad D_r := \binom{r}{l_1, \dots, l_{2^\ell}} K_L K_R.
     $$
     The surplus-marking variant ($|M| \ge s$) is separated into Proposition 1A: single-rank $f_{[s]}$ fails in general (rank-$5$ Boolean counterexample $15 > 5 = f_{[1]}$), while all-nonempty-face disjointness yields $(\mathcal{F}(P)/r!) D_r^{\mathrm{surp}} \le J_{\mathbf{s}}(P) N(P)^2 \le N(P)^{\ell + 2}$.
  2. **Closed-Form Concave Variational Optimum Across All Cut Profiles (Theorem 2)**: For every $\ell \ge 2$ ($p := \ell + 2$, $m := 2^{\ell - 1} \ge 2$), over the finite union of compact rational cut-and-marking polytopes (including non-palindromic lengths, unequal splits, subdivisions, full valid prefix sums, and surplus markings via upper-tail entropy $g$), the exact limiting exponential rate is
     $$
     C_{\ell + 2} \;=\; \frac{2 Z (1 + t^2)}{t^2}, \qquad Z := m - 1 + 2t + (m - 2)t^2,
     $$
     where $t \in (1, 4/3)$ is the unique positive root of $(m - 2)t^4 + t^3 - t - (m - 1) = 0$.
  3. **Sharpened Same-Power ($p = 4$) Bound, Optimal $p = 6$ Unconditional Bound, and Family-Wide Uniqueness (Corollary 3(1)–(3))**:
     - **$p = 4$ ($\ell = 2$, $3$ cuts)**: $t^3 - t - 1 = 0$, $x_* = t/(1 + 2t)$ solves $5x^3 - 8x^2 + 5x - 1 = 0$ via $(1 + 2t)^3 f(t/(1 + 2t)) = t^3 - t - 1$, giving $C_4 \in [11.45806307, 11.45806308)$ (with explicit rational witness $(u_1, u_2, v_2) = (4, 3, 4)/11$ yielding $C_{\mathrm{rat}}^{11} = 11^{22}/(2^{13} \cdot 3^3 \cdot 7^7) > (6\sqrt{3})^{11}$) and $B_4 \in [2.05971803, 2.05971804)$ — strictly improving Bondarenko–Poliakova at the exact same fourth power.
     - **$p = 6$ ($\ell = 4$, $15$ cuts in $4$ co-vertex faces)**: $6t^4 + t^3 - t - 7 = 0$ and $C_6 \in [59.92847844, 59.92847845)$, proving $\Phi(P) \le N(P)^6 / C_6^d$ for every convex $d$-polytope ($d \ge 1$), and unconditionally (Kuperberg 2008 + Winter 2026 only) for every centrally symmetric convex $d$-polytope ($d \ge 1$):
       $$
       N(P) \;\ge\; B_6^d, \qquad B_6 := \left(\frac{\pi C_6}{2}\right)^{1/6}, \qquad \mathbf{2.13284283 \;\le\; B_6 \;<\; 2.13284284}.
       $$
     - **Uniqueness of $p = 6$**: Exact rational $10^8$-floor certificates for $p \in \{3, 4, 5, 6, 7, 8\}$ together with the simplex tail $C_p \le 2^p \implies B_p \le 2(\pi/2)^{1/8} < 2.13284283$ for all $p \ge 8$ prove that $p = 6$ uniquely maximizes $B_p$ across the entire binary-cut primal/dual fixed-rank $N$-only family (including all geometric interpolations).
  4. **Weighted Tensor Bounds, Antipodal Cross-Polytope Coupling Barrier, and Eulerian Lattice Closure (Propositions 4–5)**: Refines $N^{\ell + 2}$ to $J_P(\mathbf{z}) A_P(w)^2$; proves $J_{C_d^\circ}(\mathbf{1}) / N(C_d^\circ)^\ell \ge 1 - (1 - 2/3^\ell)^d \to 1$ via a uniform ternary-word full-face coupling; proves full axiom closure on finite graded Eulerian lattices via join-filtered Möbius inversion and the adjoined-bottom face-product lattice $\mathcal{L}_1 \boxtimes \mathcal{L}_2$; and records the rank-$3$ $K_{2, 2}$ non-lattice Eulerian poset obstruction.
- **Explicit Attribution and Honest Scope Boundaries**:
  - **Prior attribution**: The $3$-cut / $2$-face encoding, marking-and-disjointness framework, left-shift ratio, Propositions A–C, and simplex-padding tensorization are explicitly credited to **Bondarenko–Poliakova** (`arXiv:2612.40105v1`).
  - **Classical Kuperberg–Winter vs. independent Gaussian-entropy CS bound & conjectural sharp Mahler input**: Our unconditional bound $2.13284283 \le B_6 < 2.13284284$ (Corollary 3(2)) is specifically the unique extremal bound of the **Kuperberg (2008) + Winter (2026) flag–Mahler product route** at integer cut depth $\ell = 4$ ($p = 6$). Note that by an independent Gaussian nearest-point projection entropy route (bypassing flag counts and Mahler volume), **Peiwei Wu and Qian Peng** (*An exponential lower bound for the number of faces of centrally symmetric polytopes*, Zenodo, 15 Dec 2026, `doi:10.5281/zenodo.25230617`, concept `doi:10.5281/zenodo.25229470`) established a strictly larger unconditional centrally symmetric face lower bound $N(P) > (107/50)^d = 2.14^d$, which supersedes Corollary 3(2)'s numerical CS corollary while leaving our **general (not necessarily centrally symmetric) polytope** binary cut-chain encoding, interval-atomistic lifting, universal flag–face inequalities $\Phi(P) \le N(P)^4/C_4^d$ and $\Phi(P) \le N(P)^6/C_6^d$, Kuperberg–Winter $p = 6$ optimality, and pure-`Init` Lean 4.34.1 core completely untouched. We likewise distinguish results assuming the publicly announced sharp symmetric Mahler claim $4^d/d!$ (e.g., `github.com/openai/math`, family `087`, neither assumed nor independently reviewed here), under which Winter Cor. 2 + original Bondarenko–Poliakova Thm. 1 already gives $(12\sqrt{3})^{1/4} > 2.135$ and Bondarenko–Poliakova (p. 2) report a dimension-weighted $2.4^d$ bound.
  - **Open boundaries**: Kalai's full $3^d$ conjecture (including $d = 6$, where $\lceil B_6^6 \rceil = 95 < 127 < 729$), Bárány's linear flag problem, and optimality outside the binary-cut $N$-only family remain open. No absolute priority claim is made beyond bounded public literature comparison as of December 26, 2026.

## Exact Integer-Floor Certificate Table (Scale $10^8$)

| $\ell$ | Cuts $2^\ell - 1$ | Power $p = \ell + 2$ | $\lfloor 10^8 C_p \rfloor$ | $\lfloor 10^8 B_p \rfloor$ |
|---:|---:|---:|---:|---:|
| $1$ | $1$ | $3$ | `200000000` | `146459188` |
| $2$ | $3$ | $4$ | `1145806307` | `205971803` |
| $3$ | $7$ | $5$ | `2783210937` | `212879185` |
| **$4$** | **$15$** | **$6$** | **`5992847844`** | **`213284283`** |
| $5$ | $31$ | $7$ | `12396665732` | `212354114` |
| $6$ | $63$ | $8$ | `25198386991` | `211196432` |

## Files & Reproducible Verification

**Honest separation of proofs and finite checks**: All general combinatorial, variational, tensorization, and Eulerian lattice proofs reside in [`proof.md`](proof.md). The standalone offline script [`verify_kalai_binary_cut_21328.py`](verify_kalai_binary_cut_21328.py) exhaustively checks the $9$ explicit finite Eulerian lattice models ($8$ polytopes plus the non-polytopal two-cycle Eulerian lattice: $5{,}748$ lifting triples, $1{,}274$ cut-chain round-trips, $1{,}725$ Proposition C tests, $174$ left-shift tests), Boolean controls ($40{,}320$ flags of $\Delta_7$ and the canonical $S_{16}$-orbit representative of $\Delta_{15}$), $1{,}538$ marking-profile DP-vs.-enumeration checks and $4{,}092$ subdivisions, all explicit counterexamples ($7$-element globally atomistic lattice, rank-$5$ Boolean surplus $15 > 5$, rank-$3$ $K_{2, 2}$ non-lattice poset), the adjoined-bottom product closure, dimension-weighted tensor bounds, cross-polytope coupling bounds, and all exact rational Machin/bisection certificates for $p = 3..8$ and $p \ge 8$.

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained research paper (Abstract, Sections 1–6 including §6.4 pure-`Init` Lean 4 formal core scope, explicit attribution & volume-input boundary, proofs of Lemma 1, Theorem 1, Proposition 1A, Lemma 2, Theorem 2, Corollary 3(1)–(3), Propositions 4–5, extremal benchmark table, and bibliography) |
| [`verify_kalai_binary_cut_21328.py`](verify_kalai_binary_cut_21328.py) | Standalone offline Python 3.9+ stdlib-only exact integer & `Fraction` verifier (pure 7-bit ASCII, pure LF, $\le 97$ cols, no shebang, zero floats, zero `ast.Div`, zero bare `assert`, zero `Path.write_text`) with `--mutate` executing `47` physical single-site semantic source mutations in isolated temporary files and subprocesses |
| [`KalaiBinaryCut21328Core_Lean4.tar.gz`](KalaiBinaryCut21328Core_Lean4.tar.gz) | Pure-`Init` Lean 4.34.1 formal core archive (`23,800` bytes, SHA-256 `bc17bd3ae5fb24bb5deed05678814dee0654c9756deaaad65c53d70d9d9141e2`): **18 production modules**, **166 public theorems**, **621 environment owners**, zero Mathlib, zero `sorry`, zero custom `axiom`, zero `Classical.choice`, zero `._unsafe_rec` (339 axiom-free + 69 `propext` + 213 `{propext, Quot.sound}`), and `30` physical Lean source mutations |
| [`verify_kalai_21328_lean4.py`](verify_kalai_21328_lean4.py) | Standalone offline Python 3.9+ stdlib-only cold dual-mode (`-B -S` and `-B -S -O`) Lean 4.34.1 build, `leanchecker -v` replay, owner/axiom/raw-`.olean` auditor, and `30/30` physical `.lean` source mutation harness (`11,959` bytes, pure 7-bit ASCII, pure LF, $\le 92$ cols, zero floats, zero `ast.Div`, zero bare `assert`) |

## Pure-`Init` Lean 4.34.1 Formal Core (`KalaiBinaryCut21328Core_Lean4.tar.gz`)

- **Machine-checked theorems (18 modules, 166 public theorems, 621 owners, 0 `Classical.choice`)**:
  - `Kalai.Lift` & `Kalai.Codec`: modularity-free interval-atomistic complement lifting (`escape`, `lifting`, `select_good`, `rank_exact`) and arbitrary-depth binary cut-chain compression with deterministic left-inverse, rank vector, common vertex, and injectivity (`codec`, `strict_codec`, `injective`).
  - `Kalai.Mobius`, `Product`, `ProductOrder`, `ProductGrade`, `Euler`, `Examples`: join-filtered Möbius inversion vs. unfiltered alternating sum (`mobius_of_atoms`, `unfiltered`), full graded lattice and Eulerian row closure of $\mathcal{L}_1 \boxtimes \mathcal{L}_2$ including $1 - (-1)(-1) = 0$ on bottom intervals (`product_graded`, `bottom_interval`, `prod_rows`), the 7-element globally atomistic counterexample (`obstruction`, `interval_fails`), the rank-5 Boolean surplus `15 > 5` (`surplus_counts`), and the finite surplus skeleton (`terminal_bound`, `surplus_skeleton`).
  - `Kalai.Positive`, `Roots`, `Algebra`, `Machin`, `Constants`, `Certificates`, `Ceiling`, `Cuts`, `Stationary`: homogeneous rational substitutions (`numerator`, `shifted`), exact quartic root bisection (`isolates`, `unique_cell`, `unique_root_address`), arbitrary-precision alternating Machin brackets (`atan_encloses`, `angle_identity`, `nested_pi`), family-wide ceiling $C_p \le 2^p$ (`power_cap`), exact $10^8$-scale Dedekind rational lower-cut floors `floor3..floor8` and `sixth_decimal` ($213284283/10^8 \le B_6 < 213284284/10^8$ with explicit strict upper separators), universal family uniqueness `Cuts.unique_max` quantifying over **all** $p \ge 3, p \neq 6$, strict $p = 4$ separation `witness_between`, and stationary first-order balance (`balance`, `tangent`).
- **Honest formalization boundary**: This pure-`Init` Lean 4 core does **not** formalize the identification of the Machin `piCut` series with geometric $\pi$, Stirling/tensor asymptotics, global variational concavity over all cut profiles, or the Kuperberg–Winter volume bridge to $N(P) \ge B_6^d$, which remain proved analytically in `proof.md`.
- **Cross-platform cold dual-mode verification (Linux x86-64 & Native Windows x86-64, Lean 4.34.1 commit `5045d0056413266e57c625dcd7c365b10e377c52`)**:
  - Run `PYTHONUTF8=0 python -B -S verify_kalai_21328_lean4.py` (internally executes two clean isolated cold builds under `-B -S` and `-B -S -O`, replays all 18 modules via `leanchecker -v`, audits all 621 owners and 166 `#print axioms`, scans every `.olean` binary for `_unsafe_rec`, and verifies `30/30` single-site semantic mutations directly in `.lean` proof bodies).
  - Across both Linux x86-64 (CPython 3.9/3.12) and native Windows x86-64 (CPython 3.9.13, `PYTHONUTF8=0`), `-B -S` and `-B -S -O` are byte-identical (`10/10` evidence files, `CR = 0`, `stderr = 0`), and all **8 core mathematical and compiled binary digests** match **100% byte-for-byte between Linux and native Windows**:
    - `counts.txt` (`46 B`): `9421928f65c0a1c9373cccc28c06faae53ec580f3cfe7ad2eeec221a6cddca2c`
    - `source.sha256` (`1,862 B`): `71ed61a9e68e7dd737396ee763b68f06c7033588e01849a6df4aa874de36cdd8`
    - `objects.sha256` (`1,552 B`, all 18 `.olean` binaries): `4dad599a294629b0276c13d4c3b4eeb13c0d537c90df327b13611fadbddc7282`
    - `replay.txt` (`436 B`, `18/18` `leanchecker -v`): `6ee6469618dc6c8d9226f7893234fe2c7799ccf1124b980e98a7fe9719478506`
    - `owners.txt` (`36,113 B`, `621` owners, `0 Classical.choice`): `092ebe20ba377fdd58b9f17e1a1056b9b98cffd88b6edc05e198a19bde177b1c`
    - `public-axioms.txt` (`10,219 B`, `166` public theorems): `b5e2b6d7010102bcfda36f12c7d3ca38352c17db7aa0a9ba62e436c152686273`
    - `mutations.txt` (`6,037 B`, `30/30` Lean mutations rejected): `714e02fe68d0cde245e978b6f7fc0d2786d28467f21ad8c3533d9cf13e276a9d`
    - `mutation-diagnostics.txt` (`13,039 B`): `6dd45e2baafbee321b7dc90d8ce3ac6843d2ea8fcbc41cb4f692c5751ff894c8`
    - Native Windows `stdout` (`950 B`, `version.txt` `caa53883...`): `8c5b7cb880b13ee90560260585f1d187bc83962b183e86b7770a9c06df90a7b6` (Linux `stdout` `950 B`, `version.txt` `355a9a02...`: `c6c53e847b6c4b3ebce29468690b1ce9a8d28741a44bf3f74d4873c6b4a40ade`).

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_kalai_binary_cut_21328.py
PYTHONUTF8=0 python -B -S -O verify_kalai_binary_cut_21328.py
PYTHONUTF8=0 python -B -S verify_kalai_binary_cut_21328.py --mutate
PYTHONUTF8=0 python -B -S -O verify_kalai_binary_cut_21328.py --mutate
```

### Verified Execution Record

Tested on Windows x86-64 under **CPython 3.9.13** (`PYTHONUTF8=0`), comparing `-B -S` and `-B -S -O` byte-for-byte:

- **Script file**: `verify_kalai_binary_cut_21328.py` — `42,971` bytes (`1,303` lines, max width `97 <= 115`, pure 7-bit ASCII, pure LF, Python 3.9 AST validated with `0` floats, `0` `ast.Div`, `0` `ast.Assert`, `0` `Path.write_text`), SHA-256 `d6fc3e8cf5791db291ad8695166f18df41d5d9ba474c01b161f54c1c7580346a`.
- All four runs exited with code `0`, `0` bytes on `stderr`, `0` CR bytes, and byte-identical ASCII/LF `stdout` between `-B -S` and `-B -S -O`:

| Command Mode | `stdout` Bytes | Shared Dual-Mode `stdout` SHA-256 |
|---|---:|---|
| Default (no flags) | `360` | `c40f5ddc12d0320784f5e801b7b6993f77d6406325c13be0e681e5ce8e782cd9` |
| `--mutate` (`47/47` physical source mutants killed) | `393` | `fc7afd02900d012a5971e6789d2f685c8478ea0e7c3432363057dd4735ce6a57` |

Exact `--mutate` `stdout` (identical in `-B -S` and `-B -S -O`, trailing LF):

```text
PRECURSOR: propC=1725 shifts=174
CONSTANTS: B6_floor=213284283 C6_floor=5992847844 C4_floor=1145806307 p6_unique_optimal=True
MODELS: 9 triples=5748 chains=1274 pos_ineq=32/66
DEEP: B8_flags=40320 B16_orbit=1 rank5_surplus=15>5
MARKS: profiles=1538 refinements=4092 first_side=2088
TENSOR: prod_euler=OK mirror=OK cross_coupling=OK extremal=OK
Physical semantic source mutations: 47/47 killed
```
