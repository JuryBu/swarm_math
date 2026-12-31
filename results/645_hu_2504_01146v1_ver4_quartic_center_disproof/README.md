# 645 — Tensor-Square Obstruction to Quartic Central Polynomials in $\mathrm{Ver}_4^+$ (Hu, *J. Algebra* 2026, Conjecture 5.4 / MIT Thesis Conjecture 2.10.4)

## Target Problem

- **Source**: S. Hu, *Lie algebras in $\mathrm{Ver}_4^+$*, *Journal of Algebra* **689** (2026), 112–158 (`doi:10.1016/j.jalgebra.2025.09.038`, `arXiv:2504.01146v1`, Conjecture 5.4) and S. Hu, MIT Ph.D. thesis (2026, `hdl:1721.1/174601`, §2.10.1, Conjecture 2.10.4).
- **Statement**: In the symmetric tensor category $\mathrm{Ver}_4^+$ over a field of characteristic $2$, does every non-invariant $X \in \mathfrak{gl}(V)$ admit a degree-four central element in $U(\mathfrak{gl}(V))$ of the form $\iota(X)^4 + \iota(X^{[2]})^2 + F(\iota(X), \iota(X^{[2]}), \iota(X'))$?

## Main Result

- **Explicit counterexample family for every prescribed degree bound $h \ge 1$ (refuting the non-scalar / nonzero quartic-symbol / surviving-$\iota(X)^4$ reading at $h=4$)**:
  - Let $V = k[t,u]/(t^2, u^{h+1}) \simeq 2\mathbf{1} + hP$ with $D(t)=u, D(u)=0$, and let $X = L_t$ (so $X^{[2]}=0$, $B = X' = L_u \ne 0$, $B'=0$, $[\iota(X),\iota(B)]=0$).
  - On the tensor square $V\otimes V$, the braided diagonal action $T_a = a\otimes 1 + 1\otimes a + D\otimes a'$ satisfies $T_B = u_1+u_2$ and $T_X^2 = u_1u_2$.
  - Testing the single invariant projection $e$ ($e'=0$, necessary for ordinary, braided, and invariant centrality simultaneously) on the single vector $w = 1\otimes u$ produces linearly independent commutators for all $\frac{h(h+3)}{2}$ nonconstant commutative monomials $\iota(X)^i\iota(B)^j$ ($1\le i+j\le h$) via unit-pivot triangular leading terms over $\mathbb{F}_2$ (hence over every field of characteristic $2$).
  - At $h=4$ ($V \simeq 2\mathbf{1}+4P$), all $14$ nonconstant monomials are linearly independent, and the single coordinate $u^2\otimes u^3$ isolates $[T_e, T_X^4]w$ with coefficient $1$ (and $0$ on every other monomial of degree $\le 4$). Consequently, no scalar-coefficient correction of word length $\le 4$ (even depending on $X$) yields a non-scalar central element, and there is no uniform word-length bound across varying $(V,X)$.
  - Adjoining $C = (X')^{[2]} = L_{u^2}$ as an extra word-length-one letter yields $34$ nonconstant triples $(i,j,k)$ ($1 \le i+j+k \le 4$), which collapse via $\iota(C)=\iota(B)^2$ to $24$ pairs $(i, j+2k)$: $(0,0,4)$ already evaluates to $\iota(C)^4 = \iota(L_{u^8}) = 0 \in U(\mathfrak{gl}(V))$, and the remaining $23$ non-vanishing pairs attain commutator rank $22$ on $w = 1\otimes u \in V^{\otimes 2}$ and full rank $23$ on $w_3 = 1\otimes u\otimes u \in V^{\otimes 3}$ (with $u^2\otimes u^3\otimes u$ isolating $\iota(X)^4$).

## Scope and Verification

- **Interpretive scope (`paper.md`, Section 3)**: Separates syntactic pre-cancellation word length, formal nonzero polynomials in free letters $\{S,Q,R\}$ that specialize to scalars on $(V,X)$, and post-specialization non-scalar central values / nonzero quartic filtration symbols / surviving $\iota(X)^4$ terms; derives the $b'a'$ derivative order directly from the braiding (`Hu` MIT thesis p. 70 vs. the commutative $\mathfrak{gl}(P)$ display in `arXiv:2504.01146v1` Section 7.1).
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_ver4_central_poly.py`: 609 ordered matrix-unit exchange relations across 4 small $(m,n)$ cases, free special Lie weights 1--4 (465 PBW relations), exact tensor-square and PBW normal-form rank `14/14` on the 100-generator $h=4$ witness, determinant-1 quartic minor, tensor-cube $V^{\otimes 3}$ enlarged 34-triple certificate (1 identically zero word + `23/23` independent pairs on $1\otimes u\otimes u$), and `36/36` physical single-line source mutations killed via `ValueError: FAIL:` (`--mutate`).
  - `independent_verify_ver4.py`: independent clean-room bitset verifier checking all 609 ordered pairs under both braiding placements plus one-sided order-reversal negative controls, witnesses for $h=1..6$ (full ranks $2,5,9,14,20,27$), determinant-1 quartic minor, and enlarged 34-triple certificates on both $V^{\otimes 2}$ (rank `22`) and $V^{\otimes 3}$ (full non-vanishing rank `23`).

## Files

- `paper.md` — Complete self-contained disproof manuscript.
- `verify_ver4_central_poly.py` — Primary offline verifier (`36/36` physical mutations killed).
- `independent_verify_ver4.py` — Independent clean-room verifier.

## Exact Verification Fingerprints (Dual-Mode `-B -S` & `-B -S -O`, 0 B stderr, LF)

| File | Size (B) | SHA-256 | Dual-Mode Verified Stdout |
| :--- | ---: | :--- | :--- |
| `verify_ver4_central_poly.py` | 21,752 | `45df56b9ec007c78aec2ef208607d41d0b7243a0e4e94840c228fb011e2417ff` | No-arg: `462 B` (`a11382ddbc004ee0...`); `--mutate` (`36/36` physical single-line kills via `ValueError: FAIL:`): `516 B` (`284a9593df289c2d...`) |
| `independent_verify_ver4.py` | 8,595 | `deae444282e6b6940f800cd7eca908a5587097134a5a235ed98dcce74b0c27da` | No-arg: `945 B` (`87fd1ca42d482284...`) |

## Lean 4 Formalization (`Dir645Lean4.tar.gz`)

- `Dir645Lean4.tar.gz` (`12,808 B`, SHA-256 `258475c066f0ee477108268d54b06472523cf5a6d3f793cbf5cc92a405b39cf1`): Self-contained Lean 4.34.1 pure-Init (`PARTIAL_LEAN4_CORE`, zero Mathlib, 12 `.lean` modules + `lakefile.toml` + `lean-toolchain`, 49 handwritten public theorems) formalization of the characteristic-2 tensor-square obstruction core: universal $h \ge 1$ truncated algebra relations on $\mathrm{Fin}(h+1)^2$, four-sector braided tensor-square action ($T_X^2$, $T_X^4$, general powers), unit-pivot isolation of minimal-$r$ bounded monomial support, arbitrary bounded 3-letter word scalar-collapse when commuting with $E$, general characteristic-2 `braidedExchange` ($b'a'$ derivative order), `centerPullback` for arbitrary non-faithful representations, and concrete $h=4$ 14-column/matrix and negative witnesses.
- **Scope boundary**: Certifies the universal $h \ge 1$ constructive $\mathbb{F}_2$ tensor-square obstruction and representation pullback core (`PARTIAL_LEAN4_CORE`); categorical construction of the free enveloping algebra quotient $U(\mathfrak{gl}(V))$ in $\mathrm{Ver}_4^+$ and PBW specialization remain in `paper.md` and the Python checkers.
- Verified natively on Windows (`Lean 4.34.1`, `LEAN_NUM_THREADS=1`, `-j1 -DautoImplicit=false -DwarningAsError=true -Dwarn.sorry=true`) via `lake --wfail build Dir645Core Challenge` (`9.19s`, `495.3 MB`), `Challenge.lean` (`0.17s`), and `lake env leanchecker -v` on `Dir645Core` & `Challenge` (total `15.41s`, zero `sorry`, zero warnings, `49/49` axioms strictly within `{propext, Quot.sound}` with **zero `Classical.choice`**).
