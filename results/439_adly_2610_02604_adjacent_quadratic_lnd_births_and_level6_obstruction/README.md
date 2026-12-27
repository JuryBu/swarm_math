# Adjacent-Quadratic Triangular Derivations (`arXiv:2610.02604v2`): Shifted Birth Spectrum, Exact Level-Five Normal Basis, Pole-Resonance Dependence, and Level-Six Quadratic Obstruction

## Target Problem
Ahmed M. Adly, [*Invariant Rings of Adjacent-Quadratic Triangular Derivations*](https://arxiv.org/abs/2610.02604v2) (`arXiv:2610.02604v2`, `math.AC` / `math.RA`, updated `2026-10-08`), addressing the open problems in §§15, 21 and Appendices A, F, G, N:
- **Conjectures 21.5 & A.14** (birth-spectrum transport under the variable shift $a_i \mapsto a_{i+1}$);
- **Conjecture N.1 & Remark 15.2 / Remark N.9** (exact leading-coefficient ideals, odd-degree $q$-envelope, and cubic-top ideal $(p^6 q^8)$ at level $N=5$);
- **Definition 21.1 pole-coordinate independence** (under the normalized-residue convention of Appendices I and J);
- **Level $N=6$ beyond Remark G.8** (testing the family-wide analogue of Conjecture N.1 at Lemma F.1's pole $W_6$, and computing the linear-denominator module $\mathcal{M}_m$ for $m = 14, 15, 16$).

## Main Results (`proof.md`)
1. **Tail-Ring Transport vs. Full-Ring Failure (Proposition 1 & §5)**:
   - Under the literal tail shift $a_i \mapsto a_{i+1}$ (building on Adly's tail isomorphism, Theorem 21.4), indecomposability, axial filtration, and transported top ideals are preserved uniformly across all $n$, resolving Conjectures 21.5 and A.14 as stated for the tail ring $B_{n+1}^{D_{n+1}}$.
   - In contrast, the stronger full-ring interpretation fails immediately at $N = 5 \to 6$: both exceptional indecomposables $\varphi(H)$ at bidegree $(10,24)$ (nullity `8`, product rank `8`) and $\varphi(T)$ at bidegree $(18,46)$ (nullity `39`, product rank `39`) decompose as exact integer-weighted sums of positive-degree products in $A_6^{D_6}$, certified by explicit 3-term product identities.
2. **Independent Two-Prime Descent & Exact Binary Normal Basis at $N = 5$ (Theorem 2 & Corollary 3)**:
   - Without invoking Adly's global closure Theorem 13.4 or Corollary 14.3, a self-contained two-prime residue descent at $p$ (degree-4 minimal polynomial) and $q$ (degree-2 extension) proves the free $K$-module decomposition $A_5^{D_5} = \bigoplus_{m \ge 0} K F^i H^j T^k$ ($m = 4k + 2j + i$, $i, j \in \{0,1\}$) and the exact axial leading-coefficient ideal $\operatorname{LC}_m(A_5^{D_5}) = (p^{2i+4j+6k} q^{4i+4j+8k})$ for every $m \ge 0$.
   - This simultaneously settles the previously open odd-degree $q$-envelope bound $4\lceil m/2 \rceil$ (Remark 15.2) and proves $\operatorname{LC}_3 = (p^6 q^8)$ across *all* weights (extending Remark N.9's bounded weight census `38..60`; independently verified on full filtered matrices at weights `38, 61, 62` with cubic-top image dimensions `1, 166, 185`).
3. **Failure of Unrestricted Pole-Element Independence (§3)**:
   - Under the normalized-residue convention of Appendices I and J (comparing uniformizer-trivialized coefficients $(\pi^e W)\bmod\pi$ over $\operatorname{Frac}(\text{tail kernel}/(\pi))$), the Fibonacci-weight homogeneous (non-bihomogeneous) monic translation $W' = W + V^4/(p^3 q^5)$ preserves the same local slice $x$ ($D(x)=pq$, normalized $x/(pq)$) and pole primes $\{p,q\}$, yet changes pole orders from $(2,4)$ to $(3,5)$ and collapses the resonance degree pair from $(4,2)$ to $(1,1)$. Fixed-pole-order translations preserve residue degrees.
4. **First Level-Six Quadratic Birth & Linear-Denominator Module at Degrees `14, 15, 16` (Theorem 4 & §6)**:
   - For the exact Lemma F.1 coordinate $W_6 = F_0^{(6)}/(p^4 q^8)$, the exact pole orders are $(e_p, e_q) = (4, 7)$ (one factor of $q$ cancels) and both normalized residues lie in $\operatorname{Frac}(K_6/(\pi))$ (resonance degrees $(1,1)$). Nevertheless, an explicit **63-term integral invariant** $Q \in A_6^{D_6}$ of ordinary degree `14`, Fibonacci weight `38`, and $a_0^2$-leading coefficient $8100000 p^6 q^6$ is strictly indecomposable modulo positive products and axial-linear invariants (bidegree $(14,38)$: `458` monomials, rank `447`, nullity `11`, product span rank `10`, appending $Q$ raises rank to `11`).
   - Degree `14` is the *first* quadratic birth in $A_6^{D_6}$, yielding **five** independent quadratic indecomposable directions at weights `38, 40, 42, 42, 46` (full kernel dimensions for ordinary degrees `0..16`: `1, 2, 5, 8, 14, 20, 30, 41, 60, 82, 114, 151, 200, 256, 331, 420, 533`), refuting any family-wide extrapolation of Conjecture N.1 to level six.
   - Moving past Remark G.8's degree-`13` barrier, exact primitive integer elimination certifies the level-six linear-denominator module dimensions at $m = 14, 15, 16$ as `93` (`0` new), `124` (`2` new of coefficient weights `29, 31`, lifted supports `86, 93`), and `164` (`1` new of coefficient weight `34`, lifted support `115`), and exhibits the explicit degree-`9` syzygy $V(p^4 q^3) - q^2(p^4 q V) = 0$.

## Priority & Attribution Note
- **External Audit Window**: Independently audited through `2026-12-27` across arXiv, OpenAlex, DataCite/Zenodo, HAL, aiXiv, Palomar, AFTD, AIRR, GitHub (`trureturing`, `trureturing-experiments`, `open-math-agents`, `solved-conjectures`, `formal-conjectures`), HexagonMath, IsItSolved, ColdHarvest, MathDB, and Expositions.
- **Prior-Art Delineation**: Adly's `arXiv:2610.02604v2` already establishes the tail isomorphism (Theorem 21.4), level-five global generation and presentation relations (Theorem 13.4, Corollary 14.3), even-degree $q$-envelope (Theorem 15.1), lower $p$-envelope (Theorem 15.5), §19 control example, and level-six denominator-module counts through $m \le 13$ (Theorems G.6–G.7, leaving $m = 14$ open in Remark G.8). Our results build transparently on these foundations; no unbounded presentation or finite-generation theorem at level $N=6$ is claimed.
- **Apparent OMA Collision Disproved**: `lefttosolve2/open-math-agents` PR `#119407` (`proofs/arxiv-2610.02604.lean`, merged `2026-12-01`) carries the paper's arXiv ID and a "proved" badge, but its formal statement (as documented in OMA issue `#169089`) formalizes only Adly's already-proved elementary $N=3$ flow identity (**Theorem 3.2**), not any §21 / Appendix N open problem or level-six computation.

## Files
- `README.md`: Overview, results summary, priority/attribution note, and verification record.
- `proof.md`: Self-contained pure-English manuscript with complete proofs, explicit 63-term integer witness $Q$, and exact elimination algorithm.
- `verify_adly_2610_02604_lnd.py`: Self-contained Python 3.9+ stdlib-only exact-integer verification script (`21,117` bytes, `584` lines, max width `107`, pure 7-bit ASCII, pure LF, no shebang, zero floats, zero `ast.Div`, zero `.bit_count()`).

## Verification
```sh
PYTHONUTF8=0 python -B -S verify_adly_2610_02604_lnd.py
PYTHONUTF8=0 python -B -S -O verify_adly_2610_02604_lnd.py
PYTHONUTF8=0 python -B -S verify_adly_2610_02604_lnd.py --mutate
PYTHONUTF8=0 python -B -S -O verify_adly_2610_02604_lnd.py --mutate
```

**Verified Execution Record (Windows x86-64, CPython 3.9.13, `PYTHONUTF8=0`)**:
- Source file `verify_adly_2610_02604_lnd.py`: `21,117` bytes, SHA-256 `d267ce9754d5f9c1f674f176e80d34bb8c50e8ed7c2e80328b9a847c36a2dcc0`.
- Default run (`-B -S` and `-B -S -O`): exit code `0`, `0` bytes on `stderr`, byte-identical `458`-byte ASCII/LF `stdout`, SHA-256 `04458d61e9330c7aa042ff5ab2b950077b7817c139101cefec82351bc2047b7c`.
- Physical source mutation audit (`-B -S --mutate` and `-B -S -O --mutate`): exit code `0`, `0` bytes on `stderr`, **`32/32` physical source mutants killed** (`0` survivors), byte-identical `42`-byte `stdout`, SHA-256 `4721c2c413de9e615da5942dda6fe6fb136339e033f7d01c93c9db77f9c6e1ad`.
- Independent zero-code blind-audit verifier (written from scratch without inspecting `verify_adly_2610_02604_lnd.py`): confirmed all theorems, ranks, `63`-term witness $Q$, five quadratic directions `[38, 40, 42, 42, 46]`, level-six denominator counts `93 / 124 / 164`, and level-five weight `38/61/62` cubic-top images `1 / 166 / 185` with **`30/30` physical source mutants killed** (`0` survivors) across both `-B -S` and `-B -S -O`.
