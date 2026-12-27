# Terai's Variable-Square Equation $x^2 + b^y = c^z$ at $c \equiv 5 \pmod 8$: BHV-Free Complete Closure up to $c \le 2{,}000{,}000$, Elementary Exponent Bound $3^r < 2rc$, and Unbounded-Support Sum-Branch Family $c = 5 \cdot 17^n$

## Target Problem & Exact Scope

- **Problem**: Fix a primitive Pythagorean triple $(a, b, c)$ with $a^2 + b^2 = c^2$, $\gcd(a,b) = 1$, $2 \mid a$, and hypotenuse $c \equiv 5 \pmod 8$. Terai's variable-square conjecture asks whether $(x, y, z) = (a, 2, 2)$ is the unique positive integer solution of $x^2 + b^y = c^z$.
- **Relation to prior work**: Extends the $c \le 720{,}000$ radical criterion and difference-orbit two-prime-power theorem of Xie (`hexagon:2612.07743v1` / `PALOMAR-2026-12-25-000208`, which relies on Bilu–Hanrot–Voutier primitive divisors) to a **completely BHV-free** elementary characterization, proves unbounded prime support on the conjugate sum branch $c = 5 \cdot 17^n$, and exhaustively closes **all $159{,}158$ primitive triples ($85{,}810$ distinct hypotenuses) up to $c \le 2{,}000{,}000$** with zero exceptions. Unbounded general $c \equiv 5 \pmod 8$ remains open (isolated to proper-support squarefull diagonals satisfying the valuation-size system).

## Main Results (`proof.md`)

1. **BHV-Free Elementary Exponent Bound & Terminating Characterization (Lemma 1–3 & Theorem 4)**:
   - Any nonstandard solution satisfies $y = 2r$, $z = 2k$ ($r, k \ge 3$ odd), $v_2(x) = 2$, $b^r < c^k < b^{2r}$, $k < 2r$, and $b^r = |T_k|$ for some primitive representation $c = u^2 + v^2$ ($D = u^2 - v^2$).
   - Diagonal Gaussian binomial valuation lifting gives $r v_p(b) = v_p(D) + v_p(k)$ for every $p \mid D$, yielding the purely elementary bound **$3^r < 2rc$** ($r < 2 \log_3(2c)$) with no logarithmic forms or primitive-divisor theorems.
   - Equal support $S(D) = S(b)$ is ruled out unconditionally by $b^{r-2} \ge 3^{r-2} \ge r$; any proper-support diagonal $D$ with a prime of exact valuation $1$ is ruled out unconditionally by $k \ge 3^{r-1} > 2r$. Hence every surviving candidate must have $S(D) \subsetneq S(b)$ with $D$ squarefull.
2. **Both Conjugate Orbits & Unbounded-$\omega(b_+)$ Sum-Branch Theorem (Theorem 5 & Proposition 6)**:
   - Covers *both* $b_- = |A_1 A_2 - B_1 B_2|$ and $b_+ = A_1 A_2 + B_1 B_2$ for cross-coprime two-prime-power hypotenuses $c = q_1^{e_1} q_2^{e_2} \equiv 5 \pmod 8$ without BHV and without bounding $\omega(b)$.
   - Along the sum branch of $c = 5 \cdot 17^n$ ($n$ odd positive, cf. Xie [5, Prop. 4.4]), proves rigorously that **$\omega(b_+)$ is unbounded** via congruence modulo $M = \prod_{p \mid b_{n_0}} p^{v_p(b_{n_0})+1}$ combined with compact-circle quadrant return of $((4+i)/\sqrt{17})^{2L}$ to preserve exact absolute-value residues.
3. **Complete Zero-Exception Closure up to $c \le 2{,}000{,}000$ (Theorem 7)**:
   - Exhaustively enumerates all $85{,}810$ represented hypotenuses and $159{,}158$ primitive triples (cross-checked fiber-by-fiber against $2^{\omega(c)-1}$), finding exactly $77$ strict-support pairs ($46$ for $c \le 720{,}000$) and **$15$ representation-tagged $(c, b, D, r, k)$ candidates** (across $10$ triples and $6$ distinct $(r,k)$ pairs), every single one eliminated modulo $13$ (nonzero $T_k^2 - b^{2r} \bmod 13$).
   - Independently confirmed by a diagonal-valuation-free square-difference box checking all $2{,}233$ positive integers $c^{2k} - b^{2r}$ (`1,148` for $c \le 720{,}000$) via exact integer square root.
4. **Sharp Rank Criterion & Repeated-Root Clarification (§4)**: Separates the repeated-root case modulo $q$ ($q \mid u \implies \alpha(q) = q$, e.g. $q=7$ in $(76, 357, 365)$) from the distinct-root case ($q \nmid cu \implies \alpha(q) \mid q - \chi_4(q)$), explaining all $46$ historical degenerate exceptions cleanly.

## Honest Scope & Independent Audit

- **Honest boundaries**: Theorem 7 is a finite-range theorem ($c \le 2{,}000{,}000$); full unbounded Terai conjecture at $c \equiv 5 \pmod 8$ remains open at proper-support squarefull diagonals. Credits Terai (1993), Cao–Dong (1998), Bilu–Hanrot–Voutier (2001, Thm. 1.4 & Thm. C/Table 1), Miyazaki (2015, Thm. 3.2), Keskin–Şiar (2021), and Xie (2026).
- **Independent zero-code blind audit**: Audited from the manuscript alone (`MINOR_REVISION`, **`0 P0`, `0 P1`, `4 P2`** — all 4 bibliographic/terminology P2 refinements integrated verbatim into [`proof.md`](proof.md); independently corroborated from scratch via $(f,g)$ parametrization and fiber check across all $159{,}158$ triples, $15$ mod-$13$ candidates, $2{,}233$ nonsquares, and hostile quadrant-return control at $n_0=1, M=5929$).
- **Deterministic zero-float verifier**: [`verify_terai_c5mod8_2m.py`](verify_terai_c5mod8_2m.py) (Python 3.9+ stdlib only, zero floating-point arithmetic, zero `ast.Div`, zero bare `assert`) independently reproduces the full $c \le 2{,}000{,}000$ enumeration and kills **16/16** physical source-file mutants identically under `python -B -S` and `python -B -S -O`.

## Reproduction

```bash
python -B -S verify_terai_c5mod8_2m.py
python -B -S verify_terai_c5mod8_2m.py --mutate
python -B -S -O verify_terai_c5mod8_2m.py --mutate
```

## Priority & Attribution Note

- **Audited commit**: `24268ec21569e2216e8075a46b46a38857d7c491` (`2026-12-26T19:09:06Z`).
- **Relation to W. Xie (25 Dec 2026)**: Our BHV-free elementary exponent bound $3^r < 2rc$, the symmetric two-prime-power deduction covering both conjugate orbits together with the proof that $\omega(b_+)$ is unbounded along $c = 5 \cdot 17^n$, the repeated-root Lucas rank clarification ($\alpha(7)=7$ at $(76,357,365)$), and the exhaustive closure of all $159{,}158$ primitive triples ($85{,}810$ hypotenuses, $15$ mod-$13$-eliminated candidates) up to $c \le 2{,}000{,}000$ build upon and strictly extend W. Xie, *Terai's Conjecture for Primitive Pythagorean Triples with $c \equiv 5 \pmod 8$*, `hexagon:2612.07743v1` (`2026-12-25T11:38:15Z`), `PALOMAR-2026-12-25-000208` (`2026-12-25T17:48:30Z`), Zenodo DOIs `10.5281/zenodo.25627047` (concept) / `10.5281/zenodo.25627048` (v1.0.0) / `10.5281/zenodo.25637528` (v1.0.1), and GitHub `xiewenhan228-create/terai-conjecture-lean4` through `HEAD` `778ed0ac` (`2026-12-25T17:57:04Z`).
- **Subsequent non-overlapping preprint & tracker status**: MathDB `#345299` (`a727be32582e`) remains `open` (`0` solutions). A subsequent conditional preprint by J. Chen (`10.5281/zenodo.25684870`, `2026-12-27T11:14:55Z`, $+57{,}949\text{ s}$ after this commit) treats the fixed-base purely exponential equation $a^x + b^y = c^z$ ($x,y,z \ge 2$) conditionally on the strong Fermat-Catalan classification, which is distinct from Terai's variable-square equation $x^2 + b^y = c^z$.
