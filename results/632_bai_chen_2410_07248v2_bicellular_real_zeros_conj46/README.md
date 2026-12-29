# Minimal Order-18 Disproof, Infinite Subdivision Family, and Hook-Class Theorem for Transitive Two-Class Cycle Polynomials (Bai–Chen, `arXiv:2410.07248v2`, Conjecture 4.6)

- **Target Source**: Zi-Wei Bai and Ricky X. F. Chen, *Genus distribution polynomials for bicellular bicolored maps all with real zeros*, `arXiv:2410.07248v2` (2025), **Conjecture 4.6** (p. 17; also testing Conjecture 4.7 through $n \le 18$ and correcting the printed connected $(3,3,2)$ example on p. 17).
- **Status**: Complete disproof of Conjecture 4.6 with exact minimality & uniqueness at $n=18$, an infinite counterexample family for all $n=24+2k$, and a positive imaginary-root theorem for arbitrary hook classes; passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 2 P2`**, both P2 refinements incorporated into `proof.md`).

## Main Results (`proof.md`)

1. **Exact Minimal Order-18 Disproof of Conjecture 4.6 (Theorem 1)**:
   An exhaustive exact-integer census of all `181,720` unordered partition pairs $(a,b)$ for $n = 1, \dots, 18$ (`20,177` empty connected classes) proves that **no counterexample exists for $n \le 17$**, and at the exact minimum order **$n = 18$** there are precisely **two** unordered counterexample pairs:
   $$
   ((9,9),(6,6,6)) \quad (\text{degree } 7 \text{ in } y=x^2,\text{ only } 5 \text{ negative real roots}),
   $$
   $$
   ((6,6,6),(5,5,4,4)) \quad (\text{degree } 6 \text{ in } y=x^2,\text{ only } 4 \text{ negative real roots}).
   $$
   Both pairs are automatically transitive (disjoint proper subset-sum sets), certified by exact Murnaghan–Nakayama character expansions and primitive integer Sturm chains. Both still satisfy Conjecture 4.7 (no failure of Conjecture 4.7 occurs through $n \le 18$). In addition, the connected $(3,3,2)$ polynomial is $648x^2 + 360x^4$ over $1120$ (the printed $x^6$ term on p. 17 of [1] exceeds the connected Euler bound $8+2-3-3=4$).
2. **Infinite Counterexample Family (Theorem 2)**:
   For every $k \ge 0$, $a = (13,11,2^k)$ and $b = (2^{12+k})$ on $n = 24 + 2k$ letters satisfy $P^\bullet \propto x^2 Q_3(x^2)$ with $\deg Q_3 = 5$ and only $3$ negative real roots, proved via labeled bivalent-chain subdivision with exact lift multiplicity $\binom{k+11}{11}k!2^k$ (the base enumerator $k=0$ matches Goulden–Slofstra Theorems 1.2 & 1.4).
3. **Hook-Class Imaginary-Root Theorem (Theorem 3)**:
   Whenever either cycle type is an arbitrary hook $(d, 1^{n-d})$ ($1 \le d \le n$), the transitive two-class polynomial is either identically zero or has all zeros purely imaginary (hence nonzero coefficients log-concave and unimodal), proved via first-return deletion, collinear-root Gauss–Lucas derivatives, reciprocity, and Stanley's vertical-line theorem.

## Independent Dual Verification Suite (`67/67` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr):

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_bai_chen_bicellular_real_zeros.py` | Author verification suite (exact Murnaghan–Nakayama, integer Sturm chains, connected inversion, surgery, hook theorem) | `32 / 32` |
| `audit_verify_bai_chen_bicellular_real_zeros.py` | Independent clean-room blind-referee verification suite (full `181,720`-pair `--census` through $n \le 18$, $S_8$ exhaustive $(3,3,2)$ check, Goulden–Slofstra 14-point match, $k=0,1,2$ lifts, 240 hook direct checks) | `35 / 35` |
| **Combined** | **Dual zero-shared-code offline suite** | **`67 / 67`** |

### Reproduction Commands

```bash
python3 -B -S verify_bai_chen_bicellular_real_zeros.py
python3 -B -S -O verify_bai_chen_bicellular_real_zeros.py
python3 -B -S verify_bai_chen_bicellular_real_zeros.py --mutate
python3 -B -S -O verify_bai_chen_bicellular_real_zeros.py --mutate

python3 -B -S audit_verify_bai_chen_bicellular_real_zeros.py
python3 -B -S -O audit_verify_bai_chen_bicellular_real_zeros.py
python3 -B -S audit_verify_bai_chen_bicellular_real_zeros.py --mutate
python3 -B -S -O audit_verify_bai_chen_bicellular_real_zeros.py --mutate
python3 -B -S audit_verify_bai_chen_bicellular_real_zeros.py --census
```
