# Minimal Order-18 Disproof, Infinite Subdivision Family, and Hook-Class Theorem for Transitive Two-Class Cycle Polynomials (Bai--Chen, `arXiv:2410.07248v2`, Conjecture 4.6)

- **Target Source**: Zi-Wei Bai and Ricky X. F. Chen, *Genus distribution polynomials for bicellular bicolored maps all with real zeros*, `arXiv:2410.07248v2` (2025), **Conjecture 4.6** (p. 17; also testing Conjecture 4.7 through $n \le 18$ and correcting the printed connected $(3,3,2)$ example on p. 17).
- **Status**: Complete disproof of Conjecture 4.6 with exact minimality & uniqueness at $n=18$, an infinite counterexample family for all $n=24+2k$, and a positive imaginary-root theorem for arbitrary hook classes; backed by two independent offline Python verifiers (`32 + 35 = 67` single-line physical mutations rejected, itemized transparently by category below) and a pure-`Init` `Lean 4.34.1` discrete core (`PARTIAL_LEAN4_CORE`, `4/4` exported theorems depending only on `['propext']`).

## Main Results (`proof.md`)

1. **Exact Minimal Order-18 Disproof of Conjecture 4.6 (Theorem 1)**:
   An exhaustive exact-integer census of all `181,720` unordered partition pairs $(a,b)$ for $n = 1, \dots, 18$ (`20,177` empty connected classes, `161,543` nonempty) proves that **no counterexample exists for $n \le 17$** (`107,415` pairs), and at the exact minimum order **$n = 18$** (`74,305` pairs) there are precisely **two** unordered counterexample pairs:
   $$
   ((9,9),(6,6,6)) \quad (\text{degree } 7 \text{ in } y=x^2,\text{ only } 5 \text{ negative real roots}),
   $$
   $$
   ((6,6,6),(5,5,4,4)) \quad (\text{degree } 6 \text{ in } y=x^2,\text{ only } 4 \text{ negative real roots}).
   $$
   Both pairs are automatically transitive (disjoint proper subset-sum sets), certified by exact Murnaghan--Nakayama character expansions and primitive integer Sturm chains. Both still satisfy Conjecture 4.7 (no failure of Conjecture 4.7 occurs through $n \le 18$; no claim is made for $n > 18$). In addition, the connected $(3,3,2)$ polynomial is $(648x^2 + 360x^4)/1120$ (the printed $3x^6$ term on p. 17 of [1] exceeds the connected Euler bound $8+2-3-3=4$).
2. **Infinite Counterexample Family (Theorem 2)**:
   For every $k \ge 0$, $a = (13,11,2^k)$ and $b = (2^{12+k})$ on $n = 24 + 2k$ letters satisfy $P^\bullet \propto x^2 Q_3(x^2)$ with $\deg Q_3 = 5$ and only $3$ negative real roots, proved via labeled bivalent-chain subdivision with exact lift multiplicity $\binom{k+11}{11}k!2^k$ (the known $(13,11)$ base enumerator $k=0$ matches Goulden--Slofstra Theorems 1.2 & 1.4, JCTA 117(3), 272--288 (2010)).
3. **Hook-Class Imaginary-Root Theorem (Theorem 3)**:
   Whenever either cycle type is an arbitrary hook $(d, 1^{n-d})$ ($1 \le d \le n$), the transitive two-class polynomial is either identically zero or has all zeros purely imaginary (hence nonzero coefficients log-concave and unimodal), proved via first-return deletion, collinear-root Gauss--Lucas derivatives, reciprocity, and Stanley's vertical-line theorem.

## Dual Offline Verification Suite (`32 + 35 = 67` Single-Line Physical Mutations)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr, non-zero exit on invalid CLI arguments):

| Script | Scope Verified | Single-Line Physical Mutation Breakdown |
|---|---|---|
| `verify_bai_chen_bicellular_real_zeros.py` | Exact Murnaghan--Nakayama characters, connected inversion (default full scan through $n \le 12$, `--full` through $n \le 18$), primitive integer Sturm chains, Wick surgery, hook symbol checks | `32 / 32` core algorithm mutations (`32` unique single-line anchors across `31` distinct source lines — `#11` and `#13` apply distinct edits to line `103` — all rejected strictly by mathematical `ValueError` assertions, `0` `RecursionError` catches) |
| `audit_verify_bai_chen_bicellular_real_zeros.py` | Independent implementation: full `181,720`-pair `--census` through $n \le 18$, $S_8$ exhaustive $(3,3,2)$ check, pairing-recursion cross-check for $(13,11)$ and $k=0,1,2$ subdivision lifts, `240` hook direct checks through $n \le 7$ | `35 / 35` single-line mutations: `29` algorithm/enumeration mutations (`#1--#29`) + `6` reference-oracle regression mutations (`#30--#35`) |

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

## Machine-Checked Discrete Core (`Lean 4.34.1`, `PARTIAL_LEAN4_CORE`)

The companion archive `Dir632Lean4.tar.gz` (`11,901` B, SHA-256 `4f6dc370fddb399fef4f8e1a7375dec4d2f7d64daf979304f26b79dd7afbcdce`, pure `Init` zero-Mathlib Lake package `dir632` with declarative `lakefile.toml` and `moreLeanArgs = ["-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true", "-j1"]`, 13 LF-only files, `tree_sha256` `f7d4af04dc1ec21039c6aadcc8f1f07034d689090607ab2893cb55af31045319` under `rel_path:sha256`) formally certifies **4 exported master theorems** in `Challenge.lean`, all depending **strictly on `['propext']`** (`0` `Classical.choice`, `0` `Quot.sound`, `0` `sorry`/`admit`/`axiom`/`native_decide`/`_unsafe_rec` in all 11 `.lean` source files).

**Exact Scope & Honest Boundary of the Lean 4 Package (`PARTIAL_LEAN4_CORE`)**:
(Note: the 13 unpacked source/config files and their `tree_sha256` match the native Windows verification receipt byte-for-byte, whereas the Windows JSON receipt binds the 13 unpacked members and `tree_sha256` rather than the outer gzip wrapper bytes of `Dir632Lean4.tar.gz`, whose delivered size is `11,901` B and SHA-256 is `4f6dc370fddb399fef4f8e1a7375dec4d2f7d64daf979304f26b79dd7afbcdce`. The informal header comment inside `Dir632.lean` uses broad shorthand wording; the exact machine-checked declarations are precisely split as follows.)
1. `Challenge.theorem1_master` vs. standalone M--N slice lemmas: inside the package, **8 standalone lemmas** (`supp18A_mn_0..1`, `supp18B_mn_0..5`) certify the Murnaghan--Nakayama character products on the `24 + 60 = 84` explicitly listed support entries; these 8 lemmas are **not** conjuncts or proof dependencies of `Challenge.theorem1_master`. Independently of them, `Challenge.theorem1_master` conjoins the lengths of the two listed tables (`24` and `60`), disjointness of proper subset-sum sets, the polynomial identities for `D18A`/`D18B` evaluated from those listed tables, and discrete primitive integer Sturm-chain, positivity, and log-concavity boolean assertions for `Q1`/`Q2`. Neither verifies inside Lean that the remaining `361`/`325` unlisted partitions of `18` vanish (nor invokes `agreeOnNatPoints` for a 19-point identity); exhaustive 385-partition support and the `181,720`-pair $n \le 18$ minimality census are verified independently by the Python suites and `proof.md`.
2. `Challenge.p17_332_master` vs. standalone `euler_bound_332`: `Challenge.p17_332_master` certifies the listed unrestricted polynomial, the explicit inclusion-exclusion polynomial `T332` (`648x^2 + 360x^4`), the class denominator `1120`, and `deg T332 < 6`; the arithmetic inequality `8 + 2 - 3 - 3 = 4` is certified separately by the standalone lemma `euler_bound_332` (not as a conjunct of `p17_332_master`, and without formalizing the general surface Euler characteristic theorem).
3. `Challenge.theorem2_master`: certifies the `W13_11 := gouldenSlofstra 11 13` base polynomial values, `Q3` decomposition, coefficient sum, discrete Sturm/positivity/log-concavity assertions, small-order Wick-vs-Goulden--Slofstra agreement on `(5,3)` (the 24-dart `(13,11)` matching is verified in `proof.md` and Python), and the universal natural-number recurrence `∀ k : Nat, subdivisionLift (k + 1) = 2 * (k + 12) * subdivisionLift k` for the defined binomial/factorial/$2^k$ function (the combinatorial bijection on arbitrary labeled pairings is proved in `proof.md`).
4. `Challenge.theorem3_symbol_master`: certifies 5 concrete finite hook-symbol equalities/boolean checks on `[3,2]` and `[4,3]`; the all-order hook theorem (applying standard Gauss--Lucas and Stanley's vertical-line theorem) and the root-count deductions (applying the standard Sturm sign-change theorem to the machine-checked integer Sturm chains) are established in `proof.md` (which applies, rather than re-proves, those textbook theorems).

### Clean-Room Lean 4.34.1 Reproduction Commands

Because the Lake package name (`dir632`) differs from the module roots (`Dir632` and `Challenge`), pass explicit module names to `leanchecker`:

```bash
lake --wfail build Dir632 Challenge
lake --wfail build Challenge
lake env leanchecker -v Dir632 Challenge
```

Native Windows `Lean 4.34.1` clean-room verification (`lake --wfail build Dir632 Challenge` + `lake --wfail build Challenge` + `lake env leanchecker -v Dir632` + `lake env leanchecker -v Challenge`) passed in `18.921s` (`build 13.485s`, peak ws `377.4 MB` / commit `523.5 MB`).

### Exact Artifact Inventory

- `proof.md`: `13,652` B, SHA-256 `1661cf6fe541d49eff4272689230acbefea8cf309b500a2188271c8b9789da7b`
- `verify_bai_chen_bicellular_real_zeros.py`: `13,408` B, SHA-256 `ccd32af2e43acef46c522489b45996db4b4edcf0ddd29ba760cc039dea71b9d9`
- `audit_verify_bai_chen_bicellular_real_zeros.py`: `14,823` B, SHA-256 `48a4a979949d5ad1176854d8085da71885e5363cb5a54f163f7a1fee34b386dd`
- `Dir632Lean4.tar.gz`: `11,901` B, SHA-256 `4f6dc370fddb399fef4f8e1a7375dec4d2f7d64daf979304f26b79dd7afbcdce`
