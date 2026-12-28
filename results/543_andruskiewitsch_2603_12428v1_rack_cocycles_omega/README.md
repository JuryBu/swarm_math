# Solvable Subracks Need Not Lift, and Octahedral Rack Cocycles Need Not Descend (Questions 2.18 and 2.19)

Complete negative resolutions of both Questions 2.18 and 2.19 in Section 2.5 (p. 15) of Nicolás Andruskiewitsch and Giovanna Carnovale, *Hopf algebras over Chevalley groups* ([arXiv:2603.12428v1](https://arxiv.org/abs/2603.12428v1)), strictly within their convention of unions of conjugacy classes in finite groups.

## Main Results & Prior Attribution (`proof.md`)

1. **Question 2.18 — Infinite Family of Wreath-Product Counterexamples (Theorem 1).**
   - For every prime $p \ge 5$, in the permutational wreath product $E = \mathrm{PSL}_2(31)^{\mathbb{F}_p} \rtimes D_{2p}$, we construct a single faithful connected conjugacy class $X = x^E$ surjecting onto the dihedral quandle $Y \cong R_p$ of type $\Omega$, where $x^2$ has projective order $31$ at the fixed coordinate $0$ and $16$ at every moved coordinate $j \ne 0$.
   - A local classification of solvable subgroups of $\mathrm{PSL}_2(31)$ (order $14{,}880$) forces every solvable subgroup containing an order-$16$ element to be a $2$-group (inside $D_{32}$), and every solvable subgroup containing an order-$31$ element to lie in a Borel subgroup of order $465$ with a unique cyclic $C_{31}$.
   - Horizontal transitivity contradicts the local lemma; in the vertical case, any generating subgroup embeds into $C_{31} \times \prod_B J_B$ (nilpotent), forcing a singleton by [AHV, Lemma 6.13] / Frattini quotients. Thus $X$ contains **no** solvable subrack at all (neither surjecting onto $R_p$ nor vertical), even though $E \twoheadrightarrow D_{2p}$ splits.
2. **Question 2.19 — Octahedral Quandle Counterexample and Matrix Descent Criterion (Theorem 2 & Proposition).**
   - Let $P = \mathcal{O}_4^4$ be the faithful connected six-element conjugacy class of $4$-cycles in $S_4$. Exhaustion of all $203$ set partitions confirms that the classical octahedral fold $P \twoheadrightarrow R_3$ (cf. Andruskiewitsch–Graña 2003, Carter–Saito, Clauwens) is its unique proper nonconstant rack quotient.
   - The scalar Yetter–Drinfeld $2$-cocycle $q$ induced by $\chi(g) = i$ on $C_{S_4}(g) \cong C_4$ satisfies $q(a, a) = i \ne -i = q(a, a^{-1})$, so $q$ fails to descend from any simple rack—literally, up to rack cohomology, up to braided vector space isomorphism, and even up to linear similarity of the braiding ($\operatorname{tr}(c^3) = 18i \ne -30i$).
   - Situated relative to the known cohomology/stabilizer frameworks of Etingof–Graña (2003), Eisermann (2006), Vendramin (2012, noting the typo $\mathcal{O}_2^4$ in [AHV v1, Remark 2.23(ii)]), and García Iglesias–Vendramin (2015), order-preserving nonabelian Tietze elimination (`4/4` on $R_3$, `24/25 -> C_4` on $P$, `25/25 -> 1` with $r(a^{-1}, a) = I$) establishes a self-contained descent criterion across all matrix dimensions $\mathrm{GL}(n, \mathbb{C})$: $q$ descends up to gauge from $R_3$ if and only if $q(a^{-1}, a) = q(a, a)$. We also exhibit a quadratic character separating literal descent from cohomological descent.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained proofs of Theorems 1–2, nonabelian Tietze matrix descent criterion, and literature attributions | (see root `SHA256SUMS`) |
| `verify_andruskiewitsch_rack_cocycles.py` | Primary exact integer/rational verifier (full `14,880`-element $\mathrm{PSL}_2(31)$ element/subgroup normalizer scan, $p=5,7,11$ wreath checks, all `203` partitions of $P$, scalar/braided/trace obstructions, nonabelian Tietze eliminations `4/4`, `24/25 -> C_4`, `25/25 -> 1`, quadratic literal-vs-cohomological witness, `44` physical mutations) | `4ae804b7019faff9a7076132c6ae8bf7fa592a91cb921f09f65e047dd0e5f75e` |
| `verify_andruskiewitsch_referee.py` | Independent clean-room adversarial exact verifier (full `29,760`-element $\mathrm{SL}_2(31)$ / `14,880`-element $\mathrm{PSL}_2(31)$ conjugacy & elementary-abelian normalizer classification, $p=5,7,11$ wreath orbits & $X$ connectivity, `203` set-partition quotient uniqueness, `36 x 36` exact Gaussian-integer matrix braiding eigenvalues/trace, independent nonabelian Tietze + integral HNF abelianization, `38` physical mutations) | `08b5acdb9e912e79c3405899be6f25706bd9a1651e9123dfdae5f6359b414049` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_andruskiewitsch_rack_cocycles.py
python -B -S -O verify_andruskiewitsch_rack_cocycles.py

python -B -S verify_andruskiewitsch_referee.py
python -B -S -O verify_andruskiewitsch_referee.py
```

- Primary verifier: `44/44` physical mathematical mutations killed (`stdout` SHA-256 prefix `e7144c35d26b58f2`).
- Independent adversarial verifier: `38/38` physical mathematical mutations killed (`stdout` SHA-256 prefix `129e782589271d1a`).
- Finite computations cross-check every algebraic step; the infinite family for all primes $p \ge 5$ and the all-dimension matrix criterion rest on the proofs in `proof.md`.
