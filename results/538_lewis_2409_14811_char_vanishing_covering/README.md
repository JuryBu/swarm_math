# Exact Character-Vanishing Hitting Numbers for Exterior-Square Class-Two $p$-Groups and Minimal Counterexamples to Conjecture 1

Complete negative resolution of both parts of Conjecture 1 of Mark L. Lewis, Lucia Morotti, Emanuele Pacifici, Lucia Sanus, and Hung P. Tong-Viet, *On common zeros of characters of finite groups*, Algebras and Representation Theory **28** (2025), 395–406 ([arXiv:2409.14811](https://arxiv.org/abs/2409.14811)), together with exact hitting numbers for exterior-square class-two $p$-groups across all primes, sharp minimal-order and stem-equality characterizations within class-two $p$-groups, a complete census of all `92,804` finite groups of order $\le 511$, and library-free permutation certification of the four minimal solvable counterexamples of order `384`.

## Main Results (`proof.md`)

1. **Exact Hitting Number Across All Primes (Theorem 1).** For every prime $p$ and every integer $d \ge 2$, the class-two exterior-square $p$-group $P_{p,d} = \mathbb{F}_p^d \times \Lambda^2(\mathbb{F}_p^d)$ of order $p^{d(d+1)/2}$ (whose odd-prime members coincide with the relatively free groups $F/\gamma_3(F)F^p$ of Gavioli, Mann, and Monti) satisfies
   $$h(P_{p,d}) = d - 1.$$
   A tuple $((v_1, z_1), \dots, (v_s, z_s))$ hits all nonlinear irreducible complex characters if and only if $\operatorname{span}_{\mathbb{F}_p}(v_1, \dots, v_s)$ has codimension at most $1$ in $\mathbb{F}_p^d$. In particular, $P_{2,4}$ (order $1024$, $h = 3$) disproves Conjecture 1(b) (the two-column bound for solvable groups), $P_{2,5}$ (order $32768$, $h = 4$) disproves Conjecture 1(a) (the three-column bound for all finite groups), and $h$ is unbounded even for every fixed prime $p$.
2. **Sharp Minimal Orders and Stem Characterization in Class Two (Theorem 2).** Combining the class-two support criterion $P' = [x_1, P] \cdots [x_s, P]$ with Bride's breadth bound $|P'| \le p^{T_b}$ ($T_j = j(j+1)/2$), the exact minimum order of a finite class-two $p$-group with $h(P) \ge t$ is $p^{T_{t+1}}$. Equality holds if and only if $P/Z(P) \cong \mathbb{F}_p^{t+1}$, $Z(P) = P'$, and the commutator induces $\Lambda^2(P/Z(P)) \xrightarrow{\sim} P'$. Hence among all finite groups of nilpotency class at most two, the exact minimal orders failing the two- and three-column bounds are $1024$ and $32768$.
3. **Complete Order $\le 511$ Census and Library-Free Order-384 Certification (Section 4).** Exhaustive classification across all `92,804` groups of order $1 \le n \le 511$ in GAP 4.14.0 / SmallGrp 1.4.1 establishes that the unrestricted smallest order of a finite solvable group with $h(G) > 2$ is $384$, attained by precisely four isomorphism types: $\mathrm{SmallGroup}(384, i)$ for $18124 \le i \le 18127$. Using explicit faithful permutation generators, all four groups are certified directly from permutation multiplication without invoking any group database: solvability (derived series $384 \to 192 \to 64 \to 4 \to 1$), complete $21 \times 21$ cyclotomic character tables in $\mathbb{Z}[\zeta_8] \subset \mathbb{Z}[\zeta_{24}]$ via all $9{,}261$ class-algebra central-character identities and $441 + 441$ orthogonality checks, minimal five-row obstructions of degrees $(4,4,3,2,2)$, exact $3$-column covers, and independent class-measure uniformity rejection of all $231$ unordered class pairs. Combined with $P_{2,5}$, the unrestricted minimal order failing the three-column bound lies in $[512, 32768]$.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof, explicit permutation generators, canonical character-table digests, GAP census script, and literature attributions | (see root `SHA256SUMS`) |
| `verify_lewis_2409_14811_vanishing_covering.py` | Primary exact integer/cyclotomic verifier ($P_{p,d}$ exhaustive group laws and hitting tests across $(2,3),(2,4),(2,5),(3,3),(3,4),(5,3)$, stem/direct-product checks, library-free permutation certification of all four order-384 groups via 231 class-pair rejections and 3-column covers, 41 physical mutations) | `d5fffc5b03b26755990870682ccf9473acf881ec65c2dd5cc9fc2fffdb8b4bcc` |
| `verify_lewis_2409_14811_referee.py` | Independent adversarial exact verifier (full-table $\mathbb{Z}[\zeta_8]$ central-character and row/column orthogonality certification for all four order-384 groups, exhaustive obstruction-size $\le 4$ exclusion and 48 minimal 5-row obstructions, exterior-square and class-two stem tests across primes 2, 3, 5, 7, 38 physical mutations) | `23d603c1b9bd3f96ac6b410f05ec600917cec34f3ed1be39027124c26ceb5cde` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_lewis_2409_14811_vanishing_covering.py
python -B -S -O verify_lewis_2409_14811_vanishing_covering.py
python -B -S verify_lewis_2409_14811_vanishing_covering.py --mutations

python -B -S verify_lewis_2409_14811_referee.py
python -B -S -O verify_lewis_2409_14811_referee.py
python -B -S verify_lewis_2409_14811_referee.py --mutations
```

- Primary verifier: `41/41` physical mathematical mutations killed (`--mutations` stdout SHA-256 prefix `f7d33b7227d9ace7`).
- Independent adversarial verifier: `38/38` physical mathematical mutations killed (`--mutations` stdout SHA-256 prefix `c36838f7feff2d63`).
- An independent second-round audit additionally cross-verified all `92,804` SmallGrp orders $1 \le n \le 511$, all `4/4` `IdGroup` identifications, all `37,044` class-algebra equations, all `924` class-pair rejections across all four order-384 witnesses, and the canonical compact JSON $21 \times 21 \times 8$ character-table digests listed in Section 4.2 of `proof.md`.
- Finite computational verifications serve as adversarial diagnostics for finite cases and for the four concrete order-384 witnesses; universal assertions for all primes $p$ and ranks $d, t$ rest on the algebraic proofs in `proof.md`.
