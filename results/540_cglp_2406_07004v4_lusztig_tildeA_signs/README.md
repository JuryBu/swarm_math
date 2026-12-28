# Positivity of Diagonalizing Signs in the Affine Type A Alcove Basis (Conjecture 7.10)

Complete affirmative resolution of Conjecture 7.10 (`conj:signs`) of Nicolas Chapelier-Laget, Jérémie Guilhot, Eloise Little, and James Parkinson, *The asymptotic Plancherel formula and Lusztig's asymptotic algebra for affine type A*, Selecta Math. (N.S.) **32** (2026), article 90 ([arXiv:2406.07004v4](https://arxiv.org/abs/2406.07004v4)), building on James Parkinson's prior unconditional resolution of Conjecture 7.7 ([arXiv:2610.25771v1](https://arxiv.org/abs/2610.25771v1), §6.14, Lemma 6.38 and Corollary 6.39).

## Scope & Priority Attribution (`proof.md`)

- **Prior unconditional input (Conjecture 7.7 — Parkinson [4]).** James Parkinson ([arXiv:2610.25771v1](https://arxiv.org/abs/2610.25771v1), §6.14, Lemma 6.38 and Corollary 6.39, pp. 38–39) already proved Conjecture 7.7 of [arXiv:2406.07004v4] unconditionally (showing that the leading matrices of the $N$ distinguished involutions of the balanced cell $\Delta_\lambda$ are the coordinate projections $E_{vv}$), thereby establishing the signed matrix-algebra isomorphism of [arXiv:2406.07004v4, Theorem 7.8] with signs $\epsilon_i \in \{\pm 1\}$ (compare also the adjacent $\ell^2(W)$ spectral-projection argument in Q. Tang, [hexagon:2611.00411v1](https://hexagonmath.org/pdf/2611.00411v1)/v4, §§3.6–3.7). Conjecture 7.7 is explicitly credited as a known theorem and is not claimed as new here.
- **Main new result (Resolution of Conjecture 7.10 — Theorem & Lemma).** For every partition $\lambda$ of $m = n + 1$ and every minimal left-coset representative $v \in {}^\lambda W$, define the row-constant translation $b \in P$ assigning $r - k$ to row $k$ ($1 \le k \le r$) and set $y = u^{-1} t_b v$ and $w = p y$, where $u \in {}^\lambda W$ is the column-reading anchor word and $p = w_J$ ($J = J_{\lambda'}$, $a = \ell(p)$).
  1. Because $b$ is constant along rows and drops by $1$ between consecutive rows of every column, $t_b$ preserves the closed strip $\mathcal{A}_\lambda$ while placing $y A_0^\circ$ strictly on the positive side of every $J$-simple root, forcing parabolic length additivity $\ell(x y) = \ell(x) + \ell(y)$ for all $x \in W_J$ (including terminal length-zero factors).
  2. Strip-weight uniqueness locks the extended-group endpoint label in column $v$ at weight class $b + Q_\lambda$ uniquely to $t_b v$. Combining [arXiv:2406.07004v4, Proposition 3.1] for $\pi_\lambda(C_p)$ with the alcove-path expansion of $T_y$ and the uniform degree bound of Theorem 4.7 yields the exact group-basis coefficient
     $$[b + Q_\lambda]\, c(w)_{u, v} = +1.$$
  3. By [arXiv:2406.07004v4, Theorem 5.10, Theorem 7.8(b) (unconditional via Parkinson), and Lemma 2.26], every Schur function expands nonnegatively in the group basis of $\mathbb{Z}[H]$ (including torsion), so $[b + Q_\lambda]\, c(w)_{u,v} = +1 > 0$ forces $\epsilon_u \epsilon_v = +1$ for every $v \in {}^\lambda W$. Fixing the overall scalar normalization $\epsilon_u = +1$ yields $\epsilon_v = +1$ for all $v$, settling Conjecture 7.10.
- **Minor erratum noted:** In the final sentence of [arXiv:2406.07004v4, Example 7.11, p. 45], the printed projection $E_{56}$ for $\lambda = (2,2)$ is a typographical slip for the diagonal projection $E_{55}$.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof of Conjecture 7.10, explicit prior attributions, and literature references | (see root `SHA256SUMS`) |
| `verify_lusztig_tildeA_signs.py` | Primary exact integer/Laurent alcove-path verifier across 14 partitions up to $\lambda = (3,2,1)$ ($60 \times 60 = 3{,}600$ matrix entries, `198` distinguished projections, `6,080` positive monomial transfers, `36` physical mutations) | `239b014dee70a5897fda69b3d7080afe38085f050fcbd71b70725dc40ff3ed59` |
| `verify_lusztig_tildeA_referee.py` | Independent clean-room adversarial exact verifier across 12 partitions (`158` full bridge matrices with `253` nonzero leading weight terms, `1,420` parabolic length-additivity checks, `12` full $C_p$ matrices including lower-degree terms, all `6` diagonal + `5` off-diagonal matrices of Example 7.11, `729` $\mathbb{Z}[C_2]$ Hermitian matrices, `117` $C_2/C_3/C_4$ norm vectors, `36` physical mutations) | `4feeef70e2be59ac59155d9fe35bbb03927934b2c46b59575d4d15fe72d126f3` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_lusztig_tildeA_signs.py
python -B -S -O verify_lusztig_tildeA_signs.py
python -B -S verify_lusztig_tildeA_signs.py --mutations

python -B -S verify_lusztig_tildeA_referee.py
python -B -S -O verify_lusztig_tildeA_referee.py
```

- Primary verifier: `36/36` physical mathematical mutations killed (`stdout` SHA-256 prefix `82de5bfc49ca6d7c`).
- Independent adversarial verifier: `36/36` physical mathematical mutations killed (`stdout` SHA-256 prefix `3f7d35f2c773f8b5`).
- Finite-rank computational verifications serve purely as adversarial diagnostics; the universal statement for all partitions $\lambda$ rests on the proofs in `proof.md`.
