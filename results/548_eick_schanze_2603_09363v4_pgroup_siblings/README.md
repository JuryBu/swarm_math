# Conjecture 1.3(a),(b) of Eick–Schanze (`arXiv:2603.09363v4`): Complete Subquotient-Sibling Classification at Orders $p^4$ and $p^5$

## Result Summary

This directory contains a complete proof of **Conjecture 1.3(a) and (b)** of Bettina Eick and Henrik Schanze, *The group identification problem for $p$-groups of small order*, Groups Complexity Cryptology **18** (2026), no. 2, article 3 (`arXiv:2603.09363v4`), for every prime $p > 3$:

- **Order $p^4$ (Conjecture 1.3(a)):** Among all $15$ isomorphism types, Girnat rows 9 and 10 form the **unique** nonsingleton fingerprint class, yielding exactly **$14$** distinct fingerprint classes.
- **Order $p^5$ (Conjecture 1.3(b)):** Among all $2p + 2\gcd(p-1,3) + \gcd(p-1,4) + 61$ isomorphism types, the nonsingleton fingerprint classes are **precisely**:
  - the split regular semisimple class (size $(p-1)/2$) and nonsplit regular semisimple class (size $(p+1)/2$) in James family $\Phi_6$ (rank-2, class-3 pencil, Girnat rows 10--12);
  - the split regular semisimple class (size $(p-1)/2$) and nonsplit regular semisimple class (size $(p+1)/2$) in James family $\Phi_4$ (rank-3, class-2 pencil, Girnat rows 48--50);
  - the isolated pair of Girnat rows 22 and 23 (size $2$);
  - the quartic power-coset family in row 33 (size $\gcd(4,p-1)$);
  - the two cubic power-coset families in rows 29 and 32 (size $3$ if $3\mid p-1$, singleton otherwise).

  In particular, the number of distinct fingerprint classes at order $p^5$ is **identically $67$** for every prime $p > 3$.

**Attribution:** The positive order-$p^4$ pair (rows 9 and 10) and the positive order-$p^5$ quartic family (row 33) were established in Eick--Schanze (Theorems 1.2 and 1.5), and the nonsplit regular semisimple block of $\Phi_4$ is covered by L. Blanchi (`Hexagon:2612.03179v1`, Theorem 2, $n=2$). The contribution here is the complete uniform classification across all $10$ isoclinism families for all $p>3$, including the ambient inner-derivation intertwining proof for $\Phi_6$, the complete subgroup-lift and noncentral-kernel proof for $\Phi_4$, the maximal-class and isolated-pair constructions, and the complete exclusion proof separating all $67$ classes.

## Contents

- [`proof.md`](proof.md): Self-contained mathematical proof for all primes $p > 3$, including the Girnat row catalog, the matrix-pencil dictionary for rows 10--12 and 48--50, and the complete partition and exclusion tables.
- [`verify_eick_schanze_pgroup_siblings.py`](verify_eick_schanze_pgroup_siblings.py): Primary zero-dependency pure Python 3.9 exact verifier (pc-collector construction of all groups of order $p^4$ and $p^5$ at $p=5,7$, full subgroup conjugacy classes, normal-kernel quotients, marked characteristic layers, and $48$ single-line mathematical mutation tests).
- [`verify_eick_schanze_referee.py`](verify_eick_schanze_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (finite Lie-ring construction via integer carries, exhaustive quotient-lift enumeration of all $60{,}895$ / $334{,}457$ subgroup conjugacy classes and $54{,}153$ / $319{,}021$ normal kernels at $p=5,7$, matrix-orbit and power-coset audits at $p=5,7,11,13$, and $54$ single-line mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_eick_schanze_pgroup_siblings.py
python -B -S -O verify_eick_schanze_pgroup_siblings.py
python -B -S verify_eick_schanze_pgroup_siblings.py mutate
python -B -S -O verify_eick_schanze_pgroup_siblings.py mutate

python -B -S verify_eick_schanze_referee.py
python -B -S -O verify_eick_schanze_referee.py
python -B -S verify_eick_schanze_referee.py --mutate
python -B -S -O verify_eick_schanze_referee.py --mutate
python -B -S verify_eick_schanze_referee.py --residues
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout per mode):

| Script | SHA-256 | Modes Verified | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_eick_schanze_pgroup_siblings.py` | `e9619ec18b61e0d2cee8e549a88edb449b4f625997af669afc741038cc2bfc1d` | default (`cf914d40d230c462`), `mutate` (`ead237ad6eeb37b8`) | `48/48` |
| `verify_eick_schanze_referee.py` | `50e7045c298d4ce5a96a9c94fdb29b4d93906021243ede0e963f393af2cadc61` | default (`ccfa3950b544c30e`), `--mutate` (`989f14af715f062f`), `--residues` (`44918c4c87708be9`) | `54/54` |

Exact census summary confirmed independently by both verifiers:
- $p=5$: $15 \to 14$ classes at $p^4$ ($1{,}732$ subgroup classes, $1{,}580$ normal kernels); $77 \to 67$ classes at $p^5$ ($60{,}895$ subgroup classes, $54{,}153$ normal kernels; nonsingleton sizes $3,2,2,4,2,3$).
- $p=7$: $15 \to 14$ classes at $p^4$ ($4{,}670$ subgroup classes, $4{,}434$ normal kernels); $83 \to 67$ classes at $p^5$ ($334{,}457$ subgroup classes, $319{,}021$ normal kernels; nonsingleton sizes $4,3,2,2,3,4,3,3$).
- Total single-line physical mutations killed across both independent verifiers: **`102/102`**.
