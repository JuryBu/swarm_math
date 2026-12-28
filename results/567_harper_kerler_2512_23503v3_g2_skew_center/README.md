# Conjecture 6.20 of Harper–Kerler (`arXiv:2512.23503v3`): Word Independence of the Type-$G_2$ Skew-Center Over $\mathbb{Z}[\zeta, 1/[3]_\zeta!]$ and Exact Ascending PBW Transitions

## Result Summary

This directory contains a complete resolution of **Conjecture 6.20 (`conj:Zwordindep`)** of Matthew Harper and Thomas Kerler, *Hopf Ideals, Integrality, and Automorphisms of Quantum Groups at Roots of 1* (`arXiv:2512.23503v3`, §6.4):

- **Main Theorem (All Primitive Roots $\operatorname{ord}(\zeta) = k > 6$, Exact Lattice $D = \mathbb{Z}[\zeta, 1/[3]_\zeta!]$):** For every primitive root of unity $\zeta$ of order $k > 6$ (including both $4 \mid k$ and $3 \mid r$ where $r = \operatorname{ord}(\zeta^2)$, $g = \gcd(r, 3)$), the two skew-polynomial subalgebras of the unrestricted positive quantum group of type $G_2$ attached to the two reduced expressions of the longest word coincide as graded subalgebras over $D = \mathbb{Z}[\zeta, 1/[3]_\zeta!]$.
- **Explicit Ascending PBW Change-of-Basis Formulas:** Putting $e = (-1)^{[k \equiv 2 \pmod 4]}$, $h_d = (-1)^{[4 \mid k] + r_d + 1} \zeta^{-d \binom{r_d}{2}} (\zeta^d - \zeta^{-d})^{r_d}$, and $P_t = h_{d_{a_t}} X_{a_t}$, the two middle root-power generators satisfy
  - for $g = 1$: $h_3 X_{b_3} = H(P)$ (6 terms) and $h_1 X_{b_4} = L(P)$ (3 terms);
  - for $g = 3$: $h_3 X_{b_3} = L^R(P)$ (3 terms) and $h_1 X_{b_4} = H^R(P)$ (6 terms),
  where after dividing by $h_3, h_1$ every coefficient lies in $D$ without inverting $\zeta - \zeta^{-1}$.
- **Braid-Sign Correction for $4 \mid k$ & Integral Descent:** Tracking Lusztig's modified divided-power Frobenius on Tanisaki's §2.8 braid convention reveals the exact height character $s_\beta = (-1)^{[4 \mid k](\operatorname{ht}_{\Delta'}(r_\beta \beta) - 1)}$ (exhibiting explicitly at $k = 8, N = 4$ why $T_u(f_v^{(4)}) \mapsto -f'_u f'_v + f'_v f'_u = -T_u(f'_v)$ conflicts with the unsigned display before Tanisaki Prop. 4.1 / (4.7) in those simultaneous conventions, while preserving (4.6) and divisible-index support). Combining the dual specialization at $e = \pm 1$ with a direct generic elimination of the 10-entry low-weight tables in degrees $(2, 1)$ and $(3, 2)$ and coordinate-summand descent on the free $D$-basis of Harper–Kerler Prop. 5.17 / Cor. 6.3 / Prop. 6.10 proves full integrality over $D$.

**Attribution:** The unrestricted quantum group $D$-form, ascending PBW bases (`Prop. 5.17, Thm. 5.18, Cor. 6.3, Prop. 6.10`), and non-$G_2$ cases (`Thm. 6.19`) are due to Harper–Kerler (`arXiv:2512.23503v3`). The Frobenius-transpose / PBW-kernel support architecture builds on Lusztig (`Ch. 35, 37, 39`), Tanisaki (*Osaka J. Math.* 53 (2016), §2.8, §4.3), Baumann (`arXiv:1201.0303`, Lem. 6.2(iii)), and independently Losev–Tsymbaliuk–Vu (`arXiv:2601.06696`, Lem. 5.26(a), Def. 6.2, Lem. 6.3(b)); generic $G_2$ PBW transitions via intertwiners appear in Kuniba–Okado–Yamada (*SIGMA* 9 (2013), 049, Thm. 5 & §5.4). The contribution here is the exact $4 \mid k$ braid-sign character, the two explicit all-$k$ signed ascending PBW polynomials, and the unscaled $D$-lattice descent establishing Conjecture 6.20.

## Contents

- [`proof.md`](proof.md): Self-contained proof of the main theorem, explicit $\rho$-reversal identity, braid-sign derivation and $k = 8$ Tanisaki (4.7) sign countercheck, coordinate-summand $D$-descent, and generic 10-entry elimination tables.
- [`verify_harper_kerler_g2_quantum.py`](verify_harper_kerler_g2_quantum.py): Primary zero-dependency pure Python 3.9 exact verifier (exact generic Laurent-function verification of the 10-entry degree-$(2,1)$ and $(3,2)$ tables modulo the short Serre relation, cyclotomic Frobenius-transpose sign/lattice checks across all residue classes mod 12, and `32/32` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_harper_kerler_g2.py`](verify_blind_referee_harper_kerler_g2.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (exact 101-point rational interpolation proof of the generic polynomial identities, faithful six-variable Feigin braided quantum-torus verification of all `24` root-order identities across `k = 7..18` covering all 12 residues mod 12 with `det = ±1` PBW leading-exponent faithfulness check, exact cyclotomic balanced-digit recovery confirming integrality over $D$, and `38/38` single-line physical mathematical mutation kills across both modes = `76` child refusals via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_harper_kerler_g2_quantum.py
python -B -S -O verify_harper_kerler_g2_quantum.py
python -B -S verify_harper_kerler_g2_quantum.py --mutate
python -B -S -O verify_harper_kerler_g2_quantum.py --mutate

python -B -S verify_blind_referee_harper_kerler_g2.py
python -B -S -O verify_blind_referee_harper_kerler_g2.py
python -B -S verify_blind_referee_harper_kerler_g2.py --mutate
python -B -S -O verify_blind_referee_harper_kerler_g2.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_harper_kerler_g2_quantum.py` | `a4f24ee0d4dcf05509770656dc36519d3541eed7f5695965f47fb6fd7f934431` | `36451bac6b14502f` (`--mutate`: `8f20fc5c7ae536af`) | `32/32` |
| `verify_blind_referee_harper_kerler_g2.py` | `d57b9b41fe5fafdaa2c6707c2e14a9c401ede495174fe33e54145a5154f278ee` | `358ee8748a0e5363` (`--mutate`: `3a02682d8029a2a6`) | `38/38` |

Total single-line physical mutations killed across both independent verifiers: **`70/70`**.
