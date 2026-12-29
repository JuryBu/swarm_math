# Dir 580: Edge Variables and Submaximal Rank for Ternary Operator Identities

## Problem Addressed

- **Source**: Murray R. Bremner, *Algebraic identities for linear operators on associative triple systems (long version)*, `arXiv:2512.04190v1` (December 2025), **Conjecture 4.2** and **Conjecture 5.3**.
- **Questions**: For degree-three homogeneous linear-operator identities on associative triple systems (nonsymmetric operad):
  1. (*Conjecture 4.2*, multiplicity $1$, $42 \times 42$ consequence matrix): Is the submaximal-rank locus in $\mathbb{P}^3$ precisely the union of the six projective lines derived from Theorem 4.1?
  2. (*Conjecture 5.3*, multiplicity $2$, $42 \times 140$ consequence matrix): Does Table 4 exhaust all submaximal-rank projective coefficient vectors over $\mathbb{Q}$?

## Main Results

1. **Conjecture 4.2 Confirmed over Every Field (Arbitrary Characteristic)**: Expressing the $60 \to 42$ partial-composition consequences in external edge variables $V = \langle x_0, \dots, x_5 \rangle$ and shape-specific internal edges $y_1, y_2, y_3$ reduces the rank on $a \ne 0$ to $21 + H(\dim\langle F_1, F_2, F_3\rangle)$ and reduces $r < 3$ to dependence of a $2 \times 5$ matrix $D(b,c,d)$. Combined with an exact active/inactive shape count on $a = 0$, the generic rank is $36$ and the exact reduced rank-drop locus in $\mathbb{P}^3_k$ is the union of the six projective lines $(b=c=0)$, $(c=d=0)$, $(a+b=a+d=0)$, $(a=b=0)$, $(a=c=0)$, $(a=d=0)$ in all characteristics (with $[0:0:0:1]$ lying at the intersection of three of these lines: $b=c=0$, $a=b=0$, and $a=c=0$).
2. **Conjecture 5.3 Refuted over $\mathbb{Q}$**: For $D_t = X_0 - X_1 + t X_2 - X_3$ and $P_t = D_t^2$, shapes $s = 1$ and $s = 3$ share the identical pure external sum $U_1 + W_1 = U_3 + W_3 = x_0 - x_1 + t x_2 - x_3 + t x_4 - x_5$. Subtracting the cubic identity $(U_s+W_s)^3 = (U_s+3W_s)P_t(O_s) + (3U_s+W_s)P_t(I_s)$ between $s = 1$ and $s = 3$ produces a primitive nonzero $\mathbb{Z}[t]$-row syzygy annihilating all $140$ columns, proving $\operatorname{rank} M_2(P_t) \le 41$ for all $t$. Every $t \notin \{0, 1, -1\}$ is excluded from all $42$ rows of Bremner's Table 4. At $t = 2$, the witness $(1, -2, 1, 4, -2, -4, 2, 4, -4, 1)$ achieves exact rank $41$ (signed integer $41 \times 41$ minor $-9{,}437{,}184$) against generic rank $42$ (signed integer $42 \times 42$ minor $3{,}427{,}648{,}537{,}559{,}040$).

## Independent Verification

Two completely zero-sharing, zero-float, pure Python 3.9 standard-library exact verifiers independently reconstruct the nonsymmetric-operad consequence matrices from scratch, verify both theorems (including all $611$ projective points across $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7$, all $42$ rows of Table 4, the $\mathbb{Z}[t]$ cubic syzygy, and both exact signed Bareiss integer minors), and pass full physical mutation testing:

| Verifier | Role | Normal Run (`-B -S` == `-B -S -O`) | Mutation Suite (`--mutate`, `-B -S` == `-B -S -O`) |
|---|---|---|---|
| `verify_bremner_ats_rank.py` | Primary exact verifier | `rc=0`, byte-identical stdout | `rc=0`, **28/28** one-line semantic mutants killed |
| `verify_blind_referee_bremner_ats_rank.py` | Independent zero-code blind referee verifier | `rc=0`, byte-identical stdout | `rc=0`, **35/35** one-line semantic mutants killed |

Total independent physical semantic mutations killed: **63/63**.

### Reproduction Commands

```bash
python -B -S verify_bremner_ats_rank.py
python -B -S -O verify_bremner_ats_rank.py
python -B -S verify_bremner_ats_rank.py --mutate
python -B -S -O verify_bremner_ats_rank.py --mutate

python -B -S verify_blind_referee_bremner_ats_rank.py
python -B -S -O verify_blind_referee_bremner_ats_rank.py
python -B -S verify_blind_referee_bremner_ats_rank.py --mutate
python -B -S -O verify_blind_referee_bremner_ats_rank.py --mutate
```

## Files

- `proof.md`: Complete, self-contained proof incorporating the blind referee's incidence correction.
- `verify_bremner_ats_rank.py`: Primary exact integer/rational verification script.
- `verify_blind_referee_bremner_ats_rank.py`: Independent from-scratch blind-referee verification script (including Dyck-tree 60-to-42 reconstruction, Figure 2 entry match, and exhaustive Table 4 & finite-field audits).
- `README.md`: Summary and exact reproduction instructions.
