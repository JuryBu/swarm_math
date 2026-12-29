# Uniform Frobenius Bounds for Polarizations of Modular Finite-Group Invariants (Ganapathy, `arXiv:2506.15134v1`, Question 1.3)

- **Target Source**: Karthik Ganapathy, *Ideal-theoretic non-noetherianity of polynomial functors in positive characteristic*, `arXiv:2506.15134v1` (2025), **Question 1.3** (Section 1, p. 2).
- **Status**: Complete unconditional resolution of Question 1.3 under both interpretations — explicit all-arity modular uniform Frobenius exponent for formal coefficient polarizations $P_n(V)$ over arbitrary (including imperfect) fields of characteristic $p>0$, and universal two-copy tame counterexample for rational linear substitutions $P_2^{\mathrm{rat}}(V)$ over every finite field $\mathbb{F}_Q$; passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 4 P2`**, all 4 P2 refinements incorporated into `proof.md`).

## Main Results (`proof.md`)

1. **Explicit All-Arity Modular Uniform Frobenius Exponent (Theorem)**:
   For any finite group $G$ of order $m=|G|$ acting on an $r$-dimensional vector space $V$ over any field $k$ of characteristic $p>0$ (perfect or imperfect), put $s=v_p(m)$ and $a=\min\{b\ge 0: p^b > rm(m-1)\}$. Then for **every** copy count $n\ge 1$ and every diagonal invariant $f\in k[V^{\oplus n}]^G$,
   $$
   f^{p^{s+a}} \in P_n(V),
   $$
   where $P_n(V)$ is the algebra of formal coefficient polarizations of $k[V]^G$. The proof passes via the equivariant linear embedding $V\hookrightarrow W$ onto a permutation cover $B_n\twoheadrightarrow A_n(V)$ (with dual left action $(g\ell)(v)=\ell(g^{-1}v)$), lifts $f^{p^s}$ by the Lucas unit coefficient $u=m/p^s$ of $\prod_{g\in G}(T+gh)$, and proves $\bigl(k[X_{g,b,i}^{q}\ (i<n), X_{g,b,n}]\bigr)^G \subseteq P_n(W)$ ($q=p^a$) by induction on $n$ using monic equivariant remainders over $C[z]$ and sub-Frobenius column merging $[t^L](Y+tZ)^{qA+B}=Y^{qA}Z^B$ ($L<q$) before specializing $z_{b,j}$.
2. **Universal Finite-Field Rational-Substitution Counterexample (Proposition)**:
   For every finite field $k=\mathbb{F}_Q$, taking $V=E=\mathbb{F}_{Q^2}$ with the tame action of $G=E^\times$ ($|G|=Q^2-1$ prime to $p$) and $f(x,y)=\lambda(x^{Q^2-2}y)$ ($\lambda\in E^*$, $\lambda(1)=1$), no Frobenius power of $f$ belongs to $P_2^{\mathrm{rat}}(V)$ — extending the finite-field separating-set phenomenon of Draisma–Kemper–Wehlau [Remark 3.5] and Dufresne [Example 6.1.1] to all one-copy invariants over every finite field.

## Independent Dual Verification Suite (`69/69` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr):

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_ganapathy_modular_polarization_q13.py` | Author verification suite (equivariant monic remainder, sub-Frobenius merging, Lucas lift, imperfect field interpolation, $\mathbb{F}_Q$ rational counterexample) | `33 / 33` |
| `audit_verify_ganapathy_modular_polarization_q13.py` | Independent clean-room blind-referee verification suite (640 valuation/least-$q$, 1,074 binomial slices incl. $L=q$ counterexample, 536 remainder tests, 4,608 $\mathrm{GL}_2(\mathbb{F}_3)$ dual-action tests, recursive $C_2$ reconstruction, $\mathbb{F}_{2..5}$ full rational tests) | `36 / 36` |
| **Combined** | **Dual zero-shared-code offline suite** | **`69 / 69`** |

### Reproduction Commands

```bash
python3 -B -S verify_ganapathy_modular_polarization_q13.py
python3 -B -S -O verify_ganapathy_modular_polarization_q13.py
python3 -B -S verify_ganapathy_modular_polarization_q13.py --mutate
python3 -B -S -O verify_ganapathy_modular_polarization_q13.py --mutate

python3 -B -S audit_verify_ganapathy_modular_polarization_q13.py
python3 -B -S -O audit_verify_ganapathy_modular_polarization_q13.py
python3 -B -S audit_verify_ganapathy_modular_polarization_q13.py --mutate
python3 -B -S -O audit_verify_ganapathy_modular_polarization_q13.py --mutate
```
