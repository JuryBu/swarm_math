# Linear Growth Bounds $\Theta(n)$ for Sequential vs. Joint Liquidity Commitments in Fire-Sale Interbank Networks (`hexagon:2612.08550v1`)

## Overview

In *Joint Interbank and Fire-Sale Contagion: Exact Liquidity Decoupling and the Cost of Sequential Triage* (`hexagon:2612.08550v1`, §§2, 4–7), J. Kurz studies the minimum cost $B_{\rm sim}$ of simultaneously committing liquidity so that full payment at par is the unique clearing fixed point versus $B_{\rm seq} = \min_\pi B_\pi$, the optimal-order cost of securing banks one at a time while retaining previous commitments, proving $R_2 = 3/2$ (Proposition 1) and observing a three-bank instance of ratio $839/499 \approx 1.68136$ (§§6–7; also archived by J. Kurz at Zenodo DOI [10.5281/zenodo.25662295](https://doi.org/10.5281/zenodo.25662295)).

Defining $R_n = \sup B_{\rm seq}/B_{\rm sim}$ over all $n$-bank networks with $B_{\rm sim} > 0$, this directory establishes:

1. **Theorem 1 (Linear Growth Bounds $\Theta(n)$):** For every $n \ge 3$,
   $$\lceil n/2 \rceil \le R_n \le n - \tfrac{1}{2}.$$
   In particular $R_n = \Theta(n)$ and $2 \le R_3 \le 5/2$.
2. **Theorem 2 (Explicit Rational Gate-Chain Lower-Bound Family):** For every integer $r \ge 2$ and every rational $0 < \eta \le 1$, we construct a $(2r-1)$-bank network (a directed target chain interlaced with two-holder threshold-asset gate banks) with exact optimal costs $B_{\rm sim} = 1 + (r-1)\eta$ and $B_{\rm seq} = r + (r-1)\eta$. At $n=3$, $\eta = 1/4$ gives explicit ratio $9/5 = 1.80 > 839/499$ (with all six permutation costs $9, 9/4, 8, 8, 37/4, 37/4$), exceeding $839/499$ whenever $\eta < 159/340$ and approaching $2$ as $\eta \downarrow 0$.
3. **Matrix-Inverse-Free Mass-Balance Upper Bound:** The upper bound $R_n \le n - 1/2$ holds uniformly across arbitrary discontinuous nonincreasing inverse demands, all recoveries $a,b \in [0,1]$, and singular default matrices ($b = \rho_0 = \rho_1 = 1$), using least capped fixed points and column-sum mass balance on positive-difference coordinates.
4. **Conic Carathéodory Finite Reduction:** For fixed $n$, any marked-portfolio table across all default sets is reproduced by at most $n 2^n$ assets ($24$ for $n=3$), proving via ordered-real-field quantifier elimination that $R_3$ is a real algebraic number.

### Scope Boundaries
- Theorem 1 implies $1/2 \le \liminf_{n\to\infty} R_n/n \le \limsup_{n\to\infty} R_n/n \le 1$, establishing linear order of growth $R_n = \Theta(n)$, **without** proving that $\lim_{n\to\infty} R_n/n$ exists. Whether $R_n/n$ converges as $n \to \infty$, the exact values of $\liminf_{n\to\infty} R_n/n$ and $\limsup_{n\to\infty} R_n/n$ in $[1/2, 1]$, and the exact value of $R_3 \in [2, 5/2]$ remain open.

## Files
- [proof.md](proof.md): Complete standalone paper with the mass-balance Transfer Lemma, explicit residual two-bank formulas, singular case analysis, forced-order gate-chain table, and conic Carathéodory reduction.
- [verify_firesale_bailout_ratio.py](verify_firesale_bailout_ratio.py): Zero-float, stdlib-only exact rational verifier covering $n=2$ references ($4/3, 29/20$), Kurz's $n=3$ reference ($839/499$), new $n=3..7$ gate-chain ratios ($9/5, 17/9, 13/5, 13/5, 35/11$), and 125 independent nonlinear 3-bank fixed-point checks (`15/15` physical source mutations killed via named `ValueError: FAIL:` in both `-B -S` and `-B -S -O` modes).

## Verification
```bash
python -B -S verify_firesale_bailout_ratio.py
python -B -S -O verify_firesale_bailout_ratio.py --mutate
```

## Native Windows Lean 4.34.1 Machine Verification (`PARTIAL_LEAN4_CORE`)

- **Scope Boundary (strictly `PARTIAL_LEAN4_CORE`, not end-to-end `FULL`)**: `Dir380Lean4.tar.gz` (`22,053 B`, SHA-256 `0d1205207ceb2b596326a283c614949e84fff7e3dba1c77ddb506263ad04bef4`, `21` source files, ZERO Mathlib) formally certifies **104 public theorems** over arbitrary linearly ordered fields covering the mass-transfer inequality (`Dir380.transfer`, `transfer_secure`, `offer_secures`), constructive 2-bank regular/singular clearing and exact cost bound $2S \le (2k+3)J$ (`checked_upper`, `envelope_formula`, `upper_infimum` via explicit residual row-tree interface), arbitrary-length gate-chain feasibility, forced-order induction across arbitrary bijections (`first_tail_certificate`, `step_certificate`, `forced_order`), exact simultaneous vs. sequential optima (`gate_chain_optima`, `family_supremum_lower`), and exact rational witness $\eta = 1/4 \implies 9/5 > 839/499$ (`ratio_window`, `concrete_witness`, `exact_fraction_witness`). Global Knaster–Tarski clearing-price lattice construction, raw network-to-residual-tree instantiation, and even-$n$ zero-debt padding invariance remain in `proof.md`.
- **Submitted Windows `Lean 4.34.1` Verification Receipt (`LEAN4_NATIVE_PASS`)**: Author-submitted Windows receipt `verify_receipt_Dir380Lean4.json` (`23,952 B`, SHA-256 `443c651a60a86846940fde5ac90cf9d9a7b9c0feae99dd06bb15f49b45dac6cd`, 21-file `tree_sha256` `7fc68db9e113c47fa1c007172562cea243136cbd7946a0d3bbe6d12dd164e3e2`; archive `lakefile.toml` specifies `moreLeanArgs = ["-j1", "-DautoImplicit=false", "-DwarningAsError=true", "-Dwarn.sorry=true"]`) records `errors=[]`, `warnings=[]`, `code_hits=[]`, `raw_comment_hits_count=0`, empty `stderr_tail` across all four recorded commands, total `22.719s`, and peak commit `494.3 MB`: `lake --wfail build Dir380Core Challenge` (`rc=0`, `16.718s`), `lake --wfail build Challenge` (`rc=0`, `0.172s`), `lake env leanchecker -v Dir380Core` (`rc=0`, `4.797s`), and `lake env leanchecker -v Challenge` (`rc=0`, `1.0s`). (Receipt JSON does not separately encode OS build version, network state, environment variables, or full-stream stderr byte counts beyond `stderr_tail`.) All `104/104` theorems use strictly standard axioms (`8` `[]`, `49` `[propext]`, `46` `[Quot.sound, propext]`, `1` `[Classical.choice, Quot.sound, propext]` for `Dir380.Chain.concrete_witness`).
