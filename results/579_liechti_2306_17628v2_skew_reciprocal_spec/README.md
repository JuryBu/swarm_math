# Dir 579: Dimension-Eight Reversal for Reciprocal and Skew-Reciprocal Integral Matrices

## Problem Addressed

- **Source**: Livio Liechti, *On the minimal spectral radii of skew-reciprocal integer matrices*, New York Journal of Mathematics **30** (2024), 307–322 (`arXiv:2306.17628v2`, Question 3; journal Question 1.3).
- **Question**: Let $R_g$ and $S_g$ be the least spectral radii strictly greater than $1$ among unrestricted reciprocal and skew-reciprocal matrices in $\mathrm{GL}_{2g}(\mathbb{Z})$ (no primitivity, nonnegativity, or irreducibility hypothesis). Does $S_g < R_g$ hold for every $g \ge 1$?

## Main Results

1. **Negative Resolution via Dimension-Eight Reversal ($g = 4$)**: For $1 \le g \le 6$, we have $S_g < R_g$ at $g \in \{1, 2, 3, 5, 6\}$, while at $g = 4$ (dimension eight),
   $$R_4 = H(X^8 - X^5 + X^4 - X^3 + 1) < \frac{76631}{65536} < \frac{117}{100} < \frac{76938}{65536} < \varphi^{1/3} = S_4.$$
   The four skew-reciprocal extremizers in dimension eight are $(X^6 \pm X^3 - 1)(X^2 \pm 1)$ (two with $\det = +1$ and two with $\det = -1$).
2. **Exact Odd Half-Dimension Formula and Rigidity**: For every odd $g \ge 1$ (with $R_0 = +\infty$),
   $$S_g = \min\{\varphi^{1/g},\, R_{\lfloor g/2\rfloor}^{1/2}\}, \qquad S_g < R_g \iff R_g^g > \varphi,$$
   and the non-even extremizers are uniquely the irreducible trinomials $X^{2g} \pm X^g - 1$.
3. **Unconditional Full-Sequence Normalized Limits**: With $C = \inf_{g\ge 1} R_g^g$,
   $$\lim_{g\to\infty} R_g^g = C, \qquad \lim_{g\to\infty} S_g^g = \min\{C, \varphi\}.$$
4. **Prior Literature Boundaries**: Explicitly cites Boyd (1985, §4 & Table 2), Stankov (2018), Liechti–Strenner (2020, Cor. 5.3), and Dehornoy–Lanneau–Liechti–Perroud (`arXiv:2610.19828v1`, Tables 3 & 5), documenting why topological Perron candidate tables do not constitute an unrestricted $\mathrm{GL}_{2g}(\mathbb{Z})$ certificate (including the omitted $\delta = +1$ octic polynomial $X^8 + X^7 - X^5 + X^4 + X^3 - X + 1$ with house in $(77578, 77579)/65536 < 6/5$).

## Independent Verification

Two zero-sharing, zero-float, pure Python 3.9 standard-library exact verifiers independently certify all twelve rational-disk enumerations ($1 \le g \le 6$, both $\epsilon = \pm 1$ and both $\delta = \pm 1$), the dimension-eight separation, and all theoretical reductions:

| Verifier | Role | Normal Run (`-B -S` == `-B -S -O`) | Mutation Suite (`--mutate`, `-B -S` == `-B -S -O`) |
|---|---|---|---|
| `verify_liechti_skew_reciprocal_spec.py` | Primary exact certificate | `rc=0`, byte-identical stdout | `rc=0`, **25/25** one-line semantic mutants killed |
| `verify_blind_referee_liechti_skew_reciprocal_spec.py` | Independent zero-code blind referee verifier | `rc=0`, byte-identical stdout | `rc=0`, **29/29** one-line semantic mutants killed |

Total independent physical semantic mutations killed: **54/54**.

### Reproduction Commands

```bash
python -B -S verify_liechti_skew_reciprocal_spec.py
python -B -S -O verify_liechti_skew_reciprocal_spec.py
python -B -S verify_liechti_skew_reciprocal_spec.py --mutate
python -B -S -O verify_liechti_skew_reciprocal_spec.py --mutate

python -B -S verify_blind_referee_liechti_skew_reciprocal_spec.py
python -B -S -O verify_blind_referee_liechti_skew_reciprocal_spec.py
python -B -S verify_blind_referee_liechti_skew_reciprocal_spec.py --mutate
python -B -S -O verify_blind_referee_liechti_skew_reciprocal_spec.py --mutate
```

## Files

- `proof.md`: Complete, self-contained mathematical proof incorporating all independent referee refinements.
- `verify_liechti_skew_reciprocal_spec.py`: Exact integer rational-disk and theoretical certificate verifier.
- `verify_blind_referee_liechti_skew_reciprocal_spec.py`: From-scratch independent blind-referee verifier.
- `README.md`: Summary and exact reproduction instructions.
