# Six Markings Obstruct the Genus-One Non-Separating Degeneracy Map (Question 8.34)

Complete negative resolution (with sharp threshold $n = 6$ and full six-point three-way classification) of Question 8.34 in Section 8.3 (p. 68) of Marco Fava, Nicola Pagani, and Filippo Viviani, *A complete classification of modular compactifications of the universal Jacobian* ([arXiv:2603.05455v3](https://arxiv.org/abs/2603.05455v3)).

## Main Results & Prior Attribution (`proof.md`)

1. **Pure Hand-Computed Obstruction at $n = 6$ and Persistence for All $N \ge 6$ (Theorem & Corollary).**
   - Partition $[6]$ into three pairs labeled by the three nonzero elements of $\mathbb{F}_2^2$. The zero-sum family $D_0$ (all $8$ unions of pairs and all $8$ transversals) and the system $D_1$ obtained by deleting one complementary transversal pair are Dynkin systems admitting **no** non-separating V-function realization for any $\chi \in \mathbb{Z}$: after normalizing singletons to $0$, the pair decomposition forces $f(U) = -3$, whereas adjacency along the $3$-cube (or the surviving $6$-cycle) makes all retained transversals share one integer value $t$ and forces $f(U) = 2t$, a parity contradiction requiring no computation.
   - Intersection pullback to $[N]$ and block-union embedding prove non-surjectivity of $\mathcal{D}^{\mathrm{ns}} : \Sigma^{\mathrm{ns}}_{1,N}(\chi) \to \operatorname{Deg}^{\mathrm{ns}}_{1,N}$ for every $N \ge 6$ and every prescribed $\chi \in \mathbb{Z}$.
2. **Scope and Relationship to Prior Work.**
   - In [arXiv:2603.05455v3, p. 68], surjectivity and classicality for $1 \le n \le 5$ are already stated, while [arXiv:2603.05455v3, Example 8.35] (and earlier Pagani–Tommasi, *IMRN* 2023, Theorem 6.5 / Example 6.15) already exhibits non-classical V-functions at $n = 6$. Our contribution establishes the stronger level of *complete non-realizability* (no V-function at all), its persistence for all $N \ge 6$ and all $\chi \in \mathbb{Z}$, and the exact $63$-orbit three-way classification at $n = 6$.
3. **Complete Six-Point Three-Way Classification & Appendix Certificates.**
   - Among all $3{,}708$ labelled Dynkin systems ($63$ $S_6$-orbits, matching OEIS A380571 and A381471): `2,321` (`47` orbits) admit a classical realization, `1,312` (`14` orbits) admit a V-function realization but no classical realization, and exactly `75` (`2` orbits: `15` copies of $D_0$ and `60` copies of $D_1$) admit no realization at all.
   - All $63$ orbits and explicit $64$-entry integer witness vectors $g(A) = -f(A)$ for the $61$ realizable orbits are tabulated in the Appendix of `proof.md` and independently regenerated from scratch by both exact verifiers.
   - Exhaustive enumeration for $1 \le n \le 5$ confirms `1, 2, 6, 44, 1100` normalized labelled non-separating V-functions, all classically realized with sufficient maximum denominators `1, 2, 3, 5, 9`.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete hand-computed parity proof, persistence for $N \ge 6$, three-way classification, and full 63-orbit readable certificate Appendix | (see root `SHA256SUMS`) |
| `verify_fava_pagani_viviani_dynkin.py` | Primary exact integer verifier (full $n = 1..5$ V-function & classical witness enumeration, $n = 6$ recursive unit-propagation enumeration of `3,708` systems / `63` orbits, submatrix-minor torus lattice classicality test, $\mathbb{F}_2$ parity elimination on $n = 6..10$, `41` physical mutations) | `ccb4f16fbd8937e878d4dcf925d6e3e060d8d5646f3383029de0c1d827a589dc` |
| `verify_fava_pagani_referee.py` | Independent clean-room adversarial exact verifier (lexicographic Horn next-closure enumeration, original-axiom checking of all 61 constructive witnesses, unimodular integer diagonalization torus test, independent $n = 1..5$ rational verification & $n = 7, 8$ direct $\mathbb{F}_2$ elimination, `--certificates` table generator, `40` physical mutations) | `43ac48b2cccbb04843a42c52177d371c561486d7e736e3df8e4c627b59f70448` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_fava_pagani_viviani_dynkin.py
python -B -S -O verify_fava_pagani_viviani_dynkin.py

python -B -S verify_fava_pagani_referee.py
python -B -S -O verify_fava_pagani_referee.py
python -B -S verify_fava_pagani_referee.py --certificates
```

- Primary verifier: `41/41` physical mathematical mutations killed (`stdout` SHA-256 prefix `fcd210223e7b84f8`).
- Independent adversarial verifier: `40/40` physical mathematical mutations killed (default `stdout` SHA-256 prefix `f70f31ba02ff6abb`, `--certificates` SHA-256 prefix `aad694b5bb05fea0`).
- Neither the $n = 6$ parity obstruction nor its persistence to all $N \ge 6$ depends on computation; the exact enumerations certify the complete $63$-orbit boundary classification.
