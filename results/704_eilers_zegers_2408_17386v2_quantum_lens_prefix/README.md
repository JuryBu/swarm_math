# A Prefix Obstruction for Equivariant Quantum Lens Spaces

## Target Problem

- **Source:** S. Eilers and S. E. Zegers, *Equivariant Isomorphism of Quantum Lens Spaces of Low Dimension*, *Communications in Mathematical Physics* **407**(9) (2026), Article 192, DOI [`10.1007/s00220-026-05709-y`](https://doi.org/10.1007/s00220-026-05709-y) (preprint [arXiv:2408.17386v2](https://arxiv.org/abs/2408.17386v2)), **Conjectures 7.2, 7.4, and 7.5** (pp. 39–41).
- **Status:** Complete refutation of Conjectures 7.4, 7.5 (both the arXiv v2 same-modulus $(8,8)$ statement and the journal VoR mixed-modulus $(8,5)$ print statement), and 7.2. Conjecture 7.6 is left open and no replacement regular-language classification is asserted.

## Main Result

1. **Equivariant Prefix Quotient Lemma (Section 1):** Building on the full-corner graph presentation and terminal-weight quotient exact sequences of Hong–Szymański (2003) and the gauge-invariant ideal classification of Bates–Pask–Raeburn–Szymański (2000), every circle-equivariant isomorphism $A_r(m)\cong A_r(n)$ of $s$-weight quantum lens spaces preserves the unique chain of $s+1$ gauge-invariant ideals and therefore descends to a circle-equivariant isomorphism on any prefix of length $h<s$.
2. **Refutation of Conjectures 7.4 and 7.5 (Section 2):** The printed regular language $0^*\vee 0^*1\vee 0^*(10(00)^*)^*0^*\vee 0^*20^*\vee 0^*30^*$ accepts $0^j1010$ (dimension $13+2j$) while rejecting its prefix $0^j101$ (dimension $11+2j$). Because the final type-$0$ window consists of four distinct units modulo $5$ (or modulo $8$), three units determine the fourth, so nontriviality cannot collapse under deletion of the last weight. Hence the realization and necessity assertions of Conjecture 7.4 (and the $(8,8)$ version of Conjecture 7.5) are logically incompatible for every $j\ge 0$. In the literal $(8,5)$ journal print version of Conjecture 7.5, truncating to the first level yields $C(\mathbb T)$ with circle-action kernels $\mu_8\ne\mu_5$, ruling out any equivariant isomorphism.
3. **Refutation of Conjecture 7.2 (Section 3):** For $r=15$ in dimension five ($s=3$), the unit triples $m=(1,2,8)$ and $n=(1,2,11)$ satisfy condition (VI) (both have consecutive-difference gcds $(1,3)$ with $15$) but fail condition (V): among the $120$ admissible paths from level $1$ to level $3$ ($15$ direct + $105$ via level $2$), the multiplicity of length $0\pmod{15}$ is $1+6=7$ for $m$ versus $5+4=9$ for $n$.

## Files and Reproducibility

| File | Description |
|---|---|
| `manuscript.md` | Self-contained proof of the Equivariant Prefix Quotient Lemma, two-word refutation of Conjectures 7.4 and 7.5, hand-verifiable modulo-$15$ refutation of Conjecture 7.2, and complete attribution to Eilers–Zegers (2026), BPRS (2000), Hong–Szymański (2003), and Crisp (2008). |
| `verify_quantum_lens_prefix.py` | Primary exact arithmetic verifier covering the printed regular language, nontrivial prefix non-degeneracy, modulo-$15$ admissible path counts, and pinned $B[5;m]$ shortcut census for $d=3,5,7,9,11,13$ (26/26 physical single-line mutations rejected). |
| `independent_verify_quantum_lens_prefix.py` | Zero-shared-code independent verifier implementing: (i) explicit skew-product directed graphs $E(r;m)$ with exhaustive hereditary-saturated subset enumeration proving the ideal chain has exactly $s+1$ terminal unions and full corner reachability; (ii) regex-free deterministic state-machine acceptance for $0^j1010$ vs. $0^j101$ ($j=0..5$) and exhaustive unit-tuple search over $(\mathbf Z/5)^\times$ and $(\mathbf Z/8)^\times$ confirming exact non-scalar prefix descent plus single-level $\mu_8\ne\mu_5$ kernel separation; (iii) direct 45-vertex graph path-DP on $E(15;1,2,8)$ and $E(15;1,2,11)$ (without using the carry formula) confirming full 15-residue histograms, $120=15+105$ totals, and exact $7$ vs. $9$ zero-residue separation; (iv) 22/22 physical single-line mutations rejected. |

Run offline with Python 3.9+ standard library only:

```bash
python -B -S verify_quantum_lens_prefix.py
python -B -S verify_quantum_lens_prefix.py --mutate
python -B -S independent_verify_quantum_lens_prefix.py
python -B -S independent_verify_quantum_lens_prefix.py --mutate
```
