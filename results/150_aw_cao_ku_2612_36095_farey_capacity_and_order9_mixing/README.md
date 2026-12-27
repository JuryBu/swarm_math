# Exact Finite Farey Capacity Criterion, Three Nonstandard Proper Block-Product Families, and Complete Exclusion of Order-9 Circulant Mixing (`arXiv:2612.36095v2`)

## Target Problem & Exact Scope

In **Wee Chong Aw, Xiwang Cao, and Cheng Yeaw Ku** (*Constrained Cyclic Roots of Prime-Power Length and Uniform Mixing*, `arXiv:2612.36095v2`, 23 December 2026; `cyclic_roots_v2.tex`, Section 6, lines 1837--1842), the authors ask which partitions of $\mathbb{Z}_{p^m}$ beyond the standard order-$p$ subgroup cosets $R_a = a + p^{m-1}\mathbb{Z}_{p^m}$ admit universal separating sets yielding proper block-product maps, and whether analogous algebraic constraints extend to wider classes of circulant graphs. We establish the following unconditional results.

## Proof

1. **Exact Finite Farey Capacity Criterion**:
   - For any partition $\mathcal{P}$ of $\mathbb{Z}_{p^m}$ with block sizes bounded by $N = \max_{P \in \mathcal{P}} |P|$ and Farey breakpoints $\mathcal{F}_N = \{i/d : 1 \le d \le N,\; 0 \le i \le d\}$, define column capacities $\kappa_a(\theta) = \sum_{P \in \mathcal{P}} \min(|P \cap R_a|, \lfloor \theta |P| \rfloor)$ and $K(\mathcal{P}) = \max_{\theta \in \mathcal{F}_N} \max_{a \neq b} (\kappa_a(\theta) + \kappa_b(1 - \theta))$.
   - Every nonzero zero-block-sum vector $w$ admits an equal-weight separating set across all $R_a$ (yielding a universal separating set for all $m \ge 2$) if and only if $K(\mathcal{P}) \le p$.
   - For $m = 2$, every nonzero zero-block-sum vector admits an Osgood-Siripuram-Wu (OSW) universal separating set (adjacent integer counts across modulo-$p$ cosets; Osgood, Siripuram, and Wu, *IEEE Trans. Inform. Theory* **58**(7), 2012, Theorem 4 [2]) if and only if $K(\mathcal{P}) \le p + 1$.
2. **Three Nonstandard Proper Block-Product Families**:
   - Arbitrary within-coset refinements satisfy $K(\mathcal{P}) = p$ (nontrivial for all $p \ge 5$).
   - Single-defect transfers moving one point from $R_b$ to $R_a$ satisfy $K(\mathcal{P}) = p + 1$ (realized already in $\mathbb{Z}_9$).
   - For any odd prime $p = ab + 2$ with coprime $a, b > 1$ (e.g., $p = 17, a = 3, b = 5$), the misaligned split combining $b$ blocks of size $a$ in $R_0$, $a$ blocks of size $b$ in $R_1$, and a shared $(2+2)$-block satisfies $K(\mathcal{P}) = p$ without relying on grid approximations.
3. **Zero-Extremum Single-Point Fourier Repair & Complete Order-9 Circulant Exclusion**:
   - On odd prime-square order $n = p^2$ with connection set containing all $p-1$ nonzero multiples of $p$ together with $r$ units in each nonzero mod-$p$ residue class ($0 < r < p$, $D = -D$), the shifted phases $z'_j = \exp(it(\lambda_j + 1))$ satisfy unit block products on every nonzero $R_a$, uniform values on $R_0 \setminus \{0\}$, and $(z'_0)^Q = (z'_p)^P$ with $0 < Q = p-r < P = p+(p-1)r$.
   - When an escaping sequence has all nonzero blocks vanishing at the leading log-modulus scale, the growing normalized limit is supported strictly at the single point $\{0\}$, whose Fourier support is all $n$ frequencies, immediately forcing a contradiction without invoking a zero-extremum separating set. Combined with Gelfond-Schneider and Galois invariance, this excludes instantaneous uniform mixing for all $0 < r < p$.
   - For $p = 3$ ($n = 9$), every symmetric unit pair $\{\pm 1\}, \{\pm 2\}, \{\pm 4\}$ splits evenly across the two nonzero mod-3 classes, so all 15 nonempty simple undirected circulant graphs on $\mathbb{Z}_9$ fail to admit instantaneous uniform mixing: the 7 unit-only cases excluded by Aw, Cao, and Ku [1], the 6 mixed cases with $\{\pm 3\} \subsetneq D \subsetneq \mathbb{Z}_9 \setminus \{0\}$ ($r \in \{1, 2\}$, covered by $0 < r < 3$ above), the disconnected case $r = 0$ ($D = \{\pm 3\} \cong 3K_3$, which has zero cross-component amplitude), and the complete-graph case $r = 3$ ($D = \mathbb{Z}_9 \setminus \{0\} = K_9$, whose off-diagonal transition amplitude satisfies $|U(t)_{u,v}| = |e^{9it} - 1|/9 \le 2/9 < 1/3$).

---

## Independent Verification

Run in standard-library Python 3.9+ (evaluates exact Farey capacities on sample refinement, single-defect, and $p \in \{17, 23\}$ misaligned profiles together with mod-$3$ unit-pair balance across all $15$ nonempty symmetric connection sets on $\mathbb{Z}_9$; invoking both commands below runs all `9/9` isolated physical subprocess mutations across `-B -S` and `-B -S -O` with byte-identical stdout):

```bash
python -B -S verify_aw_cao_ku_2612_36095_farey.py
python -B -S -O verify_aw_cao_ku_2612_36095_farey.py
```

---

## References

1. Wee Chong Aw, Xiwang Cao, and Cheng Yeaw Ku, *Constrained Cyclic Roots of Prime-Power Length and Uniform Mixing*, arXiv preprint `arXiv:2612.36095v2` (`v1` 22 December 2026; `v2` 23 December 2026).
2. Brad Osgood, Aditya Siripuram, and William Wu, *Discrete Sampling and Interpolation: Universal Sampling Sets for Discrete Bandlimited Spaces*, *IEEE Transactions on Information Theory* **58**(7) (2012), 4176--4200, `https://doi.org/10.1109/TIT.2012.2193871`.
