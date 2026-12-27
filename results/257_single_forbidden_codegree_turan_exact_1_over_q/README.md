# Exact Single-Forbidden-Hypergraph Codegree Turán Density $\pi_{\mathrm{co}}(F) = 1 / Q$ for All $k \ge 5$ and $Q \ge 2$ with $\gcd(k, Q) > 1$ (Including Prime Uniformities) and Complete Two-Primary-Color Impossibility for $(k, Q) = (4, 6)$

## Target Problem & Exact Scope

**Jun Gao, Oleg Pikhurko, Mingyuan Rong, and Shumin Sun (`arXiv:2601.00758v1`, *Bull. London Math. Soc.* Dec. 2026, doi:10.1112/blms.70577, p. 2, Conjecture 1.2)** and **Yang Xiao and Haotian Yang (`arXiv:2612.20082v1`, pp. 35-40, §B.1-B.3)**:

Conjecture 1.2 asks whether every rational $\alpha \in [0, 1)$ is realized as the minimum $(k - 1)$-codegree Turán density $\pi_{\mathrm{co}}(F)$ of a **single** finite $k$-uniform hypergraph $F$.

*(Exact scope & boundary: We prove that for **every** uniformity $k \ge 5$ and **every** integer $Q \ge 2$ sharing a prime factor with $k$ (i.e., $Q = p q$ with $p \mid k$ prime and $q \ge 1$, **including all prime uniformities $k = p \ge 5$**), there exists a **single** finite $k$-uniform hypergraph $F$ with exact codegree Turán density $\pi_{\mathrm{co}}(F) = 1 / Q$. In addition, for $(k, Q) = (4, 6)$ we prove that **no** symmetric uniquely-completable palette with $2$ primary colors can satisfy the extraction criterion. The general symmetric palette single-graph extraction principle is cited as prior art from Xiao-Yang §B.2 (`arXiv:2612.20082v1`, pp. 37-38), and $Q = 2$ is prior art. Realizing arbitrary rationals coprime to $k$ or settling $(4, 6)$ via $3$-primary-color or non-palette constructions remains open.)*

## Main Theorems

1. **Exact Single-Hypergraph Realization ($k \ge 5$, $\gcd(k, Q) > 1$)**: Let $k \ge 5$, $p \mid k$ be prime, and $q \ge 1$ ($Q = p q$). Define the symmetric uniquely-completable palette on label set $\mathbb{F}_p \times (\mathbb{Z} / q \mathbb{Z})$ with primary color $i \in \mathbb{F}_p$ and admissible $k$-tuples
   $$\sum_{r=1}^k i_r = 1 \text{ in } \mathbb{F}_p, \qquad \sum_{r=1}^k t_r = \Phi(i_1, \dots, i_k) \text{ in } \mathbb{Z} / q \mathbb{Z},$$
   where $\Phi(i_1, \dots, i_k) = 1$ if and only if exactly one coordinate equals $1$ and the remaining $k - 1$ coordinates equal $0$, and $\Phi = 0$ otherwise. Then:
   - No admissible tuple is primary-monochromatic (since $k i = 0 \ne 1$ in $\mathbb{F}_p$);
   - Every cross-closed rectangle $S_1 \times \dots \times S_k$ with $|S_r| < Q$ for all $r$ has every side primary-monochromatic.
   Consequently, by the Xiao-Yang single-hypergraph extraction principle (with bounded witness size depending only on $(k, Q)$ and hypergeometric exponential tail concentration), there exists a single finite $k$-graph $F$ with $\pi_{\mathrm{co}}(F) = 1 / Q$.
2. **Proof of the Four-Corner Obstruction**: In any cross-closed rectangle with sides $< p q$, fixing $k - 2$ slots gives bijections showing equal primary projection sizes $|P_r|$, and fixing $k - 3$ slots forces $P_r + P_s \subseteq c - P_t$ of equal cardinality, hence all $P_r$ are cosets of the same subgroup of $\mathbb{F}_p$—either singletons (done) or all of $\mathbb{F}_p$. If $P_r = \mathbb{F}_p$ and $q > 1$, the same coset argument on fine fibers $A_{r, i} \subseteq \mathbb{Z}/q\mathbb{Z}$ forces every fiber to be a coset of the unique subgroup of order $d \mid q$ with $q' = q/d \ge 2$, yielding quotient values $v_{r, i} \in \mathbb{Z}/q'\mathbb{Z}$ satisfying $\sum_{r=1}^k v_{r, i_r} \equiv \Phi(i_1, \dots, i_k) \pmod{q'}$ whenever $\sum i_r = 1$. Evaluating the four valid inputs $(a, -a, b, -b, 1, 0, \dots, 0)$ for $a, b \in \{0, 1\}$ gives alternating sum $0$ on the left and $1 - 0 - 0 + 0 = 1$ on the right (even when $p = 2$), contradiction!
3. **Complete Two-Primary-Color Impossibility for $(k, Q) = (4, 6)$**: Any symmetric uniquely-completable palette on $6$ labels partitioned into two primary colors $A, B$ has $|A| = |B| = 3$; the cross-completions form order-$3$ symmetric Latin cubes, which are uniquely forced to the form $\sigma(x + y + z \bmod 3)$. Hence $b = \sigma_A(0) \in B$ and $a = \sigma_B(0) \in A$ satisfy that every triple from $\{a, b\}$ completes into $\{a, b\}$, producing a non-monochromatic proper closed rectangle.

## Independent Zero-Float Verification

`verify_single_forbidden_codegree_1_over_q.py` certifies the unit four-corner defect across four $(p, k)$ configurations including prime $k = 5$ and $p = 2$, exhaustively checks unique completion and symmetry across all $6^5 = 7776$ prefixes for $(k, p, q) = (6, 2, 3)$, enumerates all $6$ symmetric order-$3$ Latin squares and all $36$ pairs of order-$3$ symmetric Latin cubes certifying the forced $2$-element closed rectangle $\{a, b\}$ in $(k, Q) = (4, 6)$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_single_forbidden_codegree_1_over_q.py
python -B -S -O verify_single_forbidden_codegree_1_over_q.py
```

## External Tracker Watch & References

- **Tracker & Post-Baseline Note**: Prior to this commit (`11d90623`, `2026-12-25T08:45:53Z`), only the open tracker card `isitsolved.com` `posed-840` (`status: open`) existed. Subsequent independent GitHub preprints (>34 hours post-baseline) by Zirun Nie appeared at `GhoulRabbit/single-codegree-densities-four` (`2026-12-26T19:09:34Z`) and `GhoulRabbit/rational-single-codegree-turan` (`2026-12-26T19:56:57Z`, v2.1 `2026-12-27T12:28:50Z`).
- **References**:
  - Jun Gao, Oleg Pikhurko, Mingyuan Rong, and Shumin Sun, *Rational codegree Turán density of hypergraphs*, *Bulletin of the London Mathematical Society* (Dec. 2026), doi:10.1112/blms.70577; `arXiv:2601.00758v1` (`2026-01-02`, `math.CO`), Conjecture 1.2 (p. 2).
  - Yang Xiao and Haotian Yang, *Denseness of single degree Turán spectra*, `arXiv:2612.20082v1` (`2026-12-12`, `math.CO`), Appendix B, §§B.1–B.3 (pp. 35–40; single-hypergraph extraction principle in §B.2, pp. 37–38).
  - *IsItSolved* open problem record `posed-840` (`arXiv:2601.00758`, Conjecture 1.2, `status: open`).
