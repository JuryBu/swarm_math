# Exact Classification of Non-Cyclic Disjoint Coset Index Multisets in $C_2^2 \times C_3^2$ vs. $C_{36}$ and General Affine Three-Fiber Capacity Bound

## Target Problem & Exact Scope

Compare the finite abelian groups $G = C_2^2 \times C_3^2$ and $C_{36} \cong C_4 \times C_9$ of order $36$ with respect to which multisets of subgroup indices $[G : H_1], \dots, [G : H_k]$ can be realized by pairwise disjoint cosets. Whether every disjoint-coset index multiset ($G$-harmonic tuple) of a finite group can be realized in a cyclic group was posed by Yuval Ginosar (recorded as Question 1 in **Leo Margolis and Ofir Schnabel**, *Beitr. Algebra Geom.* **60** (2019), 399--418) and underlies cyclic-reduction approaches to Zhi-Wei Sun's disjoint coset conjecture (`arXiv:0807.2207v1`). While **Murali Menon** (`arXiv:2608.15873v1`, August 2026) recently disproved Ginosar's question using **non-abelian** groups of orders $60$ ($A_5$) and $48$ at length $k = 5$ (noting order $48$ as the smallest counterexample found there), and sibling directory [Dir 157](../157_sun_nilpotent_two_prime_coset_compression_and_two_layer_charging/README.md) proves exact cyclic compression whenever one Sylow factor of a two-prime group $P \times Q$ is cyclic, $G = C_2^2 \times C_3^2$ (order $36 < 48$) is the smallest two-prime group with neither Sylow factor cyclic.

We provide a complete, exact classification across all lengths $1 \le k \le 36$, together with a general affine-plane three-fiber bound:

1. **Complete Exact Classification for All $1 \le k \le 36$**:
   - In $C_{36} \cong C_4 \times C_9$, guillotine recursion over the two coprime Sylow subgroup trees produces exactly **$1,488$** realizable non-singleton size vectors, **$708$** minimal-step exterior boundary vectors, and **$133$** inclusion-minimal cyclic obstructions.
   - In $C_2^2 \times C_3^2$, encoding the $30$ legal row patterns on $\mathrm{AG}(2,3)$ across the $4$ rows of $C_2^2$ compresses all $\binom{33}{4} = 40,920$ row multisets into exactly **$203$** realizability signatures.
   - Screening the $133$ minimal cyclic obstructions against the $203$ non-cyclic signatures isolates **exactly four** inclusion-minimal non-cyclic index multisets, all of total volume $35$:
     - $\{9^2, 12^5, 18^6\}$ ($k = 13$),
     - $\{9, 12^5, 18^8\}$ ($k = 14$),
     - $\{12^7, 18^7\}$ ($k = 14$),
     - $\{12^5, 18^{10}\}$ ($k = 15$).
   - Because each minimal core has volume $35$, the only strict realizable supersets add a single point (index $36$). Hence across all $1 \le k \le 36$, there are **exactly $8$** index multisets realizable in $C_2^2 \times C_3^2$ but not in $C_{36}$:
     - $k \in [1, 12]$: $0$ exceptions (universal cyclic reduction holds);
     - $k = 13, 14, 15, 16$: **$1, 3, 3, 1$** exceptions respectively;
     - $k \in [17, 36]$: **$0$** exceptions (universal cyclic reduction is restored for all $k \ge 17$).
2. **General Affine Three-Fiber Multi-Cover Bound**: In any finite affine plane of order $q \ge 3$ (not restricted to odd primes), given three families of $a, b, c$ distinct parallel lines respectively (with at least one unused parallel direction), the number of points covered by at least two families satisfies
   $$n_2 + n_3 \le q \left\lfloor \frac{a + b + c}{2} \right\rfloor.$$

## Verification

Run `python -B -S verify_c2sq_c3sq_z36_coset_classification.py` and `python -B -S -O verify_c2sq_c3sq_z36_coset_classification.py` (standard library only, zero floating-point arithmetic, 8 physical source-level mutations verified and rejected).

## Priority & Attribution Note

- **Problem lineage & prior-art boundary**: Ginosar's question on cyclic realizability of disjoint-coset index tuples appears as Question 1 in Margolis and Schnabel (*Beitr. Algebra Geom.* **60** (2019), 399--418). Murali Menon (`arXiv:2608.15873v1`, `2026-08-16T17:49:51Z`) constructed non-abelian counterexamples of orders $60$ and $48$ ($k = 5$), without addressing abelian groups, order $36$, or affine-plane multi-cover bounds.
- **External priority status**: Timestamped in commit `11016dff767f994f28d1526af30ccd70d1456f1d` (`2026-12-25T02:43:35Z`) with `0/15` external collisions on the exact 8-exception $C_2^2 \times C_3^2$ vs. $C_{36}$ classification or the general affine three-fiber bound across all B656 registries.

## References

1. Marc A. Berger, Alexander Felzenbaum, and Aviezri Fraenkel, *The Herzog-Schonheim Conjecture for Finite Nilpotent Groups*, Canadian Mathematical Bulletin **29** (1986), no. 3, 329--333, DOI: `10.4153/cmb-1986-050-0`.
2. Zhi-Wei Sun, *On the Herzog--Schonheim conjecture for uniform covers of groups*, Journal of Algebra **273** (2004), no. 1, 153--175, DOI: `10.1016/s0021-8693(03)00526-x`.
3. Zhi-Wei Sun, *Finite covers of groups by cosets or subgroups*, International Journal of Mathematics **17** (2006), no. 09, 1047--1064, DOI: `10.1142/s0129167x06003813`.
4. Gunter Lettl and Zhi-Wei Sun, *On covers of abelian groups by cosets*, Acta Arithmetica **131** (2008), no. 4, 341--350, DOI: `10.4064/aa131-4-3`.
5. Wan-Jie Zhu, *On Sun's conjecture concerning disjoint cosets*, International Journal of Modern Mathematics **3** (2008), 197--206 (`arXiv:0807.2207v1`). https://arxiv.org/abs/0807.2207v1
6. Leo Margolis and Ofir Schnabel, *The Herzog--Schonheim conjecture for small groups and harmonic subgroups*, Beitrage zur Algebra und Geometrie / Contributions to Algebra and Geometry **60** (2019), no. 3, 399--418, DOI: `10.1007/s13366-018-0419-1`.
7. Murali Menon, *Two Questions on $G$-Harmonic Tuples*, `arXiv:2608.15873v1` [math.GR] (2026). https://arxiv.org/abs/2608.15873v1
