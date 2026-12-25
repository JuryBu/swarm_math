# Exact Classification of Non-Cyclic Disjoint Coset Index Multisets in $C_2^2 \times C_3^2$ vs. $C_{36}$ and General Affine Three-Fiber Capacity Bound

## Target Problem & Exact Scope

Compare the finite abelian groups $G = C_2^2 \times C_3^2$ and $C_{36} \cong C_4 \times C_9$ of order $36$ with respect to which multisets of subgroup indices $[G : H_1], \dots, [G : H_k]$ can be realized by pairwise disjoint cosets.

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
