# Complete AS-Gorenstein Criterion for Noncommutative Taft Invariants of Down-Up Algebras

## Problem Source
- **Paper**: Simon Crawford, Jason Gaddis, and Robert Won, *Actions of Taft Algebras on Noetherian Down-Up Algebras*, *Transformation Groups* **31** (2026), no. 3, 2581--2626, DOI: `10.1007/s00031-025-09921-3`, `arXiv:2409.17890v1`.
- **Target**: **Table 1 & Section 6 closing questions** (published VoR pp. 2623--2624, `main.tex:2152-2181`), asking for a complete characterization of when the noncommutative invariant subring $R = A(\alpha,\beta)^{T_n}$ (in the $\operatorname{ord}(\sqrt{\omega}) = 2n$ branch) is Artin--Schelter Gorenstein—specifically resolving uniqueness at powers of two, completeness of the three classes at odd primes, and the structural origin of all uncircled composite-order check marks in Table 1.

## Main Results
1. **Exact Arithmetic Necessary and Sufficient Criterion (All $n \ge 2$ and $0 \le k < n$)**:
   - Setting $r = k + 1$, $s = 2k + 1$, $D = \gcd(n, r)$, $E = \gcd(n, s)$, and $h = 2$ if $E = 1$ else $h = E$, we prove
     $$A(\alpha, \beta)^{T_n} \text{ is AS Gorenstein} \iff n \mid hr + Ds,$$
     and in the affirmative case its graded Hilbert series satisfies the exact reciprocity equation $H_R(t^{-1}) = -t^{h+2D} H_R(t)$.
   - **Proof Mechanism**: Realize the exact cyclic trace series of [1, Lemma 6.11] on the commutative graded Cohen--Macaulay domain $S = K[a,b,c,d]/(a^2 - b^{2n-2}d) \hookrightarrow K[b,c,z]$. Since $R$ is a noetherian connected graded AS Cohen--Macaulay PI domain ([1, Prop. 5.19, Cor. 5.20, §6]) and $S^G$ is a commutative connected graded Cohen--Macaulay domain of Krull dimension $3 = \operatorname{GKdim} R$, both sides satisfy the Stanley / Jørgensen--Zhang reciprocity theorem ([2, Theorem 6.2; 1, Theorem 2.12; 3, Theorem 4.4]). Viewing $S^G$ as a simplicial affine semigroup algebra over $P = K[b^{n/D}, c^{n/E}, d]$, the Apéry-set / socle criterion ([4, Theorems 4.6 & 4.8]) reduces Gorensteinness to membership of the unique coordinatewise maximum $(1, B - h + 1, C - D)$ in the weight-zero box, whose weight is $-hr - Ds \bmod n$.
2. **Closed-Form Consequences & Complete Explanation of Table 1**:
   - **Powers of two ($n = 2^m$)**: Unique solution $k = n - 1$ for all $m \ge 1$.
   - **Odd primes ($n = p$)**: Exactly the three classes of [1, Theorem 6.24].
   - **Odd prime powers ($n = p^m$)**: Exactly $2m + 1$ solutions ($m+1$ with $E=1$ and $m$ with $E>1$).
   - **Composite orders**: Uniformly accounts for all $15$ rows and all $12$ uncircled entries of [1, Table 1] ($2 \le n \le 16$) as well as arbitrary composite $n$.

## Contents & Independent Verification
- `manuscript.md`: Complete short paper incorporating all independent referee refinements (crediting Rosales--García-Sánchez [4, Theorems 4.6 & 4.8] for the abstract simplicial affine semigroup Apéry-set criterion, clarifying [2, Theorem 6.2] vs. PI specialization [1, Theorem 2.12] and $\dim S^G = \operatorname{GKdim} R = 3$, giving the explicit generator-swap transform $(\alpha,\beta)\mapsto(-\alpha/\beta, 1/\beta)$ and $\eta = \theta^{-1}$, and explicitly crediting [1, Table 1 & p. 2624] for the finite observations).
- `verify_taft_downup_gorenstein.py`: Primary offline pure Python 3.9+ standard-library verifier checking all $15$ published rows of Table 1, $1{,}175$ exact Artin parameter-quotient products and Stanley reciprocity checks ($2 \le n \le 48$), $135$ independent character-ring projections ($2 \le n \le 16$), $12$ dyadic orders, $28$ odd prime powers, and `25/25` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_taft_downup.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md`, verifying the simplicial affine semigroup embedding $\Lambda \subset \mathbb{Z}_{\ge 0}^3$ and direct Apéry-set intersection maxima across $665$ parameter pairs ($2 \le n \le 36$), direct cyclotomic-field $\mathbb{Q}[\omega]/(\Phi_n(\omega))$ Molien character averaging across $77$ pairs ($2 \le n \le 12$), independent coprime divisor-inversion enumeration across $2 \le n \le 60$, constructive modular-inverse enumeration of all $2m+1$ odd prime-power classes, degenerate-box and root-order branch separation checks, and `22/22` independent physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_taft_downup_gorenstein.py
python -B -S -O verify_taft_downup_gorenstein.py
python -B -S verify_taft_downup_gorenstein.py --mutate
python -B -S independent_verify_taft_downup.py
python -B -S -O independent_verify_taft_downup.py
python -B -S independent_verify_taft_downup.py --mutate
```
