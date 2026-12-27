# Negative Resolution of Ivkovic's Final Question on Compact Left-Right Multipliers (`arXiv:2606.29525v4`)

## Problem Resolved

In *Periodicity and Devaney chaos in Banach algebras* ([arXiv:2606.29525v4](https://arxiv.org/abs/2606.29525v4), p. 27, lines 1937-1939), Stefan Ivkovic posed an unnumbered final question asking whether Devaney chaos of an invertible bounded operator $W \in GL(H)$ on a separable infinite-dimensional Hilbert space $H$ implies Devaney chaos of the left-right multiplier $\Phi(F) = W F U^*$ on the compact operators $\mathcal{K}(H)$ (where $U e_j = e_{j+1}$ is the bilateral shift).

## Main Results

1. **Two Independent Negative Proofs Ruling Out All Nonzero Bounded Periodic Intertwiners (Theorem 1):**
   - **Proof 1 (Uniform rigidity):** Combining Eisner and Grivaux's uniformly rigid Devaney chaotic Hilbert-space operator ($\|W^{q_l}-I\|\to 0$ with $q_l=(l+1)!$) with weak-nullity of orthonormal shifts shows $\ker(\Phi^N - I) = \{0\}$ on all of $\mathcal{B}(H)$ for every $N \ge 1$, while a direct finite-column lift shows $\Phi$ remains topologically transitive on $\mathcal{K}(H)$ for every right unitary factor.
   - **Proof 2 (Completely self-contained explicit non-rigid construction):** Restricting the bilateral shift on the weighted negative Sobolev space $\mathcal{L} = \{a : \sum_j |a_j|^2/(1+|j|)^2 < \infty\}$ to the closed span $H_0$ of base-four $\{0,1\}$-digit exponential eigenvectors yields an invertible Devaney chaotic operator $W$ with simultaneous half-period sign flips (giving self-contained transitivity on $\mathcal{K}(H_0)$ without invoking Bes-Peris) and a Rajchman-type Fourier gap functional proving $H_0 \cap c_0(\mathbb{Z}) = \{0\}$ and hence $\ker(\Phi^N - I) = \{0\}$ on $\mathcal{B}(H_0)$ for all $N \ge 1$.
   - **Explicit Non-Rigidity (Proposition 2):** The explicit operator satisfies $\|W^n - I\| \ge 2\sin(\pi/16) > 0$ for every $n \ge 1$, admitting no uniformly rigid subsequence and sharply separating its mechanism from uniformly rigid constructions (Eisner-Grivaux, He).
   - **Real Hilbert Spaces:** Both proofs extend to real separable Hilbert spaces and all real-linear bounded intertwiners without assuming complex linearity.
2. **Mixing Necessity (Theorem 3) and Relation to Menet-Papathanasiou:** Norm-density of periodic compact operators for $\Phi$ alone forces $W$ to be topologically mixing via a direct three-step proof using $D_0 = \{v : \|W^n v\| \to 0 \text{ as } n \to \pm\infty\}$. The continuous dense-range column intertwiner $J : \mathcal{K}(H) \to c_0(\mathbb{Z}, H)$ links chaos of $\Phi$ to Menet-Papathanasiou's theorem for $c_0$-shifts (explaining why that route gives a weaker negative answer without excluding all bounded periodic intertwiners).
3. **Positive Subclass (Corollary 4):** For every chaotic invertible scalar bilateral weighted shift $W e_j = w_j e_{j+1}$, $\Phi$ is Devaney chaotic on $\mathcal{K}(H)$ via Hilbert-Schmidt periodic column synthesis.

## Files

- `proof_ivkovic_2606_29525_compact_devaney_chaos.md`: Complete self-contained English proof with full literature attributions (Ivkovic, Eisner-Grivaux, Bes-Peris, Ivkovic-Tabatabaie, Badea-Grivaux, Rajchman, Kechris-Louveau, Menet-Papathanasiou, Menet, Grosse-Erdmann, Bonet-Martinez-Gimenez-Peris, He).
- `verify_ivkovic_2606_29525_compact_devaney_chaos.py`: Zero-float, pure Python 3.9+ standard-library verification script certifying the finite algebraic, cyclotomic-ring, discrete Fourier gap, non-rigidity phase-window, finite-column lift, and Hilbert-Schmidt tail identities, with 40/40 physical source-code mutations killed in both `-B -S` and `-B -S -O` modes.

## Independent Verification

Run with Python 3.9+ (standard library only):

```bash
python -B -S verify_ivkovic_2606_29525_compact_devaney_chaos.py --mutate
python -B -S -O verify_ivkovic_2606_29525_compact_devaney_chaos.py --mutate
```
