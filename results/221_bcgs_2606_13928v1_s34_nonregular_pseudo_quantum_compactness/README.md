# Invariance of Pseudo Quantum Compactness Under Quantum Isomorphism for Arbitrary (Non-Regular) Finite Simple Graphs (Baptista-Coutinho-Godsil-Schmidt `arXiv:2606.13928v1` §3.4)

## Target Problem & Exact Scope

**Pedro Baptista, Gabriel Coutinho, Chris Godsil, and Simon Schmidt (`arXiv:2606.13928v1`, §3.4, immediately following Theorem 15, p. 11)** & **Martino Lupini, Laura Mančinska, and David E. Roberson (`arXiv:1712.01820v2`, *J. Funct. Anal.* **279**(5) (2020), 108592, DOI `10.1016/j.jfa.2020.108592`, Theorem 4.6)**:

Theorem 15 of `arXiv:2606.13928v1` proves that pseudo quantum compactness is invariant under quantum isomorphism for **regular** graphs. Immediately following Theorem 15, the authors ask two questions: (1) whether regularity can be dropped, and (2) whether quantum compactness itself ($QP(A) = S(A)$) is invariant under quantum isomorphism.

*(Exact scope: This completely resolves Question (1) in the affirmative for all finite simple undirected graphs—including non-regular and disconnected graphs—while also generalizing Lemmas 7 and 10. Question (2) concerning true quantum compactness remains open.)*

## Main Theorems

Let $X = (V, E)$ be any finite simple undirected graph with adjacency matrix $A$, all-ones matrix $J$, coarsest equitable (1-WL) partition $\pi = \{C_1, \dots, C_k\}$, cell diagonal indicators $E_C$, block-averaging matrix $B_\pi = \sum_{C \in \pi} |C|^{-1} E_C J E_C$, and unital real $*$-algebra $\mathcal{P}_{J,\pi}(X) = \langle A, J, (E_C)_{C \in \pi} \rangle_{\mathbb{R}}$.

1. **Generalization of Lemmas 7 and 10**: For $\mathcal{Q} \in \{\mathcal{O}(X), \mathcal{QO}(X)\}$,
   $$\mathrm{ds}(\mathcal{Q}') = S(A) \iff \mathcal{Q} = \mathcal{P}_{J,\pi}(X).$$
2. **Invariance Without Regularity (Affirmative Answer to §3.4 Question 1)**: If finite simple graphs $X_1$ and $X_2$ are quantum isomorphic ($X_1 \cong_q X_2$), then $X_1$ is pseudo quantum compact if and only if $X_2$ is pseudo quantum compact.

## Proof Summary

1. **Support of Doubly Stochastic Commutants & Interior Point $B_\pi$**: For any doubly stochastic $M \in S(A)$ and any invariant color indicator $\mathbf{1}_C$ ($M\mathbf{1}_C = \mathbf{1}_C$), setting $w = A\mathbf{1}_C$ yields $Mw = w$ and $\sum_{ij} M_{ij}(w_i - w_j)^2 = 2\|w\|^2 - 2 w^{\mathsf{T}} M w = 0$, forcing $M_{ij} = 0$ whenever $w_i \ne w_j$. Inducting along 1-WL color refinement shows $M E_C = E_C M$ for all $C \in \pi$. By equitable double-counting, $B_\pi \in S(A)$. Conversely, spectral interpolation on $I \circ (A E_C J)$ shows $E_C \in \mathcal{CA}(X) \subseteq \mathcal{QO}(X) \subseteq \mathcal{O}(X)$.
2. **Real Double Commutant**: Any $M \in \mathcal{P}_{J,\pi}(X)'$ is block-diagonal on $\pi$ with uniform row/column sum $\lambda$; for $N = M - \lambda I \ne 0$, taking $0 < \varepsilon \le (\max |C| \cdot \|N\|_\infty)^{-1}$ places $B_\pi + \varepsilon N \in S(A) = \mathrm{ds}(\mathcal{Q}') \subseteq \mathcal{Q}'$, forcing $\mathcal{Q}' = \mathcal{P}_{J,\pi}(X)'$. Taking real parts of the finite-dimensional complex $C^*$-algebra bicommutant theorem gives $\mathcal{Q} = \mathcal{P}_{J,\pi}(X)$.
3. **Transport Under Quantum Isomorphism**: By Lupini–Mančinska–Roberson (`arXiv:1712.01820v2`, Theorem 4.6; *J. Funct. Anal.* **279**(5) (2020), 108592, valid for arbitrary finite graphs without regularity or tracial-state assumptions), a quantum isomorphism $u = (u_{xy})$ between $X_1$ and $X_2$ induces a bijection $f : \mathcal{I}_1 \to \mathcal{I}_2$ between their quantum orbital relations (via $(x, x') \sim_u (y, y') \iff u_{xy} u_{x'y'} \ne 0$) preserving all intersection numbers $p_{ij}^k = q_{f(i)f(j)}^{f(k)}$. Its scalar linear extension $\Phi : \mathcal{QO}(X_1) \to \mathcal{QO}(X_2)$ sending characteristic matrices $A^i \mapsto B^{f(i)}$ is a coherent-algebra isomorphism preserving matrix multiplication, transpose, Schur product $\circ$, $I$, $J$, and $A$ (hence preserving diagonal extraction $\Phi(I \circ Y) = I \circ \Phi(Y)$). Inducting through 1-WL interpolation gives $\Phi(\mathcal{P}_{J,\pi_1}(X_1)) = \mathcal{P}_{J,\pi_2}(X_2)$, completing the equivalence.

## Priority & Attribution Note

- **Step 3 exposition repair**: Replaced an earlier shorthand $\Phi(Y) = u^* Y u$ (which takes values in $M_n(\mathcal{A})$ over the underlying $C^*$-algebra $\mathcal{A}$ rather than scalar matrices when no tracial state is assumed) with the exact combinatorial quantum-orbital coherent-algebra isomorphism $A^i \mapsto B^{f(i)}$ of Lupini, Mančinska, and Roberson [2, Theorem 4.6], and unified the diagonal cell-indicator notation $E_C$ in Step 1.
- **External priority & sibling scope**: Retrospective 15-source audit (anchor commit `36d625e5`, `2026-12-25T07:18:12Z`) found `0/15` external collisions on §3.4 Question (1). Sibling `results/238_bcgs_quantum_isomorphism_qp_state_preservation` (commit `5abefb2a`, `+2,381 s`) studies §5 tracial quantum isomorphism channels on $QP(A)$ and is disjoint from §3.4 Question (1).

## Independent Zero-Float Verification

`verify_bcgs_2606_13928v1_nonregular_quantum_graphs.py` verifies exact 1-WL color refinement, $B_\pi A = A B_\pi$ and doubly stochasticity, exact algebra closure dimensions for canonical non-regular graphs $K_{2,3}$ (`5 < 6`, partition `[2, 3]`) and $P_4$ (dimension `8`, partition `[2, 2]`), exhaustive verification across all 64 labeled 4-vertex graphs, and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_bcgs_2606_13928v1_nonregular_quantum_graphs.py
python -B -S -O verify_bcgs_2606_13928v1_nonregular_quantum_graphs.py
```

## References

1. Pedro Baptista, Gabriel Coutinho, Chris Godsil, and Simon Schmidt, *Compact graphs and quantum automorphisms*, `arXiv:2606.13928v1` (2026), Lemmas 7 & 10 and §3.4, Theorem 15 (p. 11).
2. Martino Lupini, Laura Mančinska, and David E. Roberson, *Nonlocal games and quantum permutation groups*, Journal of Functional Analysis **279** (2020), no. 5, 108592, DOI: `10.1016/j.jfa.2020.108592` (`arXiv:1712.01820v2`, Theorem 4.6).
