# Exact State-Set Preservation $\Phi(QP(A_1)) \subseteq QP(A_2)$ Under Tracial Quantum Isomorphism Channels and Explicit $10 \to 4$ Non-Surjectivity Witness (BCGS `arXiv:2606.13928v1`, §5)

## Target Problem & Exact Scope

**Pedro Baptista, Gabriel Coutinho, Chris Godsil, and Simon Schmidt (*Compact graphs and quantum automorphisms*, `arXiv:2606.13928v1`, Definition 2 [p. 5], Lemma 9 [p. 9], and Section 5 Open Question 3 [p. 19])**:

For a finite graph with adjacency matrix $A$, the quantum fractional automorphism polytope/convex set $QP(A)$ is the closed convex set of matrices $(\rho(u_{ij}))$ as $\rho$ ranges over all states of the **universal** $C^*$-algebra $C(G^+(A))$ of the quantum automorphism group. Section 5 asks whether quantum isomorphism preserves $QP(A)$ (and separately whether polytopality of $QP(A)$ is preserved).

*(Exact scope & boundary: For every quantum isomorphism witness $(B, v, \tau)$—a magic unitary $v = (v_{xa})$ in a $C^*$-algebra $B$ satisfying $A_1 v = v A_2$ together with a tracial state $\tau$ on $B$—we prove at the **true universal $C^*$-state level** (via coupled left/right GNS multiplication, not merely checking first-moment linear equations) that the induced channel $\Phi(M)_{ab} = \sum_{x,y} \tau(v_{xa} v_{yb}) M_{xy}$ maps $QP(A_1)$ into $QP(A_2)$ without assuming graph regularity, traciality of $\rho$, or commutativity of $v$. Consequently, $\Phi$ also maps the commutant $QO(X_1)'$ into $QO(X_2)'$ and preserves doubly stochastic sections, identity, all-ones, trace, and 1-WL color-cell averages. We further construct an explicit noncommuting $M_2(\mathbb{C})$ magic unitary witness on both $K_4$ and $K_4 \sqcup K_1$ whose commutant has exact dimension $10$ (orbital algebra dimension $5$ on $K_4 \sqcup K_1$) and whose channel image has exact dimension $4$ ($10 \to 4$), disproving surjectivity of arbitrary tracial channels. This does **not** decide whether $QP(A_1)$ and $QP(A_2)$ are simultaneously polytopes or whether some other witness induces a bijection.)*

## Main Theorems

1. **Universal State-Set Preservation**: Let $A_1, A_2$ be adjacency matrices of quantum-isomorphic graphs with magic unitary $v = (v_{xa})$ over a $C^*$-algebra $B$ satisfying $A_1 v = v A_2$, and let $\tau$ be any tracial state on $B$. Define $\Phi(M)_{ab} := \sum_{x, y} \tau(v_{xa} v_{yb}) M_{xy}$. Then:
   $$\Phi\big(QP(A_1)\big) \subseteq QP(A_2), \qquad \Phi\big(QO(X_1)'\big) \subseteq QO(X_2)'.$$
   Moreover, $\Phi$ maps doubly stochastic matrices to doubly stochastic matrices, satisfies $\Phi(I) = I$, $\Phi(J) = J$, preserves trace, and intertwines 1-WL color-class averages $E_1 J E_1 / |C| \mapsto E_2 J E_2 / |C|$.
2. **Explicit Non-Surjectivity Witness ($10 \to 4$)**: On both $K_4$ and $K_4 \sqcup K_1$, the commutant $QO(X)'$ has exact dimension $10$ (and the orbital algebra of $K_4 \sqcup K_1$ has exact dimension $5$: four-clique diagonal, isolated-vertex diagonal, off-diagonal clique block, and two cross blocks). Taking noncommuting rank-1 projections $p = \operatorname{diag}(1, 0)$ and $q = \frac{1}{2}J_2$ in $M_2(\mathbb{C})$ on two disjoint $2 \times 2$ blocks (plus $I_2$ on the isolated vertex for $K_4 \sqcup K_1$) with normalized trace $\tau = \frac{1}{2}\operatorname{Tr}$ yields a valid quantum isomorphism channel $\Phi$ equal to conjugation-averaging over $\{\mathrm{id}, (12), (34), (12)(34)\}$, which projects the 10-dimensional commutant onto a **4-dimensional** subspace and omits classical automorphisms such as $(13)(24) \in QP(A)$.

## Proof Summary (Left-Right GNS Coupling)

Given $M \in QP(A_1)$, let $(H_\rho, u, \xi_\rho)$ be the GNS representation realizing $M_{xy} = \langle \xi_\rho, u_{xy} \xi_\rho \rangle$. Form the GNS Hilbert space $L^2(B, \tau)$ of the tracial state $\tau$ (quotienting by the GNS null ideal if $\tau$ is unfaithful), with commuting left multiplication $\lambda$ and right anti-representation $R$ sharing the same cyclic trace vector $1$. On $H = L^2(B, \tau) \otimes H_\rho$, define
$$W_{ab} := \sum_{x, y} \lambda(v_{xa}) R(v_{yb}) \otimes u_{xy}, \qquad \text{i.e., } W = \lambda(v)^t\, u\, R(v).$$
Because $\lambda(v)^t$, $u$, and $R(v)$ are magic unitaries with mutually commuting entries, their product $W$ is a magic unitary satisfying $A_2 W = W A_2$. By universality of $C(G^+(A_2))$, the vector state $\langle 1 \otimes \xi_\rho, W_{ab} (1 \otimes \xi_\rho) \rangle = \sum_{x, y} \tau(v_{xa} v_{yb}) \rho(u_{xy}) = \Phi(M)_{ab}$ belongs to $QP(A_2)$.

## Independent Zero-Float Verification

`verify_bcgs_quantum_iso_qp.py` uses exact rational matrix arithmetic and Gaussian elimination over $\mathbb{Q}$ to verify $pq \ne qp$, all four cross-block traces $\tau(a b) = 1/4$, exact entrywise equality of the tracial channel $\Phi$ with 4-element group averaging on all matrix units for $n = 4$ ($K_4$) and $n = 5$ ($K_4 \sqcup K_1$), exact commutant and image ranks $10 \to 4$, idempotence of $\Phi$, omission of $(13)(24)$ from the image, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_bcgs_quantum_iso_qp.py
python -B -S -O verify_bcgs_quantum_iso_qp.py
```

## Priority & Attribution Note

- **Repository Priority Anchor**: First committed in this repository (`5abefb2a125124a51fb710bccff3f985fd9e044e`) on `2026-12-25T07:57:53Z` (Unix `1798185473`).
- **Prior-Art & Scope Boundary**: Lupini, Mančinska, and Roberson (*J. Funct. Anal.* **279** (2020), 108592, Theorem 4.6) proved that quantum isomorphism induces an algebra isomorphism between the quantum orbital algebras $QO(X_1)$ and $QO(X_2)$, while Baptista, Coutinho, Godsil, and Schmidt (`arXiv:2606.13928v1`, Section 5, p. 19) introduced the universal state-evaluation set $QP(A)$ and asked whether quantum isomorphism maps $QP(A_1)$ to $QP(A_2)$ (preserving the commutant $QO(X)'$) and whether polytopality of $QP(A)$ is preserved. This note resolves the forward state-set and commutant preservation $\Phi(QP(A_1)) \subseteq QP(A_2)$ and $\Phi(QO(X_1)') \subseteq QO(X_2)'$ for every tracial quantum isomorphism witness via left–right GNS coupling $W = \lambda(v)^t u R(v)$, demonstrates non-surjectivity ($10 \to 4$) of individual tracial channels on $K_4$ and $K_4 \sqcup K_1$, and leaves the polytopality equivalence open. (Sibling note `results/221_bcgs_2606_13928v1_s34_nonregular_pseudo_quantum_compactness` addresses the separate Section 3.4 Question 1 on non-regular pseudo quantum compactness.)

## References

1. Pedro Baptista, Gabriel Coutinho, Chris Godsil, and Simon Schmidt, *Compact graphs and quantum automorphisms*, `arXiv:2606.13928v1` [math.CO] (submitted June 11, 2026), Definition 2 (p. 5), Lemma 9 (p. 9), and Section 5, third bullet open question (p. 19).
2. Martino Lupini, Laura Mančinska, and David E. Roberson, *Nonlocal games and quantum permutation groups*, *Journal of Functional Analysis* **279** (2020), no. 5, Art. 108592, `doi:10.1016/j.jfa.2020.108592` (`arXiv:1712.01820` [quant-ph], Theorem 4.6).
