# A Commutator That Is a Sum of Cube-Zero but Not Square-Zero Elements

## Target Problem

- **Source:** E. Gardella, T.-K. Lee, and H. Thiel, *Fully noncentral Lie ideals and invariant additive subgroups in rings*, *Journal of the London Mathematical Society* (2) **111**(3) (2025), e70127, DOI [`10.1112/jlms.70127`](https://doi.org/10.1112/jlms.70127) (preprint [arXiv:2409.03362v2](https://arxiv.org/abs/2409.03362v2)), **Question 6.7**.
- **Status:** Complete negative answer.

## Main Result

There exists a countable, nonunital associative $\mathbb Q$-algebra $R = E(A) = A \oplus (A \otimes_{\mathbb Q} A)$ satisfying every hypothesis of Question 6.7—every proper two-sided ring ideal is contained in a nonexceptional prime ideal (of characteristic zero), the commutator subgroup $[R,R]$ is full (in fact $R[R,R]R = R$), and every element of $[R,R]$ is a sum of at most **four** cube-zero elements—yet $R$ contains a commutator that is **not** a finite sum of square-zero elements.

- **Tensor-extension lifting obstruction:** Equipping $M = A \otimes_{\mathbb Q} A$ with the outer bimodule action and $(a,u)(b,v) = (ab, av+ub+a\otimes b)$, any $A$ satisfying $x \notin xA$ and $x \notin Ax$ for all $x \ne 0$ forces the entire set of square-zero elements of $E(A)$ to equal the square-zero ideal $M$.
- **Explicit valuation matrix base:** Taking $D = \{f \in \mathbb Q(t_1, t_2, \ldots) : v(f) > 0\}$ for the lexicographic monomial valuation on $G = \bigoplus_{j\ge 1}\mathbb Z e_j$ and $A = M_2(D)$ yields $A = A^2$, strict value increase on products, cofinal characteristic-zero prime ideals $P_n = M_2(I_n)$ covering all proper additive ring ideals, full commutator ideal, and an explicit 4-term decomposition (three cube-zero lifts of trace-zero $2\times 2$ square-zero matrices plus one kernel element).
- **Unique-maximal-ideal variant:** Replacing $A$ by a countable simple nil $\mathbb Q$-algebra with $A^2 \ne 0$ (Smoktunowicz 2002; Gubarev 2026) produces a nil counterexample in which $M$ is the unique maximal proper two-sided ideal.

## Files and Reproducibility

| File | Description |
|---|---|
| `manuscript.md` | Self-contained proof of the main counterexample and the simple-nil variant. |
| `verify_commutator_sqzero.py` | Primary exact Laurent-matrix & outer-tensor symbolic verifier (21/21 physical single-line mutations rejected). |
| `independent_verify_commutator_sqzero.py` | Zero-shared-code independent verifier using multi-term multivariate rational functions $\mathbb Q(t_1,\ldots,t_N)$, exact lexicographic valuation arithmetic, finite-dimensional linear-functional tensor obstruction proof via `Fraction` RREF, explicit non-monomial prime-cover sandwich & 4-cube-zero commutator decomposition, $s_4$ polynomial checks over $\mathbb F_2$ vs $\mathbb Q$, and 22/22 physical single-line mutations rejected. |

Run both verifiers offline with Python 3.9+ standard library only:

```bash
python -B -S verify_commutator_sqzero.py
python -B -S verify_commutator_sqzero.py --mutate
python -B -S independent_verify_commutator_sqzero.py
python -B -S independent_verify_commutator_sqzero.py --mutate
```
