# Two-Weight Orbit Closures and Picard-One Horospherical Fibrations

## Target Problem

- **Source:** A. S. Buch, P.-E. Chaput, and N. Perrin, *Equivariant rigidity of Richardson varieties*, *Pacific Journal of Mathematics* **338**(2) (2025), 209–229, DOI [`10.2140/pjm.2025.338.209`](https://doi.org/10.2140/pjm.2025.338.209) (preprint [arXiv:2409.11387v2](https://arxiv.org/abs/2409.11387v2)), **Question 9.6** (p. 226).
- **Status:** Complete negative answer to the printed question (excluding even an abstract isomorphism), together with the exact unit-length character-lattice criterion in horospherical rank $1$ and a smooth non-simply-connected equivariant counterexample.

## Main Result

1. **Dimension obstruction to Question 9.6:** For $G = \mathrm{SL}_3(\mathbb C)$ with upper-triangular Borel $B=TU$, the Zariski locally trivial $\mathbb P^2$-bundle $X = G \times^B \mathbb P(\mathbb C \oplus \mathbb C_{\omega_1} \oplus \mathbb C_{\omega_2}) \to G/B$ (a specialization of Pasquier's toroidal induction [5, Example 2.3]) is a smooth projective $G$-horospherical fivefold whose fibres are smooth toric (hence horospherical) surfaces of Picard number $1$, whereas every two-highest-weight orbit closure $\overline{\mathrm{SL}_3 \cdot [v_0 + v_1]}$ has dimension at most $\dim(G/B) + 1 = 4$. Thus no isomorphism—equivariant or abstract—exists.
2. **Rank-one unit-length realization criterion:** For any complete normal rank-$1$ $G$-horospherical variety with open-orbit data $(I, M = \mathbb Z m)$ and ray colour sets $(F_+, F_-)$, normality of every $\overline{G\cdot[v_0+v_1]}$ ($\mu_0\ne\mu_1$) follows from Vinberg–Popov [6, Theorem 10] (also proved directly via $( \mathbb C[G]^U[z_0,z_1])^T$). A $G$-equivariant two-weight realization exists iff (up to swapping $\pm m$) there exists $\lambda \in X^*(T)$ with $\lambda, \lambda+m$ dominant and $Z(\lambda)=I\cup F_+$, $Z(\lambda+m)=I\cup F_-$.
3. **Simply-connected sufficiency & isogeny obstruction:** When $[G,G]$ is simply connected, such $\lambda$ always exists; for $G = (\mathrm{SL}_2 \times \mathrm{SL}_2)/\langle(-1,-1)\rangle$ acting on the smooth rank-$1$ Picard-one variety $\mathbb P(\mathbb C^2\oplus\mathbb C^2)$, no $G$-equivariant two-weight realization exists.

## Files and Reproducibility

| File | Description |
|---|---|
| `manuscript.md` | Self-contained proof of Proposition 1, Lemma 2, Theorem 1, and full attribution ledger. |
| `verify_horospherical_two_weight.py` | Primary exact Cartan/Weyl root-system, alternant-character, fan, and colour-set verifier (21/21 physical single-line mutations rejected). |
| `independent_verify_horospherical_two_weight.py` | Zero-shared-code independent verifier using explicit $3\times 3$ Lie algebra $\mathfrak{sl}_3$ bracket & projective stabilizer `Fraction` RREF dimension computation ($\dim \mathrm{stab}\ge 4 \Rightarrow \dim\le 4 < 5$), torus-character unimodular isomorphism matrix, Vinberg–Popov homogenized monoid saturation vs non-homogenized $(2\omega,3\omega)$ non-saturation control, exhaustive $\mathrm{SO}_4$ isogeny obstruction & $\mathrm{GL}_2$ central lift checks, and 22/22 physical single-line mutations rejected. |

Run offline with Python 3.9+ standard library only:

```bash
python -B -S verify_horospherical_two_weight.py
python -B -S verify_horospherical_two_weight.py --mutate
python -B -S independent_verify_horospherical_two_weight.py
python -B -S independent_verify_horospherical_two_weight.py --mutate
```
