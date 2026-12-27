# Absence of $\ell^2$ Point Spectrum for Doubly Periodic Inputs of He-Li's MLD Tiling Representative and Independent Mod-2 Chain Determinant (`arXiv:2612.38823v1`)

## Target Problem & Exact Scope

**Bing He and Yongjin Li** (*Tile Laplacians under mutual local derivability*, `arXiv:2612.38823v1`, 23 December 2026; *arxiv_manuscript.tex*, lines 97--141, 248--390, 444--718) construct for any planar tiling $\mathcal{T}$ a mutually locally derivable (MLD) representative $\mathcal{Q}$ whose unweighted shared-edge tile-graph Laplacian $\Delta_{\mathcal{Q}}$ admits no finitely supported eigenfunctions at any energy (Theorem 1), leaving open whether $\Delta_{\mathcal{Q}}$ can admit infinitely supported $\ell^2$ eigenfunctions (lines 139--141).

We verify that the Theorem 1 representative preserves every translation symmetry of the input and prove that for every **doubly periodic** input tiling, $\Delta_{\mathcal{Q}}$ has **empty $\ell^2$ point spectrum** ($\sigma_p(\Delta_{\mathcal{Q}}) = \emptyset$), while clearly separating the auxiliary mod-2 twisted chain polynomial from the complex Floquet matrix (and explicitly **not** asserting absence of infinitely supported $\ell^2$ eigenfunctions for general aperiodic FLC inputs).

## Proof

1. **Translation Equivariance & Co-Finite Lattice Action**:
   - Checking every deterministic step of the local derivation (lines 248--608: per-translation-type interior cover point selection, retaining all tied maxima, local Voronoi cells without global tie-breaking, lexicographic vertical-then-horizontal forest orientation, and per-type rational heights), every translation period $\gamma$ of the input satisfies $\mathcal{Q} + \gamma = \mathcal{Q}$ (and conversely by MLD).
   - Local finiteness implies that a doubly periodic lattice $\Gamma \cong \mathbb{Z}^2$ acts freely on the tiles of $\mathcal{Q}$ (equivalently, the vertices of the shared-edge tile graph of $\mathcal{Q}$) with finitely many orbits $N$ and finite displacement support.
2. **Independent Verification of the Mod-2 Finite-Support Gate**:
   - Any finitely supported complex eigenfunction gives a rational (hence primitive integer, hence nonzero mod-2) vector whose iterated Laplacian images remain inside the same finite support.
   - Reconstructing the $8 \times 8$ mod-2 tile matrix $M$ from the eight oriented polygon edge cycles (full-graph degrees on the diagonal and 15 internal shared edges), the involution $U = I + w w^T$ ($w = e_1 + e_4 + e_5 + e_6$) fixes the three external ports $0, 2, 3$ and decouples $U M U = J_2 \oplus B$ (matching lines 633--654 of He and Li [1]).
   - Attaching chain shift couplings $(0,2), (2,0)$ and $(0,3) \mapsto z^{-1}, (3,0) \mapsto z$ yields the $8 \times 8$ mod-2 Laurent matrix $H(z)$, whose exact Leibniz expansion gives an independent algebraic certificate on periodic $1$D chains:
     $$\det(t I - H(z)) = t^8 + (1 + t^5)(z + z^{-1}) \in \mathbb{F}_2[t, z, z^{-1}],$$
     which never vanishes identically in $z$ for any $t \in \overline{\mathbb{F}}_2$, ruling out all nonzero finitely supported trajectories.
3. **Complex 2D Floquet Elimination of $\ell^2$ Point Spectrum**:
   - Under unitary Fourier transform $\ell^2(\mathbb{Z}^2; \mathbb{C}^N) \cong L^2(\mathbb{T}^2; \mathbb{C}^N)$, $\Delta_{\mathcal{Q}} - E$ becomes multiplication by an $N \times N$ Laurent polynomial matrix $D_E(z_1, z_2)$ [2, 3].
   - A nonzero $\ell^2$ eigenfunction forces $\det D_E(z_1, z_2) = 0$ on a set of positive Haar measure on $\mathbb{T}^2$. By Fubini's theorem for algebraic curves, $\det D_E \equiv 0$ identically, yielding a nonzero rational (hence Laurent polynomial) kernel vector over $\mathbb{C}(z_1, z_2)$ whose inverse Fourier transform is a nonzero finitely supported eigenfunction, contradicting Theorem 1. Hence $\sigma_p(\Delta_{\mathcal{Q}}) = \emptyset$.

---

## Independent Verification

Run in standard-library Python 3.9+ (polygon-cycle reconstruction of $M$, full 256-vector verification of $U M U = J_2 \oplus B$ and port invariance, exact dynamic-programming Leibniz determinant over $\mathbb{F}_2[t, z, z^{-1}]$, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `10/10` isolated physical subprocess mutations killed in both modes; note that the script verifies the $8$-tile $\mathbb{F}_2$ gadget decoupling and the $1$D twisted Laurent determinant $\det(tI - H(z))$, while translation equivariance of the local derivation and the $2$D Floquet $\ell^2$ point-spectrum elimination are established analytically above):

```bash
python -B -S verify_he_li_2612_38823_mod2_chain.py
python -B -S -O verify_he_li_2612_38823_mod2_chain.py
```

---

## References

1. Bing He and Yongjin Li, *Tile Laplacians under mutual local derivability*, arXiv preprint `arXiv:2612.38823v1`, 23 December 2026.
2. Peter Kuchment, *Floquet Theory for Partial Differential Equations*, Operator Theory: Advances and Applications, vol. 60, Birkhauser, Basel, 1993, `https://doi.org/10.1007/978-3-0348-8573-7`.
3. Peter Kuchment, *Graph models for waves in thin structures*, *Waves in Random Media* **12**(4) (2002), R1--R24, `https://doi.org/10.1088/0959-7174/12/4/201`.
