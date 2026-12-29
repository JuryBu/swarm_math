# Which Module $S$-Matrix Detects Weak Factorizability of Semisimple Braided Module Categories?

## Problem Source
- **Paper**: Chelsea Walton and Harshit Yadav, *Nondegenerate module categories*, *Mathematische Zeitschrift* **310**, article 37 (2025), DOI: `10.1007/s00209-025-03723-9`, `arXiv:2411.18453v2`.
- **Target**: **Question 5.17** — asking for the exact connection between the weak factorizability condition of a braided module category and the invertibility of $S$-matrices for braided module categories in the semisimple case.

## Main Results
For an indecomposable finite semisimple braided left $\mathcal{C}$-module category $(\mathcal{M}, e)$ over a braided fusion category $\mathcal{C}$ (with $I = \operatorname{Irr}(\mathcal{C})$, $A = \operatorname{Irr}(\mathcal{M})$, and transparent labels $T = \operatorname{Irr}(\mathcal{Z}_2(\mathcal{C}))$):
1. **Exact pivotal-free coordinate identity (Theorem 1)**: In canonical end bases for $E_{\mathcal{C}} = \bigoplus_{X \in I} X \otimes X^*$ and $E_{\mathcal{M}} = \bigoplus_{a \in A} [a,a]$, the Walton–Yadav universal copairing map $\Omega_{\mathcal{M}}: \operatorname{Hom}_{\mathcal{C}}(E_{\mathcal{C}}, \mathbf{1}) \to \operatorname{Hom}_{\mathcal{C}}(\mathbf{1}, E_{\mathcal{M}})$ has entries $(\Omega_{\mathcal{M}})_{a, X} = F_{a, X^*}$, where $F: k^I \to k^A$ is the full-column normalized partial-trace matrix extending Johnson-Freyd–Reutter's formula to **all** simple objects of $\mathcal{C}$. No pivotal or spherical structure on $\mathcal{C}$ or $\mathcal{M}$ is needed. Thus weak factorizability is equivalent to square invertibility of $F$.
2. **Exact rank, kernel, and cokernel formulas**: Separating the transparent columns $T$ and non-transparent columns $N = I \setminus T$ gives $\operatorname{rank}(\Omega_{\mathcal{M}}) = 1 + \operatorname{rank}(D)$, $\ker(\Omega_{\mathcal{M}}) \cong k^{|T|-1} \oplus \ker(D)$, and $\operatorname{coker}(\Omega_{\mathcal{M}}) \cong k^{A\setminus\{a_0\}} / D k^N$.
3. **Characteristic-zero characterization & distinction of the three matrices (Theorem 2)**: In characteristic zero, $(\mathcal{M}, e)$ is weakly factorizable $\iff F$ is square invertible $\iff \mathcal{Z}_2(\mathcal{C}) \simeq \mathrm{Vec}$ (in which case $\mathcal{M}$ is braided-module equivalent to the regular module, matching Davydov–Nikshych, Prop. 4.17). By contrast, Johnson-Freyd–Reutter's literal fixed-module transparent-column restriction $L = F|_T = \mathbf{1}_A \ell^{\mathsf{T}}$ always has rank $1$ (square invertible iff $\mathcal{C} \simeq \mathrm{Vec}$), while their invertible global $2$-categorical matrix $G$ is indexed by components of braided modules rather than simple objects of a single module category (and for Tannakian $\operatorname{Rep}(G)$ relates to the ordinary character table via $G^{\mathrm{framed}}\operatorname{diag}(\dim V)$).

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof (all referee refinements incorporated).
- `verify_braided_module_smatrix.py`: Primary offline pure Python 3.9+ stdlib verifier (9 cyclic pointed categories, 2 Klein-4 categories, $\operatorname{Rep}(S_3)$ regular/fiber actions, $D(S_3)$, Ising/Tambara–Yamagami, and Fibonacci models + `25/25` single-line mathematical mutations via `--mutate`).
- `independent_verify_braided_module_smatrix.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (`14` categorical models including framed vs ordinary $\operatorname{Rep}(S_3)$ character-table diagnostics + `22/22` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_braided_module_smatrix.py
python -B -S -O verify_braided_module_smatrix.py
python -B -S verify_braided_module_smatrix.py --mutate
python -B -S independent_verify_braided_module_smatrix.py
python -B -S -O independent_verify_braided_module_smatrix.py
python -B -S independent_verify_braided_module_smatrix.py --mutate
```
