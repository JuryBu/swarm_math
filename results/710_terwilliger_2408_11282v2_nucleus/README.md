# Terwilliger Problem 14.3: Intersecting Extremal Cliques Obstruct Indicator Bases for the Nucleus

## Problem Statement

Paul Terwilliger (*Graphs and Combinatorics* **41**(5), Article 94 (2025), DOI `10.1007/s00373-025-02960-3`, `arXiv:2408.11282v2`, Problem 14.3) asked whether the nucleus $\mathcal N(x)$ of a $Q$-polynomial distance-regular graph always admits an orthogonal basis consisting of $\{0,1\}$-indicator vectors. Problem 14.6 literally asks to determine those graphs for which $\bigcap_{y\in X}\mathcal N(y)$ is nonzero.

## Main Results

- **Disproof of Problem 14.3 (`manuscript.md`, Theorem 1 & Section 2)**: Using the coordinate partition criterion and the first-shell isomorphism $N_1 \cong E_1^* N$, two distinct $E_D$-annihilated cliques through $x$ sharing at least two vertices obstruct an orthogonal $\{0,1\}$-basis for $\mathcal N(x)$ via the strictly positive normalized $2\times 2$ Gram determinant $s(1-u)(1+su)>0$. Already the $6$-vertex octahedral graph $K_{2,2,2}=J(4,2)$ fails in its standard ordering $(4,0,-2)$: $\dim \mathcal N(x)=5 < 6$ distinct nonzero rows.
- **Primitive counterexamples in every diameter $D\ge2$ (`manuscript.md`, Theorem 2)**: Every balanced Grassmann graph $J_q(2D,D)$ ($q$ any prime power, $D\ge2$) is primitive and fails the indicator-basis property in its standard $Q$-ordering, complementing the positive $N>2D$ result of Lee–Park–Seong (*Discrete Math.* **350**(1), 115386 (2027)). The balanced Johnson graphs $J(2D,D)$ ($D\ge2$) and even-dimensional halved cubes $\frac12 Q_{2D}$ ($D\ge2$) fail by the same mechanism.
- **Bipartite counterexamples for every $D\ge3$ and sharp $D=2$ threshold (`manuscript.md`, Section 4)**: Folded even cubes $\square_{2D}$ ($D\ge3$) are bipartite and fail via the penultimate shell ($\binom{2D}{D-1}>2D$). For $D=2$, no bipartite counterexample exists because every connected regular bipartite diameter-$2$ graph is $K_{b,b}$ with a unique $Q$-ordering and a partition nucleus.
- **Problem 14.6 (`manuscript.md`, Section 5)**: Since $\mathbb C\mathbf 1 = E_0V = N_D(x)\subseteq \mathcal N(x)$ for every $x\in X$, the literal nonvanishing condition holds for all $Q$-polynomial distance-regular graphs.

## Files

- `manuscript.md` — Complete self-contained mathematical proof (revised to address all referee remarks).
- `verify_nucleus.py` — Primary offline pure-standard-library exact verifier across infinite-family representatives, Krein parameters, finite graphs (including Paulus P25.01, Chang, twisted Grassmann, balanced Grassmann/Johnson, halved/folded cubes, Witt/Golay, odd cycles), with `--mutate` physical mutation self-test.
- `independent_verify_nucleus.py` — Independent zero-shared-code exact verifier re-deriving the coordinate partition equivalence, Gram determinant bounds across balanced Grassmann/Johnson/halved-cube parameters, cocktail-party Krein tables and nucleus ranks, $J_2(4,2)$, folded $6$-cube and $4$-cube, and Kneser $KG(7,2)$, with `--mutate` physical mutation self-test.

## Reproducibility

```sh
python -B -S verify_nucleus.py
python -B -S -O verify_nucleus.py
python -B -S verify_nucleus.py --mutate
python -B -S -O verify_nucleus.py --mutate
python -B -S independent_verify_nucleus.py
python -B -S -O independent_verify_nucleus.py
python -B -S independent_verify_nucleus.py --mutate
python -B -S -O independent_verify_nucleus.py --mutate
```

## Lean 4 Formalization (`Dir710Lean4.tar.gz`)

- `Dir710Lean4.tar.gz`: Self-contained Lean 4.34.1 pure-Init (`PARTIAL_LEAN4_CORE`, 13 modules, 31 exported theorems) formalization covering Theorem 1 in universal spectral-projection form, the first-ball criterion, Schur closure vs orthogonal indicator basis equivalence, the infinite cocktail-party counterexample family for every `r >= 3` and every base vertex (with explicit spectral matrices, eigenvalues, first Krein rows, and exact dimension `r + 2`), and the literal Problem 14.6 constant-vector statement (does not claim full Grassmann/Johnson/bipartite-diameter-2 classification). Verified on native Windows via `lake --wfail build Dir710Core Challenge` and `lake env leanchecker -v` with zero `sorry` and standard axioms only.
