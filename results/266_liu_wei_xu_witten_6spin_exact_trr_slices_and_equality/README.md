# Exact $\mathrm{SL}_2$-Multiplicity and Genus-Zero TRR Rational Computations and Unique Nonzero Balancing Equality for Witten $6$-Spin Descendant Slices (Liu-Wei-Xu `arXiv:2612.38730v1`)

## Target Problem & Exact Scope

**Liu, Wei, and Xu (`arXiv:2612.38730v1`, pp. 3-4, 13, 22, 43, Conjectures 1.1-1.2 & Thms. 5.1, 6.1)**:

Study exact rational values and balancing inequalities ($A_1 \ge A_0$) for genus-$0$ Witten $r$-spin descendant intersection numbers with $r = 6$, $n = 7$, $c = d = 2$, $(a, b) = (4, 0)$, and initial descendant degrees $(p, q) = (0, 2)$ over the primary label partitions summing to $12$.

*(Exact scope & boundary: Using the independent Pandharipande-Pixton-Zvonkine $\mathrm{SL}_2$-invariant multiplicity formula (p. 43) together with exact genus-$0$ Topological Recursion Relations (TRR)—with zero fitting or superpotential normalization assumptions—we compute all $11$ exact rational descendant triples $(A_0, A_1, A_2)$ at this parameter stratum (including the $6$ slices with at least $4$ interior labels), proving that all satisfy $A_1 \ge A_0$ and that **$(2, 2, 2, 2, 4)$ is the unique nontrivial slice achieving exact balancing equality $A_1 = A_0 = 1/3$** (with $A_2 = 1/12$). We explicitly credit Theorems 5.1 and 6.1(1) of `arXiv:2612.38730v1` as already proving strict log-concavity and full mixed Lorentzianity for all $6$ slices (since $b = 0$ is a unit insertion); this is a finite-stratum verification of Conjecture 1.2's balancing inequality and equality locus, not a resolution of all parameters in Conjectures 1.1-1.2.)*

## Certified Exact Rational Table ($g = 0, r = 6, n = 7, (a, b) = (4, 0), (p, q) = (0, 2)$)

| Remaining Primary Labels (sorted) | $A_0$ | $A_1$ | $A_2$ | $A_1 - A_0$ | $A_1^2 - A_0 A_2$ |
|---|---:|---:|---:|---:|---:|
| `(0, 3, 3, 3, 3)` | `1/3` | `4/9` | `1/9` | `1/9` | `13/81` |
| `(1, 1, 3, 3, 4)` | `1/6` | `2/9` | `1/18` | `1/18` | `13/324` |
| `(1, 2, 2, 3, 4)` | `5/18` | `1/3` | `1/12` | `1/18` | `19/216` |
| `(1, 2, 3, 3, 3)` | `7/18` | `4/9` | `1/9` | `1/18` | `25/162` |
| `(2, 2, 2, 2, 4)` | `1/3` | `1/3` | `1/12` | **`0`** | `1/12` |
| `(2, 2, 2, 3, 3)` | `1/2` | `2/3` | `1/6` | `1/6` | `13/36` |

Among the remaining $5$ label tuples summing to $12$ with fewer than $4$ interior labels: `(0, 0, 4, 4, 4)` and `(0, 1, 3, 4, 4)` vanish identically $(0, 0, 0)$, while `(0, 2, 2, 4, 4)`, `(0, 2, 3, 3, 4)`, and `(1, 1, 2, 4, 4)` each evaluate to $(1/6, 2/9, 1/18)$ with strict gap $A_1 - A_0 = 1/18 > 0$. Thus `(2, 2, 2, 2, 4)` is the **unique** nonzero balancing equality across all $11$ partitions at this stratum.

## Independent Zero-Float Verification

`verify_witten_6spin_trr_slices.py` implements the exact $\mathrm{SL}_2$ tensor-product Clebsch-Gordan primary correlator formula $C(J) = (n' - 3)!\, 6^{3 - n'} [V_0 : \bigotimes \mathrm{Sym}^{4 - a_i}(\mathbb{C}^2)]$ and exact genus-$0$ TRR recursion in pure `Fraction` arithmetic, independently derives all $11$ triples $(A_0, A_1, A_2)$, verifies the complete table above and uniqueness of `(2, 2, 2, 2, 4)` as the sole nonzero balancing equality, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_witten_6spin_trr_slices.py
python -B -S -O verify_witten_6spin_trr_slices.py
```
