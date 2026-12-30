# Disproof of Freeness for Restricted Symmetric 2-Cocycle Presentations via a Suspended $\mathbb{RP}^2$ Contraction Support (Kochetov–Koval, *J. Algebra* 696 (2026), Question 2)

- **Target Source**: Mikhail V. Kochetov and Serhii D. Koval, *Generic graded contractions of Lie algebras*, *Journal of Algebra* **696** (2026), 245–277 (`DOI: 10.1016/j.jalgebra.2026.02.015`, `arXiv:2506.00610v2`), **Question 2** (PDF p. 22; Definitions 12 & 14, Corollary 17, Remark 18).
- **Status**: Complete unconditional negative resolution (explicit realized counterexample); passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 1 P2`**, P2 refinement incorporated into `proof.md`).

## Main Result (`proof.md`)

Take the 4-level poset $P = P_0 \sqcup \{A, B\}$ obtained by adjoining two incomparable apices $A, B$ above the 13-cell face poset $P_0$ of the octahedron boundary modulo its antipodal map ($\mathbb{RP}^2$), and set $G = \bigoplus_{i \in P} \mathbb{F}_2 e_i \cong (\mathbb{Z}/2)^{15}$ ($|G| = 32,768$). Defining $S \subset \mathcal{P}_G$ via the $96$ three-chain pairs $T_{ijk} = [u_{ij}, u_{jk}]$ plus the $2 \times 48$ four-chain auxiliary pairs $L_q = [u_{ij}, u_{kl}]$ and $D_q = [u_{jk}, u_{ij}+u_{kl}]$ gives:
1. **Realizable Generic Graded Contraction Support**: $|S| = 192$ distinct unordered pairs with zero identity or diagonal pairs; $S \in \mathcal{S}(G)$ (exact two-step rebracketing closure on all $288$ active ordered triples out of $|G|^3 = 35,184,372,088,832$, realized explicitly by a $32,768$-dimensional commutative associative graded algebra and a $98,304$-dimensional rational Lie algebra $\otimes \mathfrak{sl}_2(\mathbb{Q})$).
2. **Exact $\mathbb{Z}/2$-Torsion Quotient**: All $144$ surviving defining relations (counted up to overall sign after formal cancellation per Definition 14; not claimed minimal) yield a $144 \times 192$ integer matrix whose complete exact Smith Normal Form has invariant factors $1^{95}, 2$ ($48$ zero diagonals), proving
   $$
   \mathcal{F}_S / \langle \mathcal{R}_S \rangle \;\cong\; \mathbb{Z}^{96} \oplus \mathbb{Z}/2.
   $$
3. **Hand-Checkable Upper & Lower Certificates**: The 8-term element $w = z*A - z*B \in \langle \mathcal{R}_G \rangle \cap \mathcal{F}_S$ satisfies $2w = \partial(c*A - c*B) \in \langle \mathcal{R}_S \rangle$ via 24 signed upper-hemisphere flags while $\lambda(w) = 1 \pmod 2$ for an explicit mod-2 character vanishing on all $144$ defining relations.

## Independent Dual Verification Suite (`68/68` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr):

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_kochetov_koval_sym_2cocycle.py` | Author verification suite (poset & support $S$, exact Smith Normal Form `1^95,2`, 24-flag $2w=0$ and mod-2 $\lambda(w)=1$ certificates) | `32 / 32` |
| `audit_verify_kochetov_koval_sym_2cocycle.py` | Independent clean-room blind-referee verification suite (16 GL orbit shapes covering all $35,184,372,088,832$ triples of $G^3$, 7,776 active rational Jacobi checks, exact arbitrary-precision SNF `1^95,2`, 24-flag & mod-2 certificates) | `36 / 36` |
| **Combined** | **Dual zero-shared-code offline suite** | **`68 / 68`** |

### Reproduction Commands

```bash
python3 -B -S verify_kochetov_koval_sym_2cocycle.py
python3 -B -S -O verify_kochetov_koval_sym_2cocycle.py
python3 -B -S verify_kochetov_koval_sym_2cocycle.py --mutate
python3 -B -S -O verify_kochetov_koval_sym_2cocycle.py --mutate

python3 -B -S audit_verify_kochetov_koval_sym_2cocycle.py
python3 -B -S -O audit_verify_kochetov_koval_sym_2cocycle.py
python3 -B -S audit_verify_kochetov_koval_sym_2cocycle.py --mutate
python3 -B -S -O audit_verify_kochetov_koval_sym_2cocycle.py --mutate
```

## Lean 4 Formalization (`Dir634Lean4.tar.gz`)

- `Dir634Lean4.tar.gz`: Self-contained Lean 4.34.1 pure-Init (`PARTIAL_LEAN4_CORE`, 17 modules, 55 exported theorems) formalization of the finite-support integer counterexample `(Fin 96 -> Int) x (Z/2)` (including contraction support closure on all 288 triples, surviving row completeness, integral Smith normal form change-of-basis certificates, quotient decomposition, and independent upper/lower torsion witnesses; does not formalize the ambient Lie algebra realization or general support classification). Verified by native Windows `lake --wfail build Dir634Core Challenge` and `lake env leanchecker -v` with zero `sorry` and standard axioms only.
