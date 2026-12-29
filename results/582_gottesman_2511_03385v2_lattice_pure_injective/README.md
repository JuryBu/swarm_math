# Dir 582: First-Degree Interval Obstruction to Purity for Finite Lattices

## Problem Addressed

- **Source**: Tal Gottesman, Viktória Klász, Markus Kleinau, and René Marczinzik, *Pure minimal injective resolutions and perfect modules for lattices*, `arXiv:2511.03385v2` (December 2025), **Conjecture (p. 7, L474–477)** and **Question 3.10 (p. 6, L469–471)**.
- **Questions**:
  1. (*Finite-Lattice Conjecture*, p. 7): If the incidence algebra $A = KL$ of a finite lattice $L$ has a pure minimal injective coresolution, must $L$ be distributive? (Previously checked by the authors up to $|L| \le 10$.)
  2. (*Question 3.10*, p. 6): If a finite-dimensional algebra $A$ of finite global dimension has a pure minimal injective coresolution, is $A$ Auslander regular?

## Main Results

1. **Complete Proof of the Finite-Lattice Conjecture over Every Field (Theorem 3)**: Every finite nondistributive lattice $L$ contains a meet-irreducible element $x$ that is not meet-prime, so $b = \bigwedge (L \setminus \downarrow x) \le x$. We prove $I(x) \mid I^1(A_A)$ (Lemma 1) and $\operatorname{Hom}_A(P(b), A) \xrightarrow{\sim} \operatorname{Hom}_A(K[L \setminus \downarrow x], A)$ (Lemma 2), whence the nonzero closed-interval submodule $K[[b, x]] \hookrightarrow I(x) \hookrightarrow I^1(A_A)$ satisfies $\operatorname{Hom}_A(K[[b, x]], A) = \operatorname{Ext}^1_A(K[[b, x]], A) = 0$ ($\operatorname{grade} \ge 2 \ne 1$), destroying purity at degree $1$ over every field $K$. Combined with Theorem 5.4 of [1], this completely classifies all finite lattices whose incidence algebras have pure minimal injective coresolutions: precisely $L \cong J(P)$ for finite posets $P$ in which every element has at most one upper cover.
2. **General Algebras & Affirmative Resolution of Question 3.10 for $\operatorname{gldim}(A) \le 2$ (Proposition 4 & Theorem 5)**: For arbitrary finite-dimensional algebras of finite global dimension (not assumed split basic), right purity forces every simple module to be perfect ($\operatorname{pd}(S) = \operatorname{grade}(S)$), forces $\operatorname{grade}(M) = \min\{\operatorname{grade}(S) : S \text{ factor of } M\}$, forces $I^0$ to be projective, and implies full two-sided Auslander regularity whenever $\operatorname{gldim}(A) \le 2$ (via Fossum–Griffith–Reiten Theorem 3.7 left–right symmetry). Question 3.10 in unrestricted global dimension $\ge 3$ remains open.

## Independent Verification

Two completely zero-sharing, zero-float, pure Python 3.9 standard-library exact verifiers independently compute incidence algebras, exact minimal injective coresolutions, Bass multiplicities, interval obstructions, and serial/gldim-2 controls over both $\mathbb{Q}$ and $\mathbb{F}_2$ (including exhaustive verification across all $300$ isomorphism classes of finite lattices of orders $1 \le |L| \le 8$, $5{,}109$ nonempty upper sets, and $887$ witness pairs covering all $264$ nondistributive lattices, plus $9$-element, non-lattice, and bound-quiver controls):

| Verifier | Role | Normal Run (`-B -S` == `-B -S -O`) | Mutation Suite (`--mutate`, `-B -S` == `-B -S -O`) |
|---|---|---|---|
| `verify_gottesman_lattice_pure_injective.py` | Primary exact homological verifier | `rc=0`, byte-identical stdout | `rc=0`, **32/32** one-line semantic mutants killed |
| `verify_blind_referee_gottesman_lattice_pure.py` | Independent zero-code blind referee verifier | `rc=0`, byte-identical stdout | `rc=0`, **30/30** one-line semantic mutants killed |

Total independent physical semantic mutations killed: **62/62**.

### Reproduction Commands

```bash
python -B -S verify_gottesman_lattice_pure_injective.py
python -B -S -O verify_gottesman_lattice_pure_injective.py
python -B -S verify_gottesman_lattice_pure_injective.py --mutate
python -B -S -O verify_gottesman_lattice_pure_injective.py --mutate

python -B -S verify_blind_referee_gottesman_lattice_pure.py
python -B -S -O verify_blind_referee_gottesman_lattice_pure.py
python -B -S verify_blind_referee_gottesman_lattice_pure.py --mutate
python -B -S -O verify_blind_referee_gottesman_lattice_pure.py --mutate
```

## Files

- `proof.md`: Complete, self-contained proof incorporating all three blind-referee refinements (GKKM Ex. 3.11 & Klász et al. `2608.03856v2` antecedents, FGR Thm. 3.7 left–right symmetry citation, and explicit $\operatorname{pd} = 0$ / finitely generated duality).
- `verify_gottesman_lattice_pure_injective.py`: Primary exact verifier.
- `verify_blind_referee_gottesman_lattice_pure.py`: Independent from-scratch blind-referee verifier.
- `README.md`: Summary and exact reproduction instructions.
