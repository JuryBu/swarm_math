# Automorphism Group Schemes of Smooth Odd-Dimensional $(2,2)$-Complete Intersections in Characteristic Two (`arXiv:2601.04109v3`, Conjecture 4.9)

## Result Summary

This directory contains a complete resolution of **Conjecture 4.9** (`conj:general Aut`) of Yang Zhang, *Automorphisms of odd dimensional $(2,2)$-complete intersections in characteristic 2* (`arXiv:2601.04109v3`, forthcoming in *Proc. Amer. Math. Soc.*), proved for **every** smooth complete intersection $X = (q_0 = q_1 = 0) \subset \mathbb{P}^{2g+1}$ of dimension $2g-1 \ge 3$ ($g \ge 2$) over an algebraically closed field $k$ of characteristic two, including all nonordinary pencils with repeated polar Pfaffian roots:

- **Full fppf Short Exact Sequence & Explicit Extension Presentation:** Let $C$ be the Stein double cover of the pencil parametrizing the two families of maximal isotropic spaces, and let $J = \operatorname{Pic}^0(C)$. There is a canonical fppf short exact sequence of finite group schemes over $k$,
  $$
  1 \longrightarrow J[2] \longrightarrow \operatorname{Aut}(X) \stackrel{\rho}{\longrightarrow} \operatorname{Aut}(C) \longrightarrow 1,
  $$
  where $J[2]$ acts faithfully by translations on the smooth $g$-dimensional variety $F$ of $g$-planes in $X$. Fixing a point $c_0 \in C$ over a smooth quadric gives the explicit group-scheme presentation $\operatorname{Aut}(X) \cong \{(t, \gamma) \in J \rtimes \operatorname{Aut}(C) : 2t = [\gamma c_0 - c_0]\}$ with multiplication $(t, \gamma)(v, \delta) = (t + \gamma_* v, \gamma\delta)$.
- **Exact Ramification Jumps, $2$-Rank, Ordinary Equivalence, and $\mathrm{BT}_1$ Structure:** If the homogeneous polar Pfaffian has $r$ distinct geometric roots of multiplicities $e_p$ ($\sum_p e_p = g + 1$), then $C$ is smooth of genus $g$, has wild ramification jump $2e_p - 1$ at $p$, and has $2$-rank $f = r - 1$; in particular $C$ is ordinary if and only if the homogeneous Pfaffian is squarefree. By Elkin–Pries, $J[2] \cong (\mathbb{Z}/2 \times \mu_2)^f \times \prod_p G_{e_p - 1}$ and $\dim_k \operatorname{Lie} \operatorname{Aut}(X) = g$.
- **Core Nonordinary Proof Architecture:**
  1. *Integral Binary Norm-Lattice Recovery:* Each primary polar block $(h, q_0)$ is encoded as an integral binary norm form $A N_{S/O}(x + \theta y / A)$ over $O = k[[z]]$; Lang's $C_1$ theorem for complete discretely valued fields lifts the Arf-class isomorphism to an integral $\operatorname{GL}_2(O)$ isometry with $\det P = 1$ inside $O$ before truncating modulo $z^e$, which together with a vertex transvection lifting the deck involution establishes fppf surjectivity of $\rho$.
  2. *Nonreduced Auxiliary Complete-Intersection Curve $D_*$:* The $2g$ quadrics $q_j(T^i v) = 0$ ($0 \le i < g$) cut out a pure one-dimensional complete-intersection curve $D_* \subset \mathbb{P}^{2g+1}$ with $H^0(\mathcal{O}_{D_*}) = k$ and no vanishing linear forms (preserved over every nonreduced $k$-algebra $A$), proving scheme-theoretic faithfulness of $\ker \rho \to \operatorname{Aut}(F)$ without passing to $D_{*,\mathrm{red}}$.
  3. *Witt-DVR Specialization & Length Clamp:* Lifting to $W(k)$, applying Wang's characteristic-zero theorem, Néron's mapping property, DVR domination in the common function field, and the Reid–Deligne canonical-determinant criterion yields $F \cong J$; schematic density of $J(k)$ gives a closed immersion $K \hookrightarrow J[2]$, while Benoist's separation theorem and specialization of the characteristic-zero generic kernel closure of length $2^{2g}$ produce $(\overline{\mathcal{K}_\eta})_0 \hookrightarrow K \hookrightarrow J[2]$ with both endpoints of length $2^{2g}$, forcing $K \cong J[2]$ including all nilpotent structure.
  4. *Genus-One Boundary:* At $g = 1$, unpolarized $\operatorname{Aut}(X) \to \operatorname{Aut}(C)$ is fppf surjective with kernel $J[2]$ via $(t, u) \mapsto (2t, u)$, whereas polarized $\operatorname{Aut}(X, H) = J[4] \rtimes \operatorname{Aut}(E, 0)$ maps onto $J[2] \rtimes \operatorname{Aut}(E, 0) \subsetneq \operatorname{Aut}(C)$.

**Attribution & Prior Art:** The smooth squarefree (ordinary) normal form, hyperelliptic curve, and $F \cong J(C)$ are Bhosle (*J. reine angew. Math.* **407** (1990), §§2–3, Thm. 4); Zhang (`2601.04109v3`, Thms. 1.1/3.1, 1.2/4.1, 4.3) established $\operatorname{Aut}(X)^\circ = \mu_2^g$ and the $k$-point kernel over the branch-set stabilizer in the smooth squarefree case; Arf polar principal parts over finite fields are Schueller (*Canad. Math. Bull.* **44** (2001), Prop. 2.7, §3) and Leep–Schueller (*J. Algebra Appl.* **1** (2002), (4.3), (5.10)); the universal binary discriminant Stein cover is Hassett–Várilly-Alvarado–Varilly (*Adv. Math.* **228** (2011), §3.2, Ex. 3.2, Prop. 3.3); in dimension three ($g = 2$) the isomorphism $F \cong J(C)$ across all ordinary and nonordinary pencils is Katsura–Kondō (*Adv. Math.* **464** (2025), Prop. 2.3, Thm. 1.3), alongside Benoist–Wittenberg (*Ann. Sci. ÉNS* **53** (2020), Thm. 4.5); the characteristic-zero generic-fiber identification and residual involution action are Reid (1972 thesis, Ch. 4 Lem. 4.7 [Deligne], Thm. 4.8) and Wang (*Algebr. Geom.* **5** (2018), §2.2 Eq. (2.4), Thms. 2.8, 2.25); relative finiteness uses Benoist (*JLMS* **87** (2013), Thm. 1.7, Prop. 3.8); and the $\mathrm{BT}_1$ decomposition is Elkin–Pries (*Algebra Number Theory* **7** (2013), Thm. 1.3).

## Contents

- [`proof.md`](proof.md): Self-contained proof of the full fppf short exact sequence, jump/2-rank/ordinary equivalence, binary norm-lattice recovery, nonreduced $D_*$ faithfulness, Witt-DVR specialization and length clamp, explicit group-scheme extension, $\mathrm{BT}_1$ decomposition, and genus-one polarized vs. unpolarized boundary.
- [`verify_zhang_char2_22ci_aut.py`](verify_zhang_char2_22ci_aut.py): Primary zero-dependency pure Python 3.9 exact verifier (exact finite-field realizations across `31` smooth pencil profiles over $\mathbb{F}_2, \mathbb{F}_4, \mathbb{F}_8, \mathbb{F}_{16}$ for $g = 2, 3, 4$, Cartier-Manin matrices and stable 2-ranks, exact Lie algebra dimensions, vertex transvection deck lifts, and `32/32` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_zhang_char2_22ci_aut.py`](verify_blind_referee_zhang_char2_22ci_aut.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (`60` smooth pencil realizations covering all $3 + 5 + 7 = 15$ multiplicity partitions for $g = 2, 3, 4$ over each of $\mathbb{F}_2, \mathbb{F}_4, \mathbb{F}_8, \mathbb{F}_{16}$, `20` extra dense Arf-slot inverse cross-pairing cofactor checks, exact Cartier-Manin iterations, exact $I + \varepsilon L$ Lie algebra solver, vertex transvection ruling-swap checks, exact Jacobian deck-fiber extension checks plus a `24`-element / `13,824`-triple nonabelian semidirect extension associativity test, and `32/32` single-line physical mathematical mutation kills across both modes = `64` fresh child refusals via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_zhang_char2_22ci_aut.py
python -B -S -O verify_zhang_char2_22ci_aut.py
python -B -S verify_zhang_char2_22ci_aut.py --mutate
python -B -S -O verify_zhang_char2_22ci_aut.py --mutate

python -B -S verify_blind_referee_zhang_char2_22ci_aut.py
python -B -S -O verify_blind_referee_zhang_char2_22ci_aut.py
python -B -S verify_blind_referee_zhang_char2_22ci_aut.py --mutate
python -B -S -O verify_blind_referee_zhang_char2_22ci_aut.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_zhang_char2_22ci_aut.py` | `4b5ff9bc46edb8b42604c372612cb5d889a485c7c8daa82cb5caef6d21408397` | `7c75e1064e8b1426` (`--mutate`: `06d3f516c43ab1dc`) | `32/32` |
| `verify_blind_referee_zhang_char2_22ci_aut.py` | `9de9d01bd9baf8f54dab861065263d77a825505822504df861fdaa805515c1c3` | `5628a39a2216d624` (`--mutate`: `db810d9c2e0f134a`) | `32/32` |

Total single-line physical mutations killed across both independent verifiers: **`64/64`**.
