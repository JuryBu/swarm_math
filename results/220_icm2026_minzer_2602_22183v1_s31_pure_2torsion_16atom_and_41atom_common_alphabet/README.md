# Explicit Pure 2-Torsion Counterexamples to Squaring Preservation of No-Abelian-Embedding (16-Atom Product Model and 41-Atom Common-Alphabet Model) (ICM 2026 Dor Minzer `arXiv:2602.22183v1` §3.1)

## Target Problem & Exact Scope

**Dor Minzer (ICM 2026 survey, `arXiv:2602.22183v1`, DOI `10.1137/25m1799647`, Definitions 2.3 & 2.5 and §3.1, pp. 4–6)**:

Section 3.1 considers a connected 4-ary distribution $\mu$ with no nontrivial Abelian embeddings and its conditional squaring $\mu'$ obtained by sampling a second triple conditioned on the fourth coordinate $w' = w$ and outputting three ordered pairs. Minzer explicitly notes on p. 6 (*"Alas, this turns out to be false."*) that absence of Abelian embeddings for $\mu$ does not imply absence for $\mu'$.

*(Exact scope & attribution: The failure of squaring preservation itself is stated in Minzer's paper; minimality of atom counts is not claimed. Our contribution provides two explicit, elementary, fully machine-verified pure 2-torsion witnesses with exact normalized universal embedding groups $U(\mu) = 0$ and $U(\mu') \cong \mathbb{Z}/2\mathbb{Z}$—covering both the general unequal-alphabet Definition 2.3/2.5 setting and the literal common-alphabet $\Sigma^4$ wording of §3.1 p. 6.)*

## Main Constructions & Exact Smith Normal Form Certificates

1. **16-Atom Uniform Unequal-Alphabet Model** ($\Sigma_1 \times \Sigma_2 \times \Sigma_3 \times \Sigma_4$ of sizes `(3, 3, 3, 4)`):
   Four parity fibers conditioned on $w \in \{0, 1, 2, 3\}$:
   $$S_0 = \{000, 011, 101, 110\}, \quad S_1 = \{111, 122, 212, 221\}, \quad S_2 = \{000, 022, 202, 220\}, \quad S_3 = \{012, 020, 110, 122\}.$$
   - Pairwise fiber intersections are $(\emptyset, \{000\}, \{110\}, \emptyset, \{122\}, \emptyset)$ (exactly three singleton intersections, zero triple intersections), giving **61 distinct support points** in the squared distribution $\mu'$: **3** points of mass $1/32$ and **58** points of mass $1/64$ (total mass $1$).
   - All six pairwise bipartite marginal graphs of $\mu$ are connected (9 edges on the first three pairs, 8 edges on pairs involving the fourth coordinate), and all three squared coordinate projections are connected on all 9 ordered pairs.
   - Exact integer Smith normal form of the base-normalized relation matrices gives `[1]*9` for $\mu$ (`16 x 9`) and `[1]*23 + [2]` for $\mu'$ (`61 x 24`), proving $U(\mu) = 0$ and $U(\mu') \cong \mathbb{Z}/2\mathbb{Z}$ (explicit witness: indicator $\mathbf{1}[x \ne y] \in \mathbb{Z}/2\mathbb{Z}$ on each coordinate pair).
2. **41-Atom Common Four-Symbol Alphabet Model** ($\Sigma = \{0, 1, 2, 3\}$ on all four coordinates, matching §3.1 literal $\Sigma^4$):
   Independently splitting every symbol `0` in the first three coordinates of $\mu$ uniformly into `{0, 3}` (leaving `1, 2` and $w$ unchanged) yields a connected non-uniform distribution on **41 atoms** (minimum mass $1/128$) whose squaring has **420 support points** with full 16-symbol marginals on every coordinate pair. Twin-cloning preserves connectivity and forces clones to agree under any zero-sum embedding; exact integer Smith normal form gives `[1]*12` and `[1]*44 + [2]`, confirming $U(\mu_{\mathrm{clone}}) = 0$ and $U(\mu'_{\mathrm{clone}}) \cong \mathbb{Z}/2\mathbb{Z}$.

## Priority & Attribution Note

- **Official ICM 2026 publication & retrospective audit**: `arXiv:2602.22183v1` is published in *Proceedings of the International Congress of Mathematicians 2026 – Volume 6: Invited Lectures (Sections 12–14)*, SIAM, 2026, pp. 368–387, DOI `10.1137/25m1799647` [1] (see also [2] for the unimodular linear-algebraic framework of Abelian embeddings). Retrospective 15-source audit (anchor commit `36d625e5`, `2026-12-25T07:18:12Z`) found `0/15` external collisions (`CLEAN`; ColdHarvest `CH-19847` is an unattempted open card on the main analytic inverse problem of [1], not §3.1).

## Independent Zero-Float Verification

`verify_minzer_2602_22183v1_2torsion.py` implements an exact integer Smith normal form engine with full divisibility check (including `diag(4, 6) -> [2, 12]` control), verifies both 16-atom (61 squared points) and 41-atom (420 squared points) models, all pairwise bipartite connectivities, raw and normalized Smith factors, and 8 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_minzer_2602_22183v1_2torsion.py
python -B -S -O verify_minzer_2602_22183v1_2torsion.py
```

## References

1. Dor Minzer, *The Lens of Abelian Embeddings*, in *Proceedings of the International Congress of Mathematicians 2026 – Volume 6: Invited Lectures (Sections 12–14)*, SIAM, Philadelphia, 2026, pp. 368–387, DOI: `10.1137/25m1799647` (`arXiv:2602.22183v1`).
2. Amey Bhangale, Subhash Khot, Yang P. Liu, and Dor Minzer, *On approximability of satisfiable $k$-CSPs: VII*, `arXiv:2411.15136v1` (2024).
