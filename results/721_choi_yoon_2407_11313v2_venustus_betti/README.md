# Choi–Yoon Conjecture 7.6: A 13-Element Connected Chordal Counterexample to Rational Betti Unimodality for Venustus Real Toric Manifolds

## Problem Statement

Suyoung Choi and Younghan Yoon (*Real toric manifolds associated with chordal nestohedra*, *Journal of Combinatorial Theory, Series A* **217** (2026), 106102, DOI `10.1016/j.jcta.2025.106102`; author manuscript `arXiv:2407.11313v2`, **Conjecture 7.6**, §7.2) proved that every chordal building set is *venustus* (each even parity-selected nested subcomplex $K_D(I)$ has reduced rational homology concentrated in degree $|I|/2 - 1$) and conjectured that the sequence of rational Betti numbers $(\beta_0, \beta_1, \dots)$ of the real toric manifold $X_D$ associated with any venustus building set $D$ is unimodal.

## Main Results

- **Disproof of Conjecture 7.6 already in the chordal subclass (`manuscript.md`)**: We construct an explicit connected chordal building set $L$ on **13 elements** (real dimension $12$) with **143 blocks**, obtained by Boolean inflation of a 7-element 17-block connected chordal core $D$ by a 6-element complete set $U$. Its associated real toric manifold $X_L$ has rational Poincaré polynomial
  \[
  P(X_L; t) = 1 + 18t + 123t^2 + 333t^3 + \mathbf{444}\,t^4 + \mathbf{433}\,t^5 + \mathbf{488}\,t^6,
  \]
  exhibiting a strict valley $\beta_4 = 444 > \beta_5 = 433 < \beta_6 = 488$.
- **Infinite family for every larger ground-set size ($n \ge 14$)**: Repeatedly prepending a new first atom $x$ with blocks $\{x\}$ and $W \cup \{x\}$ preserves connectedness and chordality; at $n = 14$ it adds $272 t^7$ (after which the signed sum vanishes identically), giving connected chordal counterexamples with Poincaré polynomial $P(X_L; t) + 272t^7$ in every ground-set size $n \ge 14$.
- **Two completely independent proofs & scope clarity**:
  1. A short hand-verifiable poset Möbius proof using the signed chordal formula and Boolean-inflation recurrence $d_j = b c_{j+1}$;
  2. A direct first-principles rational augmented-chain join verification across all $4{,}096$ even characters (confirming both exact concentration / venustus property and the Betti numbers without assuming the chordal homology theorem).
  The examples are non-graphical (no crossing 2-block between $U$ and $V$); graphical unimodality remains open, and no minimality claim is made.

## Verification

Two independent zero-shared-code Python 3.9+ standard-library verifiers check every axiom, Möbius sum, direct rational homology rank table, stabilization to $n \ge 14$, and physical mutant rejection:

```bash
python -B -S verify_venustus_betti.py
python -B -S -O verify_venustus_betti.py
python -B -S verify_venustus_betti.py --mutate
python -B -S independent_verify_venustus_betti.py
python -B -S -O independent_verify_venustus_betti.py
python -B -S independent_verify_venustus_betti.py --mutate
```

## Files

- `manuscript.md`: Complete proof of the 13-element 143-block connected chordal counterexample, Möbius decomposition, stabilization to every ground-set size $n \ge 14$, direct join chain-complex verification with exact boundary rank tables, and literature scope.
- `verify_venustus_betti.py`: Primary bitmask & fraction-free sparse-column homology verifier across all 128 inner masks and 4,096 even joint characters (61/61 single-line physical mutants killed).
- `independent_verify_venustus_betti.py`: Independent zero-shared-code `frozenset` building-set, row-echelon rational boundary rank, full 13-element ($8{,}192$-subset) & 14-element ($16{,}384$-subset) Möbius stabilization, 15/16-element extension edge-case, and $0 \le u \le 5$ unimodality verifier (24/24 single-line physical mutants killed).
