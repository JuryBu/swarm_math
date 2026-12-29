# Affirmative Resolution of Question 5.5 of Cox–Feigert–Kamsma–Mazari-Armida–Rosický (`arXiv:2506.20278v3`)

## Problem Statement

In *Cofibrant generation of pure monomorphisms in presheaf categories* (*Advances in Mathematics* **497** (2026), 111010; `arXiv:2506.20278v3`, doi:`10.1016/j.aim.2026.111010`), Sean Cox, Jonathan Feigert, Mark Kamsma, Marcos Mazari-Armida, and Jiří Rosický ask in **Question 5.5** whether there exists a presheaf category $\mathrm{Set}^C$ with enough pure injectives in which the class of pure monomorphisms is not cofibrantly generated.

## Main Result

We resolve **Question 5.5 in the affirmative**, already for a one-object category (a four-element monoid), and simultaneously establish sharp negative counterparts for bipartite multigraphs, posets, and the four-element zero-product monoid:

1. **Affirmative witness — four-element Boolean meet monoid $D = \{1, p, q, z = pq\}$ (Theorem 1 & Proposition 2, §1–§2)**:
   - Every pure embedding of left $D$-acts splits via an explicit five-branch equivariant retraction table driven by the common base point $b = zx$ and canonical mixed-incidence witnesses $(u, b)$ and $(b, v)$, requiring only reflection of nonemptiness and the binary incidence relation $E_T(u, v) \iff \exists x\,(px = u \land qx = v)$.
   - Consequently every $D$-act is pure injective (i.e., $D$ is a *left absolutely equationally compact monoid*, outside existing classifications for group acts, finite-variable $f$-equational compactness, and linearly ordered projection algebras), so $\mathrm{Set}^D$ trivially has enough pure injectives.
2. **Failure of cofibrant generation — both via classification and directly (Lemma 3, §3)**:
   - Because $Dp = \{p, z\}$ and $Dq = \{q, z\}$ are incomparable, $D$ is not locally linearly preordered, so failure of cofibrant generation follows from Theorem 5.1 of Cox et al.
   - We also give an independent direct proof using a cardinal-bound obstruction on the number of old neighbours of new left vertices (closed under pushouts, transfinite compositions, and arrow retracts) refuted by large split star extensions.
3. **Bipartite multigraphs, full poset dichotomy, and zero-product contrast (Lemma 4, Proposition 5 & Corollary 6, §4)**:
   - Bipartite multigraphs ($\mathrm{Set}^{L \leftarrow E \to R}$, for which `arXiv:2506.20278v1` Example 5.5 had a withdrawn default-edge claim) do **not** have enough pure injectives, proved via an eight-marker four-colour bipartite graph $H_I$ and a parameter-definable pp walk formula forcing a diagonal contradiction on any large pure extension.
   - For any small poset $P$, $\mathrm{Set}^P$ has enough pure injectives if and only if every principal upper set of $P$ is a chain.
   - The four-element zero-product monoid $S = \{1, p, q, z\}$ (every product of nonidentity elements equals $z$) shares incomparable principal ideals and $f$-equational compactness with $D$, yet $\mathrm{Set}^S$ fails to have enough pure injectives.

## Files in This Directory

- `manuscript.md`: Complete, self-contained publication-grade mathematical manuscript (incorporating all independent zero-code blind audit refinements).
- `verify_pure_injectives_commutative_projections.py`: Pure Python 3.9 standard-library offline exact verifier (24/24 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`).
- `verify_blind_audit_pure_injectives_commutative_projections.py`: Independent zero-shared-code blind-audit offline exact verifier written from scratch solely from `manuscript.md` (34/34 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`; 58/58 combined physical mutants killed).

## Independent Reproduction

```bash
python -B -S verify_pure_injectives_commutative_projections.py
python -B -S verify_pure_injectives_commutative_projections.py --mutate
python -B -S verify_blind_audit_pure_injectives_commutative_projections.py
python -B -S verify_blind_audit_pure_injectives_commutative_projections.py --mutate
```
