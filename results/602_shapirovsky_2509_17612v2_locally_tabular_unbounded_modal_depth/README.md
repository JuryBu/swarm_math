# Locally Tabular Normal Unimodal Logic of Unbounded Modal Depth

Resolution of the modal-depth branch of Shehtman's 2016 problem and of Problems 2 and 3 in Ilya B. Shapirovsky, *Generalizations of The Finite Height Criterion for Local Tabularity* (`arXiv:2509.17612v2`, §§4.2 and 6).

## Main Results

Let $F_n = K_{2,\dots,2}$ ($n \ge 2$) be the $n$-part finite cocktail-party graph ($2n$ points partitioned into $n$ non-adjacent pairs, with $x R y$ iff $x, y$ belong to distinct pairs), and let $L = \mathrm{Log}(\{F_n : n \ge 2\})$ be the normal unimodal logic of this class.

1. **Local tabularity and structural sharpness:** Every $F_n$ is symmetric, irreflexive, single-cluster (height $1$), diameter $2$, and pretransitive of exact index $2$ (contrasting with the $1$-transitive positive case of Shapirovsky v2 Example 6.24). Every $q$-coloured valuation on $F_n$ admits a tuned refinement with at most $q^2$ cells, so $L$ is locally tabular (consistent with Shapirovsky v2 Corollary 4.10 and Theorem 5.9).
2. **Exact single-model depth bound:** Within any single $q$-coloured model on a complete multipartite frame, depth refinement stabilizes in at most $q - 1$ strict rounds via elimination of residual private colours, and this bound is attained on chain-coloured frames $F_q$ for every $q \ge 2$ (for $q = 1$, the bound is $0$, attained on any $F_2$).
3. **Exact logic-wide modal depth formula:** Writing $d_L(k)$ for the maximum over $k$-variable formulas of the minimum modal depth of an $L$-equivalent representative,
   $$d_L(0) = 0, \qquad d_L(k) = 2^k + 1 \quad (k \ge 1).$$
   The strict two-round gap between single-model stabilization ($2^k - 1$) and logic-wide stabilization ($2^k + 1$) arises from duplicating the monochromatic terminal pair in the chain witness, and is matched by an upper bound via global depth-$(q+1)$ bisimulation continuation agreement.
4. **Scope:** This negatively resolves the modal-depth branch of Shehtman (2016) and Problems 2 and 3 of Shapirovsky (`arXiv:2509.17612v2`). The superintuitionistic implication-depth branch of Shehtman (2016) was independently settled in the negative by Rodrigo Nicolau Almeida (*Uniform Local Tabularity in Intuitionistic Logic*, Advances in Modal Logic, EPTCS 447 (2026), 35–54, `doi:10.4204/EPTCS.447.3`, `arXiv:2601.11208`; corrigendum to Reference [2] author/title in `manuscript.md`). Problem 1 of Shapirovsky remains open (and $L$ is finite at every finite rank).

## Files

- `manuscript.md` — Complete self-contained mathematical proof (incorporating all independent referee refinements).
- `verify_cocktail_party_modal_depth.py` — Offline pure Python 3.9 stdlib exact verifier covering $q = 1..4$ canonical quotient enumeration (`59,038` models / `629,840` cells for $q = 4$; cumulative layer counts `4, 60, 1480, 3148, 3952, 4120`), elimination witnesses, chain-duplication witnesses, and `37` single-line physical mathematical mutations (`--mutate`).
- `verify_independent_audit_cocktail_party_modal_depth.py` — Clean-room zero-shared-code independent verifier reproducing all $q = 1..4$ canonical counts, `455` exhaustive + `400` seeded multipartite elimination checks, `8` chain witnesses ($m \le 15$), and `29` single-line physical mathematical mutations (`--mutate`), for a combined `66/66` physical mutations killed.

## Reproducible Verification

```bash
python -B -S verify_cocktail_party_modal_depth.py
python -B -S -O verify_cocktail_party_modal_depth.py
python -B -S verify_cocktail_party_modal_depth.py --mutate
python -B -S -O verify_cocktail_party_modal_depth.py --mutate

python -B -S verify_independent_audit_cocktail_party_modal_depth.py
python -B -S -O verify_independent_audit_cocktail_party_modal_depth.py
python -B -S verify_independent_audit_cocktail_party_modal_depth.py --mutate
python -B -S -O verify_independent_audit_cocktail_party_modal_depth.py --mutate
```

## Lean 4 Formalization (`Dir602Lean4.tar.gz`)

- `Dir602Lean4.tar.gz`: Self-contained Lean 4.34.1 pure-Init (`FULL` for the core universal theorem: 10 modules, 1,335 lines, 56 exported theorems) formalization proving local tabularity, absence of any uniform modal-depth bound, `d_L(0) = 0`, and `d_L(k) = 2^k + 1` for every `k >= 1` across all finite cocktail-party frames `F_n` (`n >= 2`) and all `k`-bit valuations. Verified on native Windows via `lake --wfail build Dir602Core Challenge` and `lake env leanchecker -v` with zero `sorry` and standard axioms only.
