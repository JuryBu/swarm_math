# Countable Presburger Groups of Exact Scott Sentence Complexity \(\Sigma_4\)

## Target Problem

- **Source**: J. Block, *Measuring the Complexity of Countable Presburger Models*, ZML **72** (2026), 507–531, [doi:10.60866/cam.330](https://doi.org/10.60866/cam.330), [arXiv:2601.21118v3](https://arxiv.org/abs/2601.21118v3), Section 6.1 Question 6.1 (Question 82 in the published journal edition).
- **Question**: Does there exist a countable model of ordered Presburger arithmetic \(\operatorname{Th}(\mathbb{Z}, +, <, 0, 1)\) whose optimal boldface \(L_{\omega_1\omega}\) Scott sentence complexity is exactly \(\Sigma_4\)?

## Result Summary

We answer Block's question affirmatively and prove continuum multiplicity (`proof.md`):

- **Construction**: Fix a positive transcendental real \(\xi\) and an infinite set \(I \subseteq \mathbb{N}_{>0}\). Let \(V_I \subset \mathbb{R}\) be the countable \(\mathbb{Q}\)-subspace obtained by evaluating at \(\xi\) all rational functions \(Q(T) + \sum_{i \in E} c_i/(T+i)\) (\(Q \in \mathbb{Q}[T]\), finite \(E \subset I\), \(c_i \in \mathbb{Q}\)), and set \(G(V_I) = V_I \oplus_{\mathrm{lex}} \mathbb{Z}\) with distinguished constant \(1 = (0,1)\).
- **Upper bound (\(\Sigma_4\))**: Naming the scale parameter \(a = (1,0)\), strict rational cuts in the quotient together with excluded congruence classes modulo every \(n \ge 2\) give a \(\Pi_1\) label for each element in \((G(V_I), a)\), yielding a pointed \(\Pi_3\) Scott sentence and hence a parameter-free \(\Sigma_4\) Scott sentence for \(G(V_I)\).
- **Lower bound (no \(\Pi_4\) or \(d\)-\(\Sigma_3\) Scott sentence)**: For any finite witness tuple, choosing a fresh pole \(n \in I\) outside the tuple's pole support defines the proper elementary self-embedding \(j(v, z) = ((\xi + n)v, z)\) whose image contains \(a\) and the witness tuple while omitting \(1/(\xi + n)\). Downward transfer of infinitary \(\Pi_2\) formulas sends every \(\Sigma_3\) formula true at \(a\) to \(b = (1/(\xi+n), 0)\) outside the automorphism orbit of \(a\), ruling out a \(\Pi_4\) Scott sentence by Montalbán's orbit characterization.
- **Continuum multiplicity**: Any isomorphism \(G(V_I) \cong G(V_J)\) induces positive scalar multiplication \(r V_I = V_J\) by an evaluated rational function \(r = R(\xi)\), which is a unit at all but finitely many primes \(T + n\); comparing minimum \((T+n)\)-adic valuations forces \(I \triangle J\) to be finite, yielding \(2^{\aleph_0}\) pairwise nonisomorphic countable models.

## Independent Audit & Revisions Incorporated

An independent blind referee reviewed the manuscript against the primary arXiv v3 source (`main.tex`), the published Cambridge Diamond OA journal PDF (`doi:10.60866/cam.330`), and public literature indexes, reporting **0 P0 (fatal), 0 P1 (major), and 2 P2 (minor)** items (priority check: `OVERLAP_MINOR`, no prior solution found). Both minor revisions are incorporated in `proof.md`:

1. Explicit attribution to Block's split-product observation (`main.tex` lines 319–321), Proposition 3.23 (lines 577–589), and degree-spectrum discussion (lines 828, 833–850), alongside explicit comparison with Harrison-Trainor–Ho (`arXiv:1702.06448`) and inclusion of the journal DOI (`doi:10.60866/cam.330`, Question 82) in the references.
2. Tightened the remark on [1, Lemma 3.12] in Lemma 3 to note that applying Lemma 3.12 in both directions provides an alternative route to the weaker existential transfer needed in Lemma 2, distinct from full first-order elementarity via Presburger quantifier elimination.

## Exact Independent Verification

Two independently authored pure Python 3.9 standard-library verification scripts (zero shared code, zero floating point, zero assertions, zero true division, exact rational/polynomial arithmetic and physical one-line source mutation killing) accompany the proof:

| Script | Size (bytes) | SHA-256 | Independent checks & physical mutants killed |
|---|---:|---|---|
| `verify_block_2601_21118v3_presburger_sigma4.py` | 8,090 | `2a84a28bbed3b9ffebf02c67fa3e1147b248c30831d98f4937d168a36675ea6b` | Exact rational-function algebra, proper dilation image/kernel & inverse, rational cuts at transcendental \(e\), valuation shift & continuum witness checks; **27/27** physical one-line mathematical mutants killed |
| `verify_block_2601_21118v3_referee.py` | 13,550 | `40ae9c391fc66f072a3a8dbb365d556df29ed541a795baf2fa906932ed07067b` | Independent normalized polynomial/residue arithmetic, common-denominator cross-products, constructive image inverses, synthetic division, factorial-series Horner enclosures at \(e\), 108 exact dilation fixtures, unrestricted-pole & rational-\(\xi\) failure witnesses; **25/25** physical one-line mathematical mutants killed |

Both scripts exit with code `0`, empty `stderr`, and byte-identical `stdout` across normal and optimized CPython 3.9 runs (`52/52` physical one-line mathematical mutants killed in total):

```bash
python -B -S verify_block_2601_21118v3_presburger_sigma4.py
python -B -S -O verify_block_2601_21118v3_presburger_sigma4.py
python -B -S verify_block_2601_21118v3_referee.py
python -B -S -O verify_block_2601_21118v3_referee.py
```
