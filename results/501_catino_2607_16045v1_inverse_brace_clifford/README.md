# Catino–Mazzotta–Tieni (arXiv:2607.16045v1 / Semigroup Forum 2026) Open Question: The Additive Semigroup of Every Inverse Left Brace Is Clifford

## Problem Statement

In Francesco Catino, Marzia Mazzotta, and Susanna Tieni, *Set-theoretic solutions of the Yang–Baxter equation from inverse braces* (`arXiv:2607.16045v1`, Def. 2.1 & concluding remarks p. 28; published in *Semigroup Forum*, `DOI:10.1007/s00233-026-10679-7`, Def. 3.1 & concluding remarks), an **inverse (left) brace** is a triple $(S, +, \circ)$ where $(S, +)$ and $(S, \circ)$ are inverse semigroups linked by the single left brace distributive law
$$a \circ (b + c) = (a \circ b) + (-a) + (a \circ c) \qquad (\forall a, b, c \in S).$$
Unlike weak left braces (where $a \circ a^- = (-a) + a$ is additionally assumed and forces $(S, +)$ to be Clifford by [1, Theorem 8]), general inverse left braces can have $E_+ \subsetneq E_\circ$. Having excluded only the $5$-element Brandt semigroup via GAP, the authors asked whether $(S, +)$ is always a Clifford semigroup.

## Main Result (`proof.md`)

We answer this question **affirmatively and unconditionally** for inverse left braces of arbitrary cardinality (finite or infinite), without assuming any weak-brace axiom or global identity:

- Writing the additive operation multiplicatively with inverse $x^*$ and supports $r(x) = x x^*$, $d(x) = x^* x$, the single distributive law yields the row-support bounds $r(a \circ x) \le r(a)$, $d(a \circ x) \le d(a)$, the additive endomorphism $\lambda_a(x) = a^*(a \circ x)$ satisfying $a \circ x = a \lambda_a(x)$ (Wang [3, Prop. 3.1]; [2, v1 Lemmas 2.4–2.5 & 2.10(1) / journal 3.4–3.5 & 3.10(1)]), and the inclusion $E_+ \subseteq E_\circ$ ([2, v1 Thm. 2.7 / journal Thm. 3.7]).
- **Key New Step — Support Pinching at Multiplicative Idempotents & Green $\mathcal{R}$-Class Transfer**: For any multiplicative idempotent $e \in E_\circ$ (not assumed to lie in $E_+$), putting $p = r(e)$ and $q = d(e)$, we have $\lambda_e(e) = q$, whence $\lambda_e(p) = \lambda_e(q) = q$ and $e \circ p = e = e \circ q$. Because $p, q \in E_+ \subseteq E_\circ$ commute with $e$ under $\circ$, we get $p \circ e = e = q \circ e$. Applying Lemma 1's domain bound to $p \circ e = e$ gives $q \le p$, and its range bound to $q \circ e = e$ gives $p \le q$, forcing $r(e) = d(e)$.
- For arbitrary $a \in S$, letting $e = a \circ a^\dagger \in E_\circ$, the relations $e = a \circ a^\dagger$ and $a = e \circ a$ force $r(a) = r(e) = d(e) = d(a)$, whence every additive idempotent $h \in E_+$ is central in $(S, +)$.
- As illustrated by the $2$-element strict inverse brace of [2, v1 Ex. 2.2 / journal Ex. 3.2] ($|E_+| = 1 < 2 = |E_\circ|$), the theorem does not collapse inverse left braces to weak left braces.

## Provenance and Literature Attribution

- F. Catino, M. Mazzotta, and S. Tieni (`arXiv:2607.16045v1` / *Semigroup Forum* `10.1007/s00233-026-10679-7`) introduced inverse left braces and posed the additive Cliffordness question in both the preprint and the published journal article (verified still open in the published version and its two indexed citing preprints `arXiv:2610.30845` and `arXiv:2611.15540`).
- Preliminary one-axiom identities—the inverse-sandwich formula $P^* = a^* Q a^*$, right absorption, and $E_+ \subseteq E_\circ$—are explicitly credited to S. Wang (`arXiv:2502.05861`, Proposition 3.1), Catino–Mazzotta–Miccoli–Stefanelli (*Semigroup Forum* 104 (2022), Theorem 8 / `arXiv:2105.02537` Theorem 10), and Catino–Mazzotta–Tieni [2, v1 Lemmas 2.4–2.5, 2.10(1)–(2), Thm. 2.7 / journal 3.4–3.5, 3.10(1)–(2), Thm. 3.7].
- The new contribution here is the unrestricted proof of additive Cliffordness via two-sided support pinching at arbitrary multiplicative idempotents $e \in E_\circ$ and Green $\mathcal{R}$-class support invariance.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `1 P1`, and `1 P2`** (`MINOR_REVISION`), both items fully resolved in `proof.md`:
- **P1**: Explicitly cited S. Wang (`arXiv:2502.05861`, Proposition 3.1) for the one-axiom inverse-sandwich formula and [2, v1 Lemma 2.10(1)–(2) / journal 3.10(1)–(2)] for right absorption, clearly pinpointing the new mathematical advance in Section 3 (circle-idempotent support pinching + Green $\mathcal{R}$-class transfer).
- **P2**: Provided parallel preprint (`arXiv:2607.16045v1`) and *Semigroup Forum* (`10.1007/s00233-026-10679-7`) numbering throughout (`2.1/2.2/2.4–2.5/2.7/2.10` vs. `3.1/3.2/3.4–3.5/3.7/3.10`), and explicitly attributed the $2$-element strict example to [2, v1 Ex. 2.2 / journal Ex. 3.2].

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_catino_2607_16045v1_inverse_brace.py` | 13,208 | `7c46b6fd204bc3f04287d70735bc6b682626eea821ee494e538fd8f1725a9c45` | Direct axiom/projection diagnostics across strict non-weak braces and non-Clifford inverse semigroups ($B_2, B_2^1, I_2, I_2+1, B_2(C_2), B_3$) + **`54/54`** (`45` one-cell Cayley + `9` one-line operator/predicate) physical mutations killed byte-identically (`793 B`, SHA-256 `c720da61748f112f...`) |
| `verify_catino_2607_16045v1_referee.py` | 14,387 | `eaa826a93693900aa6f97e1720dab370b7ddbd9250494515b776d3b40334b0e9` | Clean-room checks across 7 positive brace classes (including strict non-weak & Brandt-circle products), exhaustive 2-point census, pure-table CSP elimination on 7 non-Clifford inverse semigroups of orders 5–8 + **`53/53`** unique physical single-line semantic mutants killed in both child modes (`1,106 B`, SHA-256 `05bd4ef549a1ac87...`) |

Total independent dual-mode physical single-line mathematical mutations killed across both verifiers: **`107 / 107`** (`0` survivors).

```sh
python -B -S verify_catino_2607_16045v1_inverse_brace.py
python -B -S -O verify_catino_2607_16045v1_inverse_brace.py
python -B -S verify_catino_2607_16045v1_referee.py
python -B -S -O verify_catino_2607_16045v1_referee.py
```
