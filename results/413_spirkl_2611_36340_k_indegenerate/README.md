# Rundström-Spirkl-Vitorino-Xing (arXiv:2611.36340v1) Question on Minimal Excluded Subtournaments for k-In-Degenerate Tournaments

## Prior-Art Acknowledgement and Scoped Contribution

Post-commit external literature auditing (`2026-12-27`) identified an independent prior public resolution of `arXiv:2611.36340v1` Question 2.4 on ColdHarvest: **CH-182704** ([https://coldharvest.io/catalog/182704](https://coldharvest.io/catalog/182704), Run `#271`, dated `2026-12-26`, referencing `isitsolved-posed:4794`), published approximately `11.6` hours prior to the initial commit of this directory (`aa8dced6`, `2026-12-27T07:24:31Z`). That prior entry independently established the terminal strong component characterization (Theorem 1), the layered degree-quota generative construction, the order-10 single-deletion counterexample family ($|C_r|=3$, regular-7 $T-C_r$), and the exact $k=2$ isomorphism census `13,707 = 3 + 198 + 3,174 + 10,332` (`k=1` control `6`).

Accordingly, **no priority is claimed here for Question 2.4, Theorem 1, or the $k=2$ `13,707` census**. This directory is retained strictly as an independent verification of those results together with its uncollided structural and asymptotic extensions: **Theorem 2** (complete maximum-order $M = \binom{k+3}{2}$ classification, including all-$k$ non-strong critical sets) and **Theorem 3** (gapless order spectrum $[2k+3, \binom{k+3}{2}]$ for every $k \ge 1$ and $\log |\mathcal{F}_k| = \Theta(k^3 \log k)$ asymptotics).

## Source Problem

M. Rundström, S. Spirkl, D. Vitorino, and Y. Xing, *Excluded Subtournaments for Matching Tournaments*, [arXiv:2611.36340v1](https://arxiv.org/abs/2611.36340v1) (26 November 2026), §2 (`main.tex:349–352`):

> Let $k \ge 2$. What are the minimal excluded subtournaments $\mathcal{F}_k$ for the classes of $k$-in-degenerate and $k$-out-degenerate tournaments?
> (Reversing all arcs gives a bijection $\mathcal{F}_k^{\mathrm{out}} = \{T^{\mathrm{rev}} : T \in \mathcal{F}_k\}$; the $k=1$ six-class answer is prior work of Evangelista, Fan, Vitorino, and Xing, and the numerical upper bound $M = \binom{k+3}{2} = \lfloor (2k+5)^2/8 \rfloor$ appears in [1, Lemma 2.1] and Xing's 2026 Master's thesis [2, §3.1].)

## Main Results

We give an exact all-$k$ structural characterization, prove that every order in $[2k+3, \binom{k+3}{2}]$ occurs, classify all maximum-order obstructions, determine the asymptotic growth rate, and complete the exact isomorph-free classification for $k = 2$:

- **Theorem 1 (Terminal-Component Criterion and Generative Characterization):** Let $S = \{v \in V(T) : d_T^-(v) = k+1\}$ and let $C$ be the unique terminal strong component of $T[S]$. Then $T \in \mathcal{F}_k$ if and only if (1) $\delta^-(T) \ge k+1$ and $S \neq \emptyset$, (2) every vertex of $T$ (including $S$) sends an arc to $S$, and (3) $T - C$ is $k$-in-degenerate. This replaces all one-vertex deletion tests with a single canonical peeling test and yields an exact, complete generative classification of $\mathcal{F}_k$ modulo part isomorphisms preserving incidence subsets.
- **Theorem 2 (Complete Maximum-Order Classification, $M = \binom{k+3}{2}$):** Equality $n = M$ holds if and only if $|S| \in \{k+2, k+3\}$, the arcs $R \to S$ partition $R$ into disjoint stars of sizes $k+1 - d_{T[S]}^-(v)$ with $T[S]$ sink-free and $\Delta^-(T[S]) \le k+1$, $T - C$ is $k$-in-degenerate, and (when $|S| = k+2$) $\delta^-(T[R]) \ge 1$. In particular, $T[S]$ need **not** be strongly connected at maximum order (explicit families for all $k \ge 1$, plus a $k=2$ counterexample showing $k$-in-degeneracy of $T[R]$ alone is insufficient when $T[S]$ is non-strong).
- **Theorem 3 (No-Gaps Order Spectrum & Asymptotics):** Every integer $2k+3 \le n \le \binom{k+3}{2}$ is realized by $\mathcal{F}_k$ for every $k \ge 1$, and
  $$\frac{\binom{m-b}{k}^b}{M!} \le |\mathcal{F}_k| \le M\,2^{M-1}L^{M-1} \implies \log |\mathcal{F}_k| = \Theta(k^3 \log k).$$
- **Exact $k=2$ Classification (`13,707` Isomorphism Classes):** Exhaustive isomorph-free generation (independently cross-checked against all $9{,}733{,}056$ unpruned $10$-vertex tournaments via `nauty 2.9.3 gentourng`) yields exactly **`13,707`** non-isomorphic minimal obstructions for $k=2$:
  - $n = 7$: `3` (all strong $3$-regular)
  - $n = 8$: `198` (`s=4: 8/40`, `s=5: 7/113`, `s=6: 0/30` split/strong)
  - $n = 9$: `3,174` (`s=3: 0/224`, `s=4: 322/1560`, `s=5: 94/924`, `s=6: 2/48`)
  - $n = 10$: `10,332` (`s=4: 1494/6656`, `s=5: 262/1920`)

## Independent Verification

- Independent zero-code blind referee audit passed with `P0 = 0, P1 = 0` (both `P2` attribution remarks incorporated), independently reproducing all 13 rows (`k=1: 6`, `k=2: 13,707`) via BOTH an independent Python $\mathrm{Aut}(A)\times\mathrm{Aut}(H)$ generator AND an independent C direct subset-exhaustion verifier over all $9{,}733{,}056$ `gentourng` tournaments, plus `29/29` physical mutations under both `python -B -S` and `python -B -S -O`.
- Accompanying pure-integer, zero-float Python 3.9+ stdlib verifier [`verify_spirkl_2611_36340_k_indegenerate.py`](./verify_spirkl_2611_36340_k_indegenerate.py) reproduces the full census (`6` and `13,707`), supports `--list k n` to emit every representative, verifies all $k=1,\dots,5$ spectrum witnesses and counterexamples, and kills `29/29` physical source mutations under both `python -B -S` and `python -B -S -O` with identical stdout SHA-256.

## Files

- [`proof_spirkl_2611_36340_k_indegenerate.md`](./proof_spirkl_2611_36340_k_indegenerate.md): Self-contained proof of Theorems 1–3, asymptotics, and $k=2$ census.
- [`verify_spirkl_2611_36340_k_indegenerate.py`](./verify_spirkl_2611_36340_k_indegenerate.py): Pure-integer, zero-float Python 3.9+ verifier with 29 physical source mutations and `--list k n` exporter.
