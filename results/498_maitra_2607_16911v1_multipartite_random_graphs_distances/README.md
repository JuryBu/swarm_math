# Maitra (arXiv:2607.16911v1) Section 7.3 (Conjecture 7.1 & Problem 7.2): Logarithmic Typical Distances Without Positive-Density Blocks, Extended-Mean Counterexample, and Degree-Fibre Monotonicity Failure

## Problem Statement

In Neeladri Maitra, *Multipartite random graphs with given degrees: local limit, revisiting the giant, distances* (`arXiv:2607.16911v1`, Section 7.3, p. 74), two open problems are posed on uniform labelled simple multipartite graphs with prescribed within- and between-block degree arrays:

1. **Conjecture 7.1 (`\label{conj:dist}`)**: Under the assumptions of Theorem 1.11 (Assumptions 1.3, 1.4, 1.9, and 1.5), does the typical graph distance $d(U, V)$ between two uniformly chosen distinct vertices satisfy $\liminf_{n \to \infty} \mathbb{P}(d(U, V) > K \log n) > 0$ for some $K > 0$, even when not all block pairs are `GOOD` (i.e., when sparse `BAD` pools of vanishing density still carry edges)?
2. **Problem 7.2 (`\label{prob:dist}`)**: Given two graphic (or bigraphic) degree sequences satisfying $d^{(1)} \le d^{(2)}$ coordinatewise, does there always exist a monotone inclusion coupling between the uniform labelled simple graphs on $d^{(1)}$ and $d^{(2)}$?

## Main Results (`proof.md`)

We settle both Conjecture 7.1 (with a sharp boundary between finite and extended infinite offspring means) and Problem 7.2:

1. **Positive Resolution of Conjecture 7.1 Under Finite Offspring Means (Section 1, Theorem 1)**:
   - Under the ordinary finite-mean reading of Assumption 1.9 [1, eq. (1.10)], conditional on the realized degree array $D$, the empirical size-biased ratio identity (Remark 1.10, eq. (1.11))
     $$1 + \mathbb{E}[D_{n,(j,i,j)} \mid D] = \frac{\sum_{x \in V_i} d_{xj}^2}{L_{ij}}$$
     gives uniform bounds $\sum_{i,j} L_{ij} \le A n$ and $\sum_{x \in V_i} d_{xj}^2 \le C L_{ij}$ across all nonempty pools, with **no positive-density lower bound** on pool sizes.
   - Using Janson's diagonal and Blanchet–Stauffer's bipartite simplicity criteria (plus finite-pool realizability on bounded subsequences), simultaneous simplicity has a uniform positive lower bound $c_{\mathrm{simp}}(k, C) > 0$.
   - A clean full-depletion bound $(6/L)^h$ on prescribed stub pairs and Cauchy–Schwarz telescoping on ordered vertex-simple path counts yield $\mathbb{P}(d(U, V) > K \log n) \to 1$ for $K = 1/(2\log(6k\max(1,C)))$, without requiring positive survival or all-`GOOD` pairs.
   - For random degree arrays, convergence in probability to finite deterministic moment limits yields the stronger fixed-$K$ with-high-probability bound, whereas mere tightness localizes to $K(\epsilon)$ with probability at least $1 - \epsilon$, directly establishing the positive $\liminf$ of Conjecture 7.1.
2. **Negative Resolution & Quantitative Structure for Problem 7.2 (Section 2)**:
   - Explicitly citing classical degree-packing obstructions—Busch, Ferrara, Hartke, Jacobson, Kaul, and West [6, Example 1.1] ($d_1 = (3,1,2,2,0,0)$, $d_2 = (1,3,0,0,2,2)$) in the ordinary class, and Guíñez, Matamala, and Thomassé [7, Fig. 1, p. 5] ($d_1 = (2,0,1;1,2,0)$, $d_2 = (1,2,0;2,0,1)$) in the bipartite class—which already yield $p_{\max} = 0$ with realizable increments because no nested pair exists.
   - Going beyond zero-support packing obstructions via Strassen's finite transportation formula $p_{\max} = 1 - \max_S (|S|/a - |N(S)|/b)$, we give:
     * **Minimal nonrealizable-increment obstructions** ($p_{\max} = 0$) on $3$ ordinary vertices ($(1,1,0) \le (1,1,2)$) and $2 + 2$ bipartite vertices ($(1,0;1,0) \le (1,2;1,2)$);
     * **Explicit positive-support families with $p_{\max} \to 0$**: fixed single edge vs. uniform perfect matchings on $2m$ vertices ($p_{\max} = 1/(2m-1)$, realizable increment, $(2m-3)!!$ nested pairs) and on $m + m$ bipartite vertices ($p_{\max} = 1/m$, $(m-1)!$ nested pairs);
     * **Exact one-edge coupling criterion**: adding a single realizable edge $uv$ yields a partial matching of size $M$ and exact optimum $p_{\max} = M/\max(a, b)$ (so $p_{\max} = 1$ iff every lower graph omits $uv$ and every upper graph contains $uv$, illustrated by $(4,0,2,2,2,2) \le (5,1,2,2,2,2)$ with $a = b = M = 3$).
3. **Sharp Counterexample Under Extended Infinite Offspring Means (Section 3)**:
   - If [1, eq. (1.10)] is read in the extended half-line $[0, \infty]$, we construct an explicit computable deterministic two-block array (cubic bipartite cross graph plus a vanishingly sparse core of size $m \asymp 2^{-3s} N$ with dyadic even degrees $d_j = 2^{j+1}$, $w_j = 4^{s-j}$) satisfying Assumptions 1.3, 1.4 (including finite empirical second moments eq. (1.5)), 1.5, and local convergence to the alternating cubic tree, yet having $d(U, V) \le 2r + 2\log m/\log\nu_s = o(\log n)$ with high probability (transferring Fernholz–Ramachandran's diameter theorem and Addario-Berry–Crudele's connectivity theorem at each fixed $s$ via an exact pre-sampling stage selector). Here identity (2) holds exactly with $1 + \nu_s \to \infty$, violating the bounded ratio in (1).

## Provenance and Literature Attribution

- N. Maitra (`arXiv:2607.16911v1`, §7.3, p. 74) posed Conjecture 7.1 (`\label{conj:dist}`) and Problem 7.2 (`\label{prob:dist}`).
- The sole citing paper indexed on OpenAlex (`W7225205075` = P. S. Dey, N. Maitra, J. M. Manthripragada, and G. Terlov, `arXiv:2611.00123v1`) cites Maitra only on p. 13 when comparing local-limit exploration couplings for duplication-divergence graphs and does not address Conjecture 7.1 or Problem 7.2.
- Classical nonpacking degree sequences giving bare zero-support negative examples to Problem 7.2 with realizable increments are due to Busch, Ferrara, Hartke, Jacobson, Kaul, and West (*J. Graph Theory* 70 (2012), Example 1.1) and Guíñez, Matamala, and Thomassé (*Discrete Appl. Math.* 159 (2011), Fig. 1, p. 5); Strassen (1965) provides the finite transportation formula (4).
- Our contributions are: (i) the complete proof of Conjecture 7.1 without positive-density block assumptions under finite offspring means, (ii) the explicit computable sparse-core sublogarithmic counterexample delineating the extended-mean boundary, and (iii) the positive-support vanishing-probability matching families and exact one-edge criterion for Problem 7.2.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code audit returned **`0 P0`, `1 P1`, and `2 P2`** (`MINOR_REVISION`), all three items fully resolved in `proof.md`:
- **P1-1**: Explicitly cited Busch et al. [6, Example 1.1] and Guíñez–Matamala–Thomassé [7, Fig. 1] for classical bare nonpacking obstructions ($p_{\max} = 0$), and clearly separated them from our positive-support vanishing-$p_{\max}$ matching/permutation families and exact one-edge formula $M/\max(a,b)$.
- **P2-1**: Explicitly announced conditioning on the realized degree array $D$ and wrote $\mathbb{E}[D_{n,(j,i,j)} \mid D]$ in (2), clarifying that convergence in probability to finite nonrandom limits gives the stronger fixed-$K$ whp statement while tightness gives the positive $\liminf$.
- **P2-2**: Named Conjecture 7.1, Problem 7.2 (p. 74), and Remark 1.10 eq. (1.11) explicitly throughout, and corrected Section 3's closing remark to state that the sparse core violates the **bounded ratio in (1)** (whereas identity (2) itself holds exactly with $1 + \nu_s \to \infty$).

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_maitra_2607_16911v1_distances_coupling.py` | 14,770 | `4620d2a1e06ca8da66520c629140a3d0eb411971df438557ce53848d8a87db1f` | Exact transport max-flow/min-cut, graphic/bipartite obstructions, matching families $m=2..40$, full-depletion bounds, typed path sums, core stages $s=1..22$ + **`41/41`** physical single-line mutations killed byte-identically (`261 B`, SHA-256 `98cc1c79d463a809...`) |
| `verify_maitra_2607_16911v1_referee.py` | 19,705 | `45ec6699c5176bf09493273e319e8842d22969879dbe29c624c04250f1d65804` | Clean-room checks of 664 arbitrary flow relations, all 180 ordinary & 32 bipartite 1-edge transitions, Busch et al. & GMT nonpacking examples, 5,400 full-depletion cases, 2 exact stub models (6,208 & 912 path instances), stages $s=2..16$ (`156 B`, SHA-256 `c249e35527ef312f...`) + **`49/49`** physical single-line mutations killed byte-identically (`52 B`, SHA-256 `8779463d7186c5be...`) |

Total independent dual-mode physical source mutations killed: **`90 / 90`** (`0` survivors).

```sh
python -B -S verify_maitra_2607_16911v1_distances_coupling.py
python -B -S -O verify_maitra_2607_16911v1_distances_coupling.py
python -B -S verify_maitra_2607_16911v1_referee.py
python -B -S -O verify_maitra_2607_16911v1_referee.py --mutate
```
