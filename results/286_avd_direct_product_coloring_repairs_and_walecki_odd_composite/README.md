# Direct-Product Adjacent-Vertex-Distinguishing Total Coloring Counterexamples and Walecki Antipodal-Transversal Extension to All Odd Composites (`arXiv:2612.35150v2`)

> **Priority & Preemption Notice (`PREEMPTED` on $K_m \times K_n$, $K_m \times C_n$, and $r = 0$):** Prior to this directory's initial commit (`2026-12-25T09:26:18Z`), the $K_m \times K_n$, $K_m \times C_n$, and $r = 0$ results were preempted and strictly superseded (with the exact optimal $\Delta + 2$ palette for all odd $m, n \ge 3$) by `the-omega-institute/trureturing` PR `#46473`/`#46489` (`2026-12-22`), Lluis Eriksson `ARR-2026-50M5NYESNG9GRRTW` (`2026-12-23`), and Haobo Ma & Wenlin Zhang `10.5281/zenodo.25617484` (`2026-12-25T00:47:30Z`). Full priority is acknowledged to those works; only the specific Table 2 ($r = 1$) erratum audit on $C_m \times K_2$ below was not noted externally. See `Priority & Attribution Note` below.

## Target Problem & Exact Scope

**Vandita Narayan Kamat and Srinivasa Rao Kola (`arXiv:2612.35150v2`, pp. 2, 4–7, Theorems 2.13, 2.16–2.18, Table 2 & Section 4)**:
Audit the explicit AVD total coloring tables and odd-order product constructions for $C_m \times H$ and $K_m \times K_n$.

*(Exact scope & boundary: Both `v1` and `v2` retain the $r = 0$ empty-graph boundary error (1 color, not 2) and the $r = 1$ Table 2 vertex collision (layers 2 and 3 both receive color 2, breaking the exhibited coloring while keeping $\chi''_a = 4$ valid for all $m \ge 3$ via bipartite double-cover coloring). For Theorem 2.16 at base $m = 5$ and odd **composite** $n = 2s + 1$ with $\gcd(m, n) = 1$, naive step-size cyclic shifts fail whenever $\gcd(d, n) > 1$ (e.g. $m = 5, n = 9, d = 3$ has period $15 \ne 45$); we **repair and extend the proof to every odd $n = 2s + 1$** using Walecki Hamiltonian cycle decompositions equipped with a rainbow matching of antipodal edges and bidirectional orientations, giving $4n - 1 = \Delta + 3$ colors for $m = 5$ and extending Theorems 2.17-2.18 for simple cycles $C_n$ ($n \ge 3$).)*

## Key Construction: Walecki Antipodal-Transversal Partition for Odd $n = 2s + 1$

Label $V(K_n) = \{\infty\} \cup \mathbb{Z}/(2s)\mathbb{Z}$. For each $a \in \{0, \dots, s - 1\}$, define the Walecki Hamiltonian cycle
$$H_a : \infty, a, a-1, a+1, a-2, a+2, \dots, a-(s-1), a+(s-1), a-s, \infty.$$
- The $s$ cycles $H_0, \dots, H_{s-1}$ partition $E(K_n)$ (interior edge sums alternate between $2a - 1$ and $2a$, hitting every odd and even non-loop pair exactly once, while $\infty$ connects to $a$ and $a - s$).
- Each cycle $H_a$ contains **exactly one** finite antipodal edge of difference $s$ (interior differences traverse $1, 2, \dots, 2s - 1$ in magnitude), and these $s$ antipodal edges form a **perfect matching on $\mathbb{Z}/(2s)\mathbb{Z}$**.
- Orienting every $H_a$ in both directions yields $n - 1 = 2s$ directed Hamiltonian $n$-cycles $F$ in $K_n$; assigning each directed cycle $F$ its own oriented antipodal edge guarantees that all $2s$ designated edges have **pairwise distinct tails** and **pairwise distinct heads** (opposite orientations swap head and tail).

For $K_5$ with the explicit 7-color AVD total coloring (recoloring edges $03, 24 \to 6$ and $34 \to 7$ from the midpoint coloring, so step-1 edge $12$ shares missing color $7$ and step-2 edge $30$ shares missing color $5$ with disjoint endpoints) and any odd $n$ with $\gcd(5, n) = 1$, forming product cycles $(a, b) \mapsto (a + i, F(b))$ partitions $E(K_5 \times K_n)$ into $mn$-cycles. Reserving one factor $F_0$ for projected base colors and recoloring the single simultaneous special-edge/antipodal-edge overlap on each remaining $(i, F)$ with the shared missing color yields a valid $(4n - 1)$-color ($\Delta + 3$) AVD total coloring with no composite-modulus period collapse. $\square$

## Priority & Attribution Note (`PREEMPTED` on $K_m \times K_n$, $K_m \times C_n$ & $r = 0$)

- **Author attribution**: `arXiv:2612.35150v2` (`v1` `2026-12-21`, `v2` `2026-12-23`, `math.CO`) is authored by **Vandita Narayan Kamat and Srinivasa Rao Kola**.
- **Pre-commit external preemption & strict supersession**: Prior to our anchor commit (`2026-12-25T09:26:18Z`), the $\Delta + 3 = 4n - 1$ Walecki extension for $K_5 \times K_n$ ($\gcd(5, n) = 1$) and $K_m \times C_n$ was preempted and strictly superseded at optimal $\Delta + 2$ by three independent works:
  1. `the-omega-institute/trureturing` PR `#46473` (`2026-12-22T15:28:44Z`, `-237,454 s`) / PR `#46489` (`2026-12-22T16:50:14Z`, `-232,564 s`), Lean 4 `OddCompleteProduct.lean` proving $\chi''_a(K_m \times K_n) = (m-1)(n-1) + 2 = \Delta + 2$ for all odd $m, n \ge 3$ ($1$ if $m=1$ or $n=1$).
  2. L. Eriksson (AIRR Research Group), `ARR-2026-50M5NYESNG9GRRTW` v1 (`2026-12-23T00:37:53Z`, `-204,505 s`), proving $\chi''_a(K_m \times K_3) = 2m$ and $\chi''_a(K_5 \times K_5) = 18 = \Delta + 2$.
  3. H. Ma and W. Zhang, Zenodo `10.5281/zenodo.25617484` / `25617485` (`2026-12-25T00:47:30Z`, `-31,128 s`), proving $\chi''_a(K_m \times K_n) = (m-1)(n-1) + 2$ for all odd $m, n \ge 3$ and $\chi''_a(K_m \times H) = 2m$ for any odd $m \ge 3$ and nonempty $2$-regular $H$.
- **Remaining non-preempted observation**: Only the erratum audit of Kamat and Kola's Table 2 (p. 4, proof of Theorem 2.13 at $r = 1$: $f(V_2) = r + 1 = 2$ colliding with $f(V_3) = 2$ on $C_m \times K_2$) together with the bipartite double-cover $4$-AVD-total repair was not reported in the three works above.

## Independent Zero-Float Verification

`verify_2612_35150_walecki_avd.py` verifies the $r = 1$ bipartite double-cover 4-coloring for all $3 \le m \le 35$, confirms the composite-period collapse $\mathrm{lcm}(5, 9/\gcd(9,3)) = 15 < 45$, checks the exact 7-color $K_5$ AVD base coloring and disjoint missing-color bridges $\{7\}, \{5\}$, exhaustively validates the Walecki edge partition and rainbow antipodal perfect matching for every odd $n = 2s + 1$ with $3 \le s \le 12$ ($7 \le n \le 25$, covering composites $n = 9, 15, 21, 25$), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. V. N. Kamat and S. R. Kola, *A Note on Adjacent Vertex Distinguishing Total Colorings of Direct and Skew Products of Graphs*, `arXiv:2612.35150v2` [`math.CO`] (23 Dec 2026; `v1` 21 Dec 2026), 7 pp.
2. The Omega Institute (`trureturing`), *Exact AVD total palette for odd complete products*, GitHub `the-omega-institute/trureturing`, PR `#46473` / `#46489`, commit `f17cf29e2073` (22 Dec 2026).
3. L. Eriksson (AIRR Research Group), *Exact Adjacent Vertex Distinguishing Total Chromatic Numbers of $K_m \times K_n$: Infinite Odd Families, a Row-Missing Reduction, and Sharp $\Delta + 2$ Certificates*, AIRR `ARR-2026-50M5NYESNG9GRRTW` v1 (23 Dec 2026).
4. H. Ma and W. Zhang, *Solving Kamat and Kola's AVD-total coloring problem for direct products of odd complete graphs*, Zenodo `10.5281/zenodo.25617484` / `25617485` (25 Dec 2026).
5. Z. Zhang, X. Chen, J. Li, B. Yao, X. Lu, and J. Wang, *On adjacent-vertex-distinguishing total coloring of graphs*, *Sci. China Ser. A Math.* **48**(3) (2005), 289–299, DOI `10.1360/03ys0207`.
6. D. Castonguay, C. M. H. de Figueiredo, L. A. B. Kowada, C. S. R. Patrão, D. Sasaki, and M. Valencia-Pabon, *On total coloring the direct product of complete graphs*, *Procedia Comput. Sci.* **195** (2021), 306–314, DOI `10.1016/j.procs.2021.11.038`.
