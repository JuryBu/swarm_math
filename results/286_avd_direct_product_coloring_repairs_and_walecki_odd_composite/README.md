# Direct-Product Adjacent-Vertex-Distinguishing Total Coloring Counterexamples and Walecki Antipodal-Transversal Extension to All Odd Composites (`arXiv:2612.35150v2`)

## Target Problem & Exact Scope

**`arXiv:2612.35150v2` (pp. 2-6, Theorems 2.13, 2.16-2.18 & Table 2)**:
Audit the explicit AVD total coloring tables and odd-order product constructions for $C_m \times H$ and $K_m \times K_n$.

*(Exact scope & boundary: Both `v1` and `v2` retain the $r = 0$ empty-graph boundary error (1 color, not 2) and the $r = 1$ Table 2 vertex collision (layers 2 and 3 both receive color 2, breaking the exhibited coloring while keeping $\chi''_a = 4$ valid for all $m \ge 3$ via bipartite double-cover coloring). For Theorem 2.16 at base $m = 5$ and odd **composite** $n = 2s + 1$ with $\gcd(m, n) = 1$, naive step-size cyclic shifts fail whenever $\gcd(d, n) > 1$ (e.g. $m = 5, n = 9, d = 3$ has period $15 \ne 45$); we **repair and extend the proof to every odd $n = 2s + 1$** using Walecki Hamiltonian cycle decompositions equipped with a rainbow matching of antipodal edges and bidirectional orientations, giving $4n - 1 = \Delta + 3$ colors for $m = 5$ and extending Theorems 2.17-2.18 for simple cycles $C_n$ ($n \ge 3$).)*

## Key Construction: Walecki Antipodal-Transversal Partition for Odd $n = 2s + 1$

Label $V(K_n) = \{\infty\} \cup \mathbb{Z}/(2s)\mathbb{Z}$. For each $a \in \{0, \dots, s - 1\}$, define the Walecki Hamiltonian cycle
$$H_a : \infty, a, a-1, a+1, a-2, a+2, \dots, a-(s-1), a+(s-1), a-s, \infty.$$
- The $s$ cycles $H_0, \dots, H_{s-1}$ partition $E(K_n)$ (interior edge sums alternate between $2a - 1$ and $2a$, hitting every odd and even non-loop pair exactly once, while $\infty$ connects to $a$ and $a - s$).
- Each cycle $H_a$ contains **exactly one** finite antipodal edge of difference $s$ (interior differences traverse $1, 2, \dots, 2s - 1$ in magnitude), and these $s$ antipodal edges form a **perfect matching on $\mathbb{Z}/(2s)\mathbb{Z}$**.
- Orienting every $H_a$ in both directions yields $n - 1 = 2s$ directed Hamiltonian $n$-cycles $F$ in $K_n$; assigning each directed cycle $F$ its own oriented antipodal edge guarantees that all $2s$ designated edges have **pairwise distinct tails** and **pairwise distinct heads** (opposite orientations swap head and tail).

For $K_5$ with the explicit 7-color AVD total coloring (recoloring edges $03, 24 \to 6$ and $34 \to 7$ from the midpoint coloring, so step-1 edge $12$ shares missing color $7$ and step-2 edge $30$ shares missing color $5$ with disjoint endpoints) and any odd $n$ with $\gcd(5, n) = 1$, forming product cycles $(a, b) \mapsto (a + i, F(b))$ partitions $E(K_5 \times K_n)$ into $mn$-cycles. Reserving one factor $F_0$ for projected base colors and recoloring the single simultaneous special-edge/antipodal-edge overlap on each remaining $(i, F)$ with the shared missing color yields a valid $(4n - 1)$-color ($\Delta + 3$) AVD total coloring with no composite-modulus period collapse. $\square$

## Independent Zero-Float Verification

`verify_2612_35150_walecki_avd.py` verifies the $r = 1$ bipartite double-cover 4-coloring for all $3 \le m \le 35$, confirms the composite-period collapse $\mathrm{lcm}(5, 9/\gcd(9,3)) = 15 < 45$, checks the exact 7-color $K_5$ AVD base coloring and disjoint missing-color bridges $\{7\}, \{5\}$, exhaustively validates the Walecki edge partition and rainbow antipodal perfect matching for every odd $n = 2s + 1$ with $3 \le s \le 12$ ($7 \le n \le 25$, covering composites $n = 9, 15, 21, 25$), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.
