# Linear Induced Saturation Bound for Arbitrary Disjoint Unions of Chains and Nine Repeated-Longest Constant Templates (Ji–Patkós–Yue, *Order* 43 (2026), Conjecture 1.1)

- **Target Source**: Shengjin Ji, Balázs Patkós, and Erfei Yue, *Poset saturation of unions of chains*, *Order* **43** (2026), article 17 (`DOI: 10.1007/s11083-026-09731-6`, `arXiv:2505.23128v2`), **Conjecture 1.1** (published as Conjecture 1) and finite instances of **Conjecture 1.2** (published as Conjecture 2).
- **Status**: Complete unconditional positive resolution of **Conjecture 1.1** for every fixed disjoint union of chains $P = C_{i_1} + \cdots + C_{i_m}$, plus nine all-$n$ finite constant-size templates for **Conjecture 1.2** (general unequal-length Conjecture 1.2 remains open). Passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 2 P2`**, both attribution/comparison P2 points 100% incorporated into `proof.md`).

## Main Results (`proof.md`)

1. **Complete Resolution of Conjecture 1.1 (Theorem 1)**: For every $m \ge 1$ and every integer tuple $i_1 \ge \cdots \ge i_m \ge 1$,
   $$
   \operatorname{sat}^*(n, C_{i_1} + \cdots + C_{i_m}) \le c(i_1, \ldots, i_m) \cdot n \qquad (n \ge 1).
   $$
   Building on the marked-prefix-chain and greedy-completion architecture of Ji–Patkós–Yue (§2.1), we decouple the shortest-chain height cap ($k = i_m$) from the longest-chain prefix demand ($L = i_1$):
   - Take $r = m - 1$ privately marked prefix chains $D_e = \{\{s_e\} \cup T_j\}$ together with a two-tier auxiliary family $E$ of lower sets $L(A, t) = A \cup \{t\}$ and upper sets $R(A, t) = A \cup (U \setminus \{t\})$ ($A \subseteq H$, $|H| = \max(0, k-3)$), whose height is strictly capped at $k - 1$ independently of $L$, making $F = E \cup \bigcup_e D_e$ induced $P$-free (Lemma 2).
   - Any omitted set $X \notin F$ whose tail incidence word contains a separated $0/1$ inversion ($t_a \notin X, t_b \in X, b - a \ge L$) immediately yields an induced copy of $P$ in $F \cup \{X\}$ via $r$ prefix intervals inside $[a, b-1]$ and a $k$-chain through $X$ in $E \cup \{X\}$ all containing $t_b$ and omitting $t_a$ (Lemma 3).
   - The exact count of words avoiding a gap-$L$ inversion is $1 + \sum_{a=1}^d 2^{\min(L-1, d-a)} \le 1 + d \, 2^{L-1}$, bounding any greedy completion of $F$ by $O_P(n)$.
2. **Nine All-$n$ Finite Constant Templates for Conjecture 1.2 (Lemma 4 & Theorem 5)**:
   - Via the two-block expansion transfer lemma (Lemma 4), explicit templates yield valid constant upper bounds for all $n \ge 1$, tightening previously known bounds of Keszegh–Lemons–Martin–Pálvölgyi–Patkós (*JCTA* **184** (2021), Prop. 3.18 and appendix) from $12$ to $10$ for $2C_2 + C_1$ and from $20$ to $18$ for $2C_3 + C_2$, and proving all-$n$ bounds $\operatorname{sat}^*(n, 2C_3 + 2C_2) \le 34$ and $\operatorname{sat}^*(n, 3C_3 + C_1) \le 42$ (plus $C_2+C_1 \le 4$, $C_3+C_2 \le 8$, $C_3+2C_1 \le 10$, $3C_2+C_1 \le 17$, $2C_2+2C_1 \le 13$), alongside a template coordinate lower bound $h \ge L + 1$ for repeated maxima with $m \ge 3$. General unequal-length Conjecture 1.2 (e.g., $2C_5 + 2C_4$) is explicitly noted as remaining open.

## Independent Dual Verification Suite (`75/75` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr):

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_ji_poset_induced_saturation_chains.py` | Author verification suite (linear seeds, exact exception word counts, greedy completions, endpoint-chain recurrence $\Phi$ across all 9 templates / 246 canonical omitted types) | `36 / 36` |
| `audit_verify_ji_poset_induced_saturation_chains.py` | Independent clean-room blind-referee verification suite (direct up-neighbour chain enumeration without $\Phi$, factorial permutation oracle, 16 linear fixtures with 2,097 full directed witness matrices and 26 opposite-order greedy completions, all 246 canonical types plus direct verification of all 112 / 380 / 916 actual omitted subsets at block sizes $b = 1, 2, 3$) | `39 / 39` |
| **Combined** | **Dual zero-shared-code offline suite** | **`75 / 75`** |

### Reproduction Commands

```bash
python3 -B -S verify_ji_poset_induced_saturation_chains.py
python3 -B -S -O verify_ji_poset_induced_saturation_chains.py
python3 -B -S verify_ji_poset_induced_saturation_chains.py --mutate
python3 -B -S -O verify_ji_poset_induced_saturation_chains.py --mutate

python3 -B -S audit_verify_ji_poset_induced_saturation_chains.py
python3 -B -S -O audit_verify_ji_poset_induced_saturation_chains.py
python3 -B -S audit_verify_ji_poset_induced_saturation_chains.py --mutate
python3 -B -S -O audit_verify_ji_poset_induced_saturation_chains.py --mutate
```
