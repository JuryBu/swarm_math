# Integral Discrete-Morse Proof of Hanlon-Moon-Park (arXiv:2612.37901v1) Conjecture 6.3: All Cycles Are Granular Over Z with Mod-3 Core Betti Numbers

## Target Problem & Exact Scope

**Philip Hanlon, Alex Moon, and GaYee Park (`arXiv:2612.37901v1`, submitted 22 Dec 2026), Section 6, Conjecture 6.3 (p. 17)** (*On the Homology of two-step nilpotent Lie algebras indexed by trees*):

For a finite simple graph $G = (V, E)$, let $\mathcal{L}_G = \bigoplus_{v \in V} \mathbb{Z} x_v \oplus \bigoplus_{e \in E} \mathbb{Z} z_e$ be the associated two-step nilpotent graph Lie algebra over $\mathbb{Z}$ with sole nontrivial brackets $[x_u, x_v] = z_{\{u,v\}}$ ($u < v$). Its Chevalley-Eilenberg chain complex $(C_\bullet(G), \partial) = (\Lambda^\bullet \mathcal{L}_G, \partial)$ decomposes into finite-rank vertex-weight subcomplexes $C_\bullet^\mu(G)$ ($\mu \in \mathbb{N}^V$, $\operatorname{wt}(x_v) = \mathbf{e}_v$, $\operatorname{wt}(z_{\{u,v\}}) = \mathbf{e}_u + \mathbf{e}_v$). A graph $G$ is **granular** if $H_\bullet^\mu(G)$ is concentrated in at most one homological degree for every weight $\mu$.

- **Conjecture 6.3** (verified computationally in the paper for $n \le 8$): *Cycles are granular.*

**Summary of results recorded in this directory**:
For every cycle $C_n$ ($n \ge 3$) and every weight $\mu \in \mathbb{N}^n$, the integral homology $H_\bullet^\mu(C_n; \mathbb{Z})$ is torsion-free and concentrated in at most one homological degree (hence granular over $\mathbb{Z}$ and, by the Universal Coefficient Theorem, over every field of arbitrary characteristic). On core weights $\mu \in \{1, 2\}^n$, $H_k^\mu(C_n; \mathbb{Z})$ depends only on $|\mu| = \sum_{i=1}^n \mu_i$:
$$H_k^\mu(C_n; \mathbb{Z}) \cong \begin{cases} \mathbb{Z}^2, & |\mu| = 3q \text{ and } k = 2q, \\ \mathbb{Z}, & |\mu| = 3q + 1 \text{ and } k = 2q + 1, \\ \mathbb{Z}, & |\mu| = 3q + 2 \text{ and } k = 2q + 1, \\ 0, & \text{all other } k. \end{cases}$$

## Priority & Attribution Note

**External priority concession**: Conjecture 6.3 (over every field, including the exact core-weight homological degree and mod-$3$ Betti dimension formulas, together with a complete Lean 4 formalization `isGranular_cycleGraph` / `cycleGraph_degree` / `cycleGraph_finrank`) was publicly proved earlier on **`2026-12-24T05:23:40Z`** (`12.86` hours before this directory's commit `7d46d0224a2b86264cdde1091d8314334f144d37` at `2026-12-24T18:15:26Z`; Lean 4 formalization pushed `2026-12-24T13:37:19Z`) by **Constantin Mihai-Valentin** (`https://github.com/mihai14feb/granular-trees-and-cycles`). Full priority for resolving Conjecture 6.3 belongs to Constantin Mihai-Valentin. An independent postdated Lean 4 formalization over $\mathbb{C}$ was also registered by Jiaqi Lyu on `2026-12-25T13:58:20Z` (`PALOMAR-2026-12-25-000168`, `https://github.com/jiaqi32768/cycle-granularity`). This directory is retained as an independent integral discrete-Morse proof establishing torsion-freeness directly over $\mathbb{Z}$.

## Proof

### Step 1: Boolean-Interval Chain Complex Over Z

For fixed $\mu \in \mathbb{Z}^V$, a free $\mathbb{Z}$-basis of $C_\bullet^\mu(G)$ is indexed by edge subsets $B \in \mathcal{F}_\mu(G) := \{B \subseteq E : \mu_v - 1 \le \deg_B(v) \le \mu_v \text{ for all } v \in V\}$, with vertex set $A(B) := \{v \in V : \deg_B(v) = \mu_v - 1\}$. Summing $\mathbf{1}_{v \in A(B)} + \deg_B(v) = \mu_v$ gives $|A(B)| = |\mu| - 2|B|$, so $\omega_B := (\bigwedge_{v \in A(B)} x_v) \wedge (\bigwedge_{e \in B} z_e)$ has homological degree $k(B) = |A(B)| + |B| = |\mu| - |B|$, and $\partial(\omega_B)$ maps onto $\pm \omega_{B \cup \{e\}}$ with unit incidence $\pm 1 \in \mathbb{Z}^\times$ whenever $B \cup \{e\} \in \mathcal{F}_\mu(G)$.

### Step 2: Leaf-Edge Acyclic Discrete Morse Contraction on Paths $P_m$

On the path $P_m$ ($v_1 - v_2 - \dots - v_m$, edges $e_i = \{v_i, v_{i+1}\}$), $C_\bullet^\nu(P_m; \mathbb{Z})$ is chain homotopy equivalent over $\mathbb{Z}$ to $0$ or $\mathbb{Z}[-\Phi_m(\nu)]$, where $\Phi_0() = 0$, $\Phi_1(0) = 0$, $\Phi_1(1) = 1$, $\Phi_1(\nu_1) = \bot$ otherwise, and for $m \ge 2$:
1. $\nu_1 \notin \{0, 1, 2\} \implies \Phi_m(\nu) = \bot$.
2. $\nu_1 = 0$: $e_1 \notin B$ and $v_1 \notin A(B)$ are forced, giving $\Phi_m(0, \nu_2, \dots) = \Phi_{m-1}(\nu_2, \dots)$.
3. $\nu_1 = 2$: $e_1 \in B$ and $v_1 \in A(B)$ are forced, freezing $x_{v_1} \wedge z_{e_1}$ of degree $+2$ and yielding $\Phi_m(2, \nu_2, \dots) = 2 + \Phi_{m-1}(\nu_2 - 1, \nu_3, \dots)$.
4. $\nu_1 = 1$: Partition $\mathcal{F}_\nu(P_m)$ by $e_1 \notin B$ versus $e_1 \in B$ and match $B' \leftrightarrow B' \cup \{e_1\}$ whenever $\deg_{B'}(v_2) = \nu_2 - 1$. Every non-$e_1$ differential strictly increases $|B'|$, so alternating paths are strictly monotonic in $|B'|$ and the matching is globally acyclic over $\mathbb{Z}$ with $\pm 1$ pivots. Since $\deg_{B'}(v_2) \in \{0, 1\}$ in $P_{m-1}$, at most one unmatched stratum survives: $\nu_2 = 0 \mapsto 1 + \Phi_{m-2}(\nu_3, \dots)$; $\nu_2 = 1 \mapsto \bot$ ($m = 2$) or $2 + \Phi_{m-2}(\nu_3 - 1, \dots)$; $\nu_2 = 2 \mapsto 2 + \Phi_{m-2}(\nu_3, \dots)$; $\nu_2 = 3 \mapsto \bot$ ($m = 2$) or $3 + \Phi_{m-2}(\nu_3 - 1, \dots)$; $\bot$ otherwise.

On the invariant class $\nu \in \{0, 1, 2\} \times \{1, 2\}^{m-1}$ ($m \ge 1$), every active transition ($\nu_1 = 0$, $\nu_1 = 2$, $(\nu_1, \nu_2) = (1, 1)$, $(\nu_1, \nu_2) = (1, 2)$) preserves the class and $|\nu| \bmod 3$, shifting degree by $+2$ while decreasing $|\nu|$ by $3$ (or $0$ and $0$ when $\nu_1 = 0$). Induction from $m = 1, 2$ gives $\Phi_m(\nu) = \bot$ if $|\nu| \equiv 2 \pmod 3$, and $\Phi_m(\nu) = \lfloor (2|\nu| + 1)/3 \rfloor$ if $|\nu| \equiv 0, 1 \pmod 3$.

### Step 3: Exact Integral Homology of Every Cycle $C_n$ ($n \ge 3$)

1. If any $\mu_i \ge 4$, $\mathcal{F}_\mu(C_n) = \emptyset$.
2. If some $\mu_i = 0$ (rotate to $\mu_n = 0$), both edges at $v_n$ are excluded and $C_\bullet^\mu(C_n) \cong C_\bullet^{(\mu_1,\dots,\mu_{n-1})}(P_{n-1})$, free of rank $\le 1$ in a single degree.
3. If $\mu \in \{1, 2, 3\}^n$ has some $\mu_i = 3$ (rotate to $\mu_n = 3$), $x_{v_n} \wedge z_{e_{n-1}} \wedge z_{e_n}$ is forced in every basis element with zero boundary contribution ($n \ge 3$), giving $C_\bullet^\mu(C_n) \cong C_{\bullet - 3}^{(\mu_1 - 1, \mu_2, \dots, \mu_{n-2}, \mu_{n-1} - 1)}(P_{n-1})$, again free of rank $\le 1$ in a single degree.
4. For core weights $\mu \in \{1, 2\}^n$, rotate so $\mu_n = 2$ whenever $\mu \neq \mathbf{1}$. Filtering by $e_n = \{v_n, v_1\} \in B$ yields the short exact sequence of free $\mathbb{Z}$-complexes
   $$0 \longrightarrow C_{\bullet - 1}^{(\mu_1 - 1, \mu_2, \dots, \mu_{n-1}, \mu_n - 1)}(P_n) \longrightarrow C_\bullet^\mu(C_n) \longrightarrow C_\bullet^\mu(P_n) \longrightarrow 0.$$
   Both the quotient $Q_\bullet$ (sum $|\mu|$) and the subcomplex $S_\bullet$ (sum $|\mu| - 2$; for $\mu = \mathbf{1}$, pruning the two zero leaves leaves $C_{\bullet - 1}^{\mathbf{1}}(P_{n-2})$ with $n - 2 \ge 1$) lie in the invariant class:
   - $|\mu| = 3q$: $H_\bullet(Q_\bullet) \cong \mathbb{Z}[-2q]$ and $H_\bullet(S_\bullet) \cong \mathbb{Z}[-(1 + (2q - 1))] = \mathbb{Z}[-2q]$ sit in the same degree $2q$, so $0 \to \mathbb{Z} \to H_{2q}^\mu(C_n; \mathbb{Z}) \to \mathbb{Z} \to 0$ splits freely as $\mathbb{Z}^2$.
   - $|\mu| = 3q + 1$: $H_\bullet(Q_\bullet) \cong \mathbb{Z}[-(2q + 1)]$ and $H_\bullet(S_\bullet) = 0$ ($3q - 1 \equiv 2 \pmod 3$), giving $\mathbb{Z}$ in degree $2q + 1$.
   - $|\mu| = 3q + 2$: $H_\bullet(Q_\bullet) = 0$ and $H_\bullet(S_\bullet) \cong \mathbb{Z}[-(2q + 1)]$ ($3q \equiv 0 \pmod 3$), giving $\mathbb{Z}$ in degree $2q + 1$. $\blacksquare$

## Independent Verification

Run with Python 3.9+ standard library only (dual-mode byte-identical stdout, zero stderr):

```bash
python3 -B -S verify_hanlon_37901_cycles_granular.py
python3 -B -S -O verify_hanlon_37901_cycles_granular.py
```

The script checks $\partial^2 = 0$ and exact Betti ranks across `320` path complexes ($P_3, P_4$) and `416` cycle complexes ($C_3, C_4$ all $\{0, 1, 2, 3\}^n$ and $C_5, C_6$ core $\{1, 2\}^n$) and kills `20/20` physical mutations.

## References

1. Philip Hanlon, Alex Moon, and GaYee Park, *On the Homology of two-step nilpotent Lie algebras indexed by trees*, arXiv:2612.37901v1 [math.CO], submitted 22 December 2026, https://arxiv.org/abs/2612.37901v1.
2. Constantin Mihai-Valentin, *Granular trees and cycles* (manuscript and Lean 4 formalization), GitHub repository `mihai14feb/granular-trees-and-cycles`, 24 December 2026, https://github.com/mihai14feb/granular-trees-and-cycles.
3. Jiaqi Lyu, *Granularity of cycle graph Lie algebras*, Palomar Registry `PALOMAR-2026-12-25-000168`, 25 December 2026, https://palomar-registry.org/entry?id=PALOMAR-2026-12-25-000168&version=1.
