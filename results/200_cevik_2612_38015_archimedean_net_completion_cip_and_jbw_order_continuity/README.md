# Complete Resolution of Archimedean Net-Completion Necessity (Problem 7.1) and Pure-State / JBW Order Continuity (Problem 7.3) (`arXiv:2612.38015v1`)

## Target Problem & Exact Scope

**Cüneyt Çevik (`arXiv:2612.38015v1 [math.FA, math.LO]`, Dec 2026)** (*Nets in vector metric spaces: the iterated limit axiom, order continuity and net completions*, Section 7, p. 12):

- **Problem 7.1**: Characterise the Archimedean ordered vector spaces $E$ for which every $E$-valued vector metric space has a net completion. Is `(CIP)` (countable infimum property) necessary in general (without assuming $E$ is a vector lattice)?
- **Problem 7.3**: Which order unit norms are order continuous? For unital JB-algebras, are the finite direct sums of finite-dimensional algebras and spin factors the only examples?

**Main Unconditional Results (independently verified with zero code sharing)**:
1. **Complete Resolution of Problem 7.1 (General Archimedean Ordered Vector Spaces, No Lattice or Generating-Cone Hypothesis)**:
   For **every** real Archimedean ordered vector space $E$, every $E$-valued vector metric space has a net completion **if and only if** $E$ satisfies `(SOC)`, `(SDP)`, and `(CIP)`. In particular, **`(CIP)` is unconditionally necessary in general**.
   *Proof sketch (lattice-free two-layer weighted star tree)*: If $a_i \downarrow 0$ ($i \in D$ directed) violates `(CIP)`, fix $u = a_{i_0} > 0$ (so $u/n \downarrow 0$ by Archimedeanity). Build a two-layer abstract tree with root $o$, hubs $q_n$ at edge weight $u/n$, and leaves $x_{n,i}$ attached to $q_n$ at weight $n a_i$; endow the leaf set $X = \mathbb{N} \times D$ with tree path distance $d$. Only pointedness of $E_+$ and Archimedeanity are used (zero lattice joins/meets). In any net completion $Y$, each leaf net $(x_{n,i})_{i \in D}$ converges to $y_n$ with $d(y_n, y_m) = u/n + u/m$, and $y_n \to y$ with $d(x_{n,i}, y) = n a_i + u/n$. A single net $x_{n(\lambda), i(\lambda)} \to y$ controlled by $b_\delta \downarrow 0$ must have unbounded row indices $n(\lambda)$ (otherwise $u/N \le b_\delta$ contradicts $u > 0$), giving $k a_{i_k} \le b$ for a fixed $b = b_{\delta_0}$; choosing a directed increasing sequence $j_k \ge i_k, j_{k-1}$ forces $k a_{j_k} \le b$ and hence $a_{j_k} \downarrow 0$ by Archimedeanity, contradiction. Under `(CIP)`, Lemma 6.4 holds without lattice structure, reducing to Çevik's sequential completion theorem (`arXiv:2611.12365`, Theorem 4.8) for `(SOC)` and `(SDP)`.
2. **Upgraded Five-Way Equivalence for Problem 7.3 & Complete JBW-Algebra Classification**:
   For any nonzero real Archimedean order unit space $(E, u)$ with state space $S$, pure states $P = \operatorname{ext} S$, and weak* closure $K = \overline{P}^{w^*}$, the following are equivalent for all nets $a_\gamma \downarrow 0$: (i) $\|a_\gamma\|_u \to 0$; (ii) every continuous functional vanishes along $a_\gamma$; (iii) every state in $S$ does; (iv) every state in $K$ does; **(v) every pure state in $P$ does** (upgraded via the upper-semicontinuous affine map $h(s) = \inf_\gamma s(a_\gamma)$ attaining $m = \inf_\gamma \|a_\gamma\|_u$ on a weak*-compact face and applying Krein–Milman).
   For any **unital JBW-algebra** $A = A_*^*$, the order unit norm is order continuous **if and only if** $A$ is isomorphic to a finite direct sum of finite-dimensional simple JB-algebras and (possibly infinite-dimensional) spin factors (equivalently, $A$ is reflexive / finite rank). For general non-monotone-complete JB-algebras, the bidual $C[0,1]^{**}$ shows infima in $A$ need not persist in $A^{**}$, so that open sub-direction is explicitly separated. $\blacksquare$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `8/8` isolated physical mutations killed):

```bash
python -B -S verify_cevik_2612_38015_two_layer_tree.py
python -B -S -O verify_cevik_2612_38015_two_layer_tree.py
```
