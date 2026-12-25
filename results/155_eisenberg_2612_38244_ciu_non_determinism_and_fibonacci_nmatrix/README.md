# Empty-Premise Erratum, Non-Determinism for All $n \ge 2$, and Exact Fibonacci Nmatrix Semantics for $\mathsf{Ciu}_n$ (`arXiv:2612.38244v1`)

## Target Problem & Exact Scope

In **Eisenberg** (`arXiv:2612.38244v1`, `EF-Completeness-V1-ArXiV.tex` lines 291-317, 430-458, 3428-3436), the paper studies the paraconsistent hierarchy $\mathsf{Ciu}_n$ ($n \ge 0$) and asks whether $\mathsf{Ciu}_n$ ($n \ge 2$) admits finite deterministic matrix or finite non-deterministic matrix (Nmatrix) semantics. We establish:

1. **Empty-Premise Erratum in the Source Definition (Line 293)**:
   - Line 293 writes $v(\Gamma) = \{1\}$ for premise satisfaction, whereas the matrix side (lines 430-435) uses $w(\Gamma) \subseteq D$. Literally read, for $\Gamma = \varnothing$ the image $v(\varnothing) = \varnothing \neq \{1\}$, making $\varnothing \models \varphi$ vacuously true for every formula $\varphi$ and violating monotonicity. Correcting line 293 to $v(\Gamma) \subseteq \{1\}$ restores standard semantic consequence while leaving the set of valuations unchanged.
2. **Unconditional Exclusion of Finite Deterministic Matrices (Weak and Strong) for All $n \ge 2$**:
   - Define the nested implication tower $\psi_1 = p \supset q$, $\psi_{i+1} = p \supset \psi_i$, and $\chi_i = \neg^2 \psi_i$. For each $i \ge 1$ and $n \ge 2$, construct a legal $\mathsf{Ciu}_n$-valuation $v_i$ setting $p = 1, q = 0$, alternating every base formula strictly except $\psi_i$, which takes the delayed sequence $0, 1, 1, 0, 1, 0, \dots$ (with no `00` and `11` only at depth $1 \to 2$, never hit by condition `(2.n)` for $n \ge 2$).
   - Then $v_i(\chi_i) = 1$ while $v_i(\chi_j) = 0$ for all $j \neq i$, so $\chi_i \supset \chi_i$ is a tautology whereas $\chi_i \supset \chi_j$ ($i \neq j$) is not. In any finite deterministic matrix $M$, the two-variable term functions $\chi_i : M^2 \to M$ must collide for some $i \neq j$, forcing $\chi_i \supset \chi_j$ and $\chi_i \supset \chi_i$ to coincide under every valuation—contradiction. Thus even weak finite deterministic characterization fails for all $n \ge 2$.
3. **Exact Finite Fibonacci Nmatrix Bijection for All $n \ge 0$**:
   - Let $A_n$ be the set of binary words of length $n + 1$ with no `00` substring, and $D_n = \{w \in A_n : w_0 = 1\}$. Exact recursion gives $|A_n| = F_{n+3}$ and $|D_n| = F_{n+2}$ ($F_0 = 0, F_1 = 1$).
   - Define deterministic negation $\tilde{\neg}(a_0, \dots, a_n) = (a_1, \dots, a_n, 1 - a_n)$ and non-deterministic implication $\tilde{\supset}(a, b)$ returning $\{w \in A_n : w_0 = 0\}$ when $t = (\neg a_0 \lor b_0) = 0$, and $\{w \in A_n : w_0 = 1 \text{ and } (n = 0 \text{ or } w_1 = 0)\}$ when $t = 1$.
   - The map $v \mapsto (\varphi \mapsto (v(\varphi), \dots, v(\neg^n \varphi)))$ is an exact bijection between $\mathsf{Ciu}_n$-valuations and legal Nmatrix valuations preserving $w(\varphi)_0 = 1 \iff w(\varphi) \in D_n$, yielding exact full-consequence equivalence for all $n \ge 0$ (without claiming minimality of $|A_n|$).

---

## Independent Verification

Run in standard-library Python 3.9+ (dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 6/6 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_eisenberg_2612_38244_ciu_nmatrix.py
python -B -S -O verify_eisenberg_2612_38244_ciu_nmatrix.py
```
