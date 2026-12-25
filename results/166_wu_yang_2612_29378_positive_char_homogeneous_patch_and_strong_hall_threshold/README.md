# Positive-Characteristic Homogeneous Patch, Sharp Strong-Hall Threshold, and Repeated-Column Permanent Separation for Wu-Yang (`arXiv:2612.29378v1`)

## Target Problem & Exact Scope

In **Wu and Yang** (`arXiv:2612.29378v1`, `main.tex` lines 79-109, 145-1060), an exterior-algebraic twisted-differential framework proves existence of bounded-exponent nonzero coefficients in products of linear forms $P = \prod L_i^{p_i}$ under the strong Hall condition over characteristic-zero fields. We perform a line-by-line positive-characteristic audit and establish the exact positive-characteristic theorem and its sharp failure boundaries:

1. **Counterexample to Lemma 3.3 Existence in Characteristic $p > 0$ & Formal Homogeneous Patch**: In `main.tex` lines 592-648, deducing scale invariance from vanishing Euler derivative fails in characteristic $p > 0$: for $n \ge 2$ and a nonzero closed horizontal degree-$0$ $(n-1)$-form $\omega$, $\psi = x_1^p \omega$ satisfies $d\psi = \iota\psi = 0$ yet admits no representative $\eta \in V(\lambda)$ modulo $w_\lambda$ (introducing an indeterminate $t$ and applying $x \mapsto tx, dx \mapsto t\,dx$ scales $\psi$ by $t^p$ while fixing $\eta$ and $w_\lambda$, forcing $\omega$ into the image of $w_\lambda \wedge -$ and contradicting the characteristic-free uniqueness test in lines 693-701). Replacing Euler-derivative vanishing by **formal total-degree-$0$ invariance under $x \mapsto tx, dx \mapsto t\,dx$** (taking the intersection $K(z, y) \cap K(x_1, y) = K(y)$ without differentiation) restores Lemma 3.3 existence cleanly in every characteristic.
2. **Strong-Hall Positive-Characteristic Theorem ($m_F \le p$, Including Finite Fields)**: Suppose there exists a single injective matching of the $p_i + 1$ row copies into column capacities such that for every nonempty proper flat $F$ of the labeled linear matroid, the crossing count $m_F = \#\{(h, b) : h \in F, b \notin F\}$ satisfies $m_F \le p$. Then ordering the $m_F$ pairs first produces shifts $\lambda_F + 1, \dots, \lambda_F + (m_F - 1)$, all nonzero modulo $p$, eliminating poles at $\lambda = 0$ simultaneously across all flats; embedding any finite field into its algebraic closure preserves matroid ranks, flats, and matching supports, yielding a nonzero bounded-exponent coefficient $\alpha \le c$ in $P$ over **every** field of characteristic $p$ (in particular whenever $\sum (p_i + 1) \le p$).
3. **Sharpness, Non-Necessity, and Coefficient-vs.-Permanent Separation**:
   - **Uniform sharpness**: The single-row instance $L = \sum_{j=1}^{p+1} x_j$, $p_1 = p$, $c = (1, \dots, 1)$ satisfies strong Hall with $m_F = p + 1$, yet $L^p = \sum x_j^p$ has no coefficient with $\alpha \le c$.
   - **Not instance-wise necessary**: $L = x_1 + x_2$, $p_1 = p$, $c = (p, 1)$ has $m_F = p + 1$ on the flat $\{L\}$ yet retains the valid coefficient $[x_1^p] L^p = 1$.
   - **Coefficient vs. repeated-column permanent separation**: The identity linking coefficients and repeated-column permanents carries the factor $\prod \alpha_j!$. For $L = x_1$, $p_1 = p$, $c_1 = p + 1$, the bounded coefficient is $1$ while the duplicated $p \times p$ all-ones matrix has permanent $p! \equiv 0 \pmod p$. Thus nonvanishing of the bounded-exponent coefficient holds unconditionally under $m_F \le p$, whereas nonvanishing of the repeated-column permanent additionally requires every used column multiplicity $\alpha_j < p$.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact characteristic-$p$ checks over $p \in \{2, 3, 5, 7\}$ for crossing counts, shift residues, Frobenius expansions, capacity exceptions, and factorial permanent obstructions; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 5/5 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_wu_yang_2612_29378_poschar.py
python -B -S -O verify_wu_yang_2612_29378_poschar.py
```
