# Hull–Minasyan–Osin Question 3.10: Faithful Highly Topologically Transitive Non-$\mu$-Mixing Actions of Acylindrically Hyperbolic Groups

## Problem Statement

Michael Hull, Ashot Minasyan, and Denis Osin (*Ergodic Theory and Dynamical Systems* **46**(10) (2026), 2505–2541, DOI `10.1017/etds.2026.10310`, `arXiv:2407.16069v3`, Question 3.10) asked whether there exists a finitely generated acylindrically hyperbolic group $G$, a symmetric generating probability measure $\mu$ on $G$, and a faithful, highly topologically transitive action of $G$ on a compact Polish space $X$ that is not topologically $\mu$-mixing.

## Main Results

- **Explicit quantitative $F_2$ subshift with vanishing random return probability (`manuscript.md`, Section 1)**: For $G = F(a,b)$ with the uniform simple random walk $\mu$ on $\{a, a^{-1}, b, b^{-1}\}$ and height homomorphism $h: G \to \mathbb{Z}$ ($h(a)=1$, $h(b)=0$), let $P = \bigcup_{j \ge 1} \{4^j, \dots, 4^j+j\}$ (adapting the zero-density thick spacing mechanism of Banks–Nguyen–Oprocha–Stanley–Trotta) and $D = \{0\} \cup P \cup (-P)$. The compact Polish subshift $X = \{A \subseteq G : h(s)-h(t) \in D\ \forall s,t \in A\}$ carries a faithful left $G$-action (distinguishing group elements even at equal height), is topologically transitive in every finite Cartesian power via simultaneous thick-window gluing $g = a^{4^j+2R}$, and satisfies $N(U,U) = h^{-1}(D)$ for the clopen cylinder $U = \{A \in X : 1_G \in A\}$. Its $n$-step return probability obeys the full-sequence vanishing bound
  $$\mu^{*n}(N(U,U)) \le \frac{1 + L(L+3)}{\sqrt{n+1}} = O\!\left(\frac{(1+\log n)^2}{\sqrt{n}}\right) \longrightarrow 0 \qquad (L = \lfloor \log_4 n \rfloor).$$
- **Independent product-repair route (`manuscript.md`, Section 2)**: For any infinite countable group $H$ and any nonempty highly topologically transitive $H$-space $Y$, the diagonal action on $Y \times \{0,1\}^H$ remains faithful and highly topologically transitive while preserving all fiber return sets $N(U \times \Sigma, V \times \Sigma) = N(U,V)$. Applying this directly to $H = F_2 * S_{18}$ from Hull–Minasyan–Osin Proposition 3.4 repairs nonfaithfulness without passing to the non-acylindrically-hyperbolic quotient of Proposition 3.9.

## Files

- `manuscript.md` — Complete self-contained mathematical proof covering both the quantitative $F_2$ construction and the product faithfulness repair (revised to address all referee remarks).
- `verify_acyl_mixing.py` — Primary offline pure-standard-library exact verifier checking reduced free-group walk projections across $n=0..6$ (1,636 walk states), all 225 paired window gluing patterns, exact height convolutions through $n=128$, and sparse counting bounds through $4,209$, with `--mutate` physical single-line mutation self-test (`27/27` kills).
- `independent_verify_acyl_mixing.py` — Independent zero-shared-code verifier using integer-coded stack-reduced free-group words and exact `Fraction` dynamic-programming walk convolutions: verifies exact walk projection distributions, faithfulness on the full radius-3 ball of $F_2$ (53 elements), multi-pair simultaneous gluing with overlapping and repeated open pairs, exact return-probability decay milestones through $n=256$, and finite-window verification of the full-shift product repair route ($Y \times \{0,1\}^H$), with `--mutate` physical single-line mutation self-test (`22/22` kills).

## Reproducibility

```sh
python -B -S verify_acyl_mixing.py
python -B -S -O verify_acyl_mixing.py
python -B -S verify_acyl_mixing.py --mutate
python -B -S -O verify_acyl_mixing.py --mutate
python -B -S independent_verify_acyl_mixing.py
python -B -S -O independent_verify_acyl_mixing.py
python -B -S independent_verify_acyl_mixing.py --mutate
python -B -S -O independent_verify_acyl_mixing.py --mutate
```
