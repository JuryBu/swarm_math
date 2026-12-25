# Exact Roots-of-Unity Cohomology Criterion for Finite Central Extension Character Transgression and Counterexamples to Naive Quantifier Shifts (Hatui-Singla `arXiv:2612.36774v1`, Question 6.1.4)

## Target Problem & Exact Scope

**Sumana Hatui and Pooja Singla (`arXiv:2612.36774v1`, §6, Theorem 6.1.3 & Question 6.1.4, p. 25)**:

Theorem 6.1.3 decomposes representations via transgression classes indexed by **characters** $\chi \in \operatorname{Hom}(A, F^\times)$ of a finite central kernel $A \le Z(H)$ (with $H/A \cong G$), and Question 6.1.4 asks over which fields $F$ analogous lifts exist.

*(Exact scope & boundary: As literally stated without requiring distinct, nonzero, or exhaustive transgression classes, $A = 1, H = G$ (or $C_n \times G$ whenever $F$ contains a primitive $n$-th root of unity) makes the question trivially true. We give the exact necessary and sufficient cohomological criterion for the substantive projective-representation lifting problem—both for realizing a single class and for simultaneously realizing all classes in $H^2(G, F^\times)$—and record three minimal counterexamples separating non-abelian lifts, nonzero transgression, and full linearization.)*

## Main Theorem

Fix a finite group $G$, a field $F$, and a positive integer $n$ such that $F$ contains a primitive $n$-th root of unity; let $\mu_n \subset F^\times$ denote the group of all $n$-th roots of unity (with trivial $G$-action).

1. **Single-Class Criterion**: A cohomology class $c \in H^2(G, F^\times)$ arises as the transgression of some character $\chi : A \to F^\times$ of a finite central extension $1 \to A \to H \to G \to 1$ with $\exp(A) \mid n$ **if and only if**
   $$c \in \operatorname{im}\!\big(H^2(G, \mu_n) \to H^2(G, F^\times)\big).$$
2. **Simultaneous Linearization Criterion**: All classes in $H^2(G, F^\times)$ are realized simultaneously by characters of a single finite central extension $1 \to A \to H \to G \to 1$ with $\exp(A) \mid n$ **if and only if** the map $H^2(G, \mu_n) \to H^2(G, F^\times)$ is **surjective** (in which case $H^2(G, \mu_n)$ is finite, and taking the product of normalized $\mu_n$-valued cocycles realizes every class simultaneously via coordinate characters).
3. **Minimal Separating Counterexamples**:
   - *Abelian extension with nonzero transgression*: $1 \to C_2 \to C_4 \to C_2 \to 1$ over $F = \mathbb{Q}$ has abelian $H = C_4$, yet its nontrivial character yields the cocycle value $-1 \notin (\mathbb{Q}^\times)^2$, hence a **nonzero** class in $H^2(C_2, \mathbb{Q}^\times)$.
   - *Full linearization without nonzero classes*: For $G = V_4$, $F = \mathbb{F}_2$, $F^\times = 1$, so all classes are trivially linearized while no nonzero class exists.
   - *Infinite-image obstruction*: For $G = C_2$, $F = \mathbb{Q}$, $H^2(C_2, \mathbb{Q}^\times) \cong \mathbb{Q}^\times / (\mathbb{Q}^\times)^2$ is infinite, so no single finite central kernel $A$ can exhaust it.

## Independent Zero-Float Verification

`verify_hatui_singla_transgression.py` verifies the finite Heisenberg central extensions for $p \in \{2, 3\}$ (exact centers and non-commutativity), non-existence of primitive $3$rd roots of unity in $\mathbb{F}_5$, the exact $C_4 \to C_2$ carry cocycle parity witness, and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_hatui_singla_transgression.py
python -B -S -O verify_hatui_singla_transgression.py
```
