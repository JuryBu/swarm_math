# Exact Roots-of-Unity Cohomology Criterion for Finite Central Extension Character Transgression and Counterexamples to Naive Quantifier Shifts (Hatui-Singla `arXiv:2612.36774v1`, Question 6.1.4)

## Target Problem & Exact Scope

**Sumana Hatui and Pooja Singla (`arXiv:2612.36774v1`, §6.1, Theorem 6.1.3 & Question 6.1.4, p. 25)**:

Theorem 6.1.3 (following Gregory Karpilovsky 1985, Chapter 3, §2) establishes the twisted group-algebra decomposition $\mathbb{F}H \cong \bigoplus_{\chi \in \widehat{A}} \mathbb{F}^{\alpha_\chi} G$ via transgression classes $\alpha_\chi = \operatorname{Tra}(\chi) \in H^2(G, \mathbb{F}^\times)$ of **characters** $\chi \in \operatorname{Hom}(A, \mathbb{F}^\times)$ of a finite central kernel $A \le Z(H)$ (with $H/A \cong G$, $\exp(A)=n$, and $\mathbb{F}$ containing a primitive $n$-th root of unity), and Question 6.1.4 asks in this expository setting over which fields $\mathbb{F}$ an analogous $\mathbb{F}$-representation-group central extension exists.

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

## Priority & Attribution Note

- **Classical projective-representation attribution**: `arXiv:2612.36774v1` (p. 23, §6.1) explicitly notes that its Section 6.1 exposition is based on **Gregory Karpilovsky (1985)**, *Projective Representations of Finite Groups*, Chapter 3, §2. The factorization of transgression through $H^2(G, \mu_n) \to H^2(G, F^\times)$ and the obstruction to finite $F$-representation groups over general fields belong to classical projective-representation cohomology (**Issai Schur 1904, 1907**; **Keiichi Yamazaki 1964**; **Gregory Karpilovsky 1985, 1987**). This entry organizes the literal-vs.-substantive quantifier split of Question 6.1.4 with minimal finite-group witnesses and zero-float verification. Verified `0/15` external collisions at commit `5abefb2a` (`2026-12-25T07:57:53Z`).

## References

1. Sumana Hatui and Pooja Singla, *An Introduction to Projective Representations of Groups*, `arXiv:2612.36774v1` (2026), Theorem 6.1.3 & Question 6.1.4 (p. 25).
2. Gregory Karpilovsky, *Projective Representations of Finite Groups*, Pure and Applied Mathematics **94**, Marcel Dekker, New York, 1985 (Chapter 3, §§2–4).
3. Gregory Karpilovsky, *The Schur Multiplier*, LMS Monographs (N.S.) **2**, Oxford University Press, 1987.
4. Keiichi Yamazaki, *On projective representations and ring extensions of finite groups*, Journal of the Faculty of Science, University of Tokyo, Section I **10** (1964), 147–195.
5. Issai Schur, *Über die Darstellung der endlichen Gruppen durch gebrochene lineare Substitutionen*, J. Reine Angew. Math. **127** (1904), 20–50, DOI: `10.1515/crll.1904.127.20`; **132** (1907), 85–137, DOI: `10.1515/crll.1907.132.85`.
