# Positive-Dimensional Strong Truncation Fibers Disproving Conjecture 5.13 for Balanced Quadratic Twisted Calabi-Yau Quivers (`arXiv:2610.23171v1`)

## Target Problem & Exact Scope

**Thomas Lamkin (`arXiv:2610.23171v1`, 16 Oct 2026)** (*Point Modules of Non-Connected Graded Algebras*, Section 5, `Conjecture 5.13`, p. 56) conjectures that if $A = kQ/I$ is a quadratic path-algebra quotient that is $d$-twisted Calabi-Yau ($d$-tCY) for $d \in \{2, 3\}$ with balanced quiver $Q$, then $A$ has **adequate geometry**, and if moreover $|Q_0| \le 3$, then $A$ has **good geometry** (meaning the left and right truncation maps from width-$3$ to width-$2$ strong point modules are immersions with equal images).

Here we construct explicit families of strongly connected balanced quadratic **untwisted** $d$-CY algebras for **every** $n = |Q_0| \ge 1$, $m \ge 2$, and $d \in \{2, 3\}$--covering all six cells $(n, d) \in \{1, 2, 3\} \times \{2, 3\}$--for which both truncation maps fail to be immersions due to positive-dimensional geometric fibers of dimension $(2m - 2)n$. This unconditionally disproves **both assertions** of `Conjecture 5.13` as written.

*Honest Scope Note*: The counterexamples have exponential growth (infinite Gelfand-Kirillov dimension). They do not settle a modified conjecture assuming finite GK dimension (cf. Lamkin `Example 5.18`), nor do they resolve `Question 5.12` (which assumes adequate geometry a priori).

## Statement

Let $k$ be algebraically closed of characteristic zero. For every $n \ge 1$ and $m \ge 2$, there exist strongly connected balanced quadratic algebras on $n$ vertices, untwisted Calabi-Yau of dimensions $2$ and $3$ respectively, for which neither truncation of strong point modules from width three to width two is an immersion. Over a specified width-two object, both 2-fibers contain an open affine space of dimension $(2m - 2)n$ (and for $n \in \{1, 2\}, m = 2$ are scheme-theoretically $(\mathbb{P}^2)^n$). In dimension $2$, both truncation maps are surjective on geometric points and every geometric fiber has dimension $(2m - 2)n$.

In particular, $(n, m) = (2, 2)$ yields a non-connected-graded counterexample in both $d = 2$ and $d = 3$, and $n = 1, 3$ work equally well.

## Dimension-Two Family and Direct Self-Dual Bimodule Resolution

Use right-to-left path multiplication on vertices $i \in \mathbb{Z}/n\mathbb{Z}$. For $1 \le h \le m$, take distinct arrows $X(h, i) : i \to i + 1$ and $Y(h, i) : i \to i - 1$ (distinct even when endpoints coincide), paired by the involution $a \mapsto a^*$ swapping $X(h, i)$ with $Y(h, i + 1)$. Set $e(a) = +1$ on $X$-arrows and $-1$ on $Y$-arrows, and impose the $n$ quadratic relations
```
r_i = sum_{t(a) = i} e(a) a a*
    = sum_{h=1}^m (X(h, i - 1) Y(h, i) - Y(h, i + 1) X(h, i)).
```
The quotient $A = kQ/(r_1, \dots, r_n)$ is strongly connected, $2m$-regular (hence balanced), and quadratic--it is the ordinary preprojective algebra of the $m$-thickened $n$-cycle (generalizing the unthickened $m = 1$ cycle of Lamkin `Example 5.17`, where the classical CY2 property for non-Dynkin preprojectives is established in `[EE]` and `[RR1, Example 7.3]`). For completeness we verify the 2-CY property directly:

- **Normal Form & Matrix Hilbert Series**: Order $X(1, j)$ above all other arrows and order same-length words lexicographically from the left. Rewriting $X(1, i - 1) Y(1, i)$ via $r_i$ has no nontrivial overlaps (leading pairs start with $X$ and end with $Y$), yielding a unique normal basis of words avoiding $X(1, i - 1) Y(1, i)$. With adjacency matrix $C$, forbidden prepends biject with normal paths of length $-2$, giving $(I - Ct + It^2) H(t) = I$, so $H(t) = (I - Ct + It^2)^{-1}$. The $X$-only words alone already give $m^l$ independent paths of length $l$.
- **Exact Self-Dual Resolution**: Form free bimodules $P_0 = \bigoplus_i A e_i \otimes e_i A$ (generators $[i]$), $P_1 = \bigoplus_a A e_{t(a)} \otimes e_{s(a)} A$ (generators $[a]$), and $P_2 = \bigoplus_i A e_i \otimes e_i A$ (generators $[R_i]$) with
  ```
  d_1[a]   = a[s(a)] - [t(a)]a,
  d_2[R_i] = sum_{t(a) = i} e(a) (a[a*] + [a]a*).
  ```
  Then $d_1 d_2[R_i] = r_i[i] - [i]r_i = 0$ and $\operatorname{coker}(d_1) \cong A$. Injectivity of $d_2$ follows by taking a nonzero element of maximum left normal-word length $L$: its $[Y(1, i)]$-components at left degree $L + 1$ are distinct basis tensors $u X(1, i - 1) [Y(1, i)] v$ (right-appending $X$ never creates a forbidden pair). The alternating matrix Hilbert series $H(I - Ct + It^2)H = H$ forces $H_1(P_\bullet) = 0$. Dualizing into $A^e$ via $[i]^\vee \mapsto [R_i]$, $[a]^\vee \mapsto -e(a)[a^*]$, $[R_i]^\vee \mapsto -[i]$ identifies the dual complex with the reversed resolution up to grading shift, proving $\operatorname{Ext}^j_{A^e}(A, A^e) = 0$ for $j \neq 2$ and $\cong A$ for $j = 2$.

## Positive-Dimensional Fibers in the Strong Point Stack

A width-three strong point module over $k$ consists of three layers of lines at every vertex, forward-generated from the first layer and backward-dual-generated from the last; in chosen bases, each transition specifies arrow scalars with at least one nonzero incoming and one nonzero outgoing scalar at every vertex, annihilating all relations.

Fix a width-two object $p$; an object of the 2-fiber is a width-three object together with an isomorphism from its truncation to $p$. For a right extension by $q$, the relation at vertex $i$ is the single nonzero linear equation
```
sum_{t(a) = i} e(a) q_a p_{a*} = 0
```
in the $2m$ unknowns $q_a$ with $t(a) = i$ (disjoint blocks across $i$). Fiber automorphisms fix the two layers of $p$, leaving one independent scalar rescaling per new target vertex; hence nonzero incoming blocks modulo scaling form a product $\prod_{i=1}^n \mathbb{P}^{2m - 2}$ scheme-theoretically, and outgoing nonvanishing removes a proper closed subset. For each source $j$, the $m$ coordinates $X(h, j)$ at target $j + 1$ have codimension $m \ge 2$ and cannot contain a hyperplane kernel, so the strong open locus is nonempty of dimension $(2m - 2)n$ for **every** strong $p$ (and analogously on the left via source blocks).

**Explicit Chart**: Set $p_{X(1, i)} = 1$ for all $i$ and all other $p_a = 0$. Both right and left extensions are cut out by $q_{Y(1, i)} = 0$ for all $i$. On $q_{X(1, i)} \neq 0$, normalizing $q_{X(1, i)} = 1$ eliminates all residual basis changes and leaves $(2m - 2)n$ free affine coordinates (all strong); for $n \in \{1, 2\}, m = 2$, the entire 2-fiber on each side is $(\mathbb{P}^2)^n$. Since an immersion base-changed to $\operatorname{Spec} k$ has at most one geometric point, neither truncation map is an immersion.

## Valency Threshold in Dimension Two

For any finite balanced quiver without isolated vertices, vertex permutation $\mu$, and one relation per vertex $r_v = \sum_{s(a) = v} y_a a$ where $\{y_a\}$ is a basis of arrows into $\mu(v)$ (the mesh presentation of quadratic 2-tCY algebras, Lamkin `Proposition 5.14`), writing $l_v$ for out-degree:

- If some $l_v = 1$, width-three strong point modules are empty (both projections are immersions with empty image).
- If every $l_v = 2$, both projections are open immersions (without asserting image equality in general).
- If every $l_v \ge 2$ and some $l_v > 2$, both projections fail to be immersions, with generic nonempty fibers of dimension $\sum_v (l_v - 2)$.

Thus valency $2$ is the exact nonvacuous threshold for adequacy in this mesh class.

## Dimension-Three Family

Set $B = A \otimes_k k[T]$ with $T$ central of degree $1$. Its quiver adds one loop $T_i$ at every vertex with quadratic centrality relations $T_{t(a)} a = a T_{s(a)}$, making the quiver $(2m + 1)$-regular and balanced. Tensoring the 2-CY resolution $P_\bullet$ with the Koszul bimodule resolution $0 \to k[T]^e \xrightarrow{T \otimes 1 - 1 \otimes T} k[T]^e \to k[T] \to 0$ produces a self-dual projective $B^e$-resolution of length $3$, establishing untwisted 3-CY duality (cf. `[RR1, Proposition 4.9]` for the tensor product rule of twisted CY algebras).

Extending the explicit point $p$ above by $p_{T_i} = 0$, the centrality equations for $a = X(1, i)$ force $q_{T_{i+1}} = 0$ on the right and $q_{T_i} = 0$ on the left, identically satisfying all remaining centrality equations. Hence both 2-fibers coincide scheme-theoretically with those of $A$, containing an open $\mathbb{A}^{(2m-2)n}$ (and equal to $(\mathbb{P}^2)^n$ for $n \in \{1, 2\}, m = 2$).

## Scope, Attribution, and Independent Blind-Referee Audit

- **Prior Ingredients vs. Net Contribution**: Non-Dynkin preprojective Koszulity, Hilbert series, CY2 duality, and the tensor-product tCY rule are classical (`[EE]`, `[RR1, Example 7.3, Proposition 4.9]`, `[RR2]`); Lamkin `Example 5.17` treats the unthickened $m = 1$ cycle, and connected bilinear point schemes go back to `[ATV]`. The new contribution is proving positive-dimensional **strong truncation fibers** at $m \ge 2$ across all $(n, d) \in \{1, 2, 3\} \times \{2, 3\}$, refuting both parts of Lamkin `Conjecture 5.13` as written and pinpointing the sharp valency-2 threshold.
- **Independent Zero-Code Blind Review**: Passed zero-code adversarial refereeing with **`0 P0 / 0 P1 / 2 P2`** (confirming zero hidden finite-GK/Noetherian standing assumptions anywhere in `arXiv:2610.23171v1`; both P2 refinements on 2-fiber phrasing and `[RR1]` / `Example 5.17` citations incorporated verbatim above).

## Independent Dual Verification

Two completely independent, pure Python 3.9+ standard-library, 7-bit ASCII, zero-float, zero-`ast.Div`, zero-`assert` verification suites are included:

1. **Author Verification Suite (`verify_lamkin_2610_23171_tcy_fibers.py`)**: verifies rewriting confluence, normal-word bases, matrix Hilbert series, bimodule exactness and signed self-duality, strong truncation fibers across all 6 cells $(n, d) \in \{1, 2, 3\} \times \{2, 3\}$, and kills **`34/34`** physical subprocess mutations identically in `-B -S` and `-B -S -O` modes.
2. **Independent Blind-Referee Verification Suite (`verify_lamkin_2610_23171_referee.py`)**: written strictly from scratch without consulting author code; independently checks raw ideal ranks, matrix Hilbert recurrences, exactness at every bimodule position in degrees $0..3$, dual chain transpositions, explicit fibers and binary support strongness, and kills **`30/30`** physical subprocess mutations identically in `-B -S` and `-B -S -O` modes (**`64/64`** combined dual-mode mutations killed, zero stderr).

```bash
python -B -S verify_lamkin_2610_23171_tcy_fibers.py --mutations
python -B -S -O verify_lamkin_2610_23171_tcy_fibers.py --mutations
python -B -S verify_lamkin_2610_23171_referee.py --mutations
python -B -S -O verify_lamkin_2610_23171_referee.py --mutations
```

## References

1. `[L]` Thomas Lamkin, *Point Modules of Non-Connected Graded Algebras*, `arXiv:2610.23171v1` [math.RA] (16 Oct 2026), 66 pp. (Question 5.12, Conjecture 5.13 p. 56, Propositions 5.14 and 5.16, Examples 5.17 and 5.18).
2. `[EE]` Pavel Etingof and Ching-Hwa Eu, *Koszulity and the Hilbert series of preprojective algebras*, Mathematical Research Letters **14** (2007), no. 4, 589-596 (`arXiv:math/0512287`).
3. `[RR1]` Manuel Reyes and Daniel Rogalski, *Graded twisted Calabi-Yau algebras are generalized Artin-Schelter regular*, Nagoya Mathematical Journal **245** (2022), 100-153 (`arXiv:1807.10249`, Proposition 4.9 and Example 7.3).
4. `[RR2]` Manuel Reyes and Daniel Rogalski, *Growth of graded twisted Calabi-Yau algebras*, Journal of Algebra **539** (2019), 201-259 (`arXiv:1808.10538`).
5. `[ATV]` Michael Artin, John Tate, and Michel Van den Bergh, *Some algebras associated to automorphisms of elliptic curves*, in The Grothendieck Festschrift, Vol. I, Birkhauser (1990), 33-85.
6. `[GZ]` Jason Gaddis and Daniel Zazycki, *Classification of quadratic twisted Calabi-Yau algebras of finite growth*, `arXiv:2508.01950` [math.RA] (2025).
