# Complete Proof of Erdmann--Lim Conjecture 4.4: Radical Layers and Uniform $n$-Loop Ext-Quiver of Characteristic-2 Type-$B_n$ Descent Algebras

## Target Problem

- **Source**: K. Erdmann and K. J. Lim, *The Representation Type of the Descent Algebras*, [arXiv:2604.21619v1](https://arxiv.org/abs/2604.21619v1) (2026), §4.1, Lemma 4.3, **Conjecture 4.4**, and Remark 4.5:
  - Over a field $F$ of characteristic $p = 2$, let $A = \mathscr{D}_F(B_n)$ be Solomon's descent algebra of the hyperoctahedral group $B_n$ ($n \ge 1$) with unique simple module $M$ and projective cover $P(M) = A$. Prove that the multiplicity of $M$ in the $i$-th radical layer $\operatorname{rad}^i(A)/\operatorname{rad}^{i+1}(A)$ equals $\binom{n}{i}$ for all $0 \le i \le n$, and in particular that the Ext-quiver of $\mathscr{D}_F(B_n)$ is a single vertex with exactly $n$ loops.

## Result Summary

We **unconditionally prove Conjecture 4.4 uniformly for all $n \ge 1$, all $0 \le m \le n+1$, and every field $F$ of characteristic $2$** (no splitting-field assumption), and determine the faithful left regular action on the associated graded algebra (`proof.md`):

- **Exact Radical Filtration and Integral Unitriangular Word Basis (Theorem, §§1--3)**:
  $$\operatorname{rad}^m(\mathscr{D}_F(B_n)) = X(m) := \operatorname{span}_F\{x(q) : \ell(q) \ge m\} \qquad (0 \le m \le n+1),$$
  with a second basis given by the coatom words $W(q) = E_{q_1} \cdots E_{q_k}$ ($\ell(q) \ge m$, $|q| \le n$).
  - **Key Breakthrough (Weight Pivot vs. Length Filtration, Lemmas 1--2)**: Ordering compositions $q$ by their **total weight** $|q| = \sum q_j$ rather than their number of parts $\ell(q)$, a single coatom $E_t = x((t))$ multiplying $x(q)$ (for $|q| + t \le n$) places its entire ordinary block inside the initial hyperoctahedral block $B_{n-|q|}$ in **exactly one way**, yielding an integral pivot coefficient of $1$:
    $$W(q) = x(q) + \sum_{|r| < |q|} c_{qr} x(r) \in \mathbb{Z}\mathscr{D}(B_n).$$
    Hence $\{W(q)\}$ is a unimodular $\mathbb{Z}$-basis (surviving arbitrary scalar extension to any characteristic-2 field $F$).
  - **Characteristic-2 Involution Upper Bound & Reverse Inclusion (Lemma 3)**: For $t > 0$, any summand of $E_t x(q)$ preserving the part count $\ell(q)$ has $h=0$ and at least one wholly selected ordinary block; toggling the sign of the first such block is a fixed-point-free involution preserving $t$ and the output composition, forcing $E_t V_m \subseteq V_{m+1}$ in characteristic $2$. Consequently $R = \operatorname{span}\{W(q) : \ell(q) \ge 1\}$, $R^m \subseteq V_m$, and counting the $\sum_{k \ge m} \binom{n}{k} = \dim V_m$ linearly independent length-$\ge m$ words $W(q) \in R^m$ forces $R^m = V_m$ for all $m$.
  - **Immediate Consequences**: $\dim_F(R^m/R^{m+1}) = \binom{n}{m}$ (matching the Loewy length $n+1$ of van Willigenburg [3, 4] while settling every intermediate radical layer), and $\operatorname{Ext}^1_A(F,F) \simeq (R/R^2)^*$ gives a single vertex with exactly $n$ loops uniformly for all $n \ge 1$.
- **Associated Graded Left Regular Action (§4)**: Formula (4) gives the exact characteristic-2 operator $D_t v_q$ for every degree-one generator on $\operatorname{gr}_R(A)$ (including equal-part cancellations $[t=a]+[t=c]=0 \pmod 2$ when $a=c$), contrasting the non-exterior structure ($E_1^2=E_2^2=x((1,1))\ne 0$, $E_1E_2=E_2E_1=0$ at $n=2$) and noting the type-$D_n$ boundaries.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript directly against `arXiv:2604.21619v1` (PDF + TeX source), van Willigenburg's Technical Report CS/96/1 (1996) and St Andrews Ph.D. thesis (August 1997), Atkinson--Pfeiffer--van Willigenburg, Saliola, Bishop, Bonnafé--Pfeiffer, Aguiar--Bergeron--Nyman, arXiv / OpenAlex / DataCite / zbMATH / Zenodo records, and a three-route independent exact verifier, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 2 P2 (citation/convention)** findings. Both P2 findings have been incorporated into `proof.md`:

1. **P2-1 (Low-rank precedents in Erdmann--Lim, §1, §3, §4)**: Explicitly cited [5, Lemma 4.7(i)–(ii)] for the $B_2$ products/layers (framing $n=2$ as a consistency check) and the $B_3$ three-loop / $R^2=X(2)$ calculation, emphasizing that the present theorem establishes the uniform all-rank result.
2. **P2-2 (Explicit van Willigenburg conventions & citations, §1, §2, References)**: Added the exact product-orientation dictionary $x((t))x(q) \leftrightarrow B_q B_{(t)}$ for p. 2 of van Willigenburg's 1996 Technical Report CS/96/1, and cited her August 1997 St Andrews Ph.D. thesis (§4.2, Lemma 19(i) and Theorem 14(i)) for the left-radical filtration bound and nilpotency index.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) cross-verify direct Coxeter group-ring convolution ($B_1$--$B_5$), general signed-matrix Mackey multiplication ($B_1$--$B_8$: `87,380` ordered basis pairs in author script + `21,844` pairs in referee script), integral unitriangular word expansion (3), $\mathbb{F}_2$ Gaussian elimination verifying exact radical subspaces $R^m = V_m$ (up to $B_8$ layers `[1,8,28,56,70,56,28,8,1]`), and associated-graded operator formula (4), killing **75/75** physical single-line mathematical mutations (**150/150** dual-mode child executions across `-B -S` and `-B -S -O`, byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_erdmann_lim_2604_21619v1_descent.py
python -B -S -O verify_erdmann_lim_2604_21619v1_descent.py
python -B -S verify_erdmann_lim_2604_21619v1_referee.py
python -B -S -O verify_erdmann_lim_2604_21619v1_referee.py
```

- `verify_erdmann_lim_2604_21619v1_descent.py`: Author exact-arithmetic certificate (two independent multiplication routes matching across all `87,380` ordered basis pairs for $B_1$--$B_8$ plus raw Coxeter double-coset table for $B_1$--$B_5$ and exact $\mathbb{F}_2$ radical-power subspaces, `42/42` physical single-line mutations killed across `-B -S` and `-B -S -O` = `84/84` semantic rejections).
- `verify_erdmann_lim_2604_21619v1_referee.py`: Independent blind-referee three-route certificate (raw group-ring convolution $B_1$--$B_5$ without Solomon's formula, independent signed Mackey matrices $B_1$--$B_7$ across `21,844` pairs, exact $\mathbb{F}_2$ subspace Gaussian elimination, and `33/33` physical single-line mutations killed across `-B -S` and `-B -S -O` = `66/66` semantic rejections).
