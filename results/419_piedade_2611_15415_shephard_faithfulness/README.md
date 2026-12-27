# Piedade–Scrimshaw–Tranchida (arXiv:2611.15415v1) Conjecture 6.6: Faithfulness of Mixed Rank-Two Shephard Representations

## Source Problem

C. A. Piedade, T. Scrimshaw, and P. Tranchida, *Coset Geometries and Tameness of Certain Classes of Shephard Groups*, [arXiv:2611.15415v1](https://arxiv.org/abs/2611.15415v1) (11 November 2026), §2.3 and §6, **Conjecture 6.6**:

- Consider a rank-two Shephard group with one infinite-order generator $A$, one finite-order generator $Y$ of order $p \ge 2$, and edge label $r \in \{2\} \cup \{2m : m \ge 2\} \cup \{\infty\}$ (an odd finite edge between distinct vertex labels does not occur in the definition).
- **Conjecture 6.6**: Is the Burau-type geometric representation constructed in [1, §6] faithful?

## Main Results

- **Theorem (Function-Field Faithfulness & Complex Specialization Trichotomy)**:
  1. **Formal / Function-Field Faithfulness (All Mixed Pairs)**: Over the function field of the mixed-order display (equivalently in the descended rational model over $K[t,t^{-1}]$), the geometric representation is faithful for **every** admissible pair $(p, r)$ (including $r=2$ and the unbraided edge $r=\infty$).
     - For $r \ne 2$, diagonal conjugation by $\operatorname{diag}(B, 1)$ eliminates the square root $H$ via $D = BC = t^2 - q + sa$, proves the exact braid scalar $X^m = -s^m I = (YA)^m$ ($r=2m$), and reduces linear faithfulness (when the central scalar $-s^m$ has infinite order) to projective faithfulness of $C_m * C_p$ (or $\mathbb{Z} * C_p$ for $r=\infty$).
     - Simultaneous conjugation to the companion pair $(P, Q)$ yields the nonvanishing leading trace coefficient $[u^L] \operatorname{tr} W = (-1)^L \prod_{d=1}^L F_{j_d} G_{k_d} \ne 0$ for every cyclically reduced mixed word $W$ (attributing the finite-cyclic trace-degree mechanism to Baumslag–Morgan–Shalen [2, Lemma 1]).
  2. **Disproof of Universal Non-Root-of-Unity Complex Faithfulness**:
     - For $r=2$ ($E_{1,p}=\varnothing$) and $(m,p)=(2,2)$ (i.e. $r=4, p=2$), **every** complex specialization $t \ne 0$ that is not a root of unity is faithful.
     - For **every other** admissible pair $(p,r)$, the specialization is faithful at every transcendental $t$ and in explicit uniform exterior/interior annuli $|t| > 4R(M+1)$ and $0 < |t| < [4R(M+1)]^{-1}$, yet **infinitely many algebraic non-roots of unity** yield unfaithful linear specializations (via the Fricke commutator trace $\kappa_n = -2\cos(\pi/n)$ forcing nonreal $z$ and $J^{2n}=I$).
     - **Explicit Small Linear Kernel Witness**: At $r=4, p=4$ and the golden ratio $t = (1+\sqrt{5})/2$, the commutator $J = [P, Q]$ has trace $-1$ and satisfies $J^3 = +I_2$ in $\mathrm{GL}_2$ itself, yielding an explicit cyclically reduced length-$12$ word $[x, y^{-1}]^3$ in the linear kernel.
  3. **Exact Enumerable Exception Set & Prior-Art Boundaries**: For every $r \ne 2$, non-root $t$ is faithful iff $it \notin E_{m,p}$ (the union of zero sets of explicit cyclotomic Laurent gcds $g_W$). Prior results of Elzenaar–Gong–Martin–Schillewaert [6] (exterior discrete faithful regions) and Morier-Genoud–Ovsienko–Veselov [5] (complete $(m,p)=(2,3),(3,2)$ overlap via $\mu=t^2$ for the reduced $B_3$ Burau representation) are explicitly separated and credited.

## Files and Verification

- `paper_piedade_2611_15415_shephard_faithfulness.md`: Complete, self-contained English proof incorporating all three minor revisions (`P2-1`..`P2-3`, with `0 P0 / 0 P1`) from the independent zero-code blind audit (explicit $E_{1,p}=\varnothing$ scope for $r=2$, Elzenaar–Gong–Martin–Schillewaert [6] comparison, and explicit $\mu=t^2$ overlap with Morier-Genoud–Ovsienko–Veselov [5] at $(2,3),(3,2)$).
- `verify_piedade_2611_15415_shephard_faithfulness.py`: Zero-float, stdlib-only Python 3.9 exact symbolic/cyclotomic verification script checking the matrix descent, braid scalar, companion intertwiner, leading trace coefficients, Fricke identity, exterior ping-pong bounds, and exact golden-ratio linear kernel relation in $\mathbb{Z}[\sqrt{2},\sqrt{5},i]$; passes both `python -B -S` and `python -B -S -O` with byte-identical stdout and `24/24` physical source mutants killed (and independently cross-verified by a clean-room audit script killing `33/33` physical mutants in both normal and `-O` modes).
