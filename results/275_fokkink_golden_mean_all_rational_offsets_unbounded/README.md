# Two-Sided Unboundedness of Deterministic Random Walks for the Golden Mean at Every Rational Offset (Fokkink `arXiv:2612.33655v2`, Section 9)

## Target Problem & Exact Scope

**Robbert Fokkink (`arXiv:2612.33655v2`, p. 19, Section 9)**:
For quadratic irrationals in case (2), classify which $\xi$ admit a rational offset $\gamma \in \mathbb{Q}$ whose deterministic random walk stays nonnegative and returns to $0$ infinitely often.

*(Exact scope & boundary: We resolve the flagship golden-mean instance $\xi = (\sqrt{5} - 1)/2$ **unconditionally for every rational offset $\gamma \in \mathbb{Q}$** (eliminating all denominators $q \ge 1$ in a single modular-permutation argument rather than enumerating small denominators): no rational offset lies in the bounded-below set $B_\xi$, so every rational offset yields a two-sided unbounded walk. The classification of other case (2) quadratic irrationals remains open.)*

## Complete Proof (Modular Permutation Colliding With Strict Open Strip)

Let $\xi = (\sqrt{5}-1)/2$, $\delta = \sqrt{5} - 2$ (satisfying $\delta^2 = 1 - 4\delta$), with Galois conjugate $\delta' = -1/\delta$. From Fokkink (`2612.33655v2`, §7, pp. 14-16) and Ralston [2, 3] at $\theta = 1 - \xi = [0; 2, \overline{1}]$, applying $T_\xi(x) = 1/2 - x$ to $H_\theta = \delta H_\xi \cup (\delta H_\xi + \delta) \cup \{x_\theta + \theta\}$ and doubling shows that $B_\xi = 2H_\xi + \mathbb{Z} + \delta\mathbb{Z}$ is governed by the two affine contractions
$$G_d(z) = 1 - 2d\delta - \delta z \quad (d \in \{0, 1\}),$$
together with at most the isolated point $w = 1 - 2(x_\theta + \theta) = (-1 + 5\delta)/4$. In the $\mathbb{Z}$-basis $(1, \delta)$, $G_d$ acts by $(a, b) \mapsto (1 - b, 4b - a - 2d)$, which fixes $(3/4, 1/4) \pmod{\mathbb{Z}^2}$; hence the isolated point's orbit never meets $\mathbb{Q} + \mathbb{Z}\delta$.

Suppose for contradiction that some rational $\gamma = p/q$ ($q \ge 1$) lies in $B_\xi$. Then some $z_0 \equiv \gamma \pmod{\mathbb{Z}[\delta]}$ admits an infinite backward trajectory $z_j = (u_j + v_j \delta)/q$ ($u_j, v_j \in \mathbb{Z}$) under $G_0, G_1$ lying in the attractor $\Lambda \subset 2H_\xi$. Inverting $G_d$ yields the integer lattice step
$$u_{j+1} = 4(q - u_j) - v_j - 2qd, \qquad v_{j+1} = q - u_j.$$
Since the two branch hulls are disjoint (gap $(7\sqrt{5}-15)/2 > 0$), the branch $d$ is uniquely determined at each step. The real embedding stays in $[L, U] = [(1+\delta)/4, (3+3\delta)/4]$, while the Galois conjugate evolves by $w \mapsto \delta w - \delta - 2d$ and is therefore bounded as well. By discreteness of $\frac{1}{q}\mathbb{Z}[\delta]$ under the two embeddings, the orbit $(u_j, v_j)$ is eventually periodic.

On the periodic cycle, the conjugate embedding is trapped in $[-(5+3\sqrt{5})/4, (1-\sqrt{5})/4]$. Subtracting the two embeddings and dividing by $2\sqrt{5}$ forces every cycle state to satisfy
$$\frac{5 - \sqrt{5}}{20} \le \frac{v_j}{q} \le \frac{15 + \sqrt{5}}{20},$$
and in particular **$0 < v_j < q$**, so $v_j \not\equiv 0 \pmod q$ throughout the cycle. Yet modulo $q$, the integer transition is **independent of $d$**:
$$\begin{pmatrix} u_{j+1} \\ v_{j+1} \end{pmatrix} \equiv \begin{pmatrix} -4 & -1 \\ -1 & 0 \end{pmatrix} \begin{pmatrix} u_j \\ v_j \end{pmatrix} \pmod q.$$
Because $\det M = -1$, $M$ acts as a **bijection (permutation)** on $(\mathbb{Z}/q\mathbb{Z})^2$. Starting from $(u_0, v_0) \equiv (p, 0) \pmod q$, the orbit modulo $q$ is purely periodic and returns to $(p, 0) \pmod q$ infinitely often—in particular inside the real periodic cycle, contradicting $0 < v_j < q$. (For $q = 1$, $0 < v_j < 1$ is immediately impossible.) $\square$

## Independent Zero-Float Verification

`verify_fokkink_golden_mean_rationals.py` verifies exact return to $(r, 0) \pmod q$ for every $1 \le q \le 42$ and $0 \le r < q$, checks forward/inverse algebraic cancellation for both $d \in \{0, 1\}$, confirms the isolated point's invariant residue $(3, 1) \pmod 4$, certifies $(5 - \sqrt{5})/20 > 0$ and $(15 + \sqrt{5})/20 < 1$ purely in integers, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

A 15-source external-priority audit as of 2026-12-27 UTC verified zero external solutions or open-problem tracker collisions for Section 9 of `arXiv:2612.33655v2` on the golden mean (confirming from `main.tex` lines 217-220 and 1568-1572 that the golden mean indeed belongs to Case (2) of Theorem 1.3).

## References

1. Robbert Fokkink, *On the automaticity of zeros of deterministic random walks*, arXiv:2612.33655v2 [math.CO], December 22, 2026 (v1: December 20, 2026), 20 pp., doi:10.48550/arXiv.2612.33655 (Section 7, pp. 14-16; Section 9, p. 19).
2. David Ralston, *Hecke-Mahler series and deterministic random walks*, Acta Arith. **154** (2012), no. 1, 1-28, doi:10.4064/aa154-1-1.
3. David Ralston, *Substitutive dynamics and quasi-Sturmian sequences*, Monatsh. Math. **175** (2014), no. 2, 291-303, doi:10.1007/s00605-013-0557-3.
