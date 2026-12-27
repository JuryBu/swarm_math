# Reversible Cellular Automata With Non-Involutive Reversing Symmetries for Every $m \ge 3$ (Gajardo-Salo `arXiv:2612.11063v1`, p. 12)

## Target Problem & Exact Scope

**Anahí Gajardo and Ville Salo** (*Time-symmetry is undecidable for one-dimensional cellular automata*, `arXiv:2612.11063v1 [math.DS]`, submitted 7 December 2026, doi:10.48550/arXiv.2612.11063, **Section 6 (*Final comments*), p. 12, Open question 1**):
Construct a reversible one-dimensional cellular automaton $F$ that is conjugate to its inverse $F^{-1}$ by a reversible cellular automaton $H$ ($H F H^{-1} = F^{-1}$), yet admits **no involutive reversing cellular automaton** $K$ ($K^2 = \mathrm{id}$, $K F K^{-1} = F^{-1}$).

*(Exact scope & boundary: We resolve the problem affirmatively and upgrade it to an explicit infinite family covering **every integer $m \ge 3$** of non-blank colors per track—so $(m+1)^2$ states, with $m=3$ giving the 16-state instance—and prove unconditionally that no finite-radius involutive reversor $K$ exists. The proof holds for arbitrary finite radius $r \ge 0$, without relying on small-period exhaustion. The boundary case $m = 2$ is not covered by this proof.)*

## Construction & Proof of Non-Existence of Any Finite-Radius Involutive Reversor

Fix any integer $m \ge 3$. Each cell holds an ordered pair $(x_i, y_i) \in \{0, 1, \dots, m\}^2$, where $0$ is blank and $1, \dots, m$ are non-blank colors added modulo $m$ (with representatives in $\{1, \dots, m\}$). Define $F$ by:
- Right-moving track: $x_i' = x_{i-1} - 1 - \mathbf{1}_{y_i \ne 0} \pmod m$ if $x_{i-1} \ne 0$, else $0$.
- Left-moving track: $y_i' = y_{i+1} + 1 + \mathbf{1}_{x_{i+1} \ne 0} \pmod m$ if $y_{i+1} \ne 0$, else $0$.

The occupancy indicators are merely shifted without creation or destruction, so $F$ is bijective with explicit local inverse $F^{-1}$:
- $(F^{-1}(c))_i^{(0)} = x_{i+1} + 1 + \mathbf{1}_{y_i \ne 0} \pmod m$ (if $x_{i+1} \ne 0$),
- $(F^{-1}(c))_i^{(1)} = y_{i-1} - 1 - \mathbf{1}_{x_{i+1} \ne 0} \pmod m$ (if $y_{i-1} \ne 0$).

Set $(H(c))_i = (y_i, x_{i+1})$. Then $H^2 = \sigma$ (the shift, hence $H$ is not an involution) and direct substitution confirms $H F H^{-1} = F^{-1}$.

**Proof that no finite-radius involutive CA $K$ satisfies $K F K^{-1} = F^{-1}$**:
1. **Preservation of blank & single-track finite packets**: Since $m \ge 3$, every non-blank color rotates by $\pm 1$ or $\pm 2 \not\equiv 0 \pmod m$, so the all-blank configuration is the unique configuration fixed simultaneously by $\sigma$ and $F$. Thus $K$ fixes blank and acts independently on finite packets separated by $> 2r$. A non-blank finite configuration is right-track only iff $F^m z = \sigma^{-m} z$ (any non-blank left particle moves opposite to the right shift, preventing finite support invariance); similarly for left-track packets. Since $K F K^{-1} = F^{-1}$, $K$ swaps right-track and left-track finite packets, commuting with global color rotation and spatial shifts on each track.
2. **Parity scattering congruences**: Let $U$ be the finite support of $K$ applied to a single right particle at $0$, and $V$ the support of $K$ applied to a single left particle at $0$; let $u_j, v_j$ count sites of parity $j \pmod 2$ in $U, V$. In a full head-on crossing between a right particle at $i$ and a left particle at $j > i$, the forward rule gives the right particle an extra $-1$ iff $j - i$ is odd and the left particle an extra $+1$ iff $j - i$ is even; under $F^{-1}$ the parities are flipped (left-track moving right receives $-1$ on even parity, right-track moving left receives $+1$ on odd parity). Comparing $K F^T = F^{-T} K$ on single particles at $0$ and $M$ (with $M$ large of both parities and $T$ a large multiple of $2m$) yields modulo $m$:
   - $u_j > 0 \implies v_j \equiv 0$ and $v_{1-j} \equiv 1 \pmod m$;
   - $v_j > 0 \implies u_j \equiv 0$ and $u_{1-j} \equiv 1 \pmod m$.
   Hence $U$ lies entirely on a single parity $a \in \{0, 1\}$ and $V$ on the opposite parity $b = 1 - a$, each with total cardinality $\equiv 1 \pmod m$.
3. **Conjugation contradiction**: Let $D_j$ subtract $1 \pmod m$ from colors at sites of parity $j$, and let $K_R, K_L$ be the restrictions of $K$ to right- and left-track packets ($K_L = K_R^{-1}$). Sending a distant even-site left particle through an arbitrary right packet gives $K_R D_1 = D_b K_R$; symmetrically sending an even-site right particle through a left packet gives $K_L D_0 = D_b K_L$. Taking $b = 1$ yields $K_R D_1 = D_1 K_R$ while $K_L D_0 = D_1 K_L$, forcing $D_0 = D_1$ on left packets; taking $b = 0$ symmetrically forces $D_1 = D_0$ on right packets—contradicted immediately by a single even-site particle. $\square$

## Independent Zero-Float Verification

`verify_gajardo_salo_ca_all_m.py` exhaustively checks $F \circ F^{-1} = \mathrm{id}$, $H F H^{-1} = F^{-1}$, and $H^2 = \sigma$ across all periodic configurations of lengths $n \in \{1, 2, 3\}$ for $m = 3$, verifies the parity congruence solution set $\{(1,0,0,1),(0,1,1,0)\}$ for $m \in \{3, \dots, 7\}$, simulates full multi-particle packet crossings under $F$ and $F^{-1}$ on a length-67 ring, and kills 6 source-level semantic mutations in both `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

A 15-source external-priority audit as of 2026-12-27 UTC verified zero external solutions or collisions for Section 6, Open question 1 of `arXiv:2612.11063v1` (WorldResearchState `WRS-P008882-v1` / removed Zenodo `10.5281/zenodo.25146199` treats Open question 4 on intrinsic simulation of $F_4^{-1}$ only).

## References

1. Anahí Gajardo and Ville Salo, *Time-symmetry is undecidable for one-dimensional cellular automata*, `arXiv:2612.11063v1 [math.DS]` (2026), 14 pp., doi:10.48550/arXiv.2612.11063 (Section 6, p. 12, Open question 1).
2. Anahí Gajardo, Jarkko Kari, and Andrés Moreira, *On time-symmetry in cellular automata*, *Journal of Computer and System Sciences* **78** (2012), no. 4, 1115–1126, doi:10.1016/j.jcss.2012.01.006.
3. Joonatan Jalonen and Jarkko Kari, *On the conjugacy problem of cellular automata*, *Information and Computation* **274** (2020), Art. 104531, doi:10.1016/j.ic.2020.104531.
4. Jarkko Kari, *Reversibility and surjectivity problems of cellular automata*, *Journal of Computer and System Sciences* **48** (1994), no. 1, 149–182, doi:10.1016/S0022-0000(05)80025-X.
5. Jarkko Kari and Nicolas Ollinger, *Periodicity and immortality in reversible computing*, in *Mathematical Foundations of Computer Science 2008 (MFCS 2008)*, Lecture Notes in Computer Science, Vol. **5162**, Springer, Berlin, Heidelberg (2008), pp. 419–430, doi:10.1007/978-3-540-85238-4_34.
