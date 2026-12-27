# Abelianized Balloon-Module Duality, Conservation Laws, and Cyclic-Group Collapse for Welded Knots (`arXiv:2612.37504v1`)

## Target Problem & Exact Scope

In **George Altmann, Cristina Ana-Maria Anghel, and Jo\~ao Faria Martins**, *A Higher Peripheral System for Welded Links* (`arXiv:2612.37504v1 [math.GT; math.QA]`, Dec 2026), Open Problem 3.32 asks whether there exist welded knots with isomorphic classical peripheral systems distinguished by their higher longitude or fundamental $\pi$-module. Open Problem 3.32 remains **open** in the non-cyclic sector; we establish the exact structural laws and collapse boundaries for oriented single-component welded knots:

1. **All-Sign Four-End Conservation & Projection-Normalized Local Uniqueness**:
   Under the right-written semidirect product $(g, A)(h, B) = (gh, h^{-1}\cdot A + B)$, every real crossing satisfies four-end charge conservation $U' + O' = U + O$, and the local step factors are uniquely fixed in the universal free-crossing model once their classical group projections are normalized (whereas R1/R2 invariance alone admits integer-parameter shifts $P M_{\mathrm{in}}^{\pm q}$).
2. **First Elementary Ideal Inversion $\Delta_B(t) \doteq \Delta_1(t^{-1})$ & Non-Palindromic Witness**:
   Over $\Lambda = \mathbb{Z}[t, t^{-1}]$, the abelianized balloon relation matrix $I - P B(t)$ and Wirtinger Fox matrix $I - P C(t)$ satisfy $(I - P C(t^{-1}))^\top = - (P B(t))^{-1} (I - P B(t))$, pairing all elementary ideals under $t \leftrightarrow t^{-1}$. On the explicit $4$-crossing oriented welded knot with over-arcs $(2,0,0,2)$ and signs $(+,-,+,-)$, $\Delta_1(t) \doteq t - 2$ while $\Delta_B(t) \doteq 1 - 2t$, proving inversion cannot be omitted.
3. **Abelianized Longitude Annihilation & Full Cyclic-Group Peripheral Collapse**:
   For every single-component welded knot, the abelianized higher longitude vanishes identically (pairing $+U/-U$ and $-tU/+tU$ at every crossing). Whenever $W(D) \cong \mathbb{Z}$, the full fundamental $\pi$-module is free of rank $1$ over $\Lambda$ and the entire higher peripheral system collapses to that of the unknot (certifying $2, 16, 208, 3584, 74304$ signed basepointed codes for $n=1,\dots,5$ as incapable of separating any cyclic-group pair).

## Verification

Run `python -B -S verify_welded_higher_longitude_blanchfield.py` and `python -B -S -O verify_welded_higher_longitude_blanchfield.py` (standard library only, exact rational determinant and Wirtinger collapse checks for $n = 1, \dots, 4$ giving counts $2, 16, 208, 3584$, with $n = 5$ count $74304 = 2322 \cdot 2^5$ independently confirmed by exact enumeration and abelianized longitude annihilation proved analytically above; 11 physical source-level mutations verified and rejected in both modes).

## References

1. George Altmann, Cristina Ana-Maria Anghel, and Joao Faria Martins, *A Higher Peripheral System for Welded Links*, `arXiv:2612.37504v1` (`math.GT`, cross-listed `math.QA`), submitted 22 December 2026, 42 pp. (Section 3.1.1, p. 14; Open Problem 3.32, p. 24). https://arxiv.org/abs/2612.37504
2. Dror Bar-Natan, *Balloons and hoops and their universal finite-type invariant, BF theory, and an ultimate Alexander invariant*, Acta Mathematica Vietnamica **40**(2) (2015), 271--329. https://doi.org/10.1007/s40306-015-0119-y
3. Benjamin Audoux and Jean-Baptiste Meilhan, *Characterization of the reduced peripheral system of links*, Journal of the Institute of Mathematics of Jussieu **23**(6) (2024), 2441--2459. https://doi.org/10.1017/S1474748023000518
