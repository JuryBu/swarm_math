# Excluding 12-Faces and Raising the Discharging Threshold to $303/25$ for Ivan Filkovic's Problem 2 (`arXiv:2612.39642v1`)

## Target Problem & Exact Scope

In Section 5, Problem 2 (p. 22; *open.tex*, lines 43-48; building on Lemmas 4.4-4.5 and Proposition 4.6 on pp. 16-18) of *Conway's thrackle conjecture: an upper bound of $6n/5$* (`arXiv:2612.39642v1`, 23 Dec 2026), **Ivan Filkovic** studies bipartite parity embeddings of polygon thrackles satisfying the face-length, opposite-side sum ($\ge 24$), short-face vertex-disjointness (sum $\le 22$), and cyclic spacing ($w(s) = 6 - s/2$) axioms, asking for additional sufficient structural restrictions that force average face length strictly above $12$, or whether $12$-faces can be excluded altogether under forbidden short connected bicyclic subgraphs.

We prove three sharp, rigorously scoped results:

1. **12-Face-Free Equality Witness ($2m = 12f$)**:
   - Two disjoint concentric $10$-cycles linked by two antipodal radial $2$-edge paths (positions $0$ and $5$) form a simple bipartite spherical map with $(n, m, f) = (22, 24, 4)$ and simple face boundary lengths $(10, 10, 14, 14)$.
   - It satisfies every inherited map axiom (no $12$-faces at all, disjoint $10$-faces, $5$ shared sides per $(14, 10)$ pair, cyclic separation $\ge 2 = w(10) + w(10)$, and no connected bicyclic subgraph on $\le 16$ vertices), yet attains $2m = 48 = 12f$. Thus even forbidding all $12$-faces is insufficient by itself. (This certifies the combinatorial map; no thrackle drawing is claimed.)
2. **Discharging Bound $2m \ge \frac{303}{25} f$ Under Inherited Axioms + R1 + R2**:
   - Assuming the inherited map axioms (including simple $12$-face boundaries) together with **(R1)** distinct $12$-faces share no edge and **(R2)** each large face uses at most $c_s = s/2 - 1$ sides against any single short face of length $s \in \{6, 8, 10\}$, thousandths-scale discharging (initial charge $1000d - 12120$, transfers $1020, 515, 212, 10$ per side to $6$-, $8$-, $10$-, $12$-faces) plus the cyclic-run separation bound $d \ge \sum (l_s + 2w(s)j_s)$ proves
     $$2m \ge \frac{303}{25} f \qquad \text{and hence} \qquad m \le \frac{303}{253}(n - \chi).$$
3. **Necessity of the Inherited Map Axioms (Subdivided Cube Counterexample)**:
   - Subdividing every edge of the $3$-cube once yields a simple, bipartite, $2$-connected spherical map with $m > n$ and six $8$-faces. Conditions (R1) and (R2) hold vacuously, yet the average face length is only $8$. Hence (R1) and (R2) alone do not imply $2m \ge \frac{303}{25}f$, nor is it claimed that every thrackle automatically satisfies (R1) or (R2).

---

## Independent Verification

`verify_filkovic_2612_39642_discharging_303_over_25.py` constructs the explicit $(V, E, F) = (22, 24, 4)$ orientable genus-0 rotation system with face-length multiset $\{10, 10, 14, 14\}$ (zero $12$-faces, average face length $12$) and checks the exact integer-scaled transfer inequalities yielding the discharging threshold $303/25 = 12 + 3/25$. Note that the minimum connected bicyclic subgraph order of the $(22, 24, 4)$ witness is $18 > 16$, whereas the once-subdivided $3$-cube $Q_3^{(1)}$ of Claim 3 ($(V, E, F) = (20, 24, 6)$, six $8$-faces, average face length $8 < 12$) has minimum connected bicyclic subgraph order $13 \le 16$ and is proved analytically in Claim 3 above.

Run in standard-library Python 3.9+ (exact rotation-system face trace, Euler and separation checks, exact integer thousandths discharging accounting; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `8/8` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_filkovic_2612_39642_discharging_303_over_25.py
python -B -S -O verify_filkovic_2612_39642_discharging_303_over_25.py
```

## References

1. Ivan Filkovic, *Conway's thrackle conjecture: an upper bound of $6n/5$*, arXiv:2612.39642v1 [math.CO] (2026), https://arxiv.org/abs/2612.39642v1, https://doi.org/10.48550/arXiv.2612.39642 (companion archives: Zenodo https://doi.org/10.5281/zenodo.25576489 and SAT LRAT certificates https://doi.org/10.5281/zenodo.25576738).
2. Laszlo Lovasz, Janos Pach, and Mario Szegedy, *On Conway's thrackle conjecture*, Discrete & Computational Geometry 18 (1997), no. 4, 369-376, https://doi.org/10.1007/PL00009322.
3. Grant Cairns and Yury Nikolayevsky, *Bounds for generalized thrackles*, Discrete & Computational Geometry 23 (2000), no. 2, 191-206, https://doi.org/10.1007/PL00009495.
4. Radoslav Fulek and Janos Pach, *A computational approach to Conway's thrackle conjecture*, Computational Geometry 44 (2011), no. 6-7, 345-355, https://doi.org/10.1016/j.comgeo.2011.02.001.
5. Radoslav Fulek and Janos Pach, *Thrackles: An improved upper bound*, Discrete Applied Mathematics 259 (2019), 226-231, https://doi.org/10.1016/j.dam.2018.12.025.
