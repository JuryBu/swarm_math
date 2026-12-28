# Equal Diagonals with a Prescribed Barycentre (Kania Problem 6.1)

Complete mathematical resolution and structural classification for Problem 6.1 of Tomasz Kania, *Parallelepipeds of maximal facet area and total edge length in ellipsoids, through prescribed boundary points* (Results Math. **81** (2026), 186; [arXiv:2510.16488v4](https://arxiv.org/abs/2510.16488v4)).

## Main Results (`proof.md`)

1. **Dimension 3: Exact Quartic & Complete Topology (Theorem 1).** For $D = C - \frac{\operatorname{tr}(C)}{3} I$, admissibility on $S^2$ is precisely $9(y^t D y)^2 - 12 y^t D^2 y + 2 \operatorname{tr}(D^2) = 0$. The spherical locus is completely classified across all spectral types: four disjoint circles (simple spectrum, middle centered eigenvalue $h \ne 0$), a connected $4$-valent graph with $8$ vertices and $16$ edges (simple spectrum, $h = 0$, with explicit octant-gluing rules), two circles plus two isolated poles (double eigenvalue), or all of $S^2$ (scalar).
2. **Dimension 4: Two-Quadric Reduction & Quantifier-Free Sign Test (Theorem 2).** Deleting one column reduces admissibility to the intersection of two explicit quadrics $L(u) = K(u) = 0$ on $S(y^\perp)$, converted via stereographic projection and Hermite trace-form signatures into an explicit quantifier-free finite sign inequality handling vanishing resultants, tangencies, degree drop, and repeated roots.
3. **All-Dimensional Principal-Axis Even/Odd Dichotomy & Even-Order SDIEP Corollary (Theorem 3).** Every traceless compression is admissible at $b = 0$ if and only if $n$ is even: for any $n = 2m$, pairing the $m$ largest-modulus eigenvalues against the remaining $m - 1$ eigenvalues plus an adjoined zero establishes $-G \prec F$, and ordinary real Schur--Horn constructs an exact centered hollow realization in sum-difference coordinates with **no Hadamard-matrix assumption**. As a direct corollary, every normalized Suleĭmanova spectrum of arbitrary even order $n = 2m$ admits a symmetric doubly stochastic realization. Conversely, every odd dimension $n$ admits a rank-one obstruction (corresponding under shifting to the forbidden odd-order SDIEP spectrum $(1, 0, \dots, 0, -1)$).
4. **Sharp Fixed-Spectrum Radius & Uniaxial Directional Test (Theorem 4).** Dualizing the simplex diagonal norm characterizes the exact maximal radius $R(\alpha)$ via real-rooted primitives (Souroujon--Stoyanov / Pereira criterion), proving the sharp universal bound $|b|^2 \le \frac{n-2}{4}\operatorname{tr}(A^2)$ while exhibiting strict fixed-spectrum separation in dimension five: for $\alpha = (1, 1, -1, -1)$, $R(\alpha)^2 = 8/3 < 3$, certified by both $40(k^2+\ell^2)-5 = 8a + 3(4k-1)^2$ and the explicit rational matrix $M = J - 2P$. For uniaxial compressions, exact Newton power-sum conditions show that parallel lengths lie on a discrete spectrum, proving that radius bounds are not sufficient in prescribed directions.
5. **All-Dimensional Marked-Spectrum Finite Decision Test (Theorem 5).** Retaining all multiplicities in $(p_D, q_{D,y})$ gives a complete $O(n)$-orbit invariant (including repeated eigenvalues and zero projections), yielding a finite coefficient-sign decision algorithm across all dimensions (explicitly distinguished from a low-degree Schur--Horn majorization inequality).

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof and literature attributions | (see root `SHA256SUMS`) |
| `verify_kania_2510_16488v4_ellipsoid_schur_horn.py` | Primary exact rational verifier (rational Householder frames, 3D quartic/topology, 4D quadrics & Hermite signs, even/odd axes orders 4--8, 5D $8/3$ gap & uniaxial tests, 31 physical mutations) | `86be41655e438e13221c97eb624c6eb873c3e4bf15bb05b6a8607c6ef12f241b` |
| `verify_kania_2510_16488v4_referee.py` | Independent adversarial exact verifier (240 marked-spectrum checks, 108 3D spectra, 250 4D column removals, 1,285 even-order spectral prefixes & 99 complete exact orthogonal constructions including non-Hadamard $n=6,10$, 511 5D gap tests, 39 physical mutations) | `5480e170442ebe08e57f69b2c65a8db8288252ed063993140c668e4abf65353a` |

Both scripts use pure Python 3.9+ standard library exact integer/rational arithmetic (zero floating-point literals, zero `ast.Div`, zero `assert`) and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_kania_2510_16488v4_ellipsoid_schur_horn.py
python -B -S -O verify_kania_2510_16488v4_ellipsoid_schur_horn.py
python -B -S verify_kania_2510_16488v4_ellipsoid_schur_horn.py --mutations

python -B -S verify_kania_2510_16488v4_referee.py
python -B -S -O verify_kania_2510_16488v4_referee.py
python -B -S verify_kania_2510_16488v4_referee.py --mutations
```

- Primary verifier: `31/31` physical mathematical mutations killed (`stdout` SHA-256 prefix `a3b530f3184ee7fe`).
- Independent adversarial verifier: `39/39` physical mathematical mutations killed (`stdout` SHA-256 prefix `e357775cb6384ef1`).
- Finite verifications serve as adversarial diagnostics; universal claims rest on the proofs in `proof.md`.
