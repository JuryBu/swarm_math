# Recognizing Linear Pullbacks of the Cuspidal Cubic Foliation

**Target:** Problem 10.9 (Section 10.1, p. 37) of B. Scardua, *Cuspidal Cubic Projective Foliations: Global Rigidity, Deformations, and Pull-Backs*, arXiv:2609.26152v1 (2026); Journal of Pure and Applied Algebra 231(1) (2027), 108460, doi:10.1016/j.jpaa.2026.108460.

## Abstract

A degree-two codimension-one projective foliation on `P^n` (`n >= 3`) preserving
a cuspidal cubic cone descends along its vertex if its singular support (as a
set) is the union of two distinct linear subspaces of codimension two. No
transverse analytic type is needed for this first descent conclusion. If the
two transverse surface germs carry rank-one linear parts with vanishing
exterior derivative at the singular point (in particular, if they are
analytically equivalent to the germs of the standard cuspidal pencil), the
descended foliation is projectively equivalent to the standard cuspidal cubic
pencil. This yields a positive answer to the intrinsic recognition question
(Problem 10.9) of Scardua without assuming a priori holomorphic variation of
cones, singular components, or projection centers. The resulting `PGL_{n+1}`
orbit has dimension `3n + 1`.

## 1. Statement and Comparison with Problem 10.9

Work over the complex numbers. Write `F = X^2 Z + Y^3`, `C = (F = 0)` in `P^2`,
and denote by `H` the standard cuspidal cubic foliation defined by
`Omega_0 = Z dF - 3 F dZ`, which has rational first integral `F / Z^3`. Its
singularities are `p = [0 : 0 : 1]` and `q = [1 : 0 : 0]`; in affine charts at
`p` and `q`, defining germs are respectively

    2 x dx + 3 y^2 dy,        3 v u^2 du - (2 v + 3 u^3) dv.

Both germs have a nonzero linear part of rank one and vanishing exterior
derivative at the singular point. These two properties survive local
biholomorphism and multiplication by a nonvanishing holomorphic unit.

**Theorem.** Let `n >= 3`. Suppose a degree-two codimension-one holomorphic
foliation `G` on `P^n` admits an invariant irreducible cubic cone projectively
equivalent to the cone over `C`. Suppose its singular set (as a set) is the
union of two distinct linear subspaces of codimension two. Then `G` is a linear
pullback from `P^2` via projection from the vertex of that cone. If, at a
general point of each singular component, a transverse surface germ carries a
foliation whose defining 1-form has rank-one linear part and vanishing exterior
derivative at the singular point (in particular, if each germ is analytically
equivalent to the germ of `H` at `p` or `q`), then `G` is a linear pullback of
`H` itself.

Consequently, if a holomorphic family `G_t` (`|t| < eps`) based at
`G_0 = pi_0^* H` satisfies the three hypotheses of Problem 10.9 of [1] at every
small parameter `t`, then after shrinking the disc there exists a holomorphic
family of dominant linear rational maps `pi_t` through the prescribed `pi_0`
such that `G_t = pi_t^* H`. The theorem identifies the actual `PGL_{n+1}` orbit
of linear pullbacks, not merely its closure.

*Comparison with the verbatim hypotheses of Problem 10.9 in [1, Sec. 10.1,
p. 37]:* Scardua's Problem 10.9 explicitly assumes at each parameter `t` that
(i) `G_t` preserves a projective cone over `C`, (ii) `Sing(G_t)` is the union
of two codimension-two linear subspaces intersecting in codimension three, and
(iii) the two components carry the labeled transverse analytic types of `H` at
`p` and `q` respectively. The pointwise theorem proved here is strictly
stronger in its hypotheses: the codimension-three intersection condition is
dropped (it follows automatically from descent because both components are
fibers over two distinct planar singularities containing the vertex), and the
labeled analytic-equivalence hypothesis is weakened to the unlabeled necessary
1-jet and exterior-derivative conditions. Thus any family satisfying Problem
10.9 satisfies our theorem pointwise and lifts holomorphically through `pi_0`.

## 2. A Singular Ruling Forces Descent

Use homogeneous coordinates `(X, Y, Z, U_1, ..., U_{n-2})` on the affine cone
`C^{n+1}` so that the invariant cone is `F(X, Y, Z) = 0` and its vector vertex
`V` is the common kernel of `X, Y, Z` (`dim V = n - 2`). A degree-two
codimension-one foliation is represented up to nonzero scalar by an integrable
holomorphic 1-form `Omega` with homogeneous cubic coefficients, vanishing
radial contraction `i_R Omega = 0`, and no common nonconstant factor. Its zero
locus away from the origin projects to `Sing(G)`. Invariance of the cone means
`F | dF ^ Omega` coefficientwise.

For every constant vector `v in V`, contracting `F | dF ^ Omega` with `v` yields
`F | (i_v Omega) dF`, because `dF(v) = 0`. Since the irreducible cubic `F` does
not divide `d_Z F = X^2`, degree equality gives

    i_v Omega = c F                                              (1)

for a constant `c = c(v)`. We prove `c = 0`.

Suppose for contradiction that `c != 0`. By (1), every zero of `Omega` lies on
`F = 0`. Each of the two linear singular components has vector preimage of
dimension `n - 1`, whereas `dim V = n - 2`. Its image under `(X, Y, Z)` is
nonzero and projectivizes to a linear subspace of `C`. Because the irreducible
cubic `C` contains no projective line, the image is a vector line, so each
singular component is the full ruling (preimage of a point of `C`). At most one
ruling projects to the cusp `p`; on the other ruling pick a nonzero point `a`
away from `V` and the other singular component. Its projection is a smooth
point of `C`, hence `dF(a) != 0`. Near `a`, the singular support of `Omega` is
smooth of codimension two.

Translation along `v` preserves this linear ruling, and `Omega` vanishes as a
covector along it; differentiating every coefficient along `v` gives
`(L_v Omega)_a = 0`. Cartan's magic formula `L_v Omega = i_v dOmega + d(i_v Omega)`
therefore gives

    (i_v dOmega)_a = -c dF(a) != 0.                              (2)

This is impossible for a vector tangent to the smooth codimension-two singular
support at a point where `dOmega != 0`. Indeed, differentiating Frobenius
integrability `Omega ^ dOmega = 0` gives `dOmega ^ dOmega = 0`, so near `a`
the closed 2-form `dOmega` has constant rank two and its kernel defines a
regular involutive distribution (by Cartan's formula). By the holomorphic
Frobenius theorem, in local coordinates `(s_1, s_2, b)` with `ker dOmega`
spanned by the `b`-directions, `Omega ^ dOmega = 0` forces `Omega` to annihilate
all `b`-directions and hence `L_b Omega = 0`. Thus `Omega` is pulled back from
a 1-form in `(s_1, s_2)` alone. Because `Sing(Omega)` has codimension two near
`a`, it is locally the fiber over an isolated planar zero, so its tangent space
at `a` equals `ker dOmega(a)`, contradicting (2). Note that this applies the
local Kupka mechanism solely to the *hypothetical* nonzero vertical contraction
`c != 0`; it does not claim Kupka persistence for the standard pencil `H`
(whose singularities are non-Kupka).

Hence `i_v Omega = 0` for all `v in V`. Contracting `Omega ^ dOmega = 0` with
`v` yields `Omega ^ L_v Omega = 0`, so `L_v Omega = h Omega` over the function
field. Writing `h = A / B` in lowest terms, `B` must divide every coefficient
of `Omega` and is therefore constant; a nonzero polynomial `h` cannot have
homogeneous degree `-1`, so `h = 0` and `L_v Omega = 0`. Consequently every
coefficient of `Omega` is independent of `U_1, ..., U_{n-2}` and all `dU_j`
terms vanish. The surviving planar form has no common factor and vanishes on
the radial field, hence defines a degree-two foliation on `P^2`. This proves
descent without any transverse assumption.

In particular, the two singular components are the full fibers (with the vertex
in their closures) over two distinct planar singularities, there are no other
base zeros, and their intersection is precisely the vertex (codimension three).
Any transverse surface germ maps locally biholomorphically to the plane, so the
two planar singular germs inherit the stated jet properties directly.

## 3. Classification on the Plane After Descent

*Attribution to [1, Section 9]:* The five-dimensional space of cone-tangent
degree-two planar 1-forms (Lemma 9.1, equations (27)-(29) of [1]) as well as
the smooth parametrization `(u^3, -u^2)`, the cubic root filter `H(u)`, the
`e = 0` dichotomy, and the triple-root coefficient relations in the proof of
Theorem B of [1, pp. 29-30, equations (32)-(33)] already appear in Scardua's
paper. Whereas Scardua's Theorem B eliminates the triple-root branch using two
additional off-curve singularities, the new contribution here is closing the
planar recognition using only the two unlabeled local jet invariants (rank-one
linear part and vanishing exterior derivative at the two singular points),
paired with the global higher-dimensional descent of Section 2.

In the affine chart `Z = 1`, set `f = x^2 + y^3` and `eta = -2 y dx + 3 x dy`.
A projective degree-two 1-form restricts to `P dx + Q dy` with `deg P, deg Q <= 3`
and `x P_3 + y Q_3 = 0`, so `P = A + y K` and `Q = B - x K` where `deg A, deg B <= 2`
and `K` is homogeneous quadratic (15 coefficients total). Tangency to `C` along
the dense parametrization `(x, y) = (u^3, -u^2)` is equivalent to

    3 u P(u^3, -u^2) - 2 Q(u^3, -u^2) = 0.

The 15 linear columns have rank 10 (the `B` columns span exponents `0, 2, 3, 4, 5, 6`,
the `A` columns shift by 1, and `K` contributes `-u^3 K` at exponents `7, 8, 9`),
leaving the five-dimensional space [1, Lemma 9.1]:

    omega = lam df + (a + b y + c x) eta + e beta,
    beta = (x^2 + 3 y^3) dx - 3 x y^2 dy.                        (3)

The cusp `p = (0, 0)` is always singular. The coefficient Jacobian of the first
jet at `(0, 0)` has rows `(2 lam, -2 a)` and `(3 a, 0)`, with determinant
`6 a^2`. Since both admissible transverse germs have rank-one linear part, we
must have `a = 0` and `lam != 0` (independent of which germ is assigned to the
cusp). Along the smooth locus `(u^3, -u^2)`, the coefficients of (3) are

    (-2 u^3 H(u), -3 u^4 H(u)),     H(u) = e u^3 - c u^2 + b u - lam.

- If `e = 0`, the flex `q = [1 : 0 : 0]` at infinity is singular (for
  `df, eta, y eta, x eta`, the homogeneous `dX, dY` coefficients vanish at `q`
  and the `dZ` coefficients `-2 X^2 Z - 3 Y^3, -X Y Z, -X Y^2, -X^2 Y` vanish
  there). Any nonzero `b` or `c` produces a nonzero root of `H`, creating a
  third planar singularity. Hence `b = c = 0` and `omega = lam df`, giving `H`.
- If `e != 0`, every root of `H` is nonzero (since `lam != 0`) and maps
  injectively to a smooth affine singularity distinct from `p`. Because at most
  one other singularity is permitted, `H(u) = e (u - r)^3` for some `r != 0`,
  giving `c = 3 e r`, `b = 3 e r^2`, `lam = e r^3` (cf. [1, Theorem B,
  (32)-(33)]). Computing the exterior derivative of (3) with `a = 0` directly
  gives

      d omega = (7 b y + 8 c x - 12 e y^2) dx ^ dy.

  At `(r^3, -r^2)` this coefficient equals `-9 e r^4 != 0`, contradicting the
  vanishing exterior derivative of both allowed germs at their singular points.

Thus `omega = lam df`, completing the planar classification.

## 4. Holomorphic Family Lift and Orbit Dimension

Every small member `G_t` is individually a linear pullback of `H` by a
surjective linear map `C^{n+1} -> C^3`. Any two such triples differ by a source
basis change, so every `G_t` lies in the single `PGL_{n+1}` orbit `O` of `G_0`.
Over `C`, an algebraic group orbit is a smooth, locally closed embedded
subvariety, and the orbit map `B |-> B^* G_0` is a holomorphic submersion onto
`O`. Since the parameter disc is reduced and maps pointwise into `O`, the map
factors holomorphically through `O` near `t = 0`. Pulling back a local
holomorphic section through `B_0 = I` gives a holomorphic family `B_t` with
`B_0 = I` and `G_t = B_t^* G_0`, hence `pi_t = pi_0 o B_t` is a holomorphic
family of dominant linear rational maps through `pi_0` with `G_t = pi_t^* H`.

The projection center `V` is uniquely recovered as the intersection of the two
singular components, parametrized by `Gr(n - 2, n + 1)` of dimension `3(n - 2)`.
Over a fixed center, the plane foliation `H` has a one-dimensional stabilizer
in `PGL_3`: any nonzero finite fiber `F - h Z^3 = 0` is smooth and the polar
locus is the line `Z = 0`, so `C` is the unique invariant irreducible cuspidal
cubic; preserving `p`, `q`, and the flex tangent `Z = 0` forces upper-triangular
matrices, and preserving `F` kills the off-diagonal entry and imposes
`A^2 E = D^3`, yielding the 1-dimensional diagonal torus `diag(t^3, t^2, 1)`.
Thus the planar orbit has dimension `8 - 1 = 7`, and the full orbit in `P^n`
has dimension `3(n - 2) + 7 = 3n + 1` (with full `PGL_{n+1}` stabilizer of
dimension `(n - 2)^2 + 3(n - 2) + 1`).

## 5. Computational Verification and Reproduction

Two independent pure-standard-library Python 3.9 exact rational verifiers
accompany this proof (total 86 physical source-mutation tests, all killed
identically in `-B -S` and `-B -S -O` modes with empty stderr):

1. `verify_scardua_2609_26152_cuspidal_foliation.py` (author verifier, 32/32
   mutations killed): certifies the exact planar cone-tangent dimension 5 from
   15 affine coefficients, jet-determinant `6 a^2`, smooth locus factor `H(u)`,
   exterior-derivative obstruction `-9 e r^4`, stabilizer diagonal torus and
   orbit dimension `3n + 1`, and higher-dimensional descent controls.
2. `verify_scardua_2609_26152_referee.py` (independent blind-referee verifier,
   54/54 mutations killed): independently reconstructs the full homogeneous
   cubic 1-form space from scratch in `P^2` (30 columns, rank 25, kernel 5),
   `P^3` (80 columns, rank 73, kernel 7, Lie orbit rank 10), and `P^4` (175
   columns, rank 166, kernel 9, Lie orbit rank 13), proves the indeterminate
   vertical Frobenius obstruction `3 a b f`, checks non-reduced transverse
   ideal lengths 2 (at `p`) and 5 (at `q`), and executes hostile hypothesis-drop
   counterexample tests (Darboux pencil `U dF - 3 F dU`, non-integrable
   `U(dF - theta) - 3 F dU`, and Scardua Example 9.5).

Reproduce both verifiers in standard and optimized bytecode modes:

```sh
python -B -S verify_scardua_2609_26152_cuspidal_foliation.py --mutations
python -B -S -O verify_scardua_2609_26152_cuspidal_foliation.py --mutations
python -B -S verify_scardua_2609_26152_referee.py --mutations
python -B -S -O verify_scardua_2609_26152_referee.py --mutations
```

## References

[1] B. Scardua, *Cuspidal Cubic Projective Foliations: Global Rigidity,
Deformations, and Pull-Backs*, arXiv:2609.26152v1 (2026), Sections 9-10
(Lemma 9.1, Theorem B eqs. (32)-(33), Lemma 10.1, Theorem C, Problem 10.9);
Journal of Pure and Applied Algebra 231(1) (2027), 108460,
doi:10.1016/j.jpaa.2026.108460.

[2] D. Cerveau and A. Lins Neto, *Irreducible components of the space of
holomorphic foliations of degree two in complex projective space*, Annals of
Mathematics 143 (1996), 577-612.

[3] D. Cerveau, A. Lins Neto, and S. J. Edixhoven, *Pull-back components of the
space of holomorphic foliations on complex projective space*, Journal of
Algebraic Geometry 10 (2001), 695-711.
