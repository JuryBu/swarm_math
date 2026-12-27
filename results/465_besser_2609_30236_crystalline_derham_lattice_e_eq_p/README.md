# The Integral First Cohomology of a Lifted Curve at the Ramification Boundary

**Target:** Question 10.15 (p. 43) of A. Besser, R. de Jeu, P. Guan, and M. Li, *Frobenius lifts and point counting for smooth curves*, arXiv:2609.30236v1 (with the de Rham lattice interpreted as in their Remark 10.14).

## Abstract

Let a proper smooth curve over a finite field of characteristic `p` be lifted
to a complete discrete valuation ring of mixed characteristic. Under the
canonical rational comparison through rigid cohomology, the crystalline and
de Rham lattices in degree one agree if the absolute ramification index is
at most `p`, including equality (and including `p = 2`). The key mechanism is
to integrate scalar one-forms between two local lifts of the identity. On the
double intersections the denominator is `n`, not `n!`, and the displacement is
divisible by a uniformizer. A calculation on the tube of the diagonal
identifies the resulting integral cocycles with the specified rational
comparison.

## 1. Statement

Write `R` for the integers in a finite extension `K` of `Q_p`, `k` for its
residue field, `W = W(k)` for the Witt ring, and `pi` for a uniformizer of `R`.
Use the integer valuation `v_pi`, so `e = v_pi(p)`. Let `S/k` be a smooth
proper geometrically irreducible curve, and `C/R` any proper smooth lift with
identified special fibre `S`. Write `H(C)` for the image of the relative
algebraic de Rham group `H^1_dR(C/R)` in `H^1_dR(C_K/K)`. The other lattice is
the image of `H^1_cris(S/W) tensor_W R` under the canonical rational chain

    H^1_cris(S/W) tensor_W K -> H^1_rig(S/K) -> H^1_dR(C_K/K).

**Theorem.** These two lattices agree for all `e <= p` (for every prime `p`,
including `p = 2`, every genus `g >= 0`, and every smooth proper lift `C/R`).

This answers the lattice question in Besser, de Jeu, Guan, and Li [1],
Question 10.15, with the de Rham term interpreted as in their Remark 10.14.
Taken literally, Question 10.15 prints `C_k/R` on the left-hand side; the
relative de Rham cohomology of `S = C_k` as an `R`-scheme is killed by `pi`,
since `R -> k` is surjective and relative differentials agree with those over
`k`, so it cannot be the intended lattice in positive genus. It is also not
enough to show that the two abstract free modules have equal rank, or that
each lattice is preserved by Frobenius. No comparison of their Hodge
filtrations on different lifts is asserted.

Note on citations in [1]: next to (2.1) (`cupresnew.tex`), [1] cites
Berthelot [3, (2.3.1) and Corollary 5.7], which are a localization exact
sequence and a purity/cohomological dimension statement with supports. The
actual frame-comparison statements in [3] used below are Theorem 1.4 and the
remark after Corollary 1.5 (diagonal-product projections) together with
Propositions 1.8 and 1.9, especially (1.9.1) and (1.9.2) (finite scalar
extension and the canonical rigid-crystalline identification on a smooth lift
over `W`).

We use the usual rational frame independence for rigid cohomology, the
integral crystalline comparison for a smooth proper lift over `W`, and proper
formal cohomology. We recall the particular implications below; no integral
comparison over a ramified base is assumed in the proof.

## 2. Integration Near the Diagonal

Let `Y` be a smooth formal `R`-curve (the completion of a smooth curve along
its special fibre will suffice). Let `t` be an etale coordinate on a formal
affine chart `V`. Use `T = t_2 - t_1` on the formal neighbourhood of its
diagonal. If `A` is the ring of `V`, that neighbourhood has coordinate ring
`A[[T]]` over its first projection (with the adic topology of `(pi, T)`).
Indeed, formal etaleness lifts the substitution `t -> t + T` uniquely, first
modulo `T^m` on each reduction modulo `pi^r`, then by passage to the limits.
In particular, pulling back an integral function `a` by the second projection
gives `a(t + T) = sum_{j >= 0} a_j T^j` with `a_j in A`; no derivative
denominators have to be estimated.

For an integral form `w = a dt` define, with first argument `x` and second `y`,
on the *open* diagonal tube (pairs whose geometric reductions agree, i.e.,
specialize to the schematic diagonal):

    J_w(x, y) = sum_{n >= 1} a_{n-1}(x) (t(y) - t(x))^n / n.       (1)

It is analytic there over `K`. Indeed the coefficients `a_j` are power bounded
and for every radius `rho < 1` the terms are bounded by `n rho^n` times a
fixed bound, using `|1/n|_p <= n` in the normalization `|p|_p = p^(-1)`.
The normalized relative primitive in the second variable is unique:
a power series of zero derivative over `K` has no positive-degree term.
It vanishes on the diagonal, so the definition is independent of `t` and
glues on charts. In particular the following are identities on the
appropriate tubes (all three endpoints specializing to the same geometric
point on the diagonal):

    J_db(x, y) = b(y) - b(x),
    J_w(x, y) + J_w(y, z) = J_w(x, z),
    d J_w(x, y) = pr_2^* w - pr_1^* w.                           (2)

For the first two identities differentiate in the last variable and
evaluate at its initial value. For the last, the derivative in the second
variable is the defining form. Interchange the two variables and use
antisymmetry from the second identity for the derivative in the first.
These arguments can equally be made in power series in the increments,
on the diagonal branch selected by formal etaleness. In particular `d` in the
last identity is the total differential. The argument uses relative
dimension one; there is no assertion about primitives of arbitrary
higher-degree forms.

For two `R`-formal maps `f, g` from a flat formal affine chart `X` to `Y`
reducing to the same map, (1) evaluates at a displacement `Delta in pi O(X)`;
we may restrict to a common target coordinate chart. With `v_p(n) = r` the
`n`-th term is divisible by `pi^(n - e r)` when `n - e r >= 0`, and in general
belongs to `pi^(n - e r) O(X)`. These exponents tend to infinity. If `r >= 1`
then `n >= p^r >= p r`: this follows by induction since `p >= 2` and
`p r >= r + 1`. Hence all terms are integral when `e <= p`. The sum therefore
lies in the `pi`-adically complete ring `O(X)`. It need not vanish modulo
`pi`: at `e = p` the term `n = p` can be a unit, and for `p = 2` so can
`n = 4`. This is precisely why descent below uses identities, not a congruence
of the integral comparison to the identity modulo `pi`.

More generally the integer

    h(e) = max(0, max_{r >= 1} (e r - p^r))

bounds the loss of `pi`-adic integrality of (1) on formal sections that
agree modulo `pi`. The maximum exists since `p^r` eventually exceeds any
linear function of `r`. This is the same extremal arithmetic occurring in
[1, Proposition 10.3]; related integral homotopies for maps congruent modulo
`p` over `W` occur in Ertl and Sprang [6, Proposition 1]. At `e > p` the local
bound cannot in general be replaced by integrality: `w = t^(p-1) dt` and
endpoints `0, pi` give `pi^p / p`. This is not by itself a counterexample on a
proper curve.

## 3. A Cocycle and the Rational Comparison It Represents

Let `X` and `Y` now be two proper smooth `R`-lifts of `S`; denote their formal
completions by the same letters within this section. Write `X_i, Y_i` for
the formal opens above a common finite affine open cover `U_i` of `S`, refined
so that target coordinates exist. Such opens are affine: on every nilpotent
thickening this follows from affineness on the reduction, and passage to
the adic limit gives formal affines. All multiple intersections are affine
as well, by separatedness. On each `X_i` choose an `R`-formal morphism
`f_i: X_i -> Y_i` lifting the identity of `U_i`. To obtain one, lift the ring
homomorphism on the special fibre successively modulo `pi^m` using smoothness
of the affine target and completeness of the source. All restrictions map
to the corresponding intersections because this is so on special fibres.

The two-term complex of continuous relative differentials on the formal
curve computes the completed algebraic de Rham cohomology: proper formal
functions applied to the two coherent terms, followed by their finite
hypercohomology spectral sequence, gives the assertion. The algebraic
cohomology is finite over the complete ring `R` and hence already complete.
The affine cover computes the formal hypercohomology by Cech cochains,
as higher coherent cohomology on each formal affine vanishes.
Thus any integral degree-one class on `Y` is represented by

    w_i in Omega^1(Y_i / R),   b_ij in O(Y_ij),
    w_j - w_i = d b_ij,        b_ij + b_jk = b_ik.                (3)

Define on `X`

    u_i = f_i^* w_i,
    a_ij = f_i^* b_ij + J_{w_j}(f_i, f_j).                       (4)

Here `J` is evaluated on the indicated formal maps on `X_ij`. For `e <= p` all
terms are integral by Section 2. By (2) and (3), `d a_ij = u_j - u_i`.
For the triple condition, subtract `a_ik` from `a_ij + a_jk` and use the
additivity of `J_{w_k}`; the result is

    b_jk(f_j) - b_jk(f_i) + J_{w_j - w_k}(f_i, f_j) = 0.

If (3) is the coboundary of functions `s_i` (so `w_i = d s_i` and
`b_ij = s_j - s_i`), (4) is the coboundary of `s_i(f_i)`. This already
constructs an integral representative. To identify its rational class it is
crucial to compare the *specified* frames, not merely to construct an integral
linear map between free modules.

Let `D` be the rigid tube of `S`, embedded diagonally in the special fibre of
the product `X times_R Y`. Denote the projections to the rigid generic
fibres by `P` and `Q`. By frame independence for proper `S`, the two pullbacks
`P^*, Q^*` identify the rational de Rham groups with the same `H^1_dR(D/K)`.
Indeed `(S, S, X)`, `(S, S, Y)`, and `(S, S, X times_R Y)` are three smooth
proper frames of `S`. There is no boundary and therefore no
strict-neighbourhood condition from a compactification. Evaluation in the
three frames gives the ordinary analytic de Rham complexes on the respective
tubes; the projections are morphisms of frames inducing the identity on `S`.
This is exactly the change of frames in rigid cohomology: Berthelot [3,
Theorem 1.4 and the discussion immediately after Corollary 1.5] applies frame
independence to the two projections from a diagonal product (see also
Le Stum [4]), rather than choosing an abstract isomorphism. Equivalently the
open relative disk in each local projection has just the constants as relative
de Rham cohomology, by termwise integration on smaller closed disks, which is
the local Poincare lemma.

On the open `D_i` above `U_i` put

    c_i(x, y) = J_{w_i}(f_i(x), y).

These functions are analytic on the *whole open tube* by (1); integrality is
required only at the formal endpoints in (4), not on all of `D_i`. Equations
(2)-(4) give

    d c_i = Q^* w_i - P^* u_i,
    c_j - c_i = Q^* b_ij - P^* a_ij.

For the second identity split the integral starting at `f_i(x)` at `f_j(x)`,
and use `J_{db_ij}(f_i(x), y) = b_ij(y) - b_ij(f_i(x))`. Thus the two
pulled-back cocycles differ by a displayed coboundary on `D`, hence their
hypercohomology classes agree. This verification requires no acyclicity
assertion for the chosen cover of `D`: a Cech coboundary maps to zero in
hypercohomology.

It follows that the rational change of frames `(P^*)^(-1) Q^*` takes the
integral lattice of `Y` into that of `X`. Interchanging `X` and `Y` proves the
reverse inclusion under the inverse rational map. In fact the same proof,
multiplying (4) by `pi^h(e)`, gives inclusions in both directions with this
factor for arbitrary `e`. No equality for larger `e` follows from the estimate.

## 4. Crystalline Specialization and Examples

Choose a smooth proper lift `Y_0 / W` of `S` (SGA 1, III, Corollary 7.4 [5]).
Set `Y = Y_0 times_W R` and `X = C`. Over `W` the integral crystalline
Poincare lemma identifies `H^1_cris(S/W)` with `H^1_dR(Y_0/W)`; the comparison
agrees rationally with evaluation in this smooth frame. Flat base change from
`W` to `R` identifies its scalar extension with `H^1_dR(Y/R)`. The comparison
from the `W`-frame after extension of coefficients is the canonical one
through `H^1_rig(S/K)`, by finite scalar extension and the canonical
rigid-crystalline comparison on a smooth lift over `W` [2; 3, Propositions 1.8
and 1.9, especially (1.9.1) and (1.9.2)]. Section 3 identifies the two images
in `H^1_dR(C_K/K)`. The auxiliary `W`-lift need not descend from `C`; only its
special fibre is prescribed. This proves the theorem.

As a concrete non-descending example take `p = 5`, `pi^5 = 5`, `R = Z_5[pi]`,
and the Weierstrass cubic `E: y^2 = x^3 + pi * x + 1` with its point at
infinity. Its discriminant `-16(4 pi^3 + 27)` is a unit. Its `j`-invariant
`1728 * 4 pi^3 / (4 pi^3 + 27)` has `v_pi = 3`, so the generic elliptic curve
does not descend to `Q_5`. In the rational de Rham group both lattices are
exactly

    R [dx / (2y)] + R [x dx / (2y)].

In fact the first differential `w` is the nowhere vanishing invariant form.
With `t = -x/y` at infinity, `x = t^(-2)(1 + O(t^4))`, `w = (1 + O(t^4)) dt`,
with integral coefficients. The polar term of `x w` is therefore `d(-1/t)`, so
`x w` defines an integral Cech class: subtract that exact form near infinity
and use its primitive on the overlap. Its image in `H^1(O_E)` pairs with `w`
by the residue of `(+/- 1/t) w`, a unit. Since the genus-one Hodge exact
sequence has end terms `R w` and `H^1(O_E)`, these classes are an integral
basis. This computes the lattice exactly. The special fibre is supersingular:
the coefficient of `x^4` in `(x^3 + 1)^2` vanishes in `F_5` (the Hasse
invariant criterion). For an ordinary example replace the cubic by
`y^2 = x^3 + x + pi`. Its discriminant is again a unit and the coefficient of
`x^4` in `(x^3 + x)^2` is `2 mod 5`. The identical basis argument works. The
theorem does not distinguish ordinary and supersingular fibres or require an
auxiliary formal group calculation.

One can also give an exact Frobenius matrix in an adapted basis of this
common lattice for the supersingular example (not in the displayed
Weierstrass basis). The special elliptic curve has six `F_5`-points: the
numbers above `x = 0, 1, 2, 3, 4` are `2, 0, 2, 0, 1`, with one more at
infinity. Thus its crystalline `5`-Frobenius `F`, linear over `Z_5`, has
characteristic polynomial `T^2 + 5` by the elliptic Frobenius formula. On the
crystalline `Z_5`-lattice, reduction of `F` modulo `5` is nilpotent by
Cayley-Hamilton, and nonzero of rank one since its determinant is `5`. Choose
any vector `v` lifting a class not in its kernel. Then `(v, F v)` is an
integral basis by reduction modulo `5`, and in the transported basis over `R`,
with the identity automorphism on coefficients, the matrix is exactly

    [ 0  -5 ]
    [ 1   0 ].

This adapted matrix does not on its own identify the two lattices;
that is the content of the comparison on the diagonal tube.

Finally, the maximal ideal at `e = p` has no divided powers: in a torsion-free
ring `gamma_p(pi)` would equal `pi^p / p!`, a unit rather than an element of
the ideal, and `v_pi(pi^(p^2) / (p^2)!) = -p`. This explains failure of the
divided-power proof, not failure of the theorem. Ordinary one-variable
integration in (1) never introduces the obstructing factorial.

## 5. Computational Verification and Reproduction

Two independent pure-standard-library Python 3.9 exact rational verifiers
accompany this proof (total 61 physical source-mutation tests, all killed in
both standard and optimized modes):

1. `verify_besser_2609_30236_crystalline_derham.py` (author verifier, 31/31
   mutations killed): verifies valuation arithmetic `n - e v_p(n)` and `h(e)`
   across `p = 2, 3, 5, 7`, exact integral Cech cocycle and diagonal-tube
   coboundary identities (2)-(4), coordinate-invariance of `J_w`, the
   non-descending `p = 5` supersingular and ordinary Weierstrass models, and
   the adapted Frobenius companion matrix.
2. `verify_besser_2609_30236_referee.py` (independent blind-referee verifier,
   30/30 mutations killed): independently solves six exact rational Gauss-Manin
   horizontal transport systems through degree 96 for `p = 2, 3, 5` (including
   Legendre, short Weierstrass, and good binary supersingular and ordinary
   generalized Weierstrass models over `pi^p = +/- p` and `Z_2[i]`), exhibits
   genuine nonintegral Taylor coefficients (`Z_2, Z_3, Z_4, Z_5`) whose
   evaluated transport matrices at `e = p` are nevertheless integral of
   determinant 1, and checks 864 four-chart proper-curve Cech triple-overlap
   identities in genera `g = 1, 2` via exact interpolatory quadrature.

Reproduce both verifiers in standard and optimized bytecode modes:

```sh
python -B -S verify_besser_2609_30236_crystalline_derham.py --mutations
python -B -S -O verify_besser_2609_30236_crystalline_derham.py --mutations
python -B -S verify_besser_2609_30236_referee.py --mutations
python -B -S -O verify_besser_2609_30236_referee.py --mutations
```

## References

[1] A. Besser, R. de Jeu, P. Guan, and M. Li, *Frobenius lifts and point
counting for smooth curves*, arXiv:2609.30236v1 (2026), (2.1), Proposition
10.3, Corollary 10.12, Remark 10.14, and Question 10.15.

[2] P. Berthelot and A. Ogus, *Notes on crystalline cohomology*, Princeton
Mathematical Notes 21 (1978), doi:10.1515/9781400867318; *F-isocrystals and
de Rham cohomology. I*, Invent. Math. 72 (1983), 159-199,
doi:10.1007/BF01389319, Theorem 2.8 and Remark 2.10.

[3] P. Berthelot, *Finitude et purete cohomologique en cohomologie rigide*,
Invent. Math. 128 (1997), 329-377, definition (1.3.1), Theorem 1.4,
Corollary 1.5, and Propositions 1.8 and 1.9 (in particular (1.9.1) and
(1.9.2)).

[4] B. Le Stum, *Rigid Cohomology*, Cambridge Tracts in Mathematics 172
(2007); comparison of frames for constant coefficients.

[5] A. Grothendieck et al., *Revetements etales et groupe fondamental*
(SGA 1), Expose III, Corollaire 7.4.

[6] V. Ertl and J. Sprang, *Integral comparison of Monsky-Washnitzer and
overconvergent de Rham-Witt cohomology*, Proc. Amer. Math. Soc. Ser. B
5 (2018), 64-72, doi:10.1090/bproc/38.
