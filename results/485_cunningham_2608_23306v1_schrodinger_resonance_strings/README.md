# Cunningham (arXiv:2608.23306v1) Section 1.2 Conjecture: Sharp Count N of Logarithmic Resonance Slopes Without Face-Nondegeneracy Assumptions

## Problem Statement

Consider `N + 1` ordered singular sites `x_0 < x_1 < ... < x_N` (`N >= 1`) on
the real line in either of the following two one-dimensional Schroedinger
scattering settings:

1. **Semiclassical delta potentials**:
   `-h^2 u'' + sum_{j=0}^N C_j h^(1 + b_j) delta_{x_j} u = z^2 u` with
   `b_j > 0` and nonzero real `C_j`, counting distinct positive limiting
   logarithmic decay rates `t = lim (-Im z) / (h log(1/h))` (for `Re z` in a
   compact subset of `(0, infinity)`, or more generally `|z| = h^o(1)` with a
   finite positive limit).
2. **Compactly supported derivative-jump potentials** (`arXiv:2608.23306v1`,
   Definition 1.5): compactly supported potentials with convex support hull
   `[x_0, x_N]` where at each site `x_j` the lowest derivative order at which
   the two one-sided traces differ is `nu_j in N_0` (so `nu_j = 0` is a jump
   in the potential itself), counting distinct positive limiting rates
   `t = lim (-Im lambda) / log Re lambda` (equivalently jump locations of the
   derivative of the logarithmic indicator of `det S_V(-lambda)` in
   `[1, (1.2), Theorems 1.6-1.7]`).

In *Distribution of zeros of holomorphic functions and resonances in
logarithmic regions for Schroedinger operators on Euclidean space*
(`arXiv:2608.23306v1`, Section 1.2, Theorem 1.8, Section 3.3), Travis
Cunningham proved the general bound `N(N + 1)/2` for derivative-jump
potentials, verified sharpness up to `N <= 6`, and conjectured that the exact
maximum number of distinct positive logarithmic resonance slopes is `N`
without further parameter restrictions in both settings.

## Main Results (`proof.md`)

1. **Unconditional Chord Envelope Lemma Without Genericity**:
   Setting `G(t) = max(0, max_{i < j} [2t(x_j - x_i) - b_i - b_j])`,
   endpoint separation `G = max(0, U + D)` with `U(t) = max_j (2t x_j - b_j)`
   and `D(t) = max_i (-2t x_i - b_i)` yields monotone right/left maximizers
   `j(t)` (nondecreasing) and `i(t)` (nonincreasing). Therefore:
   - On every open positive linearity interval of `G`, the maximizing chord is
     **unique** (two distinct chords with identical length and cost cannot
     both represent an exposed vertex, eliminating face-cancellation loopholes);
   - Across consecutive positive pieces, `j - i` increases strictly from
     `>= 1` to `N`, yielding **at most `N` positive corners** (including
     departure from zero).
2. **Nongeneric Delta-Potential Upper Bound `<= N`**:
   Expanding the `(2, 2)` entry of the exact ordered transfer-matrix product
   over all `2^N` gap configurations `S`, every multirun configuration
   (`r >= 2`) is strictly beaten by its spanning chord (filling interior gaps
   strictly increases length `L` and strictly decreases switch cost `B`).
   An independent supermodular/Topkis lattice proof (`F_t = tL - B`, with `B`
   submodular as a weighted cut) also gives uniqueness of every exposed
   maximizing path off corners. Hence Brady's Assumption 1 (face
   nondegeneracy) is completely removed from the sharp upper bound `N`.
3. **Derivative-Jump Upper Bound `<= N`**:
   Applying the same chord lemma with `b_i = 2 + nu_i` to the ungrouped
   scattering determinant expansion of `det S_V(-lambda)` in `[1, (3.7)]`
   identifies the logarithmic `limsup` indicator off corners with `G(t)` by
   strict domination, and at isolated corners by continuity (following from
   convexity in `[1, Lemma 2.1]`), sharpening Cunningham's `N(N + 1)/2` bound
   to the exact bound `N` for all `N >= 1`.
4. **Uniform Sharpness Family for Every `N >= 1`**:
   The explicit quadratic-weight family `x_j = j`, `b_j = 2 + 6j^2`
   (`nu_j = 6j^2`) produces exact positive corners `5, 9, 15, ..., 3(2N - 1)`
   with strict positive gaps to all non-tied chords and multirun paths,
   vacuous coincident chord condition (`i^2 + (i + d)^2` strictly increasing
   in `i`), positive density `1/pi` at each corner in the jump model, and
   direct Rouche-theorem realization of every slope in the delta model.

## Provenance and Literature Attribution

- **Datchev-Marzuola-Wunsch** (`arXiv:2208.07901v2`, Trans. AMS 377 (2024),
  Theorem 7): proved a nongeneric bound of `2^N - 1` (`2^(M-1) - 1` for
  `M = N + 1` sites) in the delta model.
- **Brady** (`arXiv:2309.09951v2`, Math. Res. Lett. 32 (2025), Assumption 1,
  Theorems 1, 2, 4, Corollary 3, and Example 2): already proved the sharp
  bound `N` and its attainment for all `N >= 1` in the *generic*
  (nondegenerate-face) delta model, and explicitly anticipated a nongeneric
  extension without proof in the remark following Proposition 6.1/Theorem 2
  and Example 8.
- **Cunningham** (`arXiv:2608.23306v1`, Definition 1.5, Theorems 1.6-1.8,
  Section 1.2, Section 3.3): proved the general `N(N + 1)/2` jump-potential
  bound, checked `N <= 6`, and conjectured the sharp bound `N` without
  genericity restrictions in both classes.
- **Exact contribution here**: removes Brady's face-nondegeneracy Assumption 1
  from the delta upper bound, sharpens Cunningham's general jump-potential
  bound from `N(N + 1)/2` to `N`, and realizes both with a single explicit
  quadratic family (no all-energy classification or nongeneric degenerate-face
  two-term asymptotic formula is claimed).

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned `0 P0`, `1 P1`, and `3 P2`
(`MINOR_REVISION`, `PARTIAL_OVERLAP`), all 100% resolved in `proof.md`:
- **P1.1**: Explicitly credited Brady's Assumption 1, Theorems 1, 2, 4,
  Corollary 3, Example 2, and unproved nongeneric anticipation (remark after
  Prop. 6.1/Thm. 2 and Ex. 8), Datchev-Marzuola-Wunsch Thm. 7 (`2^N - 1`),
  and Cunningham Thm. 1.8 / Section 3.3 / `N <= 6` check, precisely scoping
  the contribution.
- **P2.1**: Replaced "first derivative jumps of orders `nu_j`" with "the
  lowest derivative order at which the two one-sided traces differ is
  `nu_j in N_0`" (clarifying `nu_j = 0` is a jump in the potential).
- **P2.2**: Fixed the logical direction at corners to continuity following
  from convexity (`[1, Lemma 2.1]`) for the `limsup` indicator.
- **P2.3**: Explicitly identified `det S_V(-lambda)`, `[1, (1.2)]`, and why
  `log Re lambda`, `log |lambda|`, and `log(1 + |lambda|)` coincide along
  finite logarithmic strips `|Im lambda| = O(log |lambda|)`.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_cunningham_2608_23306v1_resonance_slopes.py` | 9,580 | `3db0ed8d434eb1fd3e390ae17317d7f9c564372781800cf156cdc388e218a737` | `34` exact Gaussian transfer-matrix path identities, `64` binary cut/supermodularity grids, sharpness `N = 1..10` (`75 B`, SHA-256 `f0365b5ee80c1996...`) + `42/42` physical mutations killed byte-identically (`113 B`, SHA-256 `e5d8e230397198cb...`) |
| `verify_cunningham_2608_23306v1_referee.py` | 13,393 | `1b51ec2b1314d51db8d225f2eb33b4772bc425c3215cae72094aeebf09ce1950` | Independent formal Laurent-polynomial transfer identity `N = 1..5` (`[5, 14, 41, 122, 365]` monomials), `86` degenerate/adversarial tie configs (incl. 4-way cancelling face), sharpness chords `N <= 20` & all paths `N <= 10` (`248 B`, SHA-256 `7d7cfbf57a23130a...`, byte-identical) + `50/50` physical semantic mutations killed |

Total independent dual-mode physical source mutations killed: **`92 / 92`** (`0` survivors).

```sh
python -B -S verify_cunningham_2608_23306v1_resonance_slopes.py
python -B -S -O verify_cunningham_2608_23306v1_resonance_slopes.py --mutations
python -B -S verify_cunningham_2608_23306v1_referee.py
python -B -S -O verify_cunningham_2608_23306v1_referee.py
```
