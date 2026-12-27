# Independent Constructive Proof of Two $1/\pi$ Series of Z.-W. Sun (2023, Conjecture 5.1, (5.5)--(5.6))

## Priority & Literature Disclosure (`PREEMPTED` by Yerem Park, 17 Dec 2026)
- **Prior Formal Proof**: Prior to this repository commit (`0a63457d`, `2026-12-24T14:35:32Z`), **Yerem Park** (*Proof of Z.-W. Sun's six conjectural $F_n(x)$ series for $1/\pi$*, Zenodo DOI https://doi.org/10.5281/zenodo.25322628, concept DOI https://doi.org/10.5281/zenodo.25322627, deposited `2026-12-17T13:34:51Z`, `-608,441 s` / 7.04 days earlier) published complete **Lean 4.36.0 / Mathlib** formal proofs of all six series (5.2)--(5.7), including `Sun.Statement_5_5` and `Sun.Statement_5_6` (also cited in Vamshi Jandhyala, Hexagon Math `2612.02555v3`, 27 Dec 2026, Zenodo DOI https://doi.org/10.5281/zenodo.25671436).
- **Role of This Entry**: This directory is retained as an independent, zero-dependency pure-stdlib Python 3.9 constructive modular-polynomial reproduction (zero floating-point arithmetic) certifying first-principles integer reconstruction of $\Phi_7(X, Y)$ and $\Phi_{11}(X, Y)$ on the genus-3 curve $X_0(30)$, interval-free rational CM-root isolation, and rigorous 80/140-term Machin enclosures.

## Target Problem (Corrected Bibliographic Metadata)

Let
$$F_n(x) = \sum_{k=0}^{n} \binom{n}{k}\binom{n+2k}{2k}\binom{2k}{k} x^{n-k}.$$
In Zhi-Wei Sun, *Some new series for $1/\pi$ motivated by congruences*, *Colloquium Mathematicum* **173** (2023), no. 1, 89--109 (DOI: https://doi.org/10.4064/cm9017-2-2023; `arXiv:2009.04379v4`, Section 5, Conjecture 5.1, p. 16; also listed as open in Mark van Hoeij, Wei-Lun Tsai, and Dongxi Ye, *Proc. Amer. Math. Soc.*, DOI: https://doi.org/10.1090/proc/17095, `arXiv:2410.19289v2`, Section 5, Conjecture 5.1), the following two Ramanujan-type $1/\pi$ series were stated as open conjectures:
$$\sum_{n=0}^{\infty} (1290n + 289)\binom{2n}{n} \frac{F_n(-2160)}{27648^n} = \frac{96\sqrt{15}}{\pi} \qquad \text{(5.5)},$$
$$\sum_{n=0}^{\infty} (804n + 49)\binom{2n}{n} \frac{F_n(12096)}{276480^n} = \frac{120\sqrt{15}}{\pi} \qquad \text{(5.6)}.$$
In Vamshi Jandhyala, *Proofs of four conjectural series of Zhi-Wei Sun for $1/\pi$* (Hexagon Math `2612.02555v2`, 21 Dec 2026, Zenodo DOI https://doi.org/10.5281/zenodo.25488894), a level-30 degeneration curve and third-order symmetric-square Picard-Fuchs framework was introduced for four companion series, while Section 1 noted that (5.5) and (5.6) were not treated there. *(Correction note: replaces the earlier misattributed title "Series with summands involving harmonic numbers", which belongs to `arXiv:2210.07238`, and corrects the author/title of Hexagon Math `2612.02555v2` from "P. Jandhyala, Modular Proofs of Ramanujan-Type Series for 1/pi" to Vamshi Jandhyala.)*

## Main Result and Proof Architecture

Both series (5.5) and (5.6) are proved unconditionally by two independent derivations (independently audited with zero code sharing) using exact rational differential elimination, level-30 modular forms, reconstructed integer modular polynomials $\Phi_7$ and $\Phi_{11}$, and interval-free rational CM-root isolation:

1. **Exact Convergence Radii & Analytic Branch Selection**: Expressing $f(s) = \sum F_n(x) s^n = (1 - xs)^{-1}\,{}_2F_1(1/3, 2/3; 1; 27s/(1-xs)^3)$ and integrating against $\pi^{-1}(s(1-s))^{-1/2}\,ds$ gives the bivariate generating series $G(u, v)$ with exact radii $\rho(-2160) = 1/\sqrt{5832000}$ and $\rho(12096) = 1/13824$, strictly exceeding $4/M$ in both cases. Along the rational degeneration curve $z = 1/r$, $x(r) = r^2(r-3)$, $M(r) = r^3(r-4)$, the two target series sit at the rational points $r = -12$ and $r = 24$, strictly inside the analyticity disk with positive real branch $w = \sqrt{(1+z)(1-3z)(1-8z)}$.
2. **Exact Horn Differential Elimination & Weight Transfer**: Starting directly from the two left-coefficient Horn operators $P G = Q G = 0$, Gaussian elimination over $\mathbb{Q}(z)$ derives the exact weight transfer $h = J g + F L g$ ($L = z\partial_z$) and the third-order symmetric-square Picard-Fuchs operator of $L^2 + p(z)L + b(z)$ with $p = Lw/w$, certified symbolically across all 4 basis columns and independently cross-checked through $z^{43}$.
3. **Level-30 Modular Function & Schwarzian Certification (Corrected Genus)**: For $E(\tau) = \eta_3\eta_5\eta_6\eta_{10}/(\eta_1\eta_2\eta_{15}\eta_{30})$ and $R = 2 + E + E^{-1}$ on $\Gamma_0(30)$, note explicitly that $X_0(30)$ has **genus $3$** (index $72$, $8$ cusps, no elliptic points), so $R$ has $8$ simple poles and is **not** a genus-$0$ Hauptmodul on $X_0(30)$. The proof uses only modularity of $R$: the weight-$8$ form $\mathcal{E} = H(R)^2[2DR\,D^3R - 3(D^2R)^2] + N(R)(DR)^4$ has total pole order at most $8 \cdot 12 = 96$, so checking $181$ vanishing coefficients ($q^{-12}$ through $q^{168}$) exceeds the valence bound ($48 + 96 = 144$, or $132$ once holomorphic at $\infty$) and proves $\mathcal{E} \equiv 0$, hence $g = DR / (w L X)$.
4. **First-Principles Reconstruction & Valence Certification of $\Phi_7$ and $\Phi_{11}$**: Reconstructing symmetric integer modular polynomials $\Phi_P(X, Y)$ for $P \in \{7, 11\}$ directly from exact integer Newton traces of $R(\zeta^a q^{1/P})$ and certifying $\Phi_P(R(q), R(q^P)) \equiv 0$ past the total pole order bound $16(P+1)^2$ (checked through $q^{1025}$ for $P=7$ and $q^{2305}$ for $P=11$).
5. **Rational-Only CM Root Isolation & Exact Period Cancellation**: Using Atkin-Lehner involutions $W_{30}$ and $W_{15}$ (with exact phase $\kappa = 1$), $\tau_{0,7} = i\sqrt{7/30}$ and $\tau_{0,11} = 1/2 + i\sqrt{11/60}$ satisfy $\Phi_P(R(\tau_0), R(\tau_0)) = 0$. Exact $\mathbb{Z}[X]$ diagonal factorization together with purely rational factorial bounds on $q_0$ and Euler-product monotonicity isolates $R(\tau_{0,7}) = 24$ and $R(\tau_{0,11}) = -12$ without floating-point matching, giving exact implicit curvatures:
   - $P = 7, r = 24$: $\Phi_Y(24,24) = -174948941905920000$, $Y''(24) = 367/2800$, canceling the $g$-coefficient ($46 + 49 - 95 = 0$) and yielding $120\sqrt{15}/\pi$;
   - $P = 11, r = -12$: $\Phi_Y(-12,-12) = 715574327413954314240000$, $Y''(-12) = -171/880$, canceling the $g$-coefficient ($-104 + 289 - 185 = 0$) and yielding $96\sqrt{15}/\pi$.
6. **Rigorous Rational Partial-Sum Enclosures**: Via Machin's formula with alternating rational bounds and integer square-root bracketing:
   - At $N = 80$ terms: $S_{80}^{(5.5)} - 96\sqrt{15}/\pi \in (4370, 4371) \times 10^{-38}$ (note: 80 terms give ~34 decimal digits, not 40), while $S_{80}^{(5.6)} - 120\sqrt{15}/\pi \in (-1734, -1733) \times 10^{-57}$;
   - At $N = 140$ terms: $|S_{140}^{(5.5)} - 96\sqrt{15}/\pi| < 10^{-59}$ and $|S_{140}^{(5.6)} - 120\sqrt{15}/\pi| < 10^{-90}$.

## Honest Scope Separation

- **Mechanically Verified (Zero-Float Exact Python)**: Complete differential elimination over $\mathbb{Q}(z)$, 44-term weight-transfer series check, 181-term Schwarzian vanishing check, full integer reconstruction and beyond-valence substitution of $\Phi_7$ (through $q^{1025}$) and $\Phi_{11}$ (through $q^{2305}$), complete $\mathbb{Z}[X]$ diagonal factorization, rational CM nome & monotonicity brackets, exact period cancellations, 80/140-term Machin enclosures, and 24/24 physical split-anchor source mutations.
- **Paper-Level Classical Foundations**: Standard properties of ${}_2F_1$, Dedekind $\eta$-transformation laws, $\eta$-quotient modularity criteria, and the modular-form valence formula are cited at textbook level (not formalized in Lean 4).

## Reproduction

Run in both standard and optimized bytecode modes using Python 3.9+ standard library only (zero external packages, zero floating-point arithmetic):

```bash
python -B -S verify_sun_2023_pi_series_55_56.py
python -B -S -O verify_sun_2023_pi_series_55_56.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, both modes byte-identical `488 B`, `rc=0`, `stderr=0 B`, SHA-256 `4e65e6af879e5018e51c84d4776b08f4300ba2086fc605e97e1834eccd9e2221`, `24/24` physical mutations rejected).

## Related Subsequent Work & References
- Companion entry `results/89_sun23_57_erratum_and_hty24_49_pi_series` (`2026-12-24T15:58:04Z`, commit `6a4f08ac`) treats the literal $\binom{2n}{n}$-omission erratum in equation (5.7) of Sun's paper together with equation (4.9) of van Hoeij, Tsai, and Ye (`arXiv:2410.19289v2`).

1. Zhi-Wei Sun, *Some new series for $1/\pi$ motivated by congruences*, *Colloquium Mathematicum* **173**(1) (2023), 89--109, DOI: https://doi.org/10.4064/cm9017-2-2023 (`arXiv:2009.04379v4`, https://arxiv.org/abs/2009.04379v4).
2. Mark van Hoeij, Wei-Lun Tsai, and Dongxi Ye, *The modularity of Z.-W. Sun's conjectural formulas for $1/\pi$*, *Proceedings of the American Mathematical Society* (2024), DOI: https://doi.org/10.1090/proc/17095 (`arXiv:2410.19289v2`, https://arxiv.org/abs/2410.19289v2).
3. Yerem Park, *Proof of Z.-W. Sun's six conjectural $F_n(x)$ series for $1/\pi$*, Zenodo (17 Dec 2026), DOI: https://doi.org/10.5281/zenodo.25322628 (concept DOI: https://doi.org/10.5281/zenodo.25322627).
4. Vamshi Jandhyala, *Proofs of four conjectural series of Zhi-Wei Sun for $1/\pi$*, Hexagon Math `2612.02555v2` (21 Dec 2026), Zenodo DOI: https://doi.org/10.5281/zenodo.25488894; v3 (27 Dec 2026), Zenodo DOI: https://doi.org/10.5281/zenodo.25671436.
