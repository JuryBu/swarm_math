# Sharp Fractional-Power Bernstein Interpolation Cutoff and Complete Boundary-Inclusive Classification of Geometrically Regular Weighted Shifts

## Target Problem

- **Source**: C. Benhida, R. E. Curto, and G. R. Exner, *Geometrically regular weighted shifts*, *RACSAM* **119**, 54 (2025), `doi:10.1007/s13398-025-01719-y` ([arXiv:2309.05888v2](https://arxiv.org/abs/2309.05888v2), Conjecture 1.3 and the magic-square diagram of Fig. 1):
  For $p > 1$, $q = p^{-1}$, and $(N, D) \in S = (-1, 1)^2$, consider the geometrically regular unilateral weighted shift $T$ with squared weights $w_n = \alpha_n^2 = (1 + N q^n)/(1 + D q^n)$ and moments $\gamma_0 = 1$, $\gamma_{n+1} = w_n \gamma_n$. Determine the complete parameter classification across all eight relatively closed sectors and boundary rays of $S$ for:
  1. Bernstein-function interpolation (comparing the literal displayed symbol $\alpha_n = w_n^{1/2}$, squared weights $w_n$, and general fractional powers $w_n^\theta$, $0 < \theta \le 1$);
  2. Moment infinite divisibility (MID);
  3. Subnormality (SN);
  4. Complete hyperexpansivity (CHE).

## Result Summary

We establish the **exact fractional-power Bernstein interpolation threshold** together with a **unified, boundary-inclusive whole-square classification** of all four properties (`proof.md`):

- **Sharp Fractional-Power Bernstein Interpolation & Counterexamples to the Literal Reading (Theorem 2, §3)**: For every $0 < \theta \le 1$, the sequence $w_n^\theta$ admits a nonnegative Bernstein interpolant on $[0, \infty)$ (right limit at $0$) if and only if
  $$N = D \quad \text{or} \quad \bigl(N < D \text{ and } (1 - \theta)N + (1 + \theta)D \le 0\bigr).$$
  - While the nonpositive region $N < D \le 0$ is inherited from $\theta = 1$ by composition with $u \mapsto u^\theta$ (cf. Benhida--Exner--J. E. Lee--J. Lee 2025, Thm. 2.4 & Athavale--Ranjekar 2002, Cor. 3), the **mixed-sign critical boundary** $(1-\theta)N + (1+\theta)D \le 0$ for $D > 0$ (including equality) and its exact exclusions via the signed mass $d_2$ at $q^2$ are new.
  - For the literal weights $\alpha_n = w_n^{1/2}$ ($\theta = 1/2$), the exact condition is $N = D$ or $N < D,\ N + 3D \le 0$. Thus **explicit points in Sector II outside Sector I** such as $(N, D) = (-3/5, 1/5)$ (on the threshold) and $(-4/5, 1/5)$ (strictly inside) admit a Bernstein interpolant for $\alpha_n$ for every $p > 1$, disproving the literal reading of Conjecture 1.3(1) while respecting Salazar (`arXiv:2607.09868`, Thm. 7.1) for the contextually supported squared-weight ($\theta = 1$) reading.
- **Complete Boundary-Inclusive Classification Table for MID, SN, and CHE (Theorem 1, §§4--7)**:
  - **MID (§4)**: $N = D$, or $N < D$ and $N + D \le 0$, proved via the exact signed logarithmic moment expansion $b_n = -\log w_n = \sum_{m \ge 1} B_m q^{mn}$ with $B_m = ((-N)^m - (-D)^m)/m$ (excluding all of Sector III off $D = -N$, including $N = 0 < D$, via $B_2 < 0$, and constructing an explicit compound Poisson Berger probability on the affirmative side).
  - **SN (§5)**: $N = D$, or $N < D$ with either $N \le 0$ or $D = p^k N$ ($k \ge 1$), via the recurrence multipliers $m_j = (Dq^{j-1}-N)/(1-q^j)$ and prefix-product masses $c_j = \prod_{i=1}^j m_i$, together with the exact symbolic $3 \times 3$ Hankel determinant formula matching BCE Lemma 2.15.
  - **CHE (§6)**: $N = D$, or $D < N$ and $pN \le D$. Crediting the affirmative VIIIA region to BCE Thm. 2.10 and explicitly recording the two-line exclusion implied by BCE's published Berger-type charges (*Results Math.* 2026, via $(q^2-1)c_2 < 0$), we give a self-contained **single unscaled $2 \times 2$ increment Hankel minor** certificate $h_n h_{n+2} - h_{n+1}^2 = h_n^2 r_n (r_{n+1} - r_n)$ detecting every point with $D < pN$.
  - **Boundary-Complete Sector Table (§7)**: Explicitly resolves all nine relatively closed sectors (I--VIII, VIIIA), all four half-axes, both diagonals, the origin, and all positive/negative resonance rays $D = p^k N$, with exact rational witnesses at $p = 2$.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against `arXiv:2309.05888v2` (`7570055.tex` and Fig. 1), *RACSAM* 119:54 (2025), Salazar `2607.09868v1`, BCE *Results Math.* 81:17 (2026), BCE *JMAA* 538 (2024), OpenAlex/zbMATH/OpenCitations/DataCite/Zenodo citing records, and an independently written exact verifier, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 1 P1 (priority/scope), and 3 P2 (attribution/terminology)** findings. Every finding has been incorporated into `proof.md`:

1. **P1 (CHE priority and published Berger-type charge implication, Abstract, §1, §6)**: Explicitly stated the two-line CHE exclusion directly implied by the published charge formula of BCE (*Results Math.* 2026, $(q^2-1)c_2 < 0$ for $D < pN$), credited the affirmative region to BCE Thm. 2.10, and positioned the single unscaled $2 \times 2$ increment Hankel minor as a direct charge-free certificate.
2. **P2-1 (Inherited fractional-power positives for $D \le 0$, Abstract, §1, §3, Refs. [11, 12])**: Clarified that $N < D \le 0$ for $0 < \theta \le 1$ already follows by composition with $u \mapsto u^\theta$ (citing Benhida--Exner--J. E. Lee--J. Lee 2025, proof of Thm. 2.4, and Athavale--Ranjekar 2002, Cor. 3), isolating the mixed-sign threshold for $D > 0$ and its sharp exclusions as the genuinely new regime.
3. **P2-2 (Exact source notation and Thm. 1.2(5) attribution, Abstract, §1, §7)**: Spelled out the prose-versus-symbol discrepancy in BCE v2 Thm. 1.2(2),(3) vs. Cor. 2.6, characterized the squared-weight reading as a contextually supported interpretation rather than verified author intent, and cited BCE Thm. 1.2(5) for the off-diagonal non-MID verdict on the closed sector IV (including the positive $D$-axis).
4. **P2-3 (Recurrence multipliers vs. prefix-product masses, §5)**: Distinguished the recurrence factor $m_j = (Dq^{j-1}-N)/(1-q^j)$ from the unnormalised prefix-product mass $c_j = \prod_{i=1}^j m_i$, noting explicitly that quotients $c_j/c_{j-1}$ are undefined after a terminating zero factor.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) verify the fractional-power Taylor/ODE/polynomial identities across all parameter sectors, critical rays, signed log-moment expansions, compound Poisson convolutions, symbolic 82-monomial $3 \times 3$ Hankel determinant, unscaled increment minors, and exact rational witnesses, with **59/59** physical single-line mathematical mutations killed across both `-B -S` and `-B -S -O` (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_benhida_curto_exner_2309_05888v2_grws.py
python -B -S -O verify_benhida_curto_exner_2309_05888v2_grws.py
python -B -S verify_benhida_curto_exner_2309_05888v2_referee.py
python -B -S -O verify_benhida_curto_exner_2309_05888v2_referee.py
```

- `verify_benhida_curto_exner_2309_05888v2_grws.py`: Author exact-arithmetic certificate (fractional-power cutoff, literal-weight Sector II counterexamples, signed logarithmic series, Berger-type charges, symbolic $3 \times 3$ determinant, CHE increment minors, and whole-square sector consistency; `33/33` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
- `verify_benhida_curto_exner_2309_05888v2_referee.py`: Independent blind-referee certificate (63 fractional-power tuples verified modulo $t^{13}$ via ODE recurrence, exponential log-series, and polynomial identity $H^b(1+Dt)^a=(1+Nt)^a$, rational Cauchy tail bounds, 36 whole-square cases, universal 82-monomial determinant expansion, and all Section 7 exact rational witnesses; `26/26` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
