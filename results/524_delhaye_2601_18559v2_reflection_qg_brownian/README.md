# Nonnormality, Finite-Time Logistic Lower Bound, and Exact Two-Point Spectral Limit for Brownian Motion on Infinite-Colour Free Reflection Quantum Groups

## Target Problem

- **Source**: J. Delhaye, *Brownian motion on reflection quantum groups. Construction and cutoff*, [arXiv:2601.18559v2](https://arxiv.org/abs/2601.18559v2) (2026), §5, Conjecture 5.1 and Remark 5.2 (and Ph.D. thesis, Université Paris-Saclay 2025, `tel-05383125v1`, Conjecture 9.28 and Remark 9.29, pp. 116--117):
  Let $(\varphi_t)_{t \ge 0}$ be the standard Brownian convolution semigroup on the infinite-colour free reflection quantum group $H_N^{\infty+}$ (rank $N \ge 4$, the fusion/endpoint-derivative domain of Banica--Vergnioux, Lemeux, and Franz--Kula--Skalski), and let $h$ be its Haar trace. Conjecture 5.1 asserts:
  1. For every finite $t \ge 0$, $\varphi_t$ is not absolutely continuous with respect to $h$ (i.e., does not extend to a normal state on the Haar von Neumann algebra $M = \pi_h(A)''$, excluding any $L^1(M,h)$ density—beyond Remark 5.2's $L^2$ obstruction).
  2. For every real $c \in \mathbb{R}$, $\liminf_{N \to \infty} d_{\mathrm{TV}}(\varphi_{N\log N + cN}, h) \ge \frac{1}{1 + e^c}$.

## Result Summary

We prove **both assertions of Delhaye's Conjecture 5.1 unconditionally for all $N \ge 4$**, together with a stronger finite-time lower bound and the complete limiting spectral laws of symmetric colour averages (`proof.md`):

- **Nonnormality in the Haar Representation (Theorem, §2)**: The one-letter characters $(R_r)_{r \ge 1}$ are Haar-$L^2$ orthonormal and uniformly bounded by $N$ in universal (hence reduced) operator norm. By Bessel's inequality and polar-decomposition truncation of $L^1(M,h)$ by bounded elements, $R_r \to 0$ ultraweakly in $M$, whereas $\varphi_t(R_r) = A_t = N e^{-t/N} > 0$ independently of $r \ge 1$ for every finite $t \ge 0$ (including $t=0$). This rules out any $L^1(M,h)$ density (normal extension).
- **Exact Finite-Time Total Variation Lower Bound (Theorem, §2)**: For the self-adjoint arithmetic average $X_m = \frac{1}{2m}\sum_{r \in \{\pm 1,\ldots,\pm m\}} R_r$, restricting $\varphi_t$ and $h$ to the universal unital commutative $C^*$-subalgebra $C^*(X_m, 1)$ avoids nonnormality obstructions in $M$, and exact two-moment Cauchy--Schwarz / Markov bounds yield at every fixed $N \ge 4$ and $t \ge 0$:
  $$d_{\mathrm{TV}}(\varphi_t, h) \ge \frac{A_t}{1 + B_t} = \frac{N e^{-t/N}}{1 + (N - 1)e^{-t/(N-1)}},$$
  with equality $1$ at $t = 0$.
- **Complete Limiting Two-Point Spectral Law (Proposition, §3)**: For every fixed $N \ge 4$ and $t \ge 0$, generic $k$-tuples (no nonempty consecutive zero-sum sublist) expand under left-associative free-reflection fusion into $\binom{k-1}{j-1}$ ordered $j$-block terms while exceptional tuples contribute $o(1)$ as $m \to \infty$, yielding weak convergence of the spectral laws:
  $$\nu_m \Rightarrow \delta_0, \qquad \mu_m \Rightarrow (1-p)\delta_0 + p\delta_{1+B_t}, \qquad p = \frac{A_t}{1+B_t} \in (0, 1].$$
- **Profile Window & Scope Honesty (§4)**: Evaluating the fixed-rank lower bound at $t_N = N\log N + cN$ yields $A_{t_N} = e^{-c}$ and $B_{t_N} \to e^{-c}$, giving $\liminf_N d_{\mathrm{TV}}(\varphi_{t_N}, h) \ge e^{-c}/(1+e^{-c})$ for every $c \in \mathbb{R}$ with no exchange of limits. The paper explicitly proves why finite cyclic reduction modulo $s$ does not contract $(\varphi_t, h)$ to the finite-colour pair ($R_s \mapsto R_0^{(s)} + 1$ shifts Haar $0 \mapsto 1$ and Brownian $A_t \mapsto 1 + B_t > A_t$ for $t > 0$) and makes no claim of an upper bound or mutual singularity.

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript directly against `arXiv:2601.18559v2` (`main.tex` and PDF), Delhaye's 141-page 2025 doctoral dissertation (`tel-05383125v1` / `2025UPASM026`), Banica--Vergnioux (`0805.4801`), Lemeux (`1303.2151` & `1311.6115`), Franz--Kula--Skalski (`1510.08321`), Freslon (`1711.06555`, `1802.09402`, `2010.03273`), OpenAlex / DataCite / Zenodo / zbMATH / HAL / arXiv records, and an independently written exact verifier, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 3 P2 (attribution/notation/wording)** findings. All three P2 findings have been incorporated into `proof.md`:

1. **P2-1 (Attribution to Delhaye's 2025 thesis & v2 Rem. 5.2, Abstract, §§2, 4, Ref. [5])**: Credited Delhaye's 2025 dissertation (Conjecture 9.28 & Remark 9.29, pp. 116--117) alongside v2 Conjecture 5.1 & Remark 5.2 for the constant nonzero one-letter coefficients ($L^2$ obstruction) and proposed symmetric colour test, clearly delineating our new uniform norm + $L^1$ truncation proof, arithmetic normalization, two-moment bound, and limiting two-point spectral law.
2. **P2-2 (Source coordinate slip & citations, §1, Refs. [3, 4])**: Explicitly documented the centered vs. uncentered coordinate slip in Delhaye §3 ($\chi_1 = \sum p_{ii} - 1$, $\pi(R_w) = Q_w(1+\chi_1)$ with $X = \sum p_{ii}$ and endpoint $N$) and cited Lemeux Prop. 2.1 / Thm. 2.25 and Franz--Kula--Skalski Thm. 6.2, §10.4, Thm. 10.10.
3. **P2-3 (Left-associative evaluation wording, §3)**: Replaced "multiplying from the left in the specified order" with "starting with $R_{r_1}$ and right-multiplying successively by $R_{r_2}, \ldots, R_{r_k}$" to reflect left-associative noncommutative multiplication cleanly.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) cross-verify noncommutative fusion rules, Chebyshev/quotient polynomials and logarithmic derivatives, exact symbolic exponential-sum Brownian moments up to degree 5, independent noncrossing-partition Haar counts, generic vs. exceptional colour-tuple counts, exact rational two-point limit moments, cyclic-reduction mismatch, and logistic window identities, with **61/61** physical single-line mathematical mutations (**122/122** child executions across `-B -S` and `-B -S -O`) killed (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_delhaye_2601_18559v2_reflection_qg.py
python -B -S -O verify_delhaye_2601_18559v2_reflection_qg.py
python -B -S verify_delhaye_2601_18559v2_referee.py
python -B -S -O verify_delhaye_2601_18559v2_referee.py
```

- `verify_delhaye_2601_18559v2_reflection_qg.py`: Author exact-arithmetic certificate (dual noncommutative fusion implementations, Chebyshev recursion vs. binomial formulas through order 8, exact symbolic exponential-sum moments through degree 4, generic colour-tuple exhaustion through length 5, `31/31` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
- `verify_delhaye_2601_18559v2_referee.py`: Independent blind-referee certificate (dual fusion + dual quotient polynomial + third independent noncrossing-partition Haar oracle through degree 5, exact exponential-sum spectra including $(N=4,m=1,k=4)$, rational mass-positivity polynomial identity, `30/30` physical single-line mutations killed in both `-B -S` and `-B -S -O` = `60/60` semantic rejections).
