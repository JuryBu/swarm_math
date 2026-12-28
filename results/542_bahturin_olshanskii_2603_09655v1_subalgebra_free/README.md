# Exact Limiting Density of Finite-Field Algebras Without Nonzero Proper Subalgebras (Problem 10)

Complete affirmative resolution (with the exact limiting constant) of Problem 10 at the end of Section 6.4 (p. 63) of Yuri Bahturin and Alexander Olshanskii, *Locally finite varieties of nonassociative algebras* ([arXiv:2603.09655v1](https://arxiv.org/abs/2603.09655v1)).

## Main Results & Prior Attribution (`proof.md`)

1. **Exact Asymptotic Formula for Every Fixed Prime Power $q$ (Theorem).** Let $\omega_q(m)$ be the number of isomorphism classes of $m$-dimensional nonassociative $\mathbb{F}_q$-algebras having no nonzero proper subalgebra ($1 \le \dim U \le m - 1$), and set $\lambda = q/(q-1)$ and $c_q = \prod_{i=1}^\infty (1 - q^{-i})$. We prove that as $m \to \infty$,
   $$\frac{\omega_q(m)}{q^{m^3 - m^2}} \longrightarrow \frac{e^{-q/(q-1)}}{\prod_{i=1}^\infty (1 - q^{-i})} > 0.$$
   Both the labelled multiplication-table proportion and the uniform isomorphism-class proportion converge to $e^{-\lambda}$; the extra factor $c_q^{-1}$ comes from the normalization $q^{m^3 - m^2}$ relative to $q^{m^3}/|\operatorname{GL}_m(\mathbb{F}_q)|$.
2. **Scope and Relationship to Prior Work.**
   - In [arXiv:2603.09655v1], Theorem 21 (p. 57) already gives the total isomorphism-class count $\phi(m) = q^{m^3 - m^2 + c - O(q^{-m})}$ ($c = -\log_q c_q$) and exponential decay of non-rigid classes (implying $\mathbb{E}[|\operatorname{Aut}(A)|] = 1 + O_q(q^{-m})$ via Burnside's identity), and Theorem 23 (p. 61) already rules out proper subalgebras of dimensions $2, \dots, m - 1$ on isomorphism classes, leaving one-dimensional subalgebras open in Problem 10 (p. 63).
   - Probabilistic Poisson limits for random inclusions over finite fields with fixed or input-dependent targets have prior literature in Fusco–Bach (2009) and Kopyttsev–Mikhailov (2010, 2012, 2014, 2015). Our contribution is an elementary, self-contained rank-gap proof across all characteristics (including $\mathrm{char}=2$ via the triangular bijection $(a_{ij}, a_{ji}) \mapsto (a_{ij}+a_{ji}, a_{ji})$) establishing $X \xrightarrow{d} \operatorname{Poisson}(\lambda)$ via truncated Bonferroni inequalities, combined with explicit self-contained higher-dimensional and weighted stabilizer-moment bounds $\mathbb{E}[|\operatorname{Aut}(A)| - 1] \le (1 + q^{2m+1}) q^{-m^2} + q^{1 - m^3} = o(1)$.
3. **Exact Finite Cross-Checks ($m = 2$ and $m = 3, q = 2$).**
   - For $m = 2$, exact binary-cubic surjection yields $q^4(q-1)(q^3-q)/3$ labelled subalgebra-free tables (`32`, `1,296`, `15,360`, `100,000` for $q = 2, 3, 4, 5$).
   - For $m = 3, q = 2$, exhaustive enumeration of all $2^{27} = 134{,}217{,}728$ labelled tables and all $167$ nonidentity matrices in $\operatorname{GL}_3(\mathbb{F}_2)$ gives `17,915,904` line-free, `85,250,368` plane-free, and `15,593,472` subalgebra-free labelled tables, splitting into `15,593,424` rigid tables (`92,818` orbits of size `168`) and `48` labelled tables with stabilizer order `7` (`2` orbits of size `24`), totaling exactly **`92,820`** isomorphism classes (out of `801,168` total isomorphism classes).

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof, finite cross-checks, and literature attributions | (see root `SHA256SUMS`) |
| `verify_bahturin_olshanskii_subalgebra_free.py` | Primary exact integer/rational verifier (rank-gap & $\mathbb{F}_3^2$ four-line strict bound, $m=2$ counts, full $2^{27}$ table census + all 168 $\operatorname{GL}_3(\mathbb{F}_2)$ stabilizer histograms & falling-factorial moments, `30` physical mutations) | `acddc388e495ab747012afd42532fd75494b5080eebd74db5b2a7379ce77072b` |
| `verify_bahturin_olshanskii_referee.py` | Independent clean-room adversarial exact verifier (full bitmask exhaustion of all $2^{27}$ tables cross-checked against direct multiplication, independent 167 nonidentity matrix intertwiner kernels, 6 general-field Jordan/diagonal intertwiner nullities $\le m^2 s$, $m=2$ direct Cartesian exhaustion for $q=2,3,4,5$, Bonferroni/Grassmann exponents, `37` physical mutations) | `a0dc1b2dafc71149d4efaf3242537c3fbc1fef4875046dade3bde0b944ffa1ed` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_bahturin_olshanskii_subalgebra_free.py
python -B -S -O verify_bahturin_olshanskii_subalgebra_free.py

python -B -S verify_bahturin_olshanskii_referee.py
python -B -S -O verify_bahturin_olshanskii_referee.py
```

- Primary verifier: `30/30` physical mathematical mutations killed (`stdout` SHA-256 prefix `717e758065fe439f`).
- Independent adversarial verifier: `37/37` physical mathematical mutations killed (`stdout` SHA-256 prefix `f80e05ebf4067831`).
- Finite-dimensional enumerations serve solely as exact cross-checks; the asymptotic theorem as $m \to \infty$ rests on the proofs in `proof.md`.
