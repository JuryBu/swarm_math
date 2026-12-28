# A Missing Colour Under Uniform Marking of Random Regular Graphs (Conjecture 2.28)

Complete negative resolution (with simultaneous minimality $\kappa = 3, |\mathcal{X}| = 3$, dual-convention refutation, degree-five second counterexample, and Appendix E.2.2 erratum) of Conjecture 2.28 (p. 18) of I.-H. Chen, I. Lee, K. Ramanan, and S. Yasodharan, *Gibbs conditioning, atypical consensus and splitting Gibbs measures on random regular graphs* ([arXiv:2603.01322v1](https://arxiv.org/abs/2603.01322v1)).

## Main Results (`proof.md`)

1. **Minimal Three-Colour Cubic Counterexample ($\kappa = 3, |\mathcal{X}| = 3$, Theorem 1).**
   - Partition $\mathcal{X} = \{0, 1, 2\}$ ($\nu = \mathsf{Unif}(\mathcal{X})$) into $A = \{0, 1\}$ and $B = \{2\}$ with block potential $(h_{AA}, h_{AB}, h_{BB}) = (0, -100, 10)$ at the strictly interior atypical upper-tail level $c = 0$ (typical energy $-130$, full range $[-300, 30]$).
   - Data processing via the chain rule for relative entropy lifts the unique coarse minimizer $\delta_{AA}$ uniquely to $\pi^\circ = \mathsf{Unif}(A^2)$ of cost $J_0 = \log(3/2)$ across the entire upper half-space $\{e \ge 0\}$ (certified analytically via binary-entropy grouping and the single exact integer inequality $2^7 \cdot 20^{10} > 22^{11}$).
   - **Dual-convention refutation & fixed-$\delta$ inner weak limits:** We record the sign discrepancy in [arXiv:2603.01322v1] between the literal outward event $E_\delta^+ = \{e \ge c + \delta\}$ in (2.15) / Definition 2.17(2) and the inward event $E_\delta^- = \{e \ge c - \delta\}$ in (3.10) / Proposition 3.7, and prove that Conjecture 2.28 fails under **both** conventions (using the $\delta$-independent open neighbourhood $\mathcal{O} = \{e - c < s^2\} \supseteq \mathcal{G}_{\mathrm{nondeg}}(c)$ and a strictly supercritical diagonal-mixture witness $Q_\varepsilon$ **outside** $\mathcal{O}$ for $E_\delta^+$, and $\mathcal{O}_0 = \{s > 0\}$ for $E_\delta^-$). Boundary-layer convexity proofs under both $E_\delta^+$ and $E_\delta^-$ further establish unique small-$\delta$ minimizers $\rho_\delta^*$ and inner weak convergence $U_n \mid E_\delta^\pm \Rightarrow \delta_{\rho_\delta^*} \Rightarrow \delta_{\mathsf{Unif}(A)^{\otimes \mathbb{T}_\kappa}}$.
2. **Exceptional-Level Mechanism and Simultaneous Minimality ($\kappa = 3, |\mathcal{X}| = 3$, §4).**
   - Independent colour cloning plus two-orbit energy compensation proves that boundary local minimizers on interior slices can occur only at exceptional levels $c \in \kappa h(\mathcal{X}^2)$, and never at degree $\kappa = 2$. Together with [arXiv:2603.01322v1, Theorem 2.27 and Proposition 5.3] ($|\mathcal{X}| = 2$ uniform prior), $\kappa = 3$ and $|\mathcal{X}| = 3$ are simultaneously minimal.
3. **Second Route ($\kappa = 5$) and Erratum to Appendix E.2.2 (§5).**
   - Lifting the binary degree-five model of [arXiv:2603.01322v1, Example 4.7] (affinely rescaled to Example 4.6) to $\nu = \mathsf{Unif}(\{0, 1, 2\})$ gives a second counterexample. We document an arithmetic error in Eq. (E.6) of Appendix E.2.2 (where $\exp(5(J_\mu(4/5, 4/25) - J_0)) = 4096/3125 > 1$, so the critical slope in (E.5) satisfies $w^* > 1/5$ strictly—proved via exact concavity/convexity on $[0, 4/5]$ plus a uniform small-$s$ lower bound $(J_\mu - J_0)/s > 0.149566877$ on $w \le 1/4, s \le 1/16$ and compactness) and give a self-contained continuum proof of global optimality on $\{t \le s/7\}$ via $6^{30} > 2^{74}$ on $(0, 1/2]$, $30$ exact rational interval boxes on $[1/2, 4/5]$ (all $\ge 0.070875$), and marginal KL on $[4/5, 1]$.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained proofs of Theorems/Propositions, dual-convention LDP & boundary-layer limits, simultaneous minimality, and Appendix E.2.2 erratum | (see root `SHA256SUMS`) |
| `verify_chen_ramanan_gibbs_nondegeneracy.py` | Primary exact integer/rational verifier (cubic model constants & $2^7 \cdot 20^{10} > 22^{11}$, unique quotient lift, entropy/cloning/opening-direction checks, `36` physical mutations) | `01e05cecfc06abd55bb9de48f598033d458c5dcea6001f884f70dc581f69735c` |
| `verify_chen_ramanan_referee_round1.py` | Round-1 independent adversarial exact verifier (cubic continuum + `1,120` lattice points, degree-five small-$s$ + `30` closed boxes `> 70/1000` + KL tail, `122/4` quotient lift, all `62` degree-two proper supports, outward wedge & Eq. (E.6) `4096/3125` audit, `33` physical mutations) | `e7f1c8294c6afd737ed692b44e3c043aabc7aa57bd3cb50cd25854c740160f2a` |
| `verify_chen_ramanan_referee_round2.py` | Round-2 independent clean-room exact verifier (exact binary-scaled $17$-term $\operatorname{atanh}$ rational interval arithmetic for all `30` boxes to millionths `>= 0.070875`, $G'(0.731), G'(0.732), G(0.731), G(10^{-6})$, uniform origin bound `> 0.149566877`, both outward and inward boundary-layer curvatures, `62` degree-two supports, `37` physical mutations) | `ab90cc81301a4c707696769f8825757c92dac6b47d06f91dd27ec4ea0cafb07d` |

All three scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_chen_ramanan_gibbs_nondegeneracy.py
python -B -S -O verify_chen_ramanan_gibbs_nondegeneracy.py

python -B -S verify_chen_ramanan_referee_round1.py
python -B -S -O verify_chen_ramanan_referee_round1.py

python -B -S verify_chen_ramanan_referee_round2.py
python -B -S -O verify_chen_ramanan_referee_round2.py
```

- Primary verifier: `36/36` physical mathematical mutations killed (`stdout` SHA-256 prefix `a04ce4e8174f673f`).
- Round-1 independent verifier: `33/33` physical mathematical mutations killed (`stdout` SHA-256 prefix `94053863ba22b0bf`).
- Round-2 independent verifier: `37/37` physical mathematical mutations killed (`stdout` SHA-256 prefix `095bb7a3a4c6d8c6`).
- All continuum, LDP, uniqueness, and weak-limit statements rest on the rigorous proofs in `proof.md`; the three exact interval scripts certify every arithmetic inequality and finite support check.
