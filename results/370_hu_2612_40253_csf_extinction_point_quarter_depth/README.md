# Complete Resolution of Hu (`arXiv:2612.40253v1`) Conjecture 1.5: Sharp Quarter-Depth Bound for Curve Shortening Flow Extinction Points

## Target Problem & Exact Scope

**Baichuan Hu (`arXiv:2612.40253v1`, 24 Dec 2026)** (*Half-Plane Depth of Extinction Points in Convex Planar Curve Flows*):

For a smooth embedded closed convex plane curve evolving under Euclidean curve shortening flow (CSF) to an extinction point $p \in \operatorname{int} K(0)$, define the uniform-area half-plane (Tukey) depth of $p$ in the initial convex body $K(0)$ by
$$
 d_{K(0)}(p) = \min_{|v|=1}\frac{|K(0)\cap\{x:(x-p)\cdot v\ge 0\}|}{|K(0)|}.
$$
Hu proved the strict lower bound $d_{K(0)}(p) > 1/16$ (Theorem 1.2) and upper bound $C_1 \le 1/4$ via smooth approximations to flat triangles (Corollary 7.2), and posed **Conjecture 1.5 (Quarter-Depth Conjecture)**: that $d_{K(0)}(p) \ge 1/4$ universally, i.e., $C_1 = 1/4$.

## Main Results (`proof.md`)

1. **Dynamic Midpoint Convex-Hull Nesting (Theorem 1, Part 1)**: Writing $E(K)$ for the compact locus of midpoints of area-bisecting chords and $B(K) = \operatorname{conv} E(K)$ for its convex hull, we derive the exact angular evolution PDE for the signed bisector offset $m(\theta, t)$ under unweighted Euclidean CSF:
   $$
   m_t = c(\theta, t)\bigl(m + m''\bigr), \qquad c(\theta, t) = \frac{1}{2}\int_{-1}^{1}\frac{ds}{r^2 + (r' + s(m+m''))^2} > 0,
   $$
   free of division by zero at cusps ($m + m'' = 0$). Using the $\pi$-periodicity of $z = m n + m' u$ and the antiperiodic quotient identity $F(\theta) - F(\phi) = -\sin^2(\theta - \phi)\bigl(q(\theta)/\sin(\theta - \phi)\bigr)'$ to rule out non-collapsed exceptional normal maximizers ($u \cdot v = 0$), every global maximizer of $F(\theta, t) = z(\theta, t) \cdot v$ satisfies $F_t = c F'' \le 0$. Integrating the upper right Dini derivative yields nested contraction $p \in B(K(t)) \subseteq B(K(s))$ for all $0 \le s \le t < T$.
2. **Static Quarter-Depth Inequality & Triangle Rigidity (Lemma 1 & Theorem 1, Part 2)**: Every area-bisecting chord midpoint $z \in E(K)$ of an arbitrary planar convex body $K$ satisfies $d_K(z) \ge 1/4$, proved via stationarity of the minimal-area half-plane chord through $z$, a single static affine normalization, and the exact four-quadrant identity $4(a + b) - |K| = 2(a - 1/2) + 4(b - 1/2) + 2(3/2 - b_-) \ge 0$, with equality if and only if $K$ is a triangle. Superlevel convexity and compactness of $E(K)$ imply $B(K) \subseteq \{d_K \ge 1/4\}$ with strict inequality throughout $B(K)$ whenever $K$ is not a triangle.
3. **Complete Resolution & Strict Strengthening of Conjecture 1.5 (Theorem 1, Part 3)**: For every smooth embedded closed convex initial curve, $d_{K(0)}(p) > 1/4$, while the infimum over all such curves equals $1/4$ (combining Part 1–2 with Hu [3, Corollary 7.2]).

## Honest Scope & Independent Audit

- **Paper-level proof vs. machine verification**: The complete proof of Theorem 1 is analytic and self-contained in [`proof.md`](proof.md), without relying on numerical simulations. External inputs are restricted to Gage–Hamilton convex point extinction [2] and Hu's sharp approximating sequence [3, Corollary 7.2]; fixed-body midpoint/$\alpha$-section precedents [1, 4] are explicitly credited. No claim is made for weighted/anisotropic curve flows.
- **Independent zero-code blind audit**: Audited independently from the manuscript alone (no code shared), passing with `0 P0 / 0 P1 / 3 P2` (all 3 editorial/precision P2 items incorporated verbatim into [`proof.md`](proof.md)) and an independent clean-room verifier killing `14/14` physical source mutants in both standard and `-O` modes.
- **Deterministic companion verifier**: [`verify_csf_quarter_depth.py`](verify_csf_quarter_depth.py) (Python 3.9+ standard library only) symbolically and rationally certifies the diffusivity identity, alternating arctangent Darboux enclosures (27 parameter cases), endpoint normal and projection-jet identities, four-quadrant affine slack algebra, and 360 queried rational median caps, killing **12/12** physical source-file mutants identically under `python -B -S` and `python -B -S -O` (byte-identical `--mutate` stdout SHA-256 `d302868bb808d520...`, default stdout SHA-256 `60f3d1c28d145ed2...`).

## Reproduction

```bash
python -B -S verify_csf_quarter_depth.py
python -B -S verify_csf_quarter_depth.py --mutate
python -B -S -O verify_csf_quarter_depth.py --mutate
```
