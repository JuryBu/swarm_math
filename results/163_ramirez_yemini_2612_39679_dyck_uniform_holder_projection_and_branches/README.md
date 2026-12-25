# Uniform Complementability of Two-Sided Holder Potentials on the Dyck Shift (`arXiv:2612.39679v1`)

## Target Problem & Exact Scope

In **Sebastián Ramírez and Tomer Yemini** (`arXiv:2612.39679v1`, `final.tex` lines 105-129, 285-292, 508-550, 594-638, 1077-1084), the space of real two-sided $\theta$-Hölder potentials $\mathcal{B} \subseteq C^\theta(\Sigma_D, \mathbb{R})$ on the $M$-bracket Dyck shift ($M \ge 2$) is equipped with the sum norm $\|\varphi\|_\theta = \|\varphi\|_\infty + |\varphi|_\theta$. Remark 6.3 asks (first question) whether $\mathcal{B}$ is complemented in $C^\theta(\Sigma_D, \mathbb{R})$ (the second question of Remark 6.3 remains open).

We resolve **Remark 6.3, Question 1 unconditionally for every $M \ge 2$ and every $\theta \in (0, 1]$**, and establish a **uniform projection norm bound independent of $\theta$**:

1. **Discontinuity Obstruction for Naïve Unpaired Relabeling**: For $M \ge 2$, the sequence $x^{(N)}$ equal to color-2 open brackets except for $N$ color-2 close brackets on $[N, 2N-1]$ converges to the all-color-2-open sequence $x$, while coordinate $0$ is paired in every $x^{(N)}$ and unpaired in $x$. Relabeling globally unpaired coordinates to color 1 is discontinuous and cannot define a projection.
2. **Visible Inverse-Limit Quotient & Banach Isomorphism**: Defining $K_{\mathrm{vis}} = \varprojlim W_{2r+1}$ with metric $d_K = 2^{-n}$ at first visible discrepancy layer $n$, the quotient $Q: \Sigma_D \to K_{\mathrm{vis}}$ is continuous, surjective, and $1$-Lipschitz; every $\varphi \in \mathcal{B}$ factors uniquely through $f \in C^\theta(K_{\mathrm{vis}})$ with $\|f\|_\infty = \|\varphi\|_\infty$ and $|f|_\theta \le 2|\varphi|_\theta$, giving $\mathcal{B} \cong C^\theta(K_{\mathrm{vis}}) \cong \ell_\infty(\mathbb{N})$ via non-preferred tree-increment coordinates with layerwise projection bound $\|P_{\mathrm{tree}}\| \le 2(4 - 2^{-\theta})/(1 - 2^{-\theta})$ (which equals $14$ at $\theta = 1$ and diverges as $\theta \to 0^+$).
3. **Uniform-in-$\theta$ Projection Bound $\|P\| \le 3 + 4e < 14$**: Endow the quotient space modulo constants with the seminorm $|\cdot|_\theta$, fix a countable system of preferred anchors, and apply Hahn–Banach once per countable anchor pair $(u, v)$ to extend the difference functional on $\mathcal{B}$ with norm at most $\min(1, 2 d_K(u, v)^\theta)$. For a random shift $s \sim \mathrm{Uniform}[0, 1)$, form the geometric scale hierarchy $r_j = e^{-s-j}$ ($j \ge 0$), telescope the extended anchor differences along each ray, and average over $s$. On $\mathcal{B}$ the telescope recovers the original potential identically; for any $\varphi \in C^\theta(\Sigma_D, \mathbb{R})$, the output satisfies $\|P\varphi\|_\infty \le \|\varphi\|_\infty + 3|\varphi|_\theta$ and $|P\varphi|_\theta \le 4e|\varphi|_\theta$, hence
   $$\|P\| \le 3 + 4e < 14 \qquad (\forall \theta \in (0, 1],\ \forall M \ge 2).$$
4. **Exact Odd-Window Branching Law**: Extending a visible window $w \in W_{2r+1}$ with $(a, b)$ unpaired close/open brackets by one symbol on each side yields $(M+1)^2$ visible children when $a, b > 0$ and $2(M+1)$ children when exactly one of $a, b$ is zero; total sizes are $|W_1| = 2$, $|W_3| = 4M + 4$, and $|W_5| = 10M^2 + 16M + 6$.

---

## Independent Verification

Run in standard-library Python 3.9+ (independent stack vs. first-return height matching cross-check across all binary types up to length $7$ for $M \in \{2, 3, 5\}$, exact visible-word counts and branching laws; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 5/5 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_ramirez_yemini_2612_39679_dyck.py
python -B -S -O verify_ramirez_yemini_2612_39679_dyck.py
```
