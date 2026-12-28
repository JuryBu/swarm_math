# Alternative Elementary Proofs of Kaygorodov-Khudoyberdiyev-Yusupov (arXiv:2612.38449v1) Conjecture 3 and Disproof of Conjecture 10

## Target Problem & Exact Scope

**Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov (`arXiv:2612.38449v1`, submitted 23 Dec 2026), Question 3, Conjecture 3 (`\label{conj:dim}`), and Conjecture 10 (`\label{conj:almost}`)** (*Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*):

Let $\mathcal{M}_n \subseteq \mathbb{C}^{n^3}$ be the locus of structure-constant tensors of $n$-dimensional (not necessarily associative) complex algebras admitting a multiplicative basis $\{e_0, \dots, e_{n-1}\}$ ($e_i e_j = \lambda_{ij} e_{k(i,j)}$ for an index map $k : \{0, \dots, n - 1\}^2 \to \{0, \dots, n - 1\}$ and scalars $\lambda_{ij} \in \mathbb{C}$), and set $\mathcal{M}_n^{\mathrm{com}} := \mathcal{M}_n \cap \mathcal{C}_n$ and $\mathcal{M}_n^{\mathrm{anti}} := \mathcal{M}_n \cap \mathcal{A}_n$.

- **Conjecture 3 (`\label{conj:dim}`, p. 31)**: For every $n \ge 2$, $\dim \overline{\mathcal{M}_n} = 2n^2 - n$ and $\mathcal{M}_n$ is not Zariski closed; moreover $\dim \overline{\mathcal{M}_n^{\mathrm{com}}} = \frac{3n^2 - n}{2}$ ($n \ge 2$) and $\dim \overline{\mathcal{M}_n^{\mathrm{anti}}} = \frac{3n^2 - 3n}{2}$ ($n \ge 3$), giving anticommutative codimension $\frac{n(n - 1)(n - 3)}{2}$ for $n \ge 4$. (Proposition 37 of the paper proved the upper bounds and settled $n = 2$ and the dimension at $n = 3$.)
- **Conjecture 10 (`\label{conj:almost}`, p. 36)**: Asks whether almost all $n$-dimensional algebras with a multiplicative basis are degenerations of strict multiplicative-basis (magma) algebras ($e_i e_j \in \{e_0, \dots, e_{n-1}\}$).

**Summary of results recorded in this directory**:
1. **Conjecture 3 holds unconditionally for all $n \ge 2$** (and in fact $\mathcal{M}_n^{\mathrm{com}}$ is also non-closed in $\mathcal{C}_n$ for every $n \ge 2$), demonstrated via two self-contained proofs (a cyclic-shift Fourier-free decoupling proof with $2^j - 2^i$ skew weights and commutative ratio-shift degeneration, plus a triangular min-map / star-root elimination proof).
2. **Conjecture 10 fails for every $n \ge 2$**: every finite $n$-element magma generates a $\mathrm{GL}_n(\mathbb{C})$-orbit closure of dimension at most $n^2$, leaving a strict dimension deficit $(2n^2 - n) - n^2 = n(n - 1) \ge 2$ below $\dim \overline{\mathcal{M}_n}$ (and concretely, simple cyclic evolution algebras $e_i^2 = e_{(i+1) \bmod n}$ cannot lie in the orbit closure of any magma algebra, because every magma algebra admits the codimension-$1$ augmentation ideal $\sum c_i = 0$).

## Priority & Attribution Note (`PREEMPTED` by `minimumnz`, 24 Dec 2026)

**External priority concession**: Both Conjecture 3 and Conjecture 10 were resolved earlier on **`2026-12-24T04:42:42Z`** (`13.13` hours prior to this directory's commit `6761cf6b4b2445adc7e59c2d5b22cf16de2362bc` at `2026-12-24T17:50:47Z`) by **`minimumnz`** in Issue `#1` of the authors' companion repository (`https://github.com/khudoyberdiyevabror/MBMath/issues/1`). Full priority for first resolving Conjecture 3 and refuting Conjecture 10 belongs to `minimumnz`. In addition, Henry Chan Jung subsequently published an independent study of multiplicative and quasi-multiplicative basis variety dimensions on `2026-12-25T17:41:47Z` (`https://doi.org/10.5281/zenodo.25637223`). This directory is retained as an archival record of the cyclic-shift $2^j - 2^i$ tangent-kernel proof, the commutative non-closedness witness $B_n \in \overline{\mathcal{M}_n^{\mathrm{com}}} \setminus \mathcal{M}_n$, and the standalone exact integer verification suite.

## Proof

### 1. Tangent-Kernel Reduction to Proposition 37 Upper Bounds

For fixed index map $k$ and admissible scalar subspace $\mathcal{L} \in \{\mathbb{C}^{n^2}, \mathrm{Sym}_n(\mathbb{C}), \mathrm{Alt}_n(\mathbb{C})\}$ (with symmetric $k$ in the latter two cases), the parameterization $\Phi_k : \mathrm{GL}_n(\mathbb{C}) \times \mathcal{L} \to \mathbb{C}^{n^3}$, $\Phi_k(g, \lambda)(u, v) = g(T_k(\lambda)(g^{-1}u, g^{-1}v))$, is invariant under the $n$-dimensional diagonal torus $D = \mathrm{diag}(t_0, \dots, t_{n-1})$, yielding Proposition 37's upper bounds $n^2 + \dim \mathcal{L} - n \in \{2n^2 - n, \frac{3n^2 - n}{2}, \frac{3n^2 - 3n}{2}\}$. At $(I_n, \lambda)$, a tangent vector $(X, \dot{\lambda}) \in \mathfrak{gl}_n(\mathbb{C}) \times \mathcal{L}$ lies in $\ker d\Phi_k$ iff $\dot{\lambda}_{ij}$ matches the $r = k(i, j)$ diagonal equation and $X = (x_{pq})$ satisfies the off-target homogeneous system
$$\lambda_{ij}\, x_{r,\, k(i,j)} = \sum_{p \,:\, k(p,j)=r} \lambda_{pj}\, x_{pi} + \sum_{q \,:\, k(i,q)=r} \lambda_{iq}\, x_{qj} \qquad (\forall\, r \neq k(i,j)). \tag{1}$$
Whenever (1) forces $x_{pq} = 0$ for all $p \neq q$, $\dim \ker d\Phi_k = n$ and $\operatorname{rank} d\Phi_k = n^2 + \dim \mathcal{L} - n$, proving equality of closure dimension.

### 2. Cyclic-Shift Decoupling Proof of Exact Dimensions

Set $k(i, j) = \overline{i + j} := (i + j) \bmod n$ on $\{0, \dots, n - 1\}$. For each nonzero shift $a \in \{1, \dots, n - 1\}$, choosing $r = \overline{i + j + a} \neq \overline{i + j}$ decouples (1) into $n - 1$ independent $n$-variable systems in $v_m^{(a)} := x_{\overline{m+a},\, m}$:
$$\lambda_{ij}\, v_{\overline{i+j}}^{(a)} = \lambda_{\overline{i+a},\, j}\, v_i^{(a)} + \lambda_{i,\, \overline{j+a}}\, v_j^{(a)} \qquad (\forall\, i, j \in \{0, \dots, n - 1\}). \tag{2}$$
- **General and Commutative ($n \ge 2$)**: Take $\lambda_{ij} = 1$ ($\mathbb{C}[\mathbb{Z}_n]$). Then (2) reads $v_{\overline{i+j}}^{(a)} = v_i^{(a)} + v_j^{(a)}$; $i = j = 0$ gives $v_0^{(a)} = 0$, induction gives $v_m^{(a)} = m v_1^{(a)}$, and $n v_1^{(a)} = 0$ forces $v^{(a)} = 0$ in characteristic zero.
- **Anticommutative ($n \ge 3$)**: Take $\lambda_{ij} = 2^j - 2^i$. Setting $i = 0$ gives $v_j^{(a)} = \frac{2^a - 2^j}{2^{\overline{j+a}} - 2^j} v_0^{(a)}$ ($1 \le j \le n - 1$) and $v_a^{(a)} = 0$. If $2a \not\equiv 0 \pmod n$, setting $(i, j) = (a, n - a)$ reduces after canceling $2^{n-a} - 2^a \neq 0$ to $\frac{2 - 2^a - 2^{n-a}}{1 - 2^{n-a}} v_0^{(a)} = 0$, forcing $v_0^{(a)} = 0$. If $2a \equiv 0 \pmod n$ ($n = 2m$, $m \ge 2$, $a = m$), setting $(i, j) = (1, m)$ gives $\frac{2^{m+1}(2^{m-1} - 1)}{2^m - 1} v_0^{(a)} = 0$, again forcing $v_0^{(a)} = 0$.

*(An independent triangular proof using $k(i,j) = \min(i,j)$ and the star-root map is also verified in the companion script.)*

### 3. Non-Closedness of $\mathcal{M}_n$ and $\mathcal{M}_n^{\mathrm{com}}$ ($n \ge 2$) and Disproof of Conjecture 10

Let $A_n = \mathbf{C}(1/2, 0) \oplus \mathbf{0}_{n-2} \in \mathcal{M}_n^{\mathrm{com}}$ have $e_1^2 = e_2$, $e_1 e_2 = e_2 e_1 = \frac{1}{2} e_1$, $e_2^2 = e_2$, and all other products $0$. Under $E_1(t) = t e_1 + e_2$, $E_2(t) = t^2 e_2$, $E_r(t) = e_r$ ($r \ge 3$), sending $t \to 0$ produces $B_n \in \overline{\mathcal{M}_n^{\mathrm{com}}} \subseteq \overline{\mathcal{M}_n}$ with $E_1^2 = E_1 + E_2$, $E_1 E_2 = E_2 E_1 = \frac{1}{2} E_2$, and all other products $0$. Any multiplicative basis $\{w_1, \dots, w_n\}$ of $B_n$ with $w_i = a_i E_1 + b_i E_2 + z_i$ has nonempty $I := \{i : a_i \neq 0\}$ and satisfies $b_{k(i)}/a_{k(i)} = b_i/a_i + 1$ on $I$, impossible on a finite set in characteristic zero. Hence $B_n \in \overline{\mathcal{M}_n^{\mathrm{com}}} \setminus \mathcal{M}_n$.

Finally, each of the $n^{n^2}$ strict magma algebras has $\mathrm{GL}_n(\mathbb{C})$-orbit closure dimension at most $n^2 < 2n^2 - n = \dim \overline{\mathcal{M}_n}$ for all $n \ge 2$, refuting Conjecture 10. Q.E.D.

## Independent Verification

Run with Python 3.9+ standard library only (dual-mode byte-identical stdout, zero stderr):

```bash
python3 -B -S verify_kaygorodov_38449_conj3_conj10.py
python3 -B -S -O verify_kaygorodov_38449_conj3_conj10.py
```

The verifier performs exact Bareiss integer rank checks on the tangent-kernel matrices across general, commutative, and anticommutative cases ($n \le 8$, closed-form numerator signs up to $n = 24$), verifies both algebraic degenerations and the Conjecture 10 dimension gap, and kills `22/22` physical source mutations.

## References

1. Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov, *Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*, arXiv:2612.38449v1 [math.RA], submitted 23 December 2026, https://arxiv.org/abs/2612.38449v1.
2. `minimumnz`, *Conjectures 3 and 10: sharpness of Proposition 37 and a counterexample to strict degeneration*, GitHub Issue #1 in `khudoyberdiyevabror/MBMath`, 24 December 2026, https://github.com/khudoyberdiyevabror/MBMath/issues/1.
3. Henry Chan Jung, *Dimensions of the varieties of algebras with a multiplicative or quasi-multiplicative basis*, Zenodo preprint, 25 December 2026, https://doi.org/10.5281/zenodo.25637223.
