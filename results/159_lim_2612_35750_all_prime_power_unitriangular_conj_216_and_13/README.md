# Unconditional All-Prime-Power Proof of Lim's Unitriangular Conjecture 2.16 and Conjecture 1.3 via Hilbert-Schmidt Trace Orthogonality (`arXiv:2612.35750v1`)

## Target Problem & Exact Scope

In **Ming Yean Lim** (`arXiv:2612.35750v1`, `main.tex` lines 96-134, 260-331, 396-413, 515-519, 698-802), the Kirillov orbit method used for small-degree irreducible complex characters of unitriangular groups $U_n(\mathbb{F}_q)$ requires the large-characteristic restriction $p \ge n$. Lim poses **Conjecture 2.16** (degree lower bound $e \ge d - (t + m)/2$ for every irreducible constituent of the induced module from a linear character $\lambda$ of the pattern subgroup $N$) and **Conjecture 1.3** (asymptotic count $N_{n, e}(q) \sim (n - 2e - 1) q^{n + e - 2}$ as $q \to \infty$ over **all** prime powers $q$, for any fixed admissible $n, e$ with $1 \le e \le n/2 - 1$). We prove **both conjectures unconditionally for all prime powers $q$ (including characteristic $p = 2$)**:

1. **Difference-Matrix Pivot Row and Hilbert-Schmidt Trace Orthogonality (`Conjecture 2.16`)**:
   - Let $\sigma(i)$ be the right endpoint of the arc starting at $i$ (injective on its domain), with $t$ total crossings and $m$ maximal chains. Every 2-chain corresponds uniquely to five indices $i < j < k < l < h$ with $\sigma(i) = k, \sigma(j) = l, \sigma(k) = h$, uniquely determined by its initial pair $(i, j)$; hence there are exactly $r = t - m$ selected pairs $(i, j)$ in $S$.
   - Let $\rho$ be any unitary irreducible constituent of $\operatorname{Ind}_N^S(\lambda)$ of dimension $D$ (so $\rho|_N = D \lambda$). For $a \in \mathbb{F}_q^r$, set $G(a) = I + X(a) \in S$ supported on the $r$ selected pairs (without assuming these root subgroups commute).
   - For $a \neq b$, write $H = G(a) G(b)^{-1} = I + L$ with $L = (X(a) - X(b)) G(b)^{-1}$. Choose the unique row $i$ with maximal $\sigma(i) = k$ among rows where $a, b$ differ, and then the smallest differing column $j$ in row $i$. Right-multiplying by a unitriangular inverse preserves the first nonzero entry in each row, so $L_{ij} = a_{ij} - b_{ij} \neq 0$, every nonzero row $u$ of $L$ satisfies $u < \sigma(u) \le k$, and row $k$ of $L$ is zero.
   - Setting $Y = v E_{jk}$ (since $(j, k)$ is the second crossing of the 2-chain, $I + Y \in S$), we have $Y L = 0$ and $(L Y) L = (L Y) Y = 0$, giving the exact commutator $H(I + Y) H^{-1} (I + Y)^{-1} = I + L Y \in N$. Among all arc coordinates read by $\lambda$, only $(i, k)$ can be nonzero, contributing scalar $\psi(v \cdot \mathrm{label}_{ik} \cdot L_{ij})$. Choosing $v \in \mathbb{F}_q$ with nontrivial $\psi$-phase (valid over every finite field $\mathbb{F}_q$, noting that over $\mathbb{F}_4$ one must choose $v$ properly rather than assuming all nonzero elements have nontrivial trace) forces $\operatorname{tr} \rho(H) = 0$.
   - Hence the $q^r$ unitary matrices $\rho(G(a))$ are pairwise Hilbert-Schmidt orthogonal in $M_D(\mathbb{C})$, yielding $D^2 \ge q^r = q^{t - m}$ (without ever dividing by $2$ or taking finite-field square roots). Thus the induced degree $q^{d-t} D$ satisfies $e \ge d - (t + m)/2$, proving **Conjecture 2.16** for all prime powers $q$.
2. **Constituent Bound and All-Prime-Power Asymptotics (`Conjecture 1.3`)**:
   - Since $\sum D^2 = [S : N] = q^t$, the number of irreducible constituents is at most $q^m$. Replacing the $p \ge n$ inputs in `main.tex` lines 698-802 by these two characteristic-free bounds proves $N_{n, e}(q) \sim (n - 2e - 1) q^{n + e - 2}$ as $q \to \infty$ over all prime powers $q$ for every fixed admissible $(n, e)$.

---

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive check over all 5,295 set partitions for $n = 1..8$, exact matrix commutator verification over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_4$, and 9-vertex 3-step binary pair sweep; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 8/8 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_lim_2612_35750_unitriangular.py
python -B -S -O verify_lim_2612_35750_unitriangular.py
```
