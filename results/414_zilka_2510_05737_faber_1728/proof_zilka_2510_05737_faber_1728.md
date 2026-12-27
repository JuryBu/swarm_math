# Strict Taylor positivity at 1728 for the Faber polynomials of the Miller basis

**Abstract.** The Faber polynomial attached to each level-one Miller basis element has strictly positive Taylor coefficients through its degree at 1728, including its constant term. This proves the zero exclusion in Conjecture 2 of Zilka [1, version 3]. The coefficient formula is the expansion of the classical Duke-Jenkins generating kernel at the elliptic value 1728; we give a direct formal-residue proof.

## Theorem

Write $k=12\ell+k'$, where $k'\in\{0,4,6,8,10,14\}$ and $\ell\ge0$. For $0\le m\le\ell$, the Miller form is characterized by
$$
 f_{k,m}(\tau)=q^m+O(q^{\ell+1})
   =\Delta(\tau)^\ell E_{k'}(\tau) F_{k,m}(j(\tau)),
 \qquad q=e^{2\pi i\tau}.
$$
Here $E_0=1$ and the other Eisenstein series are normalized to have constant term one. Put $D=\ell-m$. In $F_{k,m}(1728+x)=\sum_{r=0}^D c_r x^r$, every $c_r$ is a positive integer. More precisely, write $E_{k'}=E_4^a E_6^b$, using the table
$$
\begin{array}{c|rrrrrr}
 k'&0&4&6&8&10&14\\ \hline
 a&0&1&0&2&1&2\\
 b&0&0&1&0&1&1 .
\end{array}
$$
With $P=\Delta/q$, $h=D-r$, and $B=2r+1+b$, one has for every $0\le r\le D$,
$$
 c_r=[q^h]\,P^{-(\ell-r)}E_4^{2-a}E_6^{-B}
 \ \ge\ \binom{B+h-1}{h}504^h. \tag{1}
$$
In particular $F_{k,m}(t)>0$ for every real $t\ge1728$.

## Proof

Use formal Laurent series in $q$. The level-one identities $j=E_4^3/\Delta$ and $E_4^3-E_6^2=1728\Delta$ give
$$
 U=j-1728=E_6^2/\Delta=q^{-1}+O(1).
$$
For $\theta=q\,d/dq$, Ramanujan's identities $3\theta E_4=E_2E_4-E_6$, $\theta\Delta=E_2\Delta$ give $\theta U=-E_4^2E_6/\Delta$. The table follows from the normalized Eisenstein series in the one-dimensional spaces of weights 8, 10, and 14.

Put $H=q^m/(\Delta^\ell E_{k'})$. Dividing the Miller normalization by $\Delta^\ell E_{k'}=q^\ell(1+O(q))$ yields $H=F_{k,m}(1728+U)+O(q)$. In particular the polynomial is monic of degree $D$. For $r\ge0$ let $\omega_r=-U^{-r-1}dU$. Its order as a multiple of $dq$ is $r-1$; hence a term $O(q)\omega_r$ has zero residue, **including when $r=0$**. The parameter $w=U^{-1}=q+O(q^2)$ gives
$$
 U^s\omega_r=w^{r-s-1}dw,\qquad
 \operatorname{Res}_{q=0}U^s\omega_r=\mathbf 1_{s=r}.
$$
Indeed powers other than $w^{-1}dw$ are exact differentials, whereas $dw/w=dq/q+O(1)dq$. It follows that
$$
 \begin{aligned}
 c_r&=\operatorname{Res}_{q=0}H\,\omega_r
 = [q^0]\frac{q^m}{\Delta^\ell E_{k'}}
       \left(\frac{\Delta}{E_6^2}\right)^{r+1}
       \frac{E_4^2E_6}{\Delta}\\
 &= [q^{\ell-m-r}]\, P^{-(\ell-r)} E_4^{2-a} E_6^{-(2r+1+b)} .
 \end{aligned}
$$

For the remainder assume $0\le r\le D$, so $\ell-r=m+h\ge0$. The three factors on the last line have constant term one and nonnegative integral coefficients: $P=\prod_{n\ge1}(1-q^n)^{24}$, $E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n$, and $E_6=1-T$ with $T=504\sum_{n\ge1}\sigma_5(n)q^n$. Here $\sigma_j(n)=\sum_{d\mid n}d^j$. Since $B\ge1$, the term $\binom{B+h-1}{h}T^h$ in the negative binomial expansion of $(1-T)^{-B}$ contributes exactly the stated lower bound in degree $h$, without cancellation. This proves (1). At $r=D$ the constant coefficient of that product is one; when $D=0$ this gives $F_{k,\ell}=1$. For $x\ge0$ the positive constant term alone now gives $F_{k,m}(1728+x)>0$. $\square$

**Consequences and scope.** For $0\le j\le D$ every derivative $F_{k,m}^{(j)}$ is positive on the closed ray; all higher derivatives vanish. Thus strict increase requires $D\ge1$, and strict convexity requires $D\ge2$. On $\tau=iy$, $y>1$, this excludes zeros of the modular form itself. At $i$ it excludes any zero in excess of those prescribed by $E_{k'}$; for $b=1$ the form still has its forced simple zero. The conclusion is about a real ray, not a complex half-plane or the location of every zero on the boundary arc.

**Relation to the generating kernel and prior literature.** In the notation of Duke and Jenkins [2, Theorem 2], the Miller index in this note is the negative of their index. After the weight-$k$ prefactor is divided out, their kernel is $f_{2-k}(q)/(j(q)-t)$, with $f_{2-k}=\Delta^{-\ell-1}E_4^{2-a}E_6^{1-b}$. Expansion at $t=1728+x$ gives $f_{2-k}\sum_{r\ge0}x^r U^{-r-1}$. Reading its $q^{-m}x^r$ coefficient gives exactly the equality in (1). This explains both the origin of the coefficient formula and why arc estimates are unnecessary; the generating kernel itself is classical and not claimed as new here. Previous zero-location results for Miller-basis Faber polynomials—including Rudnick [3] (fixed degree and large weight), Raveh [4] (the first cusp basis element $m=1$ and thresholded arc localization), and Chiriac and Jorza [5] (asymptotic regimes and degree-ratio growth)—do not give an unconditional exclusion on the closed ray $[1728,\infty)$ for every finite $(k,m)$.

## References

1. A. Zilka, [*Moments of the zeros of Faber polynomials of the Miller basis*](https://arxiv.org/abs/2510.05737v3), version 3, Conjecture 2.
2. W. Duke and P. Jenkins, [*On the zeros and coefficients of certain weakly holomorphic modular forms*](https://www.math.ucla.edu/~wdduke/preprints/serre.pdf), Pure Appl. Math. Q. **4** (2008), 1327-1340, Theorem 2.
3. Z. Rudnick, [*Zeros of modular forms of large weight*](https://doi.org/10.1112/mtk.12244), Mathematika **70** (2024), e12244, §§3.2-3.3.
4. S. Raveh, [*On the zeros of the first cusp form in the Miller basis*](https://doi.org/10.1007/s40993-025-00679-x), Res. Number Theory **11** (2025), 79.
5. L. Chiriac and A. Jorza, [*Zeros of modular forms in the Miller basis*](https://arxiv.org/abs/2605.09731), arXiv:2605.09731 (2026).
