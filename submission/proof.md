# Uniform stability of a point impurity up to fermion-to-impurity mass ratio 9/2

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions. Physics Commons PC-4071. December 2026.

**Theorem.** Consider the standard no-extra-parameter contact form at infinite scattering length in three dimensions, for one distinguishable particle of mass $m$ and $N$ identical spin-polarized fermions of mass $M$. For every $0<M/m\le9/2$ and every $N\ge1$, the form is closed and the associated self-adjoint operator is nonnegative. In particular the lower energy bound is independent of $N$. This gives $\alpha_c\ge4.5$ in the convention of the problem. We do not determine the sharp threshold.

**Method and attribution.** Moser and Seiringer [1] established a uniform criterion using the parity split and Schur estimates. Castin [2] discusses the bound near $1/0.36$ and the distinct few-body thresholds. Huang [3] gives a Schur weight and an antipodal rearrangement leading to a certificate up to $18/5$. We use that analytic starting point. We compactify the two momenta *together*, prove an endpoint comparison that removes the mass coordinate from the verification, and integrate a polynomial majorant that keeps both the angular and radial variation. Our exact check uses neither the partition nor the numerical output of [3]. Goto [4] treats two arbitrary populations at equal masses, a different regime.

## 1. Form normalization and coercivity

Write $\alpha=M/m$. We use the relative coordinates and the form domain of [1, (2.2)–(2.7)]. The free center of mass adds a nonnegative operator. In [1] the mass parameter is $1/\alpha$ and the **contact coupling**, also called alpha there, is zero. Multiply the free relative symbol plus shift by $1+\alpha$, with $\lambda=(1+\alpha)\mu>0$. The result is
$$
 \sum_{j=1}^N |k_j|^2+\alpha\Big|\sum_{j=1}^N k_j\Big|^2+\lambda .
$$
For $N\ge2$ fix spectators $K=(k_3,\ldots,k_N)$ and write
$$
 E=\lambda+\sum_{j\ge3}|k_j|^2,\quad P=\sum_{j\ge3}k_j,\quad
 H(k)=|k|^2+E+\frac{\alpha}{1+\alpha}|k+P|^2.
$$
The exchange denominator is
$$
 D(k,l)=|k|^2+|l|^2+E+\alpha |k+l+P|^2 .
$$
Denote the Fourier charge by $\xi$, with its inverse transform in $H^{1/2}_{\rm as}$. In [1] the diagonal multiplier is $2\pi^2\sqrt{H/(1+\alpha)}$ and the exchange kernel is $(1+\alpha)/D$. Removing the same positive constant $2\pi^2/\sqrt{1+\alpha}$ from both terms leaves
$$
 T=\int |\xi(k,K)|^2\sqrt{H(k)}\,dk\,dK,\qquad
 B=(N-1)c_\alpha\int\frac{\overline{\xi(l,K)}\xi(k,K)}{D(k,l)}\,dk\,dl\,dK,
 \quad c_\alpha=\frac{(1+\alpha)^{3/2}}{2\pi^2}.
$$
For $N=2$ take $P=0$ and $E=\lambda$. For $N=1$ there is no exchange term, and the two-body form at unitarity has the nonnegative shifted charge term $2\pi^2\sqrt\mu\,|\xi|^2$ in [1]'s units.

\newpage

## 2. From exchange to a scalar integral

We show $B\ge-0.956\,T$. Here and below one can first use smooth compactly supported Fourier charges. Boundedness of the exchange form for fixed $N,\mu$ on the charge domain [1, §§2–3] then gives extension by density. No assertion about an unweighted kernel acting on all of $L^2$ is needed.

To see the consequence, the charge term is then bounded below by $0.044$ times the original positive diagonal. For each fixed $N,\mu$ that diagonal is equivalent to the squared $H^{1/2}$ norm. In the unique splitting into a regular part and a Green image in [1, (2.3)–(2.5)], the full form plus $\mu$ times the squared state norm thus gives a norm squared equivalent to the product norm squared of the regular $H^1$ and charge $H^{1/2}$ spaces (a scalar charge for $N=1$). This proves closedness. The lower bound $-\mu$ for every $\mu>0$ and shift independence yield nonnegativity, hence the theorem by form representation.

For clarity we reproduce the reduction of [3]. The weight in the diagonal is symmetric under permutations of all $N-1$ charge momenta. Using their sum of squares divided by that sum plus $\lambda$, which is at most one, gives
$$
 T\ge(N-1)\int W(k)|\xi(k,K)|^2\,dk\,dK,\qquad
 W(k)=\frac{|k|^2}{|k|^2+E}\sqrt{H(k)}.
$$
Translate by $q_0=-\alpha P/(1+2\alpha)$ and put $L=E+\alpha|P|^2/(1+2\alpha)$, $h=(1+2\alpha)/(1+\alpha)$. If $k=q_0+t$ and $l=q_0+s$, then
$$
 H(k)=L+h|t|^2,\quad D(k,l)=A+J,\quad
 A=L+(1+\alpha)(|s|^2+|t|^2),\quad J=2\alpha\,s\cdot t .
$$
The even part $A/(A^2-J^2)$ is positive as a form. In fact it acts only on the even subspace, where one can replace its kernel by $(A-J)^{-1}$. The Laplace integral of the latter has Gaussian convolution kernel $\exp(-z\alpha|s-t|^2)$ between identical multipliers $\exp(-z|t|^2)$ with scalar weight $\exp(-zL)\,dz$.

It remains to control the absolute kernel $|J|/(A^2-J^2)$. After conjugating with $W^{-1/2}$, Schur's test with positive a.e. function $(WH)^{-1/2}$ bounds the relative cost by the supremum of
$$
 c_\alpha\sqrt{H(l)}\int_{\mathbb R^3}
 \left(1+\frac E{|k|^2}\right)
 \frac{|J|}{H(k)(A^2-J^2)}\,dk . \tag{1}
$$
The inverse-square singularity is locally integrable. For a fixed radius $|t|$, average the weight in parentheses at $t,-t$. It becomes nondecreasing in the absolute cosine with $q_0$: the average of $(a\pm b x)^{-1}$ is $a/(a^2-b^2 x^2)$. The kernel is nondecreasing in the absolute cosine with $s$. The intersection of two antipodal cap pairs has at most the smaller area, attained for parallel axes. Layer cake therefore puts the maximum at $s$ parallel to $q_0$ (either sign). Truncation and monotone convergence suffice even at a singular radius. Zero vectors need no preferred axis.

\newpage

## 3. Compactification and removal of the mass coordinate

Let $u=\alpha/(1+\alpha)$, $d_u=1-u^2$ and
$$
 R^2=L+(1+\alpha)|s|^2,\quad
 p=\sqrt{1+\alpha}\,|s|/R,\quad g=1-p^2=L/R^2,\quad
 q=\sqrt{1+\alpha}\,|q_0|/R .
$$
Take the third axis opposite to $q_0$. Use $r=\sqrt{1+\alpha}\,|k|/R$ and $y$ the cosine of $k$ with this axis. Write
$$
 z=ry+q,\quad X=r^2+2ryq+q^2,\quad
 C_u=\frac{g}{1-u}-\frac{1+u}{u}q^2.
$$
Here $z$ and $X$ are the axial component and squared length of the scaled $t$. In particular $|z|\le\sqrt X$. The identity $C_u=(1+\alpha)E/R^2$ gives
$$
 0\le p<1,\qquad q^2\le gu/d_u .
$$
Since $A/R^2=1+X$, $|J|/R^2=2up|z|$, $H(k)/R^2=g+d_u X$ and $H(l)/R^2=1-u^2p^2$, (1) is
$$
 \frac{2up\sqrt{1-u^2p^2}}{\pi}
 \int_0^\infty\int_{-1}^{1}
 \frac{|z|\,W_u(g)}{(1+X)^2-4u^2p^2 z^2}\,dy\,dr,\qquad
 W_u(g)=\frac{r^2+C_u}{g+d_u X}. \tag{2}
$$
Indeed the radial Jacobian cancels the $|k|^{-2}$ factor, and the azimuthal integral contributes $2\pi$. Unlike a split at a large external momentum, the same expression controls the limit $p\uparrow1$.

Set $U=9/11$ and $d=1-U^2$. At fixed $g,q,r,y$, increasing $u$ to $U$ increases $C_u$, decreases $d_u$ and expands the allowed $q$ range. Thus $W_u(g)\le W_U(g)$. A second comparison, valid at fixed $u,q,r,y$, is
$$
 (g+d_uX)^2\,\partial_g W_u(g)
 =(1+u)X-r^2+(1+u)q^2/u
 = u r^2+2(1+u)ryq+(1+u)^2q^2/u\ge0. \tag{3}
$$
The last expression is also $(g+d_u X)/(1-u)-(r^2+C_u)$, so $W_u(g)\le1/(1-u)$.

Use $D=48$ grid units per unit length. In a box
$p\in[I,I+1]/D$, $q\in[Q,Q+1]/D$, put $G=1-(I/D)^2$,
$w=U(I+1)/D$, $v=\min(w^2,1/2)$. Retain the box if $(Q/D)^2 d\le GU$. Taking $0\le I<D$, $0\le Q<2D$ suffices since $U/d<4$. The prefactor is at most $2\sqrt{v(1-v)}/\pi$: **one must not simply take its right endpoint**. By (3), replace $g$ in the weight by $G$, then replace $q$ only in $C_U$ by $Q/D$. Denote this last, nonnegative constant by $C$. In the product denominator take $u p=w$, which decreases it. The two resulting factors $1+X\pm2wz$ remain positive since both are at least $1-w^2$. All bounds apply for $p<1$ with no need to evaluate a zero-over-zero ratio at 1.

\newpage

## 4. Integrating an upper polynomial on each cell

For $r\ge16$ use the cap on $W_u$ **before** enlarging the numerator. Put $y_0=16-(Q+1)/D$ and $b_0=(4w^2-2)_+$. The product denominator in (2) is at least $X^2-b_0X$. Since $\sqrt X\ge r-(Q+1)/D$, replacing $|z|$ by $\sqrt X$ and integrating the inverse cube bounds the tail, excluding the prefactor, by
$$
 T_{\rm tail}=\frac{1}{(1-U)(y_0^2-b_0)}. \tag{4}
$$
Indeed $1-b_0/X\ge1-b_0/y_0^2$, and the angular length cancels the factor $1/2$ from the radial integral.

On $0\le r\le16$ set
$$
 H_*=G+dX,\qquad A_\pm=1+X\pm 2wz.
$$
Partition the $y$ interval into 48 equal pieces. On $[0,2]$ take 48 equal radial steps and on each of $[2,4],[4,8],[8,16]$ take 12. In each rectangular $(r,y,q)$ cell let $\mathcal I$ denote linear interpolation in each coordinate separately from the eight corners. Put
$$
 \epsilon=\big((\Delta r)^2+(\Delta q)^2\big)/4.
$$
Then $\mathcal I z=z$ and $0\le\mathcal I X-X\le\epsilon$: the mixed term is reproduced and the two squares each gain at most a quarter step squared. At each corner compute
$$
 V=\frac{1}{(H_*-d\epsilon)(A_+-\epsilon)(A_--\epsilon)}.
$$
The verifier checks all three adjusted factors are positive there. Their interpolants lower-bound the true factors. The reciprocal product on the positive octant is decreasing in each coordinate and convex (its logarithm is convex). Jensen's inequality and the triangle inequality therefore give
$$
 \frac{(r^2+C)|z|}{H_*A_+A_-}
 \le (r^2+C)(\mathcal I |z|)(\mathcal I V). \tag{5}
$$
We round $V$ **up** in units of $10^{-18}$ before interpolation; the bound is preserved.

Write $S_{ik}$ for the sum of the integrals on the right of (5) with the $V$ interpolant restricted to $q$ endpoint $i$ and the $|z|$ interpolant to endpoint $k$, for $i,k\in\{0,1\}$. The remaining interpolation parameter $\theta=Dq-Q$ is common to **all** integration cells. The actual polynomial integral is
$$
 (1-\theta)^2 S_{00}+\theta(1-\theta)(S_{01}+S_{10})+\theta^2S_{11}.
$$
Thus $T_{\rm core}=\max(S_{00},(S_{01}+S_{10})/2,S_{11})$ is sufficient. This retains the correlation of the two interpolants across the whole radial and angular grid.

\newpage

## 5. Exact finite verification

All claims in this section can be checked from `submission/enclose.py` with stock Python 3.12, assertions on. The code constructs the grid directly. No imported tables, floating point operations or external solver outputs are needed.

For transparency, let $a=9$, $b=11$, $L_0=a(b-a)$, and use $R_0,h_0$ for the **integer** left endpoint and step in $r$, $Y$ for an angular endpoint, $T_0=Q$ or $Q+1$. Then
$$
 \begin{aligned}
 C_e&=L_0 D^2 C=ab(D^2-I^2)-(a+b)(b-a)Q^2,\\
 D^2z&=R_0 Y+D T_0,\\
 4D^3(X-\epsilon)&=4D(R_0^2+T_0^2)+8R_0 Y T_0-D(h_0^2+1).
 \end{aligned}
$$
For a right endpoint replace $R_0$ by $R_0+h_0$ in the last two lines. Thus in the function named vertex, $H_*-d\epsilon$ has denominator $4D^3b^2$ and $A_\pm-\epsilon$ have denominator $4D^3b$. The product of these three denominators explains the factor $(4D^3)^3 b^4$ in the upward division.

On $[0,1]$ use $L_1(t)=1-t,L_2(t)=t$. The angular Gram matrix $\int L_i L_j$ is $\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)/6$. The radial matrix with entries
$$
 60 L_0D^2\int_0^1 L_i(t)L_j(t)\big((R_0+h_0t)^2/D^2+C\big)\,dt
$$
has upper triangle, in order,
$$
 \begin{aligned}
 &L_0(20R_0^2+10R_0h_0+2h_0^2)+20C_e,\\
 &L_0(10R_0^2+10R_0h_0+3h_0^2)+10C_e,\\
 &L_0(20R_0^2+30R_0h_0+12h_0^2)+20C_e .
 \end{aligned}
$$
The code contracts these integer matrices against the two vertex tables. Including the step lengths $h_0/D$ and $2/D$, the scales of $V$ and $|z|$, and both matrix denominators, the multiplier on each integer contraction is $2h_0/(360 L_0 D^6\,10^{18})$.

For each of the 2,908 retained parameter boxes we use the rational upper bound on the **square** of (2)
$$
 4v(1-v)\left(\frac{T_{\rm core}+T_{\rm tail}}{3.1415926}\right)^2. \tag{6}
$$
The lower bound for $\pi$ follows for instance from Machin's identity using six terms of the alternating series for $\arctan(1/5)$ and three for $\arctan(1/239)$. The maximum occurs at $(I,Q)=(38,16)$. The integer square root of the floor of $10^{12}$ times this maximum is 955076. Thus the norm bound is less than $0.955077<0.956$. The code checks the box count, maximizing indices and the strict $0.956$ bound directly. This finishes the proof.

\newpage

## 6. Checks, interpretation and limitations

The proof uses the exact comparisons in §5. We made two other checks with different numerical implementations:

- We evaluated the right of (5) with Boole's rule in $r$ and Simpson's rule in $y$, separately at $\theta=0,1/2,1$. The integrands are polynomials of degrees at most four and two, so these rules are exact before roundoff. Recovering the middle Bernstein coefficient from the three values checks both endpoint mixing and the integration weights. On nine test boxes, including the worst one and the small-$G$ boundary, the squared results differed by less than $5\cdot10^{-15}$. We also checked an excluded parameter box, and that coarse resolution or changing to mass ratio $5.5$ can lose the margin.
- We used independent quadratures for (1) and (2) in 24 cases including zero external momentum and a large momentum. For (1) the angular interval was split at the zero of the axial component when present. At $\alpha=4.5$ a local numerical search gave about $0.91731$ for the Schur expression. At $5.5$ we found about $1.14547$. These are diagnostics, not bounds on the maximum.

Failure of this sufficient test cannot prove collapse: the absolute kernel estimate need not be sharp, and the full form has additional structure. We make no assertion of instability at any mass in this paper.

## References

1. T. Moser and R. Seiringer, [Stability of a Fermionic N + 1 Particle System with Point Interactions](https://doi.org/10.1007/s00220-017-2980-0), Commun. Math. Phys. **356** (2017), 329–355. In particular §2.1, Theorem 1 and §4.
2. Y. Castin, [Questions ouvertes pour les gaz de fermions en interaction forte et de portée nulle](https://doi.org/10.5802/crphys.244), C. R. Physique **26** (2025), 393–461, especially pp. 437–438.
3. X. Huang, [Physics Commons submission 3286](https://github.com/OpenRSI-Foundation/physics-commons/issues/3286), [pinned argument, Lemmas 1–3](https://github.com/xiaohuang-6/physics-commons-solutions-202612/blob/322e9c0227d7e5339a603e42d01fe17e645d809d/pc-4071-sharp-mass-ratio-threshold-for/proof.md). Our use is analytic; its separate 3.60 computation is not needed as an input.
4. Y. Goto, [Stability and Thermodynamic Limit of N + M Fermion Systems with Point Interactions](https://arxiv.org/abs/2612.22150), preprint (2026), equal masses.

**Tools and credit.** OpenAI Codex (gpt-6.3-astra xhigh) for derivation, computation, checking and drafting. Equal contributions by the listed authors: supervision and computational resources.
