# Half-specular vacuum ducts: exact short-tube optimum and the long-tube limit

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90362 | 19 December 2026 | Partial solution for review

## 1. Results

Use exactly the class in [1]. Let $D\subset\mathbb R^2\times[0,L]$ be a compact convex body of volume $\pi L$, with piecewise $C^2$ boundary (finitely many regular patches and seams of area zero), with both end sections of positive area. Write $|D_z|=\pi R(z)^2$. Inject uniformly on the bottom with angular probability $(v\cdot n)_+\,d\Omega/\pi$ for the inward normal $n$. At each side hit use a fresh cosine draw or specular reflection with equal probabilities, independently. Stop at the first subsequent end hit. Write
$$
 C(D)=R(0)^2\,\Pr_D(\text{exit at }L),\qquad C_L=C(B_1\times[0,L]).
$$

**Theorem 1.** For $0<L\le 1/2$,
$$
                         C(D)\le C_L .
$$
The inequality is strict for nonconstant $R$. There is no assumption on slice shapes or centers, no bound on individual areas and no requirement of equal end areas.

**Theorem 2.** As $L\to\infty$,
$$
 C_L=\frac8L+O\!\left(\frac{\log L}{L^2}\right),\qquad
 0\le \sup_D C(D)-C_L=O\!\left(\frac{\log L}{L^2}\right).
$$
More precisely, uniformly over the class, with $E=L^{-1}\int_0^L(R-1)^2dz$,
$$
 C(D)\le\frac{8}{L(1+3E/2)}+
                   O\!\left(\frac{\log L}{L^2}\right). \tag{1}
$$
In particular any sequence of ducts matching the optimal leading term must have $E\to0$. A strict improvement on the cylinder at large $L$ would require $E=O((\log L)/L)$.

The exact comparison for general $L>1/2$ remains open here. The diffuse theorem of [1] weights the two ends of each crossing interval. With specular reflections the relevant radii include intermediate cuts, so we instead control all of them. For short tubes the key is the flux loss between unequal disks. For long tubes bounded variation makes the intermediate radii locally interchangeable in an integrated estimate.

\newpage
## 2. Comparison kernel

We use the reduction in [1, §§1–5], summarized with its argument here. Set
$$
 h(d)=\left(\frac{2}{\sqrt{4+d^2}+d}\right)^2,\quad
 p_j=\frac{j}{2^{j+1}}\quad(j\ge1),\quad
 H(d)=\sum_{j\ge1}p_j h(d/j).
$$
The $p_j$ sum to one. For a pair $s,t\in[0,L]$ put $z_i=s+(t-s)i/j$ and $d=|s-t|/j$ within a term of order $j$. For every probability $\nu$ on $[0,L]$,
$$
 C(D)\le\iint\sum_{j\ge1}\frac{p_j}{j}\sum_{i=1}^j
      V_d(R(z_{i-1}),R(z_i))\,d\nu(s)d\nu(t), \tag{2}
$$
where $V_d(r_1,r_2)$ is the ordinary straight-flight flux across centered disks,
$$
 V_d(r_1,r_2)=\frac{S-\sqrt{S^2-4r_1^2 r_2^2}}{2},
 \qquad S=r_1^2+r_2^2+d^2 . \tag{3}
$$
This is nondecreasing in either radius. In particular $V_d(r,r)=r^2 h(d/r)$. The cylinder right hand side is $\iint H(|s-t|)\,d\nu(s)d\nu(t)$, and equals $C_L$ at the probability $\mu$ in §3.

**Why (2) holds.** Let caps always re-emit by the cosine law. In stationary flux, ordinary hits have measure surface area divided by $\pi$, with the usual cosine angles. Projection preserves the associated ray measure, and both reflection rules preserve incidence flux. Seams and grazing events have zero measure, also at any finite hit index. Retain all cap hits and all side redraws. The resulting transition kernel $T$ is reversible with respect to $\lambda$, the same surface measure reduced by half on the sides: reverse a flight with intervening mirrors and include the retention factors at both ends. Almost sure return to the caps from stationary cap starts follows by recurrence.

As in the diffuse Dirichlet principle [2, Proposition 3.3], $C(D)$ is the minimum of $\frac12\int(F(x)-F(y))^2\,d\lambda(x)T(x,dy)$ for cap values zero and one. Indeed the hitting probability is harmonic on the side, hence orthogonal in energy to zero-cap variations. Its energy reduces by stationarity to the lower-cap integral of the probability to reach the upper cap next, allowing intermediate retained side hits. This proves reciprocity as well; in particular $C(D)\le\min(R(0)^2,R(L)^2)$.

Use side value $F(x)=\nu([0,z(x)])$. Expanding the square gives the $\nu\otimes\nu$ average of upward retained-transition flux spanning the two cuts (take interior limits at caps). Interior levels have no side area. For a single straight leg between levels separated by $d>0$ the corresponding flux is the integral of
$$
 \frac{d^2}{\pi^2(d^2+|x-y|^2)^2}
$$
over the two slices by projected solid angle and convex visibility. Riesz rearrangement bounds it by centered disks, giving (3) by disk integration [1, §4]. At a repeated level the flux is that section's normalized area.

\newpage

## 3. Moving cuts and cylinder measure

Mark every ordinary hit independently with probability $1/2$. Side marks cause redraws; cap marks have no effect. A block of $j$ legs between marks occurs with frequency $2^{-j-1}$ per ordinary hit. A cap inside a block splits retained transitions. Within the block, for $s<t$, assign leg $i$ the moving cuts $z_{i-1},z_i$. In any upward retained transition spanning $s,t$, some leg starts below its assigned first cut and reaches or exceeds its second: compare the successive hit heights minus the moving cuts. Different spanning transitions use disjoint legs. This count allows reversals.

Each conditioned leg still has ordinary flux, since the prescribed hit rules preserve it, even with unmarked cap redraws. Thus counting successes and summing over blocks gives (2); use symmetry for $s>t$, repeated cuts on the diagonal, and take limits for end cuts. In the cylinder a success is equivalent to one spanning transition in the following counting sense. The axial step between successive side hits is constant until a redraw, by preservation of axial velocity and circular chord length; any cap truncation can only shorten the step. A successful leg exceeds the moving-cut step, so tracing back full steps gives a start below $s$ or at the bottom cap, and tracing forward gives a finish above or at $t$ or at the top cap. No second success can occur in that transition. Thus the axial test has exactly the displayed cylinder energy.

**Constant potential.** There is a symmetric probability $\mu$ on $[0,L]$ with
$$
 \int H(|s-t|)\,d\mu(t)=C_L\quad(0\le s\le L),\qquad
 w:=\mu(\{0,L\})\ge1-\tfrac12 L\log 2 . \tag{4}
$$
Indeed $h'(0+)=-1$, $h'(\infty)=0$, and
$$
 h''(d)=1-\frac{d(d^2+6)}{(d^2+4)^{3/2}}\in(0,1]\qquad(d\ge0).
$$
So $H'(0+)=-1/2$ and $H''(|x|)$, using ordinary derivatives at positive arguments, is an even probability density bounded by $\sum p_j/j^2=(\log 2)/2$. Add independent increments of this law with overshoots clipped to the interval. Jumps larger than $L$ couple all starts, giving a unique stationary probability $\mu$, necessarily symmetric. Its interior density is the convolution with $H''(|x|)$, giving the atom bound. Its potential has zero second derivative in the open interval: the cusp contributes $-\mu$ and cancels the convolution. Thus it is constant by symmetry.

This constant is the minimum energy: every bounded-variation axial competitor has a signed increment of mass one, and its difference from $\mu$ has zero cross term by constant potential and nonnegative energy. Axial steps are dense in the axial side $L^2$ space, energy is continuous there by stationarity, and rotational averaging cannot increase the cylinder energy. Finally $H(d)\ge1-d/2$ by convexity, hence $C_L\ge 1-L/4$ since $\mathbb E|s-t|\le L/2$ for two independent draws from the same law (integrate twice the product of the distribution function and its complement).

\newpage
## 4. A radius envelope for short ducts

Assume $L\le1/2$. By (4), $w\ge4/5$ (use $\log 2<4/5$). If either end radius is less than $\sqrt{7/8}$ we have strict inequality by reciprocity and $C_L\ge7/8$. Otherwise put
$$
 R(0)=1-a+q,\quad R(L)=1-a-q,\quad X(z)=1-2z/L.
$$
By Brunn–Minkowski, $R$ is concave and continuous up to the endpoints (use compactness there for upper semicontinuity). The average of $R$ is at most one since the average of $R^2$ is one. Integrating its chord gives $a\ge0$, with equality only if $R$ is constant. Thus
$$
 a+|q|\le1-\sqrt{7/8}<1/15.
$$
For an interior $z$, integrate the two chords through $z$ to get
$$
 1\ge \tfrac12\big[R(z)+(z/L)R(0)+(1-z/L)R(L)\big].
$$
In particular
$$
 R(z)\le 1+qX(z)+a\,Y(z),\qquad
 Y(z)=\begin{cases}-1&z=0,L,\\ 1&0<z<L.\end{cases} \tag{5}
$$
Use this envelope in (2), with $\nu=\mu$. Keeping the actual endpoint values will be essential.

For one step let the two envelope radii be $m+u,m-u$ where $m=1+b$. Thus $m\ge14/15$, $|u|\le1/15$. Directly from (3),
$$
 V_d(m+u,m-u)=V_d(m,m)
   -u^2\left(\frac{2\sqrt{4m^2+d^2}}{\sqrt{4u^2+d^2}+d}-1\right).
$$
At $d=u=0$ take the whole subtracted term to be zero. As a function of $m$, $V_d(m,m)$ has derivative $2v(d)$ at one, $v(d)=1-d/\sqrt{4+d^2}$, and second derivative $2-2d^3/(4m^2+d^2)^{3/2}\le2$. Consequently
$$
 V_d(m+u,m-u)\le h(d)+2v(d)b+b^2-k_j u^2,\qquad
 (k_1,k_2,k_3,k_4)=(13/5,29/5,8,10), \tag{6}
$$
and take $k_j=0$ for $j>4$. Indeed $d\le1/(2j)$, and for $j=1,2,3,4$,
$$
 \frac{56}{15(1+k_j)}-\frac1{2j}\ge\sqrt{\frac4{225}+\frac1{4j^2}}.
$$
Both sides are positive and the differences of squares are $376/18225$, $66/7225$, $292/18225$, $38/3025$. For later indices even the first index bound suffices.

\newpage

## 5. Averaging the intermediate cuts

Draw independent $s,t$ from $\mu$, then $j$ with weights $p_j$, then $i$ uniformly from $1,\ldots,j$. Use bars for averages over the two ends of step $i$, and $\Delta$ for half the first value minus half the second. By (5),
$$
 b=q\bar X+a\bar Y,\qquad u=q\Delta X+a\Delta Y .
$$
Reflecting both draws about the center reverses every $X$ and preserves $Y,d$. Thus the mixed terms vanish in both squares and $\mathbb E[v(d)\bar X]=0$.

**The linear term.** At fixed $j$, average $\bar Y$ over the steps. If both draws equal the same end, the result is $-1$, with $v=1$. For opposite ends it is $1-2/j$. These events have probability $w^2/2$ each. With just one end draw the result is $1-1/j$, otherwise one. Since $0<v\le1$, multiplication by $v$ can increase the average only in the opposite-end case at $j=1$ (the repeated end is unchanged); the increase there is at most $L/2$. Using $\sum p_j/j=1/2$ and $p_1=1/4$ gives
$$
 \mathbb E[v(d)\bar Y]\le
  1-w^2-(2w-w^2)/2+w^2L/16
  \le 1-4/5-8/25+1/32=-71/800.
$$
Together with $a^2\mathbb E\bar Y^2\le a/15$ this costs at most $-133a/1200$ in (6). Here and below the unused negative square in $a$ may be dropped.

**Endpoint imbalance.** Let $V=\int X^2d\mu\ge w$. With $\lambda_i=(i-1/2)/j$, one has
$$
 \bar X=(1-\lambda_i)X(s)+\lambda_i X(t),\qquad
 \Delta X=(X(s)-X(t))/(2j).
$$
Independence and symmetry give $\mathbb E[(\Delta X)^2\mid j]=V/(2j^2)$ and
$$
 \mathbb E[\bar X^2\mid j]
 =V j^{-1}\sum_i\big((1-\lambda_i)^2+\lambda_i^2\big)
 =V\left(\frac23-\frac1{6j^2}\right).
$$
Thus the coefficient of $q^2$ is at most
$$
 V\left(\frac23-\sum_{j=1}^4 p_j\frac{1+3k_j}{6j^2}\right)
 =-\frac{217}{11520}V.
$$
The constant part of (6) averages to $C_L$ by (4). We obtain
$$
 C(D)\le C_L-\frac{133}{1200}a-\frac{217}{11520}Vq^2 .
$$
This proves Theorem 1. We need no assertion about equality among constant-area profiles.

\newpage

## 6. Long ducts, uniformly in the profile

Here $L\ge2$. Concavity and volume give $\max R\le\sqrt3$: integrate the square of the tent from zero at the ends to the maximum (one leg if the maximum is at an end). Hence the total variation of $R$ is at most $2\sqrt3$. Set $r=\max(R,1/2)$, $w(z)=r(z)^{-3}$, and $Z=\int_0^L w(z)\,dz$. The tangent at one gives
$$
 w\ge 1+3(1-R),\qquad Z\ge L(1+3E/2), \tag{7}
$$
since the clipped value 8 exceeds that tangent for $0\le R\le1/2$, and the average of $R^2$ is one.

Use $d\nu=w\,dz/Z$ in (2). For $s,t$ set $b=\max_{[s,t]} r$ (use the interval in either order), $l=|s-t|$, and $G(b,l)=b^2H(l/b)$. By monotonicity, replacing all radii in the sum by $b$ bounds it by $G(b,l)$. Two useful estimates are
$$
 \int_{\mathbb R}G(b,|x|)\,dx=8b^3,\qquad
 G(b,l)\le\min(3,117/l^2). \tag{8}
$$
In fact $\int_0^\infty h(x)dx=4/3$ by $x=2\sinh t$, and $h(x)\le\min(1,1/x^2)$; also $\sum jp_j=3$ and $\sum j^2p_j=13$.

The logarithmic derivative of $b^2 h(l/(bj))$ with respect to $\log b$ is between 2 and 4, by direct differentiation. Thus on $[1/2,\sqrt3]$ the derivative in $b$ of $G$ is bounded by eight times the majorant in (8). Since $r^{-3}$ is bounded and Lipschitz there,
$$
 w(s)w(t)G(b,l)
 \le w(s)^2G(r(s),l)+O\big(\operatorname{osc}_{[s,t]}r\big)\min(3,117/l^2).
$$
For each $l$, $\int_0^{L-l}\operatorname{osc}_{[s,s+l]}r\,ds\le2\sqrt3\,l$ by integration against the variation measure. Hence the double integral of the error is $O(\log L)$, with an absolute constant. By (8) the main integral is at most $8\int w(s)^2r(s)^3ds=8Z$. Dividing by $Z^2$ proves (1). The clipping makes the constants independent even of the smaller aperture.

\newpage
## 7. Matching the cylinder and checking the bounds

For the cylinder the uniform trial in (2) gives $C_L\le 8/L$. To bound in the other direction use (4). For any subinterval $I$ of length at most one, evaluation at any point of $I$ gives
$$
 H(1)\mu(I)\le C_L\le 8/L.
$$
Let $T(x)=\int_x^\infty H(t)\,dt$. By (8), $T(x)=O(1/(1+x))$ for $x\ge0$. Integrating (4) against Lebesgue measure in $s$ yields
$$
 L C_L=8-\int\big(T(t)+T(L-t)\big)d\mu(t)
        =8-O\big((\log L)/L\big)
$$
by summing over unit intervals from either end. This proves Theorem 2, including the necessity statements by comparing with (1) and using boundedness of $E$.

**What the estimates do not decide.** The short-duct argument uses a large stationary mass on the end planes and the high cost of mismatched radii over short steps. The long-duct estimate has an additive error and cannot rule out small improvements at finite lengths. Neither calculation assumes a uniform bound on the number or curvature of the smooth patches.

**Checks.** The auxiliary code checks the two-radius identity, the Taylor bound, rational constants, step weights and the kernel integral. A second calculation evaluates the original root formula with certified elementary inequalities and sums over finite pairs, independently checking the averaging convention. This is not a simulation-based inference or a finite test of all ducts.

## References

[1] X. Zhang and Z. Cui, [Physics Commons PC-90362, proposal #3360](https://github.com/OpenRSI-Foundation/physics-commons/issues/3360), December 2026. [Is the round cylinder the best vacuum duct?](https://github.com/DelicateNorman/convex-knudsen-ducts/blob/9b5f91c62dc9443455a2e6c830a983afd9e8ab85/proof.md), §§1–7. Source of the mixed-path bound, disk computation, cylinder law and earlier diffuse result. We use the classical Riesz rearrangement inequality as in its §4.

[2] F. Comets, S. Popov, G. M. Schütz and M. Vachkovskaia, [Knudsen Gas in a Finite Random Tube: Transport Diffusion and First Passage Properties](https://doi.org/10.1007/s10955-010-0023-8), 2010. [Preprint](https://arxiv.org/pdf/1004.1206v1), §2 and Proposition 3.3. We apply the energy argument to the retained-hit chain, not a diffusion approximation.
