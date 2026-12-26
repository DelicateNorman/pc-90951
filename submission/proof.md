---
title: "Sharp local stability and a diameter test for two-flight variance"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90951"
---

# Results

We use the collision sampling of [PC-90951](https://openrsi.foundation/openrsi-physics/commons/p/PC-090951/). In a smooth strictly convex body $K\subset\mathbb R^3$ of positive principal curvatures, choose a uniform wall point and an inward cosine direction $u=cn+t$ at the inward unit normal $n$. Thus $c$ has density $2c$ on $(0,1)$ and $t$ has uniform azimuth and length $\sqrt{1-c^2}$. Write $L=L(x,u)$ for the chord length from that point. The second length is the specular partner $L^*=L(x,cn-t)$ with probability $p$ and otherwise comes from an independent cosine direction at the same wall point. Write $B_p$ for the variance of the sum divided by twice the squared mean length $\mu^2$. Put
$$
                 \Delta_p=B_p-(1+p)/8 .
$$
The subtracted value is the value on balls.

The proposal [P] computed the second variation in each smooth direction and demonstrated failure of the global inequality at $p=1/3$. A fixed-direction test does not exclude a sequence of increasingly localized or oscillatory deformations. We obtain the following uniform results.

**Theorem 1.** Translate $K$ to have volume centroid zero and scale to volume $4\pi/3$. Let $s$ be its Hausdorff distance to the unit ball. For each fixed $0\le p<p_*=233/683$,
$$
 \inf_{K:\ d_H(K,\mathbb B)=s}\Delta_p(K)
          =\left(\frac9{16}(1-p)+o(1)\right)
                       \frac{s^2}{\log(1/s)}\qquad(s\downarrow0),       \tag{1}
$$
where the infimum is over the normalized bodies above. At $p_*$ the sphere already fails to minimize locally, as it does for $p_*<p\le1$.

In particular the constant in (1) at **one quarter** is $27/64$. No common upper or lower bound on the curvatures is required. We will also show quadratic coercivity in the spherical $H^1$ norm of the radial perturbation.

**Theorem 2.** With arbitrary size and $p=1/4$,
$$
 \frac{\operatorname{diam} K}{\mu}\ge45
       \quad\Longrightarrow\quad
 B_{1/4}\ge\frac5{32}+\frac{16897}{51609600}.                          \tag{2}
$$
The proof uses a polynomial in the directional cosine with a diameter, keeping the specular correlation.

Together these results restrict any violation of the proposed bound to a region bounded away from both balls and degeneration, compact after taking closure in the space of normalized convex bodies. We have no decision of the global question in that region.

# A uniform second-order estimate

Use the quantities of [P],
$$
 f=\frac{\mathbb E L^2}{\mu^2}-\frac98,\qquad
 g=\frac{\operatorname{Var}_x(\mathbb E[L\mid x])}{\mu^2},\qquad
 d=\frac{\mathbb E(L-L^*)^2}{2\mu^2}.
$$
Conditioning on the reflection gives
$$
                  \Delta_p=(1+p)f+(1-p)g-pd .                       \tag{3}
$$
For volume $V$, surface area $S$ and $I=\int_K\int_K |x-y|^{-2}\,dx\,dy$,
$$
             \mu=4V/S,\qquad f=SI/(8\pi V^2)-9/8.                   \tag{4}
$$
Indeed at a fixed direction the projected area element absorbs $c$. Integrating the chord gives the volume. In polar coordinates for the inner integral of $I$, integrate the forward distance over the body, which gives half the chord squared integrated over the projection.

Write the radial function as $1+h(x)$ for $x\in S^2$, and use normalized spherical averages $\langle\cdot\rangle$. Define
$$
 \epsilon=\|h\|_\infty+\|\nabla h\|_\infty,\qquad
 E=\langle h^2+|\nabla h|^2\rangle .
$$
In this section we need only $\epsilon$ small. We first prove
$$
                \Delta_p=Q_p(h)+O\big(\sqrt\epsilon\,E\big),        \tag{5}
$$
where $Q_p$ is the usual second-order coefficient on smooth radial variations. All constants are independent of higher derivatives. The distinction between (5) and the directional expansion will be essential in computing the infimum.

## The marginal term

The volume and area densities are $(1+h)^3/3$ and $(1+h)\sqrt{(1+h)^2+|\nabla h|^2}$. Their Taylor remainders after quadratic terms have integrals $O(\epsilon E)$. For $I$ pull the integrals back to the ball by $z\mapsto z+U(z)$, $U(z)=h(z/|z|)z$. The Jacobian is $(1+h)^3$ and the Lipschitz constant of $U$ is $O(\epsilon)$. For two points $z,w$, let
$$
                     D(z,w)=\frac{|U(z)-U(w)|}{|z-w|}.
$$
Divide the perturbed kernel by the original one and expand the resulting smooth function of $(U(z)-U(w))/|z-w|$ and the two boundary values of $h$, including the Jacobians. The error is bounded by $C\epsilon(D^2+h_z^2+h_w^2)$, with $h_z=h(z/|z|)$. Its integral against the original kernel is $O(\epsilon E)$. In fact the two $h^2$ terms are immediate and
$$
 \int_{\mathbb B}\!\int_{\mathbb B}
       \frac{|U(z)-U(w)|^2}{|z-w|^4}\,dz\,dw
                        \le C\int_{\mathbb B}|\nabla U|^2\le C E .
$$
To see this, put $w=z+a$, use the squared integral bound for the derivative along the segment, and for each fixed $a$ translate $z$ by a fraction of $a$. The translated set is inside the ball by convexity, leaving the integrable kernel $|a|^{-2}$ for $|a|\le2$. These estimates also bound the integrated quadratic terms by $O(E)$ and the linear terms by $O(\sqrt E)$. Thus taking the combination in (4) costs only $O(\epsilon E)$ in the quadratic expansion. The first variation is zero by rotational and scaling invariance.

## Rays, including grazing directions

For the unit sphere use the inward direction $u_0=-cx+t$, with tangent vector $t$ as in Section 1. Put
$$
          r_c=1-2c^2,\qquad y_0=x+2cu_0=r_c x+2ct .
$$
Carry $u_0$ by the shortest rotation taking $-x$ to the actual inward normal at $(1+h(x))x$. Denote the result by $u$ and the final radial coordinate by $y\in S^2$, so that
$$
         (1+h(y))y=(1+h(x))x+Lu .
$$
In particular $|u-u_0|\le C|\nabla h(x)|$. In the product measure of uniform $x$ and the cosine draw we claim
$$
 \|L-2c-b\|_2\le C\sqrt\epsilon\sqrt E,\qquad
           b=\frac{h(y_0)-r_c h(x)}{c}-2t\cdot\nabla h(x).         \tag{6}
$$
We give details to deal with nearly flat or highly curved small patches.

We use the elementary sphere estimate
$$
      |h(v)-h(w)|\le C|v-w|(G(v)+G(w)),\qquad
                  \langle G^2\rangle\le C E,                      \tag{7}
$$
where $G$ may include $|h|+|\nabla h|$. For instance take also the centered maximal function of $|\nabla h|$ over spherical disks. The mean deviation from the average on a disk of radius $r$ is at most $Cr$ times the mean of $|\nabla h|$ there, for small disks by the ball Poincaré inequality in normal coordinates. Comparing means on concentric disks of radii $r/2^j$ and summing gives the estimate from a point to its disk average. Compare the two disk averages at radius the distance between the points by a common enclosing double disk. Large distances are covered by the $|h|$ term. The maximal operator is bounded on $L^2$: the disjoint-ball covering argument gives a weak $L^1$ bound since fivefold disks have bounded area ratio. At level $s$ apply that bound to the part of the input exceeding $s/2$, then integrate the distribution bound against $2s\,ds$.

Taking squared lengths in the endpoint equation gives
$$
 L=-2(1+h(x))x\cdot u+
       (2+h(x)+h(y))\frac{h(y)-h(x)}{L}.                          \tag{8}
$$
The angular chord $|x-y|$ is at most $CL$. The first term in (8) is
$$
     2c+2ch(x)-2t\cdot\nabla h(x)+O(\epsilon|\nabla h(x)|),
$$
by the normal formula, or by rotating in the plane of $x,\nabla h(x)$ through angle $\arctan(|\nabla h|/(1+h))$. Consequently
$$
 |L-2c|\le C(G(x)+G(y)),\qquad |b|\le C(G(x)+G(y_0)).             \tag{9}
$$
Using the ordinary Lipschitz bound instead gives $|L-2c|\le C\epsilon$ uniformly. At the other end let $c'$ be the inward cosine for the reverse flight. Then $|c-c'|\le C\epsilon$ by the same uniform estimate there.

The true flux law uses the actual area density instead of the uniform $x$ law, changing weights by $1+O(\epsilon)$. End reversal preserves this true law by projecting both ends to the plane perpendicular to the direction. The sphere law also has this property. Thus all three $G$ terms in (9) have $L^2$ norm $O(\sqrt E)$. Restricted to $c<\sqrt\epsilon$, their norms are $O(\sqrt{\epsilon E})$. For $G(y)$ use reversal and $c'\le\sqrt\epsilon+C\epsilon$, and for $G(y_0)$ use sphere reversal. The small-cosine region therefore satisfies (6).

On $c\ge\sqrt\epsilon$ we have $|y-y_0|\le C(|L-2c|+|h(x)|+|\nabla h(x)|)$ by normalizing the endpoint vector. In the last term of (8) first replace $2+h(x)+h(y)$ by $2$, at cost bounded by $C\epsilon(G(x)+G(y))$. Then
$$
 \left|\frac{2(h(y)-h(x))}{L}-\frac{h(y_0)-h(x)}{c}\right|
           \le C\frac{\epsilon}{c}(|L-2c|+|y-y_0|).
$$
Here $|h(y)-h(x)|\le C\epsilon L$ and $h$ is $C\epsilon$-Lipschitz. Combining with (9) proves (6).

The conditional mean is therefore $4/3+\mathbb E[b\mid x]$ up to the error in (6). The mirror difference is $b-b^*$ up to twice that error, with the same frame for both directions. Since $\|b\|_2=O(\sqrt E)$ by (9), taking the variance and squared difference, and replacing the true density and $\mu$ by their sphere values, costs $O(\sqrt\epsilon E)$. For the variance, subtract the constant $4/3$ first. Together with (4) this proves (5).


# Spectrum and coercivity

Let $h_j$ be the spherical harmonic components, $\Lambda_j=j(j+1)$, $H_j=\sum_{i=1}^j i^{-1}$ and $P_j(1)=1$ for the Legendre polynomials. Write
$$
         Q_p(h)=\sum_{j\ge1} q_j\,\langle h_j^2\rangle .
$$
The modes do not mix by rotation invariance, and constants give zero by scaling. The coefficients, as in [P, Sections 4–7], are
$$
\begin{aligned}
 T_j&=2\int_{-1}^1\frac{1-P_j(2z^2-1)}{1-z}\,dz,\\
 f_j&=\tfrac9{16}(\Lambda_j+2-4H_j),\qquad
 g_j=\tfrac9{16}\left(\tfrac2{2j+1}-\tfrac23\right)^2,\\
 d_j&=\tfrac9{32}(4\Lambda_j-16+T_j),\qquad
 q_j=(1+p)f_j+(1-p)g_j-pd_j .
\end{aligned}                                                     \tag{10}
$$
For clarity we verify the coefficients for a harmonic with mean square one. Under volume preservation the area has relative quadratic coefficient $\Lambda_j/2-1$. Regularize the inverse-square kernel by adding a positive constant to the denominator. In the quadratic term of $I$ all contributions other than variation of both radial endpoints together are independent of degree by rotation invariance and the volume constraint. They cancel the mixed contribution at degree one, since translating the ball does not change $I$. Hence after removing the regularization the difference is
$$
   4\pi^2\int_{-1}^1\frac{P_j(z)-z}{1-z}\,dz=-8\pi^2(H_j-1).
$$
The identity follows by integrating $(P_{j-1}-P_j)/(1-z)=(P_j'+P_{j-1}')/j$. Passage to the limit is justified by the volume pullback bounds of Section 2, valid also with the regularization. Since $I(\mathbb B)=4\pi^2$, (4) gives $f_j$.

For $g_j$, average (6) in azimuth and then in $c$, using $2\int_0^1 P_j(1-2c^2)\,dc=2/(2j+1)$ from the Legendre generating function. For $d_j$, let $y_\pm=r_c x\pm2ct$. By the addition formula the rotational average of the squared difference $[h(y_+)-h(y_-)]^2$ equals $2(1-P_j(2r_c^2-1))$. The corresponding average of $[h(y_+)-h(y_-)]\,t\cdot\nabla h(x)$ is $4c(1-c^2)P_j'(r_c)$ by differentiating the correlation in $x$ with the endpoints fixed. Thus in the average of $(b-b^*)^2$ the endpoint contribution is $T_j$, the mixed term is $-8\int_{-1}^1(1+z)P_j'(z)\,dz=-16$ and the gradient term is $4\Lambda_j$. This verifies (10).

We have $q_1=0$, $q_2=(233-683p)/200$. Also $T_3=32/3$, and for every $j$,
$$
                 0\le T_j\le16H_j.
$$
Indeed bound the squared endpoint difference by twice the sum of the squared differences through $x$ and rotate. In particular
$$
             q_j=a_p\Lambda_j+O(\log(j+1)),\qquad
                         a_p=\tfrac9{16}(1-p).                    \tag{11}
$$
For $p\le p_*$ all degrees $j\ge3$ give strict positivity. At $j=3$ this follows from (10). For $j\ge4$, $32q_j/9$ is bounded below by
$$
              (2-2p)\Lambda_j+4+20p-(8+24p)H_j .
$$
It is positive at $j=4,p=p_*$ and increases with $j$ for $p\le p_*$, with its minimum in $p$ at $p_*$. Thus for $p<p_*$,
$$
              q_j\ge c_p(1+\Lambda_j)\quad(j\ge2),\qquad c_p>0.    \tag{12}
$$

For normalized bodies $s=\|h\|_\infty$ follows from $(1-s)\mathbb B\subset K\subset(1+s)\mathbb B$ and the converse Hausdorff bound for these inclusions. The support plane at $(1+h(x))x$ has distance at least $1-s$ from the center. By the radial normal formula this gives $\epsilon=O(\sqrt s)$. Normalization of volume and centroid gives
$$
           |\langle h\rangle|+|\langle xh\rangle|
                                      \le C\langle h^2\rangle ,
$$
by expanding the third and fourth radial powers. Thus the $H^1$ norm squared in degrees zero and one is $O(E^2)$, and (5), (12) prove
$$
                         \Delta_p\ge c'_p E                        \tag{13}
$$
for sufficiently small $s$ when $p<p_*$. All constants in (13) work simultaneously for all the allowed shapes at those distances.

# Sharp Hausdorff cost

## Lower estimate

Take an extremum $x_0$ of $|h|$. Write $M=\log(1/s)$ and $\delta=\sqrt s/M$. Average $h$ with a smooth nonnegative rotationally symmetric probability kernel supported in the cap of radius $\delta$ about $x_0$. Its average differs from $h(x_0)$ by $O(\sqrt s\,\delta)=o(s)$. Choose the kernel by rescaling a fixed smooth radial bump in geodesic coordinates. On degree $j$ the averaging operator multiplies evaluation at $x_0$ by a scalar $\beta_j$, with
$$
                 |\beta_j|\le\min\{1,C/(\delta^2\Lambda_j)\}
                           \quad(j\ge1).
$$
Indeed apply the average to $P_j(x\cdot x_0)$, bounded by one, and use the spherical Laplacian once by parts. The $L^1$ norm of the Laplacian of the kernel is $O(\delta^{-2})$ by rescaling. Degrees zero and one contribute only $O(s^2)$ by normalization. Using the diagonal addition formula in normalized spherical area and Cauchy-Schwarz gives
$$
  (s-o(s))^2\le Q_p(h)
                  \sum_{j\ge2}\frac{(2j+1)\beta_j^2}{q_j}.
$$
By (11)–(12) the sum through $1/\delta$ is at most $(2/a_p)\log(1/\delta)+O_p(1)$, as the errors in replacing $q_j$ by $a_p\Lambda_j$ are summable here. The remaining sum is $O_p(1)$ by the decay of $\beta_j$. Hence the full bound on the sum is $(M/a_p)(1+o(1))$. Equations (5) and (13) now give the lower estimate in (1).

## Realizing the constant

For $b>0$ small take the smooth radial perturbation
$$
                h_b(x)=b\log\frac{2}{20b+1-x_3}.
$$
It gives positive curvatures. In fact with $y=1-x_3$, $|\nabla y|^2=y(2-y)$, $\|\nabla^2 y\|\le1$, so
$$
 \|\nabla^2h_b\|\le \frac b{20b+y}+\frac{2by}{(20b+y)^2}<1/5 .
$$
The numerator of the second fundamental form for radial function $r$ is $r^2 I+2\nabla r\otimes\nabla r-r\nabla^2r$, positive for this choice. Equivalently the homogeneous gauge $|z|/r(z/|z|)$ has nonnegative Hessian away from zero by the same tangent matrix, and is convex on lines through zero.

Direct integration gives
$$
\begin{aligned}
 \|h_b\|_\infty&=b\log(1/b)+O(b),\qquad
        \langle h_b^2\rangle=O(b^2),\qquad \|\nabla h_b\|_\infty=O(\sqrt b),\\
 \langle|\nabla h_b|^2\rangle
   &=\frac{b^2}{2}\int_0^2\frac{y(2-y)}{(20b+y)^2}\,dy
                      =b^2\log(1/b)+O(b^2).
\end{aligned}
$$
Apply (5) **before** normalizing. The contribution of $q_j-a_p\Lambda_j$ to $Q_p$ is $o(b^2\log(1/b))$: split at a large fixed degree, using the $L^2$ bound below it and the small relative error in (11) above it. The centroid and the scale change are both $O(b)$ by the $L^2$ bound, so after normalization the Hausdorff distance is still $s_b=b\log(1/b)+O(b)$. Translation and dilation leave the statistic unchanged. Therefore
$$
             \Delta_p\sim a_p b^2\log(1/b)\sim a_p s_b^2/\log(1/s_b).
$$
The distances $s_b$ depend continuously on $b$ and extend to zero at $b=0$. All sufficiently small positive distances occur by the intermediate value theorem, with $b\to0$. This proves (1).


# The borderline probability

Take a spheroid $x_1^2+x_2^2+(1+\tau)x_3^2\le1$ with $\tau$ close to zero. We obtain
$$
       \Delta_p=\frac{233-683p}{9000}\tau^2
                   +\frac{353p-143}{6300}\tau^3+O(\tau^4).        \tag{14}
$$
At $p=p_*$ the cubic coefficient is $-257/71715$. Positive $\tau$ therefore disproves local minimality at the endpoint. For larger probabilities the quadratic term suffices.

Here is an exact expansion procedure. Use height parameter $z=\sqrt{1+\tau}\,x_3$, weight $w=\sqrt{1+\tau z^2}$ and $A=\int_0^1 w\,dz$. Symmetry allows $0\le z\le1$. The height density is $w/A$, and $\mu=4/(3A)$. For azimuth $\phi$ the two lengths are
$$
 L_\pm=\frac{2cw}{1+\tau U_\pm^2},\qquad
 U_\pm=\frac{-\sqrt{1+\tau}\,zc\ \pm
             \sqrt{1-z^2}\sqrt{1-c^2}\cos\phi}{w}.
$$
Indeed $U_\pm$ are the vertical direction components, and intersection with the quadratic boundary gives the lengths. Write $\mathbb E_0$ for cosine and azimuth averaging at fixed $z$. The three normalized moments are obtained by integrating
$$
           \mathbb E_0 L_+^2,\qquad \mathbb E_0 L_+L_-,\qquad
                            (\mathbb E_0 L_+)^2
$$
against $9Aw\,dz/16$. Through degree three in $\tau$ they give respectively
$$
\begin{aligned}
 9/8+\tau^2/40-3\tau^3/140,\qquad
 9/8-3\tau^2/40+23\tau^3/420,\qquad
 1+\tau^2/1125-2\tau^3/1575 .
\end{aligned}
$$
Expand the denominators by geometric series and $w$ by the binomial formula. Odd azimuth powers disappear, $\cos^{2i}\phi$ averages to $\binom{2i}{i}4^{-i}$, $c^j$ to $2/(j+2)$ and the $dz$ integral of $z^j$ is $1/(j+1)$. This leaves rational arithmetic, reproduced in the accompanying code. The expansions are uniform on the compact parameter domain. Weighting these three terms by $1,p,1-p$ and subtracting $2+(1+p)/8$ gives (14).

# A directional test away from the ball

Let $\mathbb E$ include wall and direction sampling, and use its real $L^2$ inner product. Write $P$ for conditional expectation given the wall point, $R$ for specular pairing and $\ell=L/\mu-1$. Then
$$
          B_{1/4}=\langle\ell,T\ell\rangle,\qquad
                        T=I+R/4+3P/4 .
$$
Here brackets with two arguments denote this inner product. The operator $T$ has eigenvalues $2,5/4,3/4$ on functions of the wall point, the remaining even directions and the odd directions under $R$. Thus for any test function $\xi$ of the direction alone,
$$
 B_{1/4}\ge2\langle\ell,\xi\rangle-\langle\xi,T^{-1}\xi\rangle
            =2\langle\xi\rangle_{\rm dir}-\mathbb E_x N(x),      \tag{15}
$$
where the directional average on the right is **uniform** over the full sphere. Indeed $\mathbb E[L\xi]/\mu=\langle\xi\rangle_{\rm dir}$ by projection, and writing $\xi_o=(\xi-R\xi)/2$ gives
$$
         N(x)=2P\xi+\tfrac45P(\xi^2)+\tfrac8{15}P(\xi_o^2)
                                      -\tfrac3{10}(P\xi)^2 .
$$
The inequality follows by completing the square.

Fix a diameter direction $e$, put $z=u\cdot e$ and choose
$$
        \xi=-3/10+(8/5)z^2-3z^4-z^6/2+(26/5)z^8 .
$$
For $h=|n\cdot e|$ we have
$$
       2\langle\xi\rangle_{\rm dir}=88/315,\qquad
       N(x)\le11789/163840+(61/40)h .                            \tag{16}
$$
We give a polynomial certificate. In computing even powers write $z=hc+\sqrt{1-h^2}\,t_1$, where $t_1$ is one component of the tangent vector. Its sign is reversed in $R\xi$ and odd powers of $t_1$ vanish in $P$. For $i,j\ge0$ the required moments are
$$
          P(c^{2i}t_1^{2j})=
              \frac{i!j!}{(i+j+1)!}\frac{\binom{2j}{j}}{4^j}.
$$
This gives a polynomial $N(h)$ of degree at most sixteen with $N(0)=11789/163840$. Put $D(h)=(N(h)-N(0))/h$. On each of the two halves substitute $h=(b+y)/2$, $b=0,1$, obtaining $\sum_{j=0}^{15}a_{bj}y^j$. The largest of the 32 rational numbers
$$
          \sum_{j=0}^i a_{bj}\binom{i}{j}/\binom{15}{j},
                           \quad b=0,1,\quad 0\le i\le15
$$
is $35786216136259/23482368000000<61/40$. These are the Bernstein coefficients on $0\le y\le1$, so their maximum bounds $D$. The code includes the finite certificate.

For diameter length $D_0$ let $A_e$ be the area of the perpendicular projection. Its chord length function is concave, nonnegative and attains $D_0$. Its superlevel set at height $sD_0$ has area at least $(1-s)^2 A_e$ by contraction about a maximizing point. Hence $V\ge D_0 A_e/3$. By projection on both sides,
$$
                  \mathbb E_x h=2A_e/S\le 3\mu/(2D_0).
$$
For $D_0\ge45\mu$ this gives $\mathbb E_x h\le1/30$. Substitution in (15)–(16) proves (2).

Under the normalization of Theorem 1 the isoperimetric inequality gives $\mu\le4/3$, so every violating body has diameter below 60. Its centroid is at the origin. Blaschke selection and volume continuity therefore give a compact closure of this class among convex bodies with nonempty interior. Theorem 1 excludes a whole neighborhood of the unit ball. Neither of these steps assumes any classification of energy minimizers.

# Reference

- [P] X. Zhang and Z. Cui, [Does a sphere minimize two-flight timing variance when one reflection in four is specular?](https://github.com/OpenRSI-Foundation/physics-commons/issues/8520), [pinned technical note](https://github.com/DelicateNorman/cosine-echo/blob/07a2f7fef3f29df282defb508fbbb62724d43aa1/proof.md), especially Sections 1–7.

