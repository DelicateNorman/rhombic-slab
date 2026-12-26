# Can one concave cap describe plastic collapse?

**A clamped rhombus with diagonal ratio two under uniform pressure**

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions / 26 December 2026 / Newly posed problem

## 1. One question and three loads

Take the open rhombus $\Omega=\{(x,y):|x|+2|y|<2\}$. Its side is $\sqrt5$. The plate is rigid and perfectly plastic in bending, with unit capacity for either sign of each principal bending moment. Ignore membrane forces and transverse shear deformation. Divide pressure times side squared by the moment capacity.

For a transverse velocity $u$, positive downwards, write $V=\int u$ for work at unit pressure and $J=|D^2u|_*(\mathbb R^2)$ for the variation of the Hessian with the nuclear norm (sum of absolute eigenvalues). Extend by zero. Define the clamped coefficient
$$
     K=\inf\{5J/V:u\in C^\infty_c(\Omega),\ V>0\}.
$$
Thus $J$ in this formula is simply the integral of the matrix norm. There is **no sign condition** in the open plate.

Let $C$ be the infimum of the same ratio for continuous polyhedral caps: on a closed convex polygon $P\subset\overline\Omega$ with interior, $u$ is a nonzero concave piecewise affine function vanishing on $\partial P$; elsewhere it is zero. Use finite pieces. Let $T$ restrict these to pyramids of arbitrary convex polygonal base, with a single apex projecting anywhere inside the base.

**Question. Is $K=C$?** The limiting value counts, even if there is no optimal finite pattern. Does the moving slab need a more complicated shape than a single concave graph cut off at zero?

**Results for review.** In this normalization,
$$
  61.06514<K\le C<61.34859<61.58958<T<61.58962. \tag{1}
$$
The full-plate pyramid gives 75. Optimizing the base and apex cannot close the gap to the explicit cap. We derive a finite approximation with error control for $C$ and a complete hierarchy of static certificates for $K$. Neither settles equality.

\newpage

## 2. What work must a mechanism pay?

With the square (Johansen) criterion $-I\preceq M\preceq I$, the support function at a symmetric curvature matrix $H$ is $\|H\|_*$. Diagonalize $H$ and choose the signs independently in its principal frame. This is the equal-capacity case of [1, §2.2]. It differs from both von Mises and Tresca.

For a continuous piecewise affine displacement, the gradient jump along a fold is normal to it. The Hessian there is the signed normal slope change times $n\otimes n$ times length measure. Integrating by parts on every face proves this, without any vertex atoms. Hence $J$ charges length times absolute slope change, **including a jump to the stationary exterior**. A simple support would change this accounting.

Any continuous polyhedral competitor vanishing outside $\overline\Omega$ gives an upper bound on $K$ if $V>0$. Indeed first replace $u(x)$ by $u(x/r)$, $0<r<1$ (here $x$ is a planar position). Its volume is $r^2V$ and in two dimensions $J$ is unchanged. Smooth by a nonnegative unit-mass mollifier of sufficiently small support. This preserves volume, does not increase $J$ by the triangle inequality, and produces an admissible smooth function. Let $r\uparrow1$. This also works with any integrable compactly supported function whose distributional Hessian is a finite measure supported in $\overline\Omega$, with the function zero outside it.

For a cap the interior jumps are all nonpositive in the Hessian, whereas the outer jumps are nonnegative. The total trace is zero, by testing the distribution against a smooth cutoff identically one near the support. Consequently
$$
        J=2D,\qquad D=\int_{\partial P}g\,ds,\qquad
        g=-\partial_n u\quad\text{from inside},\qquad
        5J/V=10D/V. \tag{2}
$$
Here $n$ points out. Along each open side $g$ is a positive constant: a touching plane is zero on that side line, and of several such planes only the least steep can be active inside. For the pyramid $(1-|x|/2-|y|)_+$, the quadrant has $D=5/2$, $V=1/3$, giving 75.

The identity depends on the signs of the curvature. Applying it to a general velocity would assume away the difficulty in the question.

\newpage

## 3. Exact lower certificate

A bounded symmetric field $M$ satisfying the yield condition and
$$
              \operatorname{div}\operatorname{div}M=-p
                    \quad\text{in }\mathcal D'(\Omega)
$$
gives $K\ge 5p$ by testing against smooth velocities. No boundary traction conditions are needed in this clamped problem.

Set $s=x/2,t=y$ in the first quadrant. On $s,t\ge0$, $s+t\le1$ use the degree-$m$ Bernstein basis
$$
  B_{ij}=\frac{m!}{i!j!(m-i-j)!}s^it^j(1-s-t)^{m-i-j}.
$$
Use coefficients $(A_{ij},B'_{ij},E_{ij})/d$ for $(M_{xx},M_{xy},M_{yy})$, ordered first by increasing $i$ and then increasing $j$. They are stored as integer triples; below write $H=B'$. The nonnegative weights sum to one. It suffices at each triple to check
$$
 d\pm A,\ d\pm E\ \ge0,\qquad (d\pm A)(d\pm E)\ge H^2
$$
with matching signs. These are exact semidefinite tests, including singular endpoints.

Reflect the diagonal entries evenly in each coordinate and the mixed entry oddly in each. Require $H=0$ on the two index axes, $A_{1j}=A_{0j}$ and $E_{i1}=E_{i0}$ wherever both terms occur. Thus the first normal derivative of the relevant diagonal component vanishes at the seam. The mixed derivative contributes no seam measure: the odd component vanishes along the whole axis, as does its tangential derivative there. Equivalently, differentiating first in $x$ gives no atom, and the resulting trace across $y=0$ is zero. These one-variable integrations also preclude an extra force at the origin.

Write $\Delta_i,\Delta_j$ for forward differences. Differentiating the Bernstein expansion twice gives the following test at every $i+j\le m-2$:
$$
  \Delta_i^2 A +4\Delta_i\Delta_j H+4\Delta_j^2 E=-b.
  \tag{3}
$$
Indeed $\partial_x=\partial_s/2$, and the mixed term occurs twice. Then $5p=5m(m-1)b/(4d)$.

\newpage

## 4. Exact upper certificate and cross-checks

In a quadrant the input is a list of integer triples $(c,a,b)$, $c>0$, $a,b\ge0$. Put
$$
 u(x,y)=\max\{0,\min_i(c_i-a_i|x|-b_i|y|)\}
$$
in the rhombus and zero outside. The inner minimum is concave. Intersect all the nonnegative half-planes with the quadrant triangle. On any surviving segment of the oblique side the minimum must vanish throughout. At a singleton test the value. On a segment require a plane identically zero there: finitely many nonzero affine restrictions could only account for finitely many zeros. Testing just the original vertices can miss a positive middle.

Clip this footprint again for each plane $f$, retaining the cell where $f$ is least. Ignore zero-area cells and forbid duplicate planes. Integrate over signed triangles from zero to consecutive vertices $X,Y$ using
$$
  \det(X,Y)\,[f(0)+f(X)+f(Y)]/6 .
$$
The signed fan works also for cells missing the origin, by cancellation or the polygon moment formulas. For a counterclockwise outer zero edge, add $a\,dy-b\,dx$ to $D$; this is $g$ times length. The common quadrant multiplicity cancels in (2).

**Results.** The files checked by [check.py](check.py) give

- $m=320,\ d=40000000000000,\ b=19142677484$. All 51,681 coefficient matrices obey yield and all 51,040 equations (3) hold. The lower bound is $61.06514117396$.
- The 49 planes in the quadrant are active. Their exact quotient is strictly between $61.3485880623$ and $61.3485880624$.

[audit.py](audit.py) independently scatters each barycentric monomial through pairs of physical gradients and tests yield by the eigenvalue discriminant. For the cap it finds intervals on individual lines, counts the internal slope jumps (including the axes), and checks equality to the outer work. For volume it sums projected face area times plane intercept divided by three, by the divergence theorem on the solid under the graph with vector field $(x,y,z)/3$. Axis faces have zero flux. Both exact quotients agree. This second geometry implementation is a diagnostic for the supplied data, not a general degeneracy handler.

\newpage

## 5. Why polynomial lower certificates are complete

This property concerns the unrestricted coefficient $K$. Take the subspace of integrable symmetric fields of the form $D^2u$, $u\in C_c^\infty(\Omega)$. The linear functional sending this Hessian to $-(K/5)\int u$ is well defined, since no nonzero affine function is compactly supported. By the definition of $K$, changing the sign of $u$ as needed, its norm is at most one in the integral nuclear norm. Hahn–Banach and $L^1$ duality give a bounded moment tensor of operator norm at most one with double divergence $-K/5$. Average its reflection transforms (conjugating by the reflection matrices) to impose the parity of §3.

For any desired small loss, evaluate the tensor at $rx$, $r<1$ close to one, now on a larger rhombus. Double divergence acquires a factor $r^2$. Smooth with a sufficiently small radial mollifier. The new field has the same constant double divergence near the closed original rhombus and satisfies the bound by convexity. Multiply by a factor slightly below one to leave strict slack.

Approximate the smoothed field on the closure in $C^2$ by polynomials. For example cut it off smoothly outside a neighborhood, convolve with a narrow Gaussian, then truncate the entire Taylor series on the compact set. Average for parity again. The residual
$$
             R=-p-\operatorname{div}\operatorname{div}M
$$
for the desired scaled pressure is polynomial, even in both coordinates and uniformly small. Add to $M_{yy}$ the polynomial
$$
                  \int_0^y (y-t)R(x,t)\,dt .
$$
The path stays in the rhombus. This preserves both parities and uses at most $\|R\|_\infty/2$ of slack.

Finally the Bernstein coefficients of a fixed polynomial at elevated degree $m$ converge uniformly to its values at $(i/m,j/m)$ in the simplex coordinates. For the monomial $s^a t^b$ the coefficients are $(i)_a(j)_b/(m)_{a+b}$ by multinomial expansion, using falling factorials. The error is $O(1/m)$ for these fixed exponents. The slack therefore gives strict coefficient inequalities. The balance and seam equalities form a rational linear space, including the pressure variable. Rational points are dense there by elimination. Clear denominators. This proves that the supremum over the integer certificates in §3 equals $K$.

\newpage

## 6. Reducing the cap problem by symmetry

Reflection averaging of velocities works for $K$, but a sum of two caps need not be a cap. Instead take the convex polytope
$$
                 B=\{(x,y,z):(x,y)\in P,\ 0\le z\le u(x,y)\}.
$$
Center each interval parallel to the $y$ axis on $y=0$ at fixed $(x,z)$. This preserves volume and gives another polytope of the same type. In fact if the original endpoints are $-L(x,z)$ and $R(x,z)$, both $L$ and $R$ are concave piecewise affine on their common projection. The new half-length is $(R+L)/2$. Intervals are nested as height increases and the new base fits the rhombus, since its allowed $y$ intervals were already centered.

Here is the effect on (2). Away from finitely many breakpoints, an upper edge is $y=R(x,0)$ and its plane gives $R(x,z)=R(x,0)-vz$ locally for $z$ just above zero. Then $v>0$, and with $q=R_x$,
$$
               g\,ds=\frac{1+q^2}{v}\,dx .
$$
Indeed on that patch $u=(R(x,0)-y)/v$. The analogous formula holds for $L$ at the lower edge with $y$ reversed. The function $(q,v)\mapsto (1+q^2)/v$ is convex for $v>0$ by the quadratic perspective inequality. Thus replacing the two functions by their average cannot increase the sum of the two contributions.

If the base has an extreme side $x=x_+$ parallel to the slices, its length is unchanged. The maximum $x$ at height $z$ is unchanged as well. Its initial inward speed equals $1/g$ on that side: the side plane bounds the projection and is active above any relative interior point for small height. This also follows by taking the one-sided slope of the projected polygon. The same holds on the left. A singleton extreme section stays a singleton. In particular there is no vertical roof wall after centering: on ordinary edges the new speeds are strictly positive, and at extreme sides the projection recedes. At singleton extremes the original projection already recedes for positive $z$. These facts give a continuous cap, including at the vertices by polyhedrality.

Center next in the $x$ direction. This preserves the first symmetry. Thus the infimum $C$ may be taken over doubly symmetric caps. If $B$ is a pyramid, all its horizontal sections are translates of scaled copies of the base. Centering takes it to another pyramid with the corresponding apex coordinate zero. This proves the same reduction for $T$, including originally off-center apices.

\newpage

## 7. A finite approximation for arbitrary caps

For a fixed polygon with outward side normals $n_i$, offsets $h_i$ and slopes $g_i>0$, the cap is bounded above inside by every side plane $g_i(h_i-n_i\cdot x)$. Replacing it by their minimum preserves the side slopes and increases or preserves $V$, with no change to $D$. There is no need for a face that fails to meet the base along an edge.

Let $C_N$ be the infimum for such minima on convex polygons of at most $N$ sides in the plate, without requiring symmetry. For $0<\delta\le1/10$, set
$$
 N=\lceil 20/\delta\rceil,\quad \epsilon=12\delta^2.
 \qquad (1-\epsilon)^3 C_N\le C\le C_N . \tag{4}
$$

**A uniform inner disk.** By §6 and (1)'s explicit cap, take symmetric competitors with quotient below 64 approaching $C$. For any fixed unit direction let $w$ be the width of $P$ in that direction. On a generic parallel slice with maximum height $H>0$, the slope must reach at least $H/a$ and at most $-H/b$ if the distances from a maximum to the ends are $a,b$. It starts and ends at zero in the exterior. Its total variation is at least $2H(1/a+1/b)\ge8H/w$. The slice integral is at most $wH$. Integrating the variation gives at most $J$: on each fold the jump is projected once onto the slice direction, and the transverse length contributes a second projection factor. Hence $64>5J/V\ge40/w^2$. Central symmetry then puts the disk of radius $1/3$ about zero in $P$.

**Coarsening the boundary.** Split it into arcs of length at most $\delta$ with outward normals varying over at most $\delta$ radians within each arc, ignoring jumps at the cuts. Use both equal arclength cuts and cuts at the changes of angular bin for bins of size at most $\delta$ around the circle. Convexity orders the normals; the perimeter is at most 12 by summing absolute coordinate variations. The count is at most $\lceil12/\delta\rceil+\lceil2\pi/\delta\rceil\le N$.

Connect successive endpoints. The resulting inscribed polygon may have collinear subdivisions. On one arc of length $L$ let the chord have length $\ell$, unit outward normal $\nu$, equation $\nu\cdot x=h$. The chord normal is in the same angular range because its length vector is the integral of the unit tangents. Thus $\ell\ge L\cos\delta$.

\newpage

## 8. The cost of a chord

Write $n(z)$ for the outer normal at arc point $z$. We have
$$
 \int_{\rm arc}n\,ds=\ell\nu,\qquad
 \int_{\rm arc}n(z)\cdot z\,ds=\ell h+2A ,
$$
where $A$ is the area between arc and chord. These follow by closing the arc with the reversed chord and using the divergence theorem. They include a straight arc with $A=0$. Subtract the initial endpoint inside the second integral and use $|n(z)\cdot \tau(w)|\le\delta$ for all regular arc tangents $\tau(w)$. This gives $2A\le \delta L^2/2$ by integration over ordered pairs. In particular
$$
         0\le e=2A/\ell\le 2\delta^2,\qquad h\ge1/3-2\delta^2.
$$
For the latter inequality, integrate $n(z)\cdot z\ge1/3$ and use $\ell\le L$. Thus the origin is strictly inside the chord polygon.

For every $x\in P$, integrate $u(x)/g(z)\le n(z)\cdot(z-x)$ along the arc. With $\gamma=\ell/\int_{\rm arc}(1/g)\,ds$ we get
$$
 u(x)\le\gamma(h+e-\nu\cdot x),\qquad
 \ell\gamma\le\int_{\rm arc}g\,ds
$$
by Cauchy–Schwarz. Put the plane $\gamma(h-\nu\cdot y)$ on this chord. Since $\epsilon h\ge(1-\epsilon)e$, at $y=(1-\epsilon)x$ the plane is at least $(1-\epsilon)u(x)$. This holds for **every** chord, so the new polygon contains $(1-\epsilon)P$ and the new minimum has volume at least $(1-\epsilon)^3V$. Its outer work is at most the sum of $\ell\gamma$; on collinear subdivisions use the smallest slope for the merged side. Now (2) proves (4).

For fixed $N$, the assertion $C_N<q$ for rational $q$ is decidable over the real closed field. Enumerate the number of sides and use ordered vertices, outward unit normals, positive slopes and support inequalities. Each cell of the minimum is a bounded intersection of finitely many half-planes. Enumerate nonparallel line pairs for vertices, retaining feasible points and ordering around each cell, with separate tie and empty cases. Integrate by triangles. Lengths use positive square roots. This is a finite semialgebraic test, even with redundant constraints; bisection and (4) give two-sided bounds in principle. The size needed for high precision can be prohibitive.

\newpage

## 9. Optimizing the whole single-apex class

By §6 put the apex at the center at unit height. Write $\rho(\theta)=e^{f(\theta)}$ for the radius of the base, and restrict to one quadrant with $0\le\theta\le\pi/2$. For the centered pyramid the height on a spoke is $1-r/\rho$. Hence
$$
 D_{\rm quad}=\int(1+f'^2)\,d\theta,\qquad
 V_{\rm quad}=\tfrac16\int e^{2f}\,d\theta.
$$
In fact $g$ is the reciprocal of the distance to the tangent line, i.e. $\sqrt{1+f'^2}/\rho$, and $ds=\rho\sqrt{1+f'^2}\,d\theta$. These identities hold on each side. The rhombus imposes
$$
 f\le F=\log r_0-\log\cos(\theta-\alpha),
 \quad r_0=2/\sqrt5,\quad \alpha=\arctan 2 .
$$
For a trial coefficient $60c$ consider the minimum of
$$
    \mathcal J_c(f)=\int_0^{\pi/2}(1+f'^2-c e^{2f})\,d\theta
                    \quad (f\in H^1,\ f\le F). \tag{5}
$$
We temporarily drop convexity of the base. We use only $30.79<30c<30.80$. A minimizer exists. Raise each candidate by a constant until it touches the obstacle; this can only decrease the action. The derivative energies along a minimizing sequence are bounded since $F$ is bounded. Contact and the one-dimensional Cauchy–Schwarz inequality give a uniform bound and equicontinuity. Take a uniformly convergent subsequence and use weak lower semicontinuity of the gradient energy.

**Structure forced by the obstacle.** Evenly reflect the minimizer and obstacle across the endpoints. Downward variations give
$$
                    f''+c e^{2f}\ge0
$$
distributionally, with equality on free intervals. This assertion across a reflected endpoint follows by folding a nonnegative test function onto the original interval; endpoint values were not prescribed. In particular $f$ is locally semiconvex since $f''$ is bounded below by a constant. One-sided slopes exist and can jump only upwards. At contact with a smooth obstacle they must agree with $F'$ (the left slope must be at least $F'$ and the right at most $F'$). Contact at the endpoints is impossible since the reflected obstacle has downward corners there.

\newpage

## 10. Two scalar matching equations

A free interval with both endpoints in contact is impossible: $f$ would be strictly concave there while $F$ is strictly convex. Thus contact is a single closed interval, possibly initially a point. Both free arcs start at a symmetry axis with zero derivative. Using $s$ for the angle measured inwards from that axis, they have the form
$$
             f(s)=\log(a/\sqrt c)-\log\cosh(as).
$$
This solves the initial value problem with $a=\sqrt c\,e^{f(0)}$ in the local coordinate. In particular the derivative inwards at contact is negative. Hence the contacts lie strictly on opposite sides of the normal $\theta=\alpha$.

Put $M=2$ at the long-axis tip and $M=1/2$ at the short-axis tip. Then $\arctan M$ is the angle from that axis to the normal. Write $m$ for the magnitude of the logarithmic slope at the match, $t$ for the free arc length in angle, and $d_0=4c/5$. Slope and value matching give
$$
 t=\arctan M-\arctan m,\quad m=a\tanh(at),\quad
 a^2=d_0+(1+d_0)m^2.
$$
In particular $m$ is a root in $(0,M)$ of
$$
    \arctan m + a^{-1}\operatorname{atanh}(m/a) = \arctan M. \tag{6}
$$
The left side starts at zero and exceeds the target at $M$. Its derivative is
$$
  \frac{1+d_0}{a^2}(1-r\operatorname{atanh}r),\qquad r=m/a .
$$
Here $r<1/\sqrt{1+d_0}<3/4$ and $\operatorname{atanh}(3/4)=\log(7)/2<1$. This proves uniqueness. We have identified a global minimizer by existence and necessary conditions, without presuming a stationary profile is optimal.

On the free arc the action is $(1+a^2)t-2m$, by integrating $f'^2=a^2-c e^{2f}$ and $-f''=c e^{2f}$. On the remaining contact segment to the normal it is $(1-d_0)m$. Consequently the minimum of (5) is
$$
       \sum_{M=2,\,1/2}(1+d_0)\big[(1+m^2)t-m\big]. \tag{7}
$$

\newpage

## 11. From the relaxation back to polygons

The polar curve just found is convex after the two reflections. Its signed curvature has sign given by $1+f'^2-f''$, positive on the free arcs and zero on the straight portions. The joined curve is regular, simple and $C^1$ including the axes. Its tangent angle is nondecreasing and turns once (the polar angle plus a periodic correction), so it bounds a convex body.

Sample this curve at equally spaced angles in each quadrant, include the matching points, and use inscribed polygons. Their radii converge uniformly and stay bounded away from zero. Their chord directions approach the tangent uniformly over each arc by uniform continuity of the regular velocity and projection onto its initial direction. The radial direction is uniformly transverse to the tangent since $f'$ is bounded. Thus the polygonal logarithmic radial derivatives converge uniformly away from their vertices in the sense that the supremum error over the side interiors goes to zero. This follows also by taking the ratio of the radial and angular components of each chord direction. Both integrals in §9 converge. This argument likewise extends the pyramid comparison to any fixed convex base with an interior apex projection by almost everywhere tangent convergence and a uniform positive inradius about that projection.

[cone.py](cone.py) bisects (6) with ball arithmetic, only branching on certified signs. With 100 bisections at 180-bit precision, (7) is between $4.02$ and $4.04$ times $10^{-7}$ for $30c=30.79479$ and between $-7.57$ and $-7.56$ times $10^{-7}$ for $30c=30.79481$. A positive minimum gives a **strict** lower bound for $T$ since the denominator $\int e^{2f}$ is uniformly bounded above. A negative one gives a strict upper bound by polygonal approximation. This proves the last part of (1).

![Comparison in plan. The left fan is drawn with sampled rays. At right the hinges near the long tips meet a range of points on the long axis.](hinges.png)


\newpage

## 12. What is left to prove?

One possible proof of equality would supply caps and bounded equilibrium tensors with a common limiting quotient. Another would dominate the work-to-dissipation ratio of every smooth test by those of caps. Averaging with reflections does not remove changes of curvature sign. Centering horizontal intervals in §6 used the convexity of the solid under a nonnegative graph. That step does not justify replacing a general velocity by such a graph.

A strict inequality can, in principle, always be witnessed by a finite upper calculation for $K$ and a finite lower calculation for $C$. To see the former, use the product
$$
              b(x,y)=\prod_{\sigma,\tau=\pm1}(2+\sigma x+2\tau y)^2 .
$$
A polynomial times $b$, extended by zero, has zero value and gradient on the boundary and so has no boundary Hessian term. It gives an upper bound as in §2. These tests with rational polynomial coefficients suffice for the infimum: divide any smooth compactly supported velocity by $b$, extend by zero, approximate in $C^2$ on the closed plate by rational polynomials as in §5, then multiply back. Integrate $V$ exactly. Enclose the variation by subdividing triangles and bounding the continuous integrand with interval arithmetic, using
$$
      \|H\|_*=\max\{|\operatorname{tr}H|,
                        \sqrt{(H_{11}-H_{22})^2+4H_{12}^2}\}.
$$
The enclosures converge as the mesh and arithmetic errors tend to zero. For $C$ use (4) and the finite comparison at a rational threshold. If $K<C$, a positive margin survives both approximations. The lower calculation may be extremely expensive. These arguments establish availability of finite evidence in the strict case; they do not predict its existence.

The static certificate and the cap show $C/K<1.00465$. The single-apex calculation discards one tempting way of getting equality. The issue is whether the residual difference can be driven to zero while all curvature of one sign remains confined to the perimeter of the moving part. Neither the optimizer's status nor the number of stable digits on refining a fan answers this.

**Independent numerical diagnostic.** [figure.py](figure.py) solves the two initial value problems in §10 for unknown initial radii, matching angles and common load, integrating the work terms along the way. It returns $61.58959389$ for the single-apex coefficient. The certified signs in §11 do not depend on this computation.

\newpage

## 13. Relation to the literature

**Boundary conditions and scope.** A regular polygon has equal angles. The rhombus here has acute angle with cosine $3/5$. The skew angle also appears in [4], but a held-down simple support and a support allowing lift-off are both different from the clamp here. Our question is a new restriction on mechanisms. We do not attribute this equality to [3] or [4], or interpret their numbers as bounds for it.

1. J. Bleyer, G. Carlier, V. Duval, J.-M. Mirebeau and G. Peyré, [A Gamma-convergence result for the upper bound limit analysis of plates](https://arxiv.org/abs/1410.0326v1), 2014, §§2 and 5.1. Support functions, Hessian energies, clamping and square-plate benchmarks.
2. E. N. Fox, [Limit analysis for plates: the exact solution for a clamped square plate ...](https://doi.org/10.1098/rsta.1974.0047), 1974. The abstract describes the extension to regular polygons.
3. E. H. Mansfield, [Collapse pressures for rhombic plates](https://doi.org/10.1016/S0020-7403%2899%2900002-8), 2000. Historical comparison via the discussion in [4, §§2, 7.2]; see also the [2002 discussion](https://doi.org/10.1016/S0020-7403%2802%2900070-X).
4. M. Z. Naser, [Human–AI agents collaboration on a long-standing open problem in mechanics: skew-slab collapse](https://arxiv.org/abs/2612.35560v1), preprint marked 23 November 2026, especially §§2, 4.1–4.3 and 7.2; [journal record](https://doi.org/10.1016/j.ijsolstr.2026.114470).
5. J. Wüst and W. Wagner, [Systematic prediction of yield-line configurations for arbitrary polygonal plates](https://doi.org/10.5445/IR/1000038707), 2007 report, §§2.3 and 7. Enumeration using rotating planes associated with supported edges differs from proving an infimum statement for arbitrary smooth tests.
6. A. Makrodimopoulos, [A fundamental class of stress elements in lower bound limit analysis](https://doi.org/10.1098/rspa.2020.0425), 2020, abstract on rigorous stress interpolation of arbitrary order. The completeness argument in §5 is self-contained.

[Research record](log.md) and [reproduction guide](README.md). Prepared using OpenAI Codex (gpt-6.3-astra xhigh) for literature searches, analysis, software and writing. Original text and data CC BY 4.0; code Apache-2.0.
