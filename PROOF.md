# A fourth-order pinned perimeter obstruction for convex billiards

## 1. Statements and conventions

Let $\Omega$ be a bounded convex planar domain with regular $C^2$ boundary, traversed counterclockwise by arclength $s$ of period $L$. Write $\kappa$ for curvature. Throughout assume

$$
\kappa\text{ is absolutely continuous},\qquad \kappa_s\in BV(\mathbb R/L\mathbb Z).
$$

Equivalently $D_s^2\kappa$ is a finite signed measure: in the reverse direction take a periodic BV primitive of this zero-mass measure, adjust by a constant to recover $D_s\kappa$, and integrate. A jump means right trace minus left trace, independent of point values.

Let $P_q$ be the maximum perimeter of an ordered once-around inscribed $q$-gon and $P_q(z)$ the maximum with one vertex fixed at $z$. Use nondecreasing lifts spanning one turn, including repeats for compactness. The pinned value varies continuously by parametrizing the successive gaps on a fixed simplex. A pinned maximizer need not reflect at its pin.

**A (pinned gap).** Suppose $\kappa>0$. If $\kappa_s$ has a nonzero jump, then

$$
\limsup_{q\to\infty}q^4\max_{z\in\partial\Omega}(P_q-P_q(z))>0.
$$

With that jump at the origin of the normalized coordinate in §3, at least one of $x=0,1/(2q)$ has a positive scaled limiting gap along a common subsequence. There is no restriction on the sizes, signs or accumulation of other jumps.

**B (regularity).** A caustic collar forces $\kappa>0$ and a $C^3$ boundary. The same regularity follows if instead one assumes positive curvature and

$$
P_q(z)=P_q\quad\text{for every }z\text{ and every sufficiently large }q.\tag{1}
$$

**C (removal).** Under the hypotheses of B, including the BV assumption and either the collar or positive curvature with (1), a boundary that is $C^\infty$ outside a finite set is $C^\infty$ everywhere. The conclusion of B alone is not the hypothesis of C.

A physical collar here means a topological foliation of a full inner neighborhood of the boundary by boundaries of compact convex bodies with nonempty interior strictly inside the table. The bodies are strictly nested (the smaller lies in the interior of the larger), varying continuously and exhausting the table toward the outside. Each leaf is a caustic: reflection preserves tangency in the sense of supporting lines. No differentiability of these leaves is required. Equivalently for the arguments below one may start with a continuous foliation of a full grazing strip by ordered invariant angle graphs tending to grazing. No smooth rigidity theorem enters A–C.

## 2. Why the collar gives (1)

Write $c(s,t)=|\gamma(t)-\gamma(s)|$ and measure the outgoing angle $\delta\in(0,\pi)$ from the positive tangent. At each boundary point the two extreme rays of the angular cone of a leaf body are its supporting rays. They vary continuously: the directions to points of the body vary as compact sets under Hausdorff convergence, and lie strictly inside the inward half-circle. Hausdorff continuity also follows by parametrizing nested bodies by area: distinct one-sided nested limits would leave an open gap in the foliation. Neither ray can be tangent to the table since it meets an interior body.

The two choices form disjoint circles of directed chords. The billiard map is continuous and injective there by transversality and reversibility. It permutes the circles, since an embedded circle inside a circle is the entire circle. Choose the branch with the body on the left. At a point of positive curvature (which exists by total turning) its ray tends to the forward tangent as the bodies exhaust the table. The tangent has unique contact there, so the other endpoint converges to the same point. Reflection tends to the forward tangent too, whereas the other branch tends to the backward tangent. Thus sufficiently outer leaves preserve the chosen branch everywhere. The endpoint map on it is a circle homeomorphism with continuous lift $s<F(s)<s+L$, $F(s+L)=F(s)+L$, hence increasing.

For a transverse chord let $e$ be its unit direction and $T$ the unit tangent. Differentiation gives $c_1=-e\cdot T(s)$, $c_2=e\cdot T(t)$ and

$$
c_{12}=\frac{(e\cdot T(s))(e\cdot T(t))-T(s)\cdot T(t)}{c}>0,
$$

the product of the two positive endpoint angle sines divided by length. Fix $s$ and set $s_-=F^{-1}(s), s_+=F(s)$. Reflection makes $g(y)=c_2(s_-,y)+c_1(y,s_+)$ zero at $s$. For $y>s$ close by, replacing the neighbors by $F^{-1}(y),F(y)$ increases both terms and gives zero; the inequalities reverse on the left. Differentiating only the fixed-neighbor expression yields

$$
0\ge g'(s)=\sin^2\delta(s)\left(1/c(s_-,s)+1/c(s,s_+)\right)-2\kappa(s)\sin\delta(s).
$$

Indeed each second derivative contributes a squared normal projection divided by length and a curvature term from $T'$. Thus $\kappa>0$ everywhere. Strict convexity and compactness now make grazing convergence uniform. Strict containment strictly orders the extreme directions, and continuity fills an open annulus containing a full grazing strip.

For clarity, normalize the translation number by $L$. The minimum and maximum of $(F^n(s)-s)/L$ differ by at most one by monotonicity and periodicity. The minima are superadditive and maxima subadditive, so after division by $n$ both converge to the same number (divide a long iterate into blocks of fixed length and a remainder). The error is at most $1/n$, giving continuity in the graph. The number increases weakly with the ordered lifts, is positive on each graph by the minimum step, and tends to zero at grazing. It equals $p/q$ precisely when $F^q(s)-s-pL$ has a zero: absent a zero there is a uniform strict sign, and a zero gives the number by iteration.

There is no open band of constant rational rotation. The billiard map preserves the finite area $\sin\delta\,ds\,d\delta$: take an exterior derivative of $dc=-\cos\delta\,ds+\cos\delta_{\rm next}\,dt$ on the chord space. Almost every point in an invariant band is recurrent under the $q$th iterate: in each member of a countable base the set never returning has disjoint forward images and hence zero area; take preimages to exclude finitely many returns as well. But on a graph of rotation $p/q$, between consecutive fixed points of $F^q-pL$ the iterates move monotonically to an endpoint. Thus the iterate fixes almost every point in the band modulo a turn, hence every point by continuity and full support. This contradicts strict ordering of the lifts and of their iterates (the endpoint increases strictly with angle by $c_{12}>0$).

For every sufficiently large $q$ the rotation $1/q$ therefore occurs with rotations arbitrarily close on both sides. On those sides $F^q(s)-s-L$ has opposite strict signs throughout. Continuity gives $F^q(s)=s+L$ everywhere on the intervening graph.

Take a primitive $U'=\cos\delta$ on the lift of this graph. **Only on $s\le t\le s+L$**, the function $c(s,t)-U(t)$ has unique maximum at $F(s)$: its interior derivative $c_2(s,t)-c_2(F^{-1}(t),t)$ is positive before that point and negative after by twist. The maximum plus $U(s)$ is constant, say $C$: comparing at the optimizers for $s$ and $s+\eta$ bounds the difference quotient by partial difference quotients with common limit $c_1(s,F(s))+U'(s)=0$. Both optimizers stay interior locally. Summing $c(s,t)\le C+U(t)-U(s)$ bounds every polygon by $qC+U(s+L)-U(s)$, independent of start since $U'$ is periodic. The graph orbit from every pin attains this bound. This proves (1).

## 3. A cell formula for a signed measure

In original units put $A=\oint\kappa^{2/3}ds$ and $dx=\kappa^{2/3}ds/A$ on $\mathbb T=\mathbb R/\mathbb Z$. Dilate lengths by $A^{-3}$ so that the new integral is one. Until conversion back, use normalized lengths and curvature. With tangent angle $\theta$,

$$
w=ds/dx=\kappa^{-2/3},\qquad \theta_x=w^{-1/2},\qquad
w'=-(2/3)\kappa^{-7/3}\kappa_s,\qquad \mu=Dw',\quad d\nu=w^{-1}d\mu.
$$

Indeed $w$ is positive Lipschitz and $w'$ is BV by monotone change of variable and multiplication by a Lipschitz factor. In original variables an atom has mass $b=-(2A/3)\kappa^{-5/3}[\kappa_s]$ since curvature scales by $A^3$ and its arclength derivative by $A^6$. Original gaps are $A^3$ times normalized gaps.

Define the periodic extension and the right-trace coefficient

$$
K(t)=t^2(1-t)^2/16\quad(0\le t\le1),\qquad
B(x)=-\frac{1}{320}\left(\frac{w'(x+)}{w(x)}\right)^2-\frac{1}{1920w(x)}.
$$

$K,K'$ vanish at both ends and $K''(0)=K''(1)=1/8$, so $K$ is even and $C^2$ on the circle. For a partition of mesh $H$, use half-open cells $I=[x,x+d)$, omitting zero steps. The arc minus chord deficit satisfies

$$
D(x,d)=\frac{d^3}{24}+d^4\int_I K((y-x)/d)\,d\nu(y)+d^5B(x)+R_I,
\qquad \sum_I|R_I|=O(H^5).\tag{2}
$$

To prove this, set $f(t)=w(x+dt)$, $M=\int_0^1 f$, $T(u,v)=\int_u^v f^{-1/2}$ and $I_j=\int_{0<u<v<1}f(u)f(v)T(u,v)^j\,du\,dv$. Squaring the norm of $d\int_0^1 f(t)e^{i\theta(x+dt)}dt$ and expanding the cosine gives squared chord divided by $d^2$ equal to $M^2-d^2 I_2+d^4 I_4/12+O(d^6)$. Taking the square root gives

$$
D=d^3 F(f)+d^5 G(f)+O(d^7),\quad F=I_2/(2M),\quad G=I_2^2/(8M^3)-I_4/(24M).
$$

All estimates are uniform: $f$ stays between fixed positive bounds, so differentiation of the integrands and denominator bounds the first three derivatives of $F$ and first of $G$ in sup norm. At constant $c$, $F=1/24$, $G=-1/(1920c)$; $F$ is invariant under constant rescaling.

At $1$, differentiating the two endpoint factors, angle integral and denominator, respectively, gives

$$
F'(1)[g]=\frac12\int_0^1\left(\frac{t^3+(1-t)^3}{3}-\frac{t(1-t)}2-\frac1{12}\right)g(t)\,dt=\int_0^1 K''g.
$$

Here the angle term uses $\int_{u<t<v}(v-u)\,du\,dv=t(1-t)/2$. In particular a unit hinge $(t-\alpha)_+$ gives $+K(\alpha)$. For $c=w(x)$ and $g=f/c-1$, integration by parts twice gives $(d/c)\int_I K((y-x)/d)\,d\mu(y)$: the second derivative measure in $t$ is $d/c$ times the transported measure, and both endpoint terms vanish. Replacing $1/c$ by $1/w(y)$ costs $O(d^2|\mu|(I))$ in $F$.

Only in the quadratic term replace $g$ by $at$, $a=dw'(x+)/c$. Their difference is bounded by $d|\mu|(I)/c$ by integration from the right trace, and both are $O(d)$, hence the quadratic error is $O(d^2|\mu|(I))$. For $f=1+at$ put $S=v-u$; then

$$
T=S-a(v^2-u^2)/4+a^2(v^3-u^3)/8+O(a^3).
$$

Multiplying out and integrating with $\int_{u<v}u^iv^j=1/((i+1)(i+j+2))$ gives $I_2=1/12+a/24-a^2/160+O(a^3)$, hence $F=1/24-a^2/320+O(a^3)$. The cubic Taylor error and replacing $G(f)$ by $G(c)$ now give $|R_I|\le C(d^6+d^5|\mu|(I))$. Summing proves (2), without excluding dense atoms or singular continuous variation.

## 4. Relaxation of the polygon mesh

Let $h=1/q$. Minimizing total deficit is equivalent to maximizing perimeter. Work freely or with $x_0=ha$ for fixed real $a$. The uniform grid gives $h^2/24+O(h^4)$ by (2). For minimizers $H\to0$: any arc of coordinate length bounded below has deficit bounded away from zero by compactness and strict convexity, even at a whole turn. The noncubic terms sum to $O(H^4)$, so

$$
E=\sum_i(d_i-h)^2(d_i+2h)=\sum_i d_i^3-h^2\le C(h^4+H^4),
$$

using $\sum_i d_i=1$. If $H\ge2h$, then $E\ge H^3/4$, impossible for small $H$. Thus $E=O(h^4)$, $\sum_i(d_i-h)^2=O(h^3)$ and $d_i/h=1+O(\sqrt h)$ uniformly.

In the free case start at the first vertex at or after zero, so $0\le x_0\le2h$. Interpolate linearly and periodically by

$$
x_i=ih+h u_q(ih),\qquad \int_0^1|u_q'|^2=\sum_i(d_i-h)^2/h^3.
$$

The base value and derivative norm are bounded. The square-root modulus from Cauchy–Schwarz gives uniform compactness; pass to a uniform and weak $H^1$ limit $u$. After subtracting $h^2/24$ and dividing by $h^4$, the cubic excess is $(1/8+o(1))\int|u_q'|^2$, giving only a **lower limit bound** by $\int|u'|^2/8$. The $B$ sum tends to $\int B\,dx$ since $B$ is regulated and the weights are $d_i(d_i/h)^4$. For $y=x_i+td_i$,

$$
qy-i-u(y)-t=u_q(ih)-u(y)+t(d_i/h-1)=o(1)
$$

uniformly because $|y-ih|=O(h)$ on the periodic lift. Assign each endpoint once before replacing the kernel; its original contribution is zero. Uniform continuity and finite total variation show that the scaled measure term equals

$$
\int_{\mathbb T} K(qy-u(y))\,d\nu(y)+o(1).\tag{3}
$$

Conversely sample any periodic $H^1$ function $u$ at $ih$ in the vertex formula. Uniform continuity gives positive steps with $d_i/h\to1$ uniformly. Interpolant derivatives are cell averages of $u'$, converging strongly in $L^2$ by approximation by continuous functions and contraction of averaging. Thus these **recovery polygons** attain the kinetic limit with equality and preserve $u(0)=a$ exactly when prescribed. No free labeling restriction is needed for recovery.

## 5. One sequence for all competitors

Write $\nu=\nu_c+\sum_j b_j\delta_{r_j}$, with nonatomic part and distinct atoms, $\sum_j|b_j|<\infty$. There exist integers $q\to\infty$ with $qr_j\to0$ modulo one for each $j$ and

$$
\int \phi(y)e^{2\pi i m q y}\,d\nu_c(y)\longrightarrow0
\quad (m\in\mathbb Z\setminus\{0\},\ \phi\in C(\mathbb T)).\tag{4}
$$

Indeed average the squared modulus over $1\le q\le N$. The geometric average on the product space is bounded by one and tends to zero except where $m(y-z)\in\mathbb Z$. These finitely many shifted diagonals have zero product variation by nonatomicity. Dominated convergence and Chebyshev give a density-one set for each fixed tolerance and finite set of tests. For any finite vector of locations, returns to a neighborhood of zero have bounded gaps: cover the compact closure of its integer orbit by finitely many translates of that neighborhood by orbit points. Subtracting one of the finitely many indices from any integer produces a return. Such returns have positive lower density and intersect the test sets arbitrarily late. Diagonalize over increasing finite lists of locations, modes and a countable uniformly dense family of continuous tests, with tolerances tending to zero. Total variation extends (4) to every continuous test after the sequence is fixed.

Approximate $K$ uniformly by trigonometric polynomials in (3), using (4) with $\phi=e^{-2\pi i m u}$. The diffuse limit is $\nu_c(\mathbb T)/480$ since $\int_0^1K=1/480$. The atoms converge by evenness and absolute summability. Define

$$
J(u)=\frac18\int_0^1|u'|^2\,dx+\sum_j b_j K(u(r_j)),\qquad u\in H^1_{\rm per}(0,1).\tag{5}
$$

The potential is bounded and continuous under uniform convergence. Normalizing free functions by integer shifts, the same compactness and weak lower semicontinuity give minimizers. By §4, every limiting lower bound for optimizing polygons is at least the corresponding minimum plus $\int B\,dx+\nu_c(\mathbb T)/480$; sampling a minimizer gives the reverse upper bound. Thus the scaled minimum deficits converge with precisely that additive constant. Subtracting and restoring original units gives, for the boundary point $z(x)$,

$$
\lim q^4(P_q-P_q(z(a/q)))=A^3\left(\min_{u(0)=a}J(u)-\min J\right).\tag{6}
$$

This is along the selected denominators. Both the cost of relaxing the grid and its phase displacement survive.

## 6. Contact of minimizers and the two pins

Two free minimizers agreeing anywhere agree everywhere. Indeed their pointwise minimum and maximum are also minimizers: sorting preserves the sum of squared derivatives almost everywhere and the sum of the potentials pointwise. Variation against smooth periodic tests gives each minimizer the measure equation

$$
u''=4\sum_j b_j K'(u(r_j))\delta_{r_j}.
$$

The nonnegative difference $v$ of the sorted pair therefore has BV derivative and satisfies $v''=v\sigma$, with $|\sigma|\le4\|K''\|_\infty\sum_j|b_j|\delta_{r_j}$ by divided differences, taken zero at equality. At a zero the slope jump vanishes and both one-sided slopes must be zero by minimality there. Integrating twice from that point $t$ gives $v(x)=\int_{(t,x]}(x-y)v(y)\,d\sigma(y)$. On a right interval of length $\ell$ the supremum is bounded by itself times $\ell\|\sigma\|_{\rm TV}$. Choose this factor below one and iterate around the circle. No isolated-atom assumption is involved.

If both gaps in (6) vanish for $a=0,1/2$, a minimizer at either pin is free. Reflection $u\mapsto2a-u$ preserves $J$ and the pin, so contact forces $u\equiv a$. Equality of these constant energies and $K(0)=0$, $K(1/2)=1/256$ give $\sum_j b_j=0$. Now **every constant** minimizes. At $1/4$, $K'=3/256$, so the equation gives $0=(3/64)\sum_j b_j\delta_{r_j}$. This is equality of signed measures, forcing each singleton mass to vanish. The pins test the whole measure, not a spatially isolated cell. This contradicts the specified jump and proves A.

Under (1) there are therefore no jumps. A BV function with nonatomic derivative has a continuous representative, obtained by taking the cumulative measure and adding a constant. Hence $\kappa\in C^1$ and the Frenet equations give $\gamma\in C^3$. With §2 this proves B; it does not imply absolute continuity of the remaining measure.

## 7. Removing a finite exceptional set

Place one exceptional point at $x=0$ and denote the others by $0<r_j<1$. By B the measure has no atoms. Apply the selection in §5 to integers $n$ with these additional finite return conditions $nr_j\to0$ modulo one, then take $q=n+1$. Equation (4) persists because the extra factor $e^{2\pi i m y}$ is a continuous multiplier. Now $qr_j\to r_j$ modulo one. The pinned limit at zero is pure kinetic energy with unique minimizer zero. Compactness and recovery thus give $\max_i|qx_i-i|\to0$ for **all** maximizing polygons pinned there: otherwise a subsequence violating this would have the same zero limit. The other exceptional phases stay uniformly away from integers, so no other vertex is exceptional for large selected $q$.

Fix such a $q\ge3$ satisfying (1). Every pinned maximizer is free. No vertices coincide: keep one copy of each point and insert a new point on a nontrivial arc to increase length strictly (if all coincide the perimeter is zero). The cyclic arclength Hessian is negative semidefinite with strictly positive neighbor entries by twist and no other off-diagonal entries. Its principal block deleting the pin is negative definite. Otherwise extend a nonzero block null vector by zero at the pin and take componentwise absolute values. The quadratic form cannot decrease, hence remains zero. By semidefiniteness this gives a full nonnegative null vector; the row at a zero forces both neighbors to vanish, propagating around the cycle, a contradiction.

For uniqueness lift two maximizing polygons between the same pin and its translate by $L$. Sorting vertexwise into lower and upper polygons preserves order and cannot decrease the sum of perimeters. For crossed edges $(a,b),(c,d)$ with $a<c<d<b$, the gain is the integral of the mixed chord derivative over $[a,c]\times[d,b]$; uncrossed edges give equality. Thus both sorted polygons maximize. At their common pin, stationarity holds even there by (1). The expression $c_2(s_-,s)+c_1(s,s_+)$ strictly increases in either neighbor, using the preceding vertex translated back one turn. The ordered neighbors must agree, and propagation gives uniqueness. Compactness then implies continuity of the pinned maximizing polygon as the pin varies: any subsequential limit maximizes at the limiting pin by (1).

Now vary the pin as a free **planar** point $Z$. All remaining vertices lie on smooth arcs and the edges have positive lengths. The stationarity equations at those vertices are smooth in their parameters and in $Z$, with invertible derivative in the vertex parameters by the deleted block. The smooth implicit function theorem gives a smooth branch and hence a smooth perimeter $V(Z)$. On the nearby actual boundary, continuity and local uniqueness put the maximizers on this branch, so $V=P_q$. By stationarity its gradient is the sum of the two unit vectors from the neighbors to $Z$. Both have positive outward normal component at the original pin by strict convexity. Thus $V=P_q$ is locally a regular smooth curve. The regular boundary arc contained in it is open in that curve locally by projection onto the common tangent. It is therefore smooth, also in arclength, controlling all derivatives without differentiating a rough pin parametrization. Repeat for each exceptional point to prove C.

## 8. A one-jump example

For $0\le t\le2\pi$ take the periodic radius of curvature

$$
\rho(t)=1+\epsilon\left(\sin(t/2)+\frac{4\cos t}{3\pi}\right),\qquad Z'(t)=\rho(t)e^{it},\qquad \epsilon=\pm0.3.
$$

The radius is positive. The real first harmonic cancels ($-4/3+4/3=0$) and the imaginary part vanishes by symmetry. Hence the curve closes; one strictly increasing tangent turn gives strict convexity (each linear projection has just one maximum and minimum). Since $ds=\rho\,dt$, $[\kappa_s]=-\epsilon/\rho(0)^3$, $A=\int_0^{2\pi}\rho^{1/3}dt$ and $b=2A\epsilon/(3\rho(0)^{4/3})$. The rest of the measure has integrable density, so (4) holds on the full sequence by Fourier decay, also obtained by approximating the weighted density in $L^1$ by step functions. The atom is at zero. Constants realize zero kinetic cost at each pin, hence (6) becomes

$$
A^3\{bK(a)-\min(0,b/256)\}.
$$

At $a=1/2$ for positive $\epsilon$ and $a=0$ for negative $\epsilon$, the respective limits are $1.309974$ and $1.100334$ rounded to six decimals. The numerical experiment checks stationary candidates, not global optimality.

The [bibliography and scope notes](README.md#references) distinguish these conclusions from smooth rigidity. In particular a general continuous curvature need not have an integrable weak derivative, and even after B diffuse variation can persist without any smooth arcs.
