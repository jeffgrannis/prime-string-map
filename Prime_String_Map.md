# Prime pairs on a string

Jeff Grannis · Working note 1.0 · 29 December 2026

Why do the pairs around 42 and 420 give the same two broad lobes? Two different experiments help separate the effect of the gap from the effect of the surrounding primes.

## A loop made from two waves

Choose positive integers $p<q$. Give both waves amplitude $1/2$ and phase offset $H$. Write $M=(p+q)/2$ and $d=(q-p)/2$. The cosine addition rule gives

$$
u(\phi,0)=\frac{\cos(p\phi-H)+\cos(q\phi-H)}{2}
=\cos(M\phi-H)\cos(d\phi).
$$

Draw a circle of radius $R$ and change its radius by $A u(\phi,0)$ with $0<A<R$. The two dashed curves on the [poster](Why_Two_Lobes.svg) have radii $R\pm A\cos(d\phi)$. The distance from the reference circle to either boundary is $A|\cos(d\phi)|$.

**Lobe count.** The two boundaries meet where $\cos(d\phi)=0$. Over one turn the solutions are

$$
\phi_j=\frac{(2j+1)\pi}{q-p},\qquad j=0,1,\ldots,q-p-1.
$$

There are exactly $q-p$ meetings. Each arc between successive meetings, including the arc through the starting angle, forms one lobe of the envelope. The blue curve has many additional crossings of the reference circle. Those crossings do not count as envelope zeros.

| Pair | Midpoint $M$ | Half-gap $d$ | Phase $H$ in radians | Envelope lobes |
| --- | ---: | ---: | ---: | ---: |
| 41 and 43 | 42 | 1 | 5 | 2 |
| 419 and 421 | 420 | 1 | 8 | 2 |
| 103 and 107 | 105 | 2 | 6 | 4 |
| 101 and 109 | 105 | 4 | 6 | 8 |

The first two rows keep the gap fixed. The last two keep the midpoint fixed. Composite frequencies also obey the identity. For example, 25 and 27 have a two-lobed envelope. The lobe count alone cannot identify primes.

### Which choices came from the Fold Atlas?

The Number-n view assigns angular frequencies to prime factors. For the primes shown, its single angular harmonic at radius $1/2$ is

$$
\frac12\cos\big(p\theta-(p+\lfloor\log_2 p\rfloor)\big).
$$

Set $\phi=\theta-1$. Each displayed pair shares $H=\lfloor\log_2 p\rfloor=\lfloor\log_2 q\rfloor$. The poster uses the shifted angle and calls it $\theta$. The phase fixes the fine pattern and leaves the envelope unchanged.

The [program](Prime_String_Map.py) implements the original angular term in the function named atlas_term. Its loop option selects two odd primes of equal bit length and excludes Mersenne primes, which use an additional layer in the Atlas. Only the single harmonic is retained. The lobe-count argument above has no such restrictions.

The original 256-point angular grid can confuse high frequencies with lower ones. At $\theta_j=2\pi j/256$, changing a frequency by an integer multiple of 256 leaves the samples unchanged. Consequently 419 and 421 give the same samples as $-93$ and $-91$ when the original phases are retained. The poster evaluates the continuous formula at 24 points per carrier cycle. The interactive loop uses 16 and magnifies a short arc.

### A traveling wave

Replace $\phi$ by $\phi-t$. The result is a periodic solution of $u_{tt}=u_{\phi\phi}$. A half-turn changes the sign of each odd frequency, so the displacement reverses after a half-turn and returns after a full turn. The radius is a way to display a scalar wave. We have chosen its motion.

## A string pinned at 103 and 107

The second experiment starts with the weighted prime sum from [Why 420?](https://github.com/jeffgrannis/twin-prime-windows/blob/main/Why_420.md). All logs in this section are natural. Write $v_+=\max(v,0)$.

$$
w_q=\frac{\log q}{2\sqrt q},\qquad
W(X)=\sum_{q\ \mathrm{prime}}w_q\big(\log4-|\log(q/X)|\big)_+,\qquad
G(x)=W(4x)-4W(x/4).
$$

Choose a center $N$ and radius $R$ on the $4x$ axis. Define

$$
a=(N-R)/4,\quad b=(N+R)/4,\quad h=\log(b/a),\qquad s=\frac{\log(x/a)}{h}.
$$

With $N=420$ and $R=8$ the endpoints are 103 and 107. Subtract the line between their heights in log coordinates.

$$
f(s)=G(ae^{hs})-(1-s)G(a)-sG(b),\qquad 0\le s\le1.
$$

This pins both ends at zero. It removes the height difference whose signed contributions were measured in *Why 420?* In particular, the earlier 7.25% and the energy fractions below have different denominators and measure different quantities.

### The forces

As a function of $\log x$, each term is piecewise linear. The first triangle has slope jumps $w_q(1,-2,1)$ at $q/16,q/4,q$. The second has jumps $w_q(-4,8,-4)$ at $q,4q,16q$. Combining the jumps at $q$ gives the five multipliers $1,-2,-3,8,-4$.

An interior jump $J_j$ at $x_j$ produces a point force $P_j=-hJ_j$ at $s_j=\log(x_j/a)/h$. The function $\min(s,s_j)-ss_j$ vanishes at both ends and has a slope jump of $-1$ at $s_j$. Hence

$$
-f''=\sum_jP_j\,\delta(s-s_j),\qquad
f(s)=\sum_jP_j\big[\min(s,s_j)-ss_j\big].
$$

Both expressions for the profile have the same endpoints and slope jumps, so their difference is a straight line vanishing at both ends. This proves equality without a curve fit.

At 420, the terms for 419 and 421 pull up at $419/4$ and $421/4$. The terms for 1657, 1663, 1667, 1669, 1693, 1697, 1699 and 1709 pull down at $q/16$. Terms with no interior slope change disappear when the line is subtracted.

### Release and energy

Remove the forces and release the string from rest with unit tension and density. For fixed ends the solution is

$$
u(s,t)=\sum_{k\ge1} A_k\sin(k\pi s)\cos(k\pi t),\qquad
A_k=\frac{2}{(k\pi)^2}\sum_jP_j\sin(k\pi s_j).
$$

The formula for $A_k$ follows by testing the point-force equation against $\sin(k\pi s)$. The browser draws the full motion by extending $f$ to an odd, two-periodic function $F$ and taking $[F(s-t)+F(s+t)]/2$. Half a cycle gives $-f(1-s)$ and a full cycle gives $f(s)$.

The initial velocity is zero. Integration by parts and orthogonality give

$$
E=\frac12\int_0^1|f'(s)|^2\,ds=\frac12\sum_j P_j f(s_j),\qquad
E_k=\frac{(k\pi A_k)^2}{4}.
$$

| Terms retained | Interval | Mode 1 | Mode 3 |
| --- | --- | ---: | ---: |
| 419 and 421 only | [103, 107] | 89.100% | 7.104% |
| Other primes only | [103, 107] | 88.586% | 8.511% |
| All | [103, 107] | 11.884% | 67.901% |
| All | [102.75, 107.25] | 29.950% | 1.099% |
| All except 103 and 107 | [102.75, 107.25] | 4.754% | 67.091% |

Each row uses its own total energy over all modes. The first-mode amplitudes for the two groups have opposite signs. The third-mode amplitudes have the same sign. The [numerical checks](data/checks.txt) show how the signed amplitudes combine before squaring.

Moving the endpoints brings two strong bends inside the interval. The result depends on the window. As a second check, take $N=342$ with $R=8$. Both 341 and 343 are composite and the third mode still carries 74.386% of the energy. This rules out a large third-mode share as a sufficient test for central twin primes.

## Scope and references

The sum-to-product identity is elementary. The fixed-end calculation uses the classical wave equation. The shared mathematics of wave propagation gives no physical evidence that the primes are fundamental strings. Relativistic strings have additional constraints.

- Jeff Grannis, [Why 107?](https://github.com/jeffgrannis/rh/blob/main/notes/Why_107.md) and [Why 420?](https://github.com/jeffgrannis/twin-prime-windows/blob/main/Why_420.md), for the original prime windows.
- MIT OpenCourseWare, [8.251, Lecture 5](https://ocw.mit.edu/courses/8-251-string-theory-for-undergraduates-spring-2007/0cca13a5a5fa624cb90d0b457692b8d6_lec5.pdf), for the classical string and boundary conditions.
- David Tong, [String Theory](https://damtp.cam.ac.uk/user/tong/string/string.pdf), sections 1.3–1.4, for traveling modes and the additional constraints.

See the [README](README.md) for reproduction commands and the [three-page PDF](Prime_String_Map.pdf) for a visual summary.
