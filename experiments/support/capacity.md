# Quadratic coverage and a logarithmic error in the actual support profile

This extends the [phase profile](phase.md) to the
quadratic range. The arithmetic input is the
[exact correction theorem](correction.md),
which uses multiplicativity on small-prime dilations. The extra step is
a two-band rounding of a dyadic moment using Dirichlet approximation.
It costs only logarithmically many positions, even at a quadratic
modulus.

Write
$$
  S=\sum_{j\ge1}2^{-j}\varphi(j),\quad a_n=\varphi(n)/2,\quad
  s_n=\sum_{j\ge1}2^{-j}a_{n+j},\quad W(n)=2^Ks_n-s_{K+n}.
$$
Use $I_K=[K+3,2K+2]\cap\mathbb Z$, $F_i(y)=\sum_n y_na_{n+i}$,
$W_K(y)=\sum_n y_nW(n)$ and $T(y)=\sum_n y_ns_{K+n}$.
Fix an integer $h\ge0$. For $h\ge1$ impose
$F_i(y)=\mathbf1_{i=0}$ for $0\le i<h$. For $h=0$ impose
**odd** $F_0(y)$ instead. Let $D_h(z)$ be the least support of
a ternary $y$ on $I_K$ satisfying this condition and
$W_K(y)\equiv z\pmod M$, with $+\infty$ if impossible.

On the real cube $[-1,1]^{I_K}$ define the linear programming quantities
$$
 \begin{aligned}
 C_h &= \max\{T(y): F_i(y)=0\ (0\le i<h)\},\\
 J_h(w) &= \min\{\|y\|_1:T(y)=w,\ F_i(y)=0\ (0\le i<h)\}
                         \quad(0\le w\le C_h).
 \end{aligned}                                                     \tag{1}
$$
When $h=0$ there are no early row constraints in (1). Then $C_0$
is the sum of the $K$ positive tail weights and $J_0$ amounts to
taking the largest weights first, with a possible final fraction.

For any fixed $A_0>2$ take powers of two $M=2^m\le K^{A_0}$. Put
$$
 L=\max(2,M/K),\quad x=2^{2K+2-m}S,\quad R=2^K-1,\quad
 w=M\sup_{q\ge1}\frac{(\|qz/M\|-R\|qx\|)_+}{q},              \tag{2}
$$
where $q$ runs over integers and $\|\cdot\|$ denotes distance
to the nearest integer.

**Theorem.** Uniformly for large $K$ and all $z$, with constants
allowed to depend on $h,A_0$, the following hold.

* If $D_h(z)<\infty$ then $w\le C_h+O(1)$. For $h=0$ one has
  $w\le C_0$ exactly.
* If $w\le C_h-AK\ln L$ for some sufficiently large fixed $A$,
  then $D_h(z)<\infty$.
* For each fixed $0<\epsilon<1$, if $w\le(1-\epsilon)C_h$ then
  $$
                  D_h(z)=J_h(w)+O_\epsilon(\ln L).             \tag{3}
  $$

In particular $w\le M/2$. At every sufficiently large depth **every
residue** admits odd pairing for every dyadic modulus
$$
                  M\le \frac{15}{\pi^2}K^2-O(K\ln K).         \tag{4}
$$
Here and below the subtracted $O$ means a sufficiently large
constant times the indicated quantity. For pairing one and any
fixed number $h-1$ of additional exact zeros the same statement
holds with $6(\sqrt{10}-3)/\pi^2$ in place of $15/\pi^2$.
The latter leading coefficient is best possible uniformly over
fixed $h$ for the lower bound on $2C_h/K^2$.
With pairing one alone, the explicit bound improves to
$M\le0.600K^2$ for even $K$ and $M\le0.336K^2$ for odd $K$
by the calculation below.

Formula (2) needs only a finite amount of data at this accuracy.
Truncating $S$ after $3K+2$ terms changes $w$ by $O(K)$, by the
$MR$-Lipschitz bound in $x$. Restricting the supremum to $q\le L$
also loses at most $M/(2L)\le K/2$. In fact a single Dirichlet
approximation suffices by Section 2.

If $S$ is rational with odd denominator part $q_0$ then
$w=M/(2q_0)$ at the midpoint for all large $K$, and $w\le M/(2q_0)$
for every residue. Thus all-residue coverage and midpoint coverage
both have threshold $2q_0 C_h$ up to $O_{h,q_0}(K\ln K)$.
In particular (4) has the sharp leading coefficient if $S$ is dyadic
rational. We do not establish which rationality case holds.

## 1. Real capacity from multiplicativity

Let $Z$ be the image of the real cube under
$V(y)=((F_i(y))_{i<h},T(y))$. It contains a Euclidean ball about
zero of radius $c_h K^2$ with $c_h>0$. We give details so this
applies even at exceptional depths. Its support function at
$(\lambda,b)\in\mathbb R^h\times\mathbb R$ is
$$
              \sum_{n\in I_K}\left|\sum_{i<h}\lambda_i a_{n+i}
                                            +b s_{K+n}\right|. \tag{5}
$$
The elementary formula
$\sum_{j\le X}\varphi(j)=3X^2/\pi^2+O(X\ln(2X))$
follows by summing $\varphi(j)=j\sum_{d\mid j}\mu(d)/d$
and using $\sum\mu(d)/d^2=6/\pi^2$. On every subinterval
$K\alpha<n\le K\beta$ with $1\le\alpha\le\beta\le2$, the
sum of the expression inside absolute values, **before** taking
absolute values, is
$$
 \frac{3K^2}{\pi^2}\int_\alpha^\beta
       \left(x'\sum_{i<h}\lambda_i+b(1+x')\right)dx'
      +O_h((|\lambda|+|b|)K\ln K).                           \tag{6}
$$
The geometric weights in $s$ permit the shifted formula to be
summed, or one may truncate after $3\lceil\log_2 K\rceil$ terms.
Moving endpoints by bounded distances also costs $O_h(K)$ for
unit directions. If (5) were $o(K^2)$ along some unit directions,
using the two halves of $[1,2]$ in (6) would force $b=o(1)$
and $\sum\lambda_i=o(1)$.

For $h\ge1$ take a fixed index $i$ on a subsequence with
$|\lambda_i|\ge 1/(2\sqrt h)$. There are $\gg_h K$ choices of
$n$ with $\varphi(n+i)/(n+i)\ge1/2$ and
$\varphi(n+j)/(n+j)\le1/(100h^2)$ for every other $0\le j<h$.
Indeed assign each such $j$ a disjoint finite set of primes $p>h$
with product of $1-1/p$ below $1/(100h^2)$ and prescribe
$n\equiv-j\pmod p$ there. At all other primes through a
sufficiently large fixed cutoff $Y$ above the assigned primes require
$n+i\equiv1\pmod p$. This leaves one progression with constant
modulus. The mean of $\sum_{p>Y,p\mid n+i}1/p$ on it is
$O(1/Y)+o_Y(1)$ by counting one class at each prime. Thus at least
half the progression works. These positions contradict (5) being
$o(K^2)$. For $h=0$ the contradiction was immediate. The support
function criterion for a ball proves the assertion.

The same summatory formula gives
$$
 C_0=\frac{15}{2\pi^2}K^2+O(K\ln K).
$$
For any $h$ the support function criterion also gives
$$
 C_h=\min_{\lambda\in\mathbb R^h}
          \sum_n\left|s_{K+n}-\sum_{i<h}\lambda_i a_{n+i}\right|.
                                                                    \tag{7}
$$
Indeed the largest feasible point on the last axis is obtained
by intersecting the supporting half spaces with that axis.
The inradius bound allows the minimization to be restricted to
$|\lambda|=O_h(1)$. Apply (6) separately where the integrand
changes sign, then optimize over its slope to obtain
$$
 C_h\ge \frac{3K^2}{\pi^2}\min_c\int_1^2|1-cx'|\,dx'
                  -O_h(K\ln K)
     =\frac{3(\sqrt{10}-3)}{\pi^2}K^2-O_h(K\ln K).            \tag{8}
$$
The minimizing $c$ is $\sqrt{2/5}$, by splitting the mass
$x'\,dx'$ in half.

To see sharpness as $h$ grows, take primorial depths
$K=\prod_{p\le Y}p$, $Y\to\infty$. For fixed $j$,
$d(n+j)=d(K+n+j)+o(1)$ in mean over $I_K$, where $d(v)=\varphi(v)/v$.
The factors through $Y$ agree and each omitted reciprocal sum
has mean $O(1/Y+(\ln K)/K)$. In (7) take $\lambda_0=0$ and
$\lambda_j=(1+c)2^{-j}$ for $1\le j<h$, with $c=\sqrt{2/5}$.
The residual is, up to mean absolute error $o_h(K)+O(2^{-h}K)$,
$$
                 \tfrac K2(1-cn/K)\sum_{1\le j<h}2^{-j}d(n+j).
$$
The mean of each $d(n+j)$ against $|1-cn/K|$ is
$(6/\pi^2)\int_1^2|1-cx'|\,dx'+o(1)$ by partial summation.
Consequently $\liminf_K C_h/K^2$ is at most the coefficient in
(8) plus $O(2^{-h})$.

### A sharper one-row bound from the primes through seven

Use $m_*=210$, $k=K\bmod m_*$, and define periodic arrays
$$
 D_r=m_*\prod_{p\mid m_*,\ p\mid r}(1-1/p),\quad
 G_r=\sum_{j=1}^{m_*}2^{m_*-j}D_{r+j},\qquad B_*=2^{m_*}-1.
$$
On $n\equiv r\bmod m_*$ the average of $\varphi(n)/n$ is
$(6/\pi^2) m_* D_r/\sum D$, with error $O((\ln K)/K)$ over
the whole interval. More generally the sum to any cutoff within
the interval has error $O(\ln K)$, by extracting the factor
$D_r/m_*$ and expanding $\sum_{d\mid n,(d,m_*)=1}\mu(d)/d$.
The constant follows since $\sum D=m_*^2\prod_{p\mid m_*}(1-1/p^2)$.
The same estimate applies to the shifts in the tail by truncation
and partial summation. Apply (7) for $h=1$ in each class, splitting
the interval at the sign change of the conditional mean as in (8).
It gives
$$
 \frac{2C_1}{K^2}\ge\frac{6}{\pi^2\sum D}\min_\lambda
   \sum_{r=0}^{209}\int_1^2
       |(G_{r+k}/B_*)(1+x')-\lambda D_r x'|\,dx'
            -O((\ln K)/K).
$$
The minimizing $\lambda$ on the right is in $[0,9]$, since
$D_r\ge48$ and $G_r/B_*\le210$. For each $r$ choose
$1\le u_r\le2$ and minorize the absolute value by taking its
argument before $u_r$ and its negative afterwards. The integral
is then bounded below by
$$
    (G_{r+k}/B_*)(2u_r+u_r^2-11/2)+\lambda D_r(5/2-u_r^2).
$$
Add and take the worse endpoint $\lambda=0,9$.
The [integer certificate](primes.py) checks all 210 classes
with $u_r$ on the mesh $2^{-24}$, using $\pi<22/7$.
Run it with Python 3.9 or later. The lower bounds before the
vanishing error are $0.600279$ for even $K$ and $0.336061$
for odd $K$, rounded down. The strict slack above the claimed
constants absorbs both the error here and the loss in the
coverage theorem.

## 2. Two short bands of binary digits

Index $I_K$ from $i=0$ to $K-1$, starting at $K+3$.
The prefix identity gives for every integer vector
$$
  W_K(y)/M\equiv Ux-T(y)/M\pmod1,\qquad
                       U=\sum_{i=0}^{K-1}2^iy_{K+3+i}.         \tag{9}
$$
In particular all witnesses have $|T(y)|\ge w$ by multiplying
by any $q$ in (2) and using $|U|\le R$.
For $h\ge1$ the bounded minimizer in (7) gives
$|T(y)|\le C_h+O_h(1)$ when the early pairings are as required.
This proves the first assertion.

Set $Q=\lceil L\rceil$, $d=\lceil\log_2 Q\rceil$. By the
pigeonhole principle choose a reduced fraction $a/q$ such that
$$
         x=a/q+\theta,\quad 1\le q\le Q,\quad
                    |\theta|\le 1/(qQ).
$$
Write $v=z/M$ and choose an integer $j$ nearest to $qv$.
Project $v-j/q$ onto $[-R|\theta|,R|\theta|]$, obtaining $u$,
and set $e=v-j/q-u$. Then
$$
           M|e|=M\big(\|qv\|/q-R|\theta|\big)_+\le w.        \tag{10}
$$

We can match $u$ using only the top $d$ significant binary digits
of a suitable integer and separately use the lowest
$f=\lceil\log_2 q\rceil$ positions to set a residue modulo $q$.
Precisely, take $t=u/\theta$ if $\theta\ne0$ and zero otherwise.
For $t\ne0$ put
$$
 \ell=\max(f,\lfloor\log_2|t|\rfloor+1-d),\quad
           U_1=\operatorname{sgn}(t)2^\ell\lfloor|t|/2^\ell\rfloor.
$$
For $t=0$ take $U_1=0$ and $\ell=K-d$.
Use the $d$ positions beginning at $\ell$ with a common sign
to realize $U_1$. These are legal since $|t|\le R$ and $K\ge2d$.
We have $|\theta U_1-u|\ll1/Q$. For $t\ne0$ this follows from
$2^f|\theta|\le 2/Q$ at $\ell=f$, and from
$2^\ell|\theta|\le 2|u|/2^d$ at higher bands.
Choose an integer $0\le U_0<q$ by
$$
          a(U_0+U_1+U')\equiv j\pmod q,                      \tag{11}
$$
where $U'$ is the moment outside the two bands before the final
corrections. The lowest $f$ positions realize $U_0$, allowing the empty
band at $q=1$. Its extra error is at most $q|\theta|\le1/Q$.
This choice is postponed until the other positions are known.

If $e\ne0$ then either $|t|=R$ or $\theta=0$, so we may take
$\ell=K-d$ and every possible middle moment satisfies
$|\theta U'|\le 2^{K-d}|\theta|\ll1/Q$. Thus **any** choice on
the remaining positions is allowed before computing (11).
If $e=0$ we instead set the middle positions all
zero and choose (11) right away. The resulting signed sum on the
two bands has the desired weighted residue up to $O(dK)$ and
early pairings $O_h(dK)$ by (9). In this case simply apply
$O_h(d)$ exact bounded corrections, avoiding the occupied
positions. Here and below the exact correction in the case $h=0$
uses one early row to toggle parity.

In particular (10) loses at most $O(K)$ in approximating $w$.
Indeed take $U'=0$ in (11). The integer $U=U_0+U_1$ has
$|U|\le R$ and $M\|v-Ux\|\le M|e|+O(K)$.
The triangle inequality as in (9) gives $w\le M\|v-Ux\|$.

## 3. Rounding while keeping the exact corrections available

Here is the correction detail used in the dense case. A set of
$O_h(d+\ln K)$ positions disjoint from the bands can be reserved
in advance for every possible correction of size at most $C dK$
in each required coordinate, for any fixed $C$. In the weighted
coordinate this means a residue with such an integer representative.
Use the [all-depth correction](correction.md)
separately in each coordinate, with all others zero, to prepare
$\lceil Cd\rceil$ copies of $K$ and one copy of each power of two
up to $K$. Negate as necessary and use quotient and remainder
upon division by $K$. For $h=0$ use one early coordinate as in
Section 2. All supports can be disjoint, since the number used
so far is $O_h(\ln K)$ and the theorem permits $K/(\ln K)^2$
exclusions. Its final paragraph allows every $M$ here. This reserve
is needed only for $L\ge\sqrt K$, when its size is $O_h(d)$.

Assume $e\ne0$. Work on the indices left after deleting both
bands and, in the dense case, the correction reserve. The image
$Z'$ of this smaller cube satisfies
$$
                  (1-O_h(d/K))Z\subseteq Z'\subseteq Z,       \tag{12}
$$
since deleting $O_h(d)$ positions reduces every unit support
function by at most $O_h(dK)$ and $Z$ contains the ball of
Section 1. The constants can depend on $C$ here. By (10) and
(12), if $w\le C_h-AK\ln L$ with $A$ sufficiently large, we
can realize the vector
$$
                         v_*=(0,\ldots,0,-Me)
$$
on the smaller real cube.

Choose a real representation of $v_*$ of minimum $\ell^1$ norm.
After fixing its signs, take an extreme minimizing point in
the box for its magnitudes. At most $h+1$ magnitudes are strictly
between zero and one, since any more give linearly dependent
columns and a two-sided feasible variation. Discard these few
positions. The resulting ternary sum has no larger support than
the real optimum and its vector differs from $v_*$ by $O_h(K)$.

Include the two bands as in Section 2, using the rounded sum for
$U'$ in (11). By (9), $v=j/q+u+e$, and $M/Q\le K$, the weighted
error modulo $M$ has an integer representative of size $O_h(dK)$.
Indeed the phase error contributes $O(K)$ and the bands change
$T$ by $O(dK)$. The early pairing errors are $O_h(dK)$ as well.
These error constants do not depend on the reserve. Hence one
can fix $C$ large enough at the outset and apply that reserve
to correct exactly. For odd pairing the early correction needed
is only zero or one. No recomputation of (11) is needed because
the applied corrections are exact in $W_K$ itself.

When $L<\sqrt K$ the real solution of minimum norm on the smaller
cube costs $O_h(L)$, by scaling a point from its ball of radius
$\gg_h K^2$ to $v_*$, whose norm is at most $M/2$. Therefore the
rounded positions and both bands together use $o(K/(\ln K)^2)$
positions. Instead of reserving corrections, split the errors
into $O_h(d)$ bounded parts and apply the correction directly
afterwards. This proves the existence assertion in every case.

## 4. Comparing the support costs

For $w\le(1-\epsilon)C_h$, a witness gives a real vector of
cost at most its support with last coordinate $w$ and first
coordinates $O_h(1)$, by (9), a possible sign reversal and scaling.
Let $v_0=(0,\ldots,0,w)$. The ball of radius $\epsilon c_h K^2$
about $v_0$ lies in $Z$ by convexity. Mix the vector with weight
$\lambda=O_{h,\epsilon}(1/K^2)$ of a point of $Z$ to reach $v_0$
exactly. Explicitly, for starting vector $v_0+E$ use the point
$v_0-(1-\lambda)E/\lambda$. The cost increases by at most
$K\lambda$. This proves $D_h(z)\ge J_h(w)-O_{h,\epsilon}(1/K)$.

For the upper bound when $e\ne0$ take an optimizer for $J_h(w)$,
scaling and reversing signs to realize $v_*$ of Section 3.
Removing the deleted coordinates perturbs $v_*$ by $O_h(dK)$.
By (12) the ball of radius $\epsilon c_h K^2/2$ about $v_*$
lies in $Z'$ for large $K$. The same mixing argument at weight
$O_{h,\epsilon}(d/K)$ realizes $v_*$ exactly on the smaller
cube at cost $J_h(w)+O_{h,\epsilon}(d)$ or less. Use the rounding
and corrections of Section 3. For $e=0$ the direct construction
costs only $O_h(d)$. This proves (3).

If $S$ is rational then for large $K$ the fractional part of $x$
has reduced denominator $q_0$. All denominators contributing
positively to (2) must then be multiples of $q_0$, and the largest
contribution occurs at $q_0$ by the circle triangle inequality.
For odd $q_0$ the midpoint gives $w=M/(2q_0)$ as claimed.

## 5. A capacity limit detecting the denominator

For $h=0$ put $H(K)$ equal to the largest dyadic $M\le K^3$
at which all residues admit odd pairing. The same result holds if
only the midpoint is tested. Then
$$
 \limsup_K \frac{H(K)}{K^2}=
 \begin{cases}
    15q_0/\pi^2 & S\text{ rational with odd denominator part }q_0,\\
    +\infty & S\text{ irrational}.
 \end{cases}
$$
For rational $S$ the lower bound follows by taking successively
large $m$ and
$K=\lceil(2^m\pi^2/(15q_0))^{1/2}+m^2\rceil$.
The upper bound follows from (9) at the midpoint, valid even
for $M\le K^3$, since $|T(y)|\le C_0$.

In fact for irrational $S$, at unbounded depths $K$ all residues
at $M=2^{\lfloor A_0\log_2 K\rfloor}$ have $D_h(z)=O_h(\ln K)$,
and thus also at every smaller dyadic modulus. For each large
$K$ make the Dirichlet choice in Section 2. If $R\|qx\|>1/2$,
then $e=0$ for every target, giving the assertion. Otherwise,
if $R\|qx\|\le1/2$ for all large depths, write $x_K=x$ and
take a nearest numerator $p_K$ so that
$|q_K x_K-p_K|\le1/(2R)$, with $q_K\le Q=O(K^{A_0})$. At
successive depths one has $x_{K+1}=2^r x_K$ for $r=1$ or $2$.
Thus
$$
 |2^r p_Kq_{K+1}-p_{K+1}q_K|\ll K^{A_0}2^{-K}=o(1).
$$
This integer must vanish, so $p_K/(2^{2K+2-m}q_K)$ stabilizes
with limit $S$, a contradiction. Taking $A_0=3$ proves the
infinite limit. For an extension to almost $K$ bits without the
logarithmic support bound see [the separate note](full-width.md).
