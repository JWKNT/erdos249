# Exact interpolation on the original scan

The estimates [at nearby real frequencies](paired-intact-shifts.md)
raise a transfer question. Can a real multiple of an intact
comparison be reproduced modulo one, up to a fixed phase, by
multiplying ordinary harmonics from other starts or rows?

**For a single trial the multiplier must be an integer.** This
holds at every sufficiently large scale for every row and
reference at either cutoff, even using both cutoffs and all
steps together at the given gap. It concerns exact identities
on the consecutive scan. It does not bound approximate matches
or the first-harmonic average.

The proof yields an integral lattice theorem for the actual
real sums before centering. In particular the consecutive
translates of a single comparison, multiplied by $2^{m-1}$,
generate the entire integer lattice through any length
$X^{1-\eta}$ with fixed $0<\eta<1$. We first prove the
corresponding result for the half-totient gap itself.

## 1. Short blocks of gap differences generate the integer lattice

Let $G$ be an original gap, $0<G\le.075X$ and $Q_X\mid G$ as in
[the test](paired-disjoint.md#1-the-statistic). Write
$f(n)=\varphi(n)/2$, $g(n)=f(n+G)-f(n)$ for $n>2$ and
$I=[2.5565X,2.6335X]\cap\mathbb Z$. For
$1\le k\le X^{1-\eta}$ and every sufficiently large $X$,
$$
 \boxed{\displaystyle
   \sum_{t\in I}\mathbb Z (g(t),\ldots,g(t+k-1))=\mathbb Z^k.}       \tag{1}
$$
We show full rank modulo every prime. This suffices, since
after full rank at one prime the lattice has finite index,
and any prime divisor of that index would cause rank loss.

**At two.** We use the square in
[the product argument](paired-intact-identities.md#2-a-single-contribution-modulo-four).
If a nonzero $R\in\mathbb F_2[x]$ of degree below $k$ annihilates
$g$ on $I$, take a fixed even $a>2/\eta$ and a prime
$p\equiv3\bmod4$ with $z=p^a\in[2.632X,2.633X]$ by the
prime number theorem in this fixed progression. Put $D=4p$.
There is a nonzero multiple $M$ of $R$ in
$\mathbb F_2[x^D]$ of degree at most $D\deg R=o(X)$.
Indeed lift $R$ to an integral polynomial and multiply all
$R(\xi x)$ over $D$-th roots of unity. The result has integral
coefficients by Galois invariance and only powers divisible
by $D$ by rotation. The product omitting $\xi=1$ is integral
too. Reduction at a prime over two preserves nonvanishing
of each factor since the roots are units. Hence $M(E)g(y)=0$
if $y,\ldots,y+\deg M$ are in $I$, where $E$ shifts by one.

Let $e$ be the lowest exponent of $M$. Choose $\nu=0$ if
$p\mid G$, and otherwise choose $\nu=0$ or $1$ so that
$(-1)^\nu G$ is a nonsquare modulo $p$. This is possible
since $-1$ is a nonsquare. Use $y=z-\nu G-e$.
All required starts are in $I$ by the margins and degree bound.
Since $4\mid G$ eventually, every argument in the expansion
is one modulo four. At such arguments the half-totient is
odd precisely at even powers of primes three modulo four.
On the side containing $z$ all inputs are multiples of $p$,
so only $z$ contributes in the range $[2.55X,2.72X]$.
On the other side all inputs are nonsquares modulo $p$ if
$p\nmid G$. If $p\mid G$ they are also multiples of $p$ but
$z$ is excluded there by minimality of $e$. This contradicts
annihilation.

**At an odd prime $\ell$.** Here the result holds for
$k\le c_0 X$ for an absolute $c_0>0$. Suppose a nonzero
polynomial of degree below $k$ gives a recurrence for $g$
on $I$. Trim the initial and final zeros. The recurrence
extends $g$ on $[2.56X,2.62X]$ to a bi-infinite sequence $u$
of translate dimension $d<k$, for $c_0<.001$. Indeed both
outer coefficients are nonzero, so a block of the order of
the recurrence determines the extension in both directions.
A single nonzero coefficient gives the zero extension.
A bi-infinite sequence of translate dimension at most $D$
which vanishes on $D$ consecutive terms vanishes everywhere
by this same propagation applied to a shortest dependence.

Set $p=3$ unless $\ell=3$, in which case set $p=5$.
By irrationality of $\log_2 p$, choose fixed positive powers
$A,B$ of $2,p$ in either order with $1<s=A/B<1.002$.
Let
$$
 K=1+\left\lceil\frac{\ln 3}{\ln s}\right\rceil,\qquad
 a_j=A^j B^{K-j},\qquad Y_j=X/a_j\qquad (0\le j\le K).
$$
There are only two fixed lists. Take $c_0$ small enough that
$d\le10^{-5}Y_K$ for both. For all large $X$,
$2p a_j\mid G$ by the definition of $Q_X$.

For $a=a_j$, the multiplier
$$
 h_a(n)=\prod_{r^v\parallel a} r^{v-1}(r-1+\mathbf1_{r\mid n}),
 \qquad f(an)=h_a(n)f(n)
$$
uses primes $r$ and is an everywhere nonzero function of
period $2p$ over $\mathbb F_\ell$. Therefore $u(an)/h_a(n)$
has translate dimension at most $2pd\le10d$, by restricting
translates to a progression and then using each of the
$2p$ translates of the reciprocal. For $an$ in the extension
interval this sequence agrees with $f(n+G/a)-f(n)$ since
$h_a(n+G/a)=h_a(n)$.

For $1\le j\le K$ and $2.57Y_j\le n\le2.61Y_j$, the
arguments $a_j n,a_{j-1}n$ both lie in that interval.
Subtract the corresponding sequences. Writing $\gamma=G/X$,
we get an extension of dimension at most $20d$ for
$$
 f(n+G/a_j+C_j)-f(n+G/a_j),\qquad
 C_j=G/a_{j-1}-G/a_j=\gamma(s-1)Y_j\le.00015Y_j.
$$
Consequently on
$J_j=[(2.57+\gamma)Y_j,(2.61+\gamma)Y_j]$ the original $f$
has an extension of dimension at most $20d+C_j\le.00035Y_j$.
Indeed solve the difference equation of step $C_j$ globally,
seeding with the first $C_j$ values on $J_j$. Multiplication
of an annihilator of the extended right side by $x^{C_j}-1$
gives the asserted bound.

Adjacent intervals $J_j,J_{j+1}$ overlap in more than
$.03Y_{j+1}$ consecutive integers, exceeding the sum of the
dimension bounds. By propagation their extensions coincide
everywhere. The union covers $[.9Y_1,2.60Y_1]$, since
$Y_K\le Y_1/3$. This contradicts
[odd-characteristic interpolation](odd-interpolation.md).
Indeed let $D$ be the dimension of the common extension and
take $B'=\lceil.9Y_1\rceil$ and $k'=D+1$ in that theorem.
As $D\le.00035Y_K$, the last required index
$\max(2B'+5k',32k')+k'-1$ is below $2.60Y_1$.
This proves (1).

## 2. The lattice before centering

Use any finite family of intact comparisons at the common
gap. The shift $0\le d\le X^{1-\eta}$, step $h$, length
$K\in\{L,m\}$, row $r$ and reference $i$ may vary by trial.
Let $q=2^{m-1}$, $h_0=2\Pi$, $\Delta_u=x^u-1$ and put
$$
 \begin{aligned}
 F_j(x)&=(x^j-2^j)/(x-2),\\
 C(x)&=x^{d+1}\Delta_h
       (2^{m-K} x^{2rh}F_K(x)-x^{ih}F_m(x)),\\
 A(t)&=D_K^{t+d}(2r)-D_m^{t+d}(i).
 \end{aligned}
$$
Here $A$ is the actual **real** comparison before any reduction.
Write $Z(t)$ for the vector of $qA(t)$ across trials, $C_j$
for the vector of coefficients $[x^j]C$ across trials.
For any base $t_0$ in the common scan,
$$
 \boxed{\displaystyle
 \sum_t\mathbb Z(Z(t)-Z(t_0))=\sum_t\mathbb Z Z(t)
                       =\sum_j\mathbb Z C_j.}                   \tag{2}
$$
Here one can omit the extra $q\mathbb Z^n$ in the
[centered lattice](paired-intact-lattice.md).

In fact $qA(t)=C(E)\Delta_G V(t)/2$, with $\Delta_u$ now
acting by substitution of $E$ for $x$. The columns are
integral since $\Delta_{h_0}V$ is even by the
[proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and $\Delta_{h_0}$ divides every $C$. Removing a common
monic factor from all the polynomials leaves their coefficient
lattice unchanged. Multiplication gives one inclusion and
long division from the leading coefficient gives the other.
Hence $Z(t)$ lies in the right side of (2), using the columns
of $C/\Delta_{h_0}$.

For the opposite inclusion, $\Delta_{h_0}^2$ kills the affine
and periodic parts of $V$ exactly. Thus
$$
 Z(t+h_0)-Z(t)=-\sum_j C_j\big(g(t+h_0+j)-g(t+j)\big).
$$
We may use every $t\in I$ as both starts fit. The degree of
$C\Delta_{h_0}$ is at most $X^{1-\delta}$ with some fixed
$\delta>0$, since $Nh=X^{.8+.1/\ln2+o(1)}$.
Apply (1), then remove the monic factor $\Delta_{h_0}$.
This proves (2), even using just differences at distance
$h_0$ on the left.

## 3. Which multipliers can be interpolated?

Let $w$ be any vector of **real** weights and use a subscript
$w$ for the corresponding linear combination. By (2),
$$
 e(A_w(t))\text{ is constant on the scan}
 \iff C_w\in q\mathbb Z[x]
 \iff e(A_w(t))=1\text{ throughout}.                            \tag{3}
$$
Thus if $e(\alpha A_w(t))$ agrees up to a fixed phase with
$e(A_v(t))$, with both $v,w$ integral, then $\alpha C_w$
has integer coefficients. If $C_w\ne0$, $\alpha$ must be
rational with reduced denominator dividing the content of
$C_w$. In particular a single trial has primitive $C$, by
the final reference coefficient of magnitude one and the
spacing of the columns. This proves the claim at the start.
More generally $J$ consecutive translates of a single trial
give the full lattice $\mathbb Z^J$ in (2) for any
$J\le X^{1-\eta}$. Indeed over every prime field their
polynomials are consecutive monomial multiples of a nonzero
polynomial.

Here is a restriction even when the content permits the
transfer. For the same integer weights let
$$
 \begin{aligned}
 R(x)&=x^d\Delta_h(x^{2rh}-x^{ih}),\\
 P(x)&=x^d\Delta_h(2^{m-K}x^{2rh+K}-x^{ih+m}),\\
 T(x)&=(2-x)C(x)/x=2^m R(x)-P(x).
 \end{aligned}
$$
The subscript $w$ or $v$ continues to denote linear combination.
Write $U$ for the corresponding real omitted sum as in
[the ordinary products](paired-intact-identities.md). With
$F(t)=\sum_{j\ge1}2^{-j}V(t+j)$,
$$
      2^m A_w=T_w(E)\Delta_G F,\qquad
      2^m U_v=-P_v(E)\Delta_G F.
$$
These identities follow by summing the omitted slots. If
$e(A_v-\alpha A_w)$ is constant and
$$
                   \|P_v\|_\infty+|\alpha|\|T_w\|_\infty<q,
$$
then necessarily
$$
              P_v=-\alpha T_w,\qquad P_v(2)=0,\qquad
                      U_v=\alpha A_w
$$
as real sums. Indeed (3) gives $T_v-\alpha T_w\in q\mathbb Z[x]$,
so $P_v+\alpha T_w$ is a multiple of $q$ of norm below $q$.
The cap holds when $|\alpha|\le X^{-1+o(1)}$ and both sets
of weights have maximum magnitude at most $X^{.2-\epsilon}$
for fixed $\epsilon>0$, after combining identical trials.
For $J$ different steps, $s$ references and peak weight $M$,
the [incidence count](paired-intact-height.md#1-capacity)
gives $\|P\|_\infty\le2JsN(2^{m-L}+3)M$ and
$\|R\|_\infty\le4JsNM$, and $J\le2m^3$. Thus an exact
rewrite of a small real offset within this cap carries the
same perturbation in the omitted sum. This explains a
limitation of transferring the nearby-frequency estimates.

## 4. Smith factors on both lengths

Use one step, $s=1,2$ references, all rows and $J\le L$
consecutive shifts beginning at zero. Write $b=m-L$ and
$B=2^b$. The nonzero Smith factors in (2) are
$$
 1^{(N+s)J},\qquad B^{(N-1)\min(J,b)},\qquad
                (2^m)^{(N-1)(J-b)_+}.
$$
In particular at one reference the uncentered comparisons
have full real affine rank $2NJ$, even beyond $J=b$.

Remove $x\Delta_h$ by monic division. The physical starts
are at distances at least $h\gg m+J$, so the coefficient
inputs at distinct starts are disjoint blocks. The $J$
shifted reference polynomials $x^d F_m$ at each reference
are monic of distinct degrees. Their values on coefficient
inputs therefore give independent integer variables.

Subtract comparisons at one fixed reference from those
at the other if present. This gives $(s-1)J$ independent
reference differences, with redundant copies, so retain just
one reference. Change the remote coefficient inputs integrally
to those of one anchor row and the differences against it.
Subtract the anchor comparisons from every other row.
The anchor gives $2J$ unit factors, using the reference
variables and the monic polynomials up to sign
$$
              x^d(BF_L-F_m)=-x^{L+d}F_b,\qquad 0\le d<J.
$$
Each of the other $N-1$ independent remote blocks has rows
$x^dF_m,Bx^dF_L$ for $0\le d<J$. For $d\ge b$ subtract
$Bx^{d-b}F_m$ from $Bx^dF_L$, leaving $-2^m x^{d-b}F_b$.
After dividing out the indicated factors $1,B,2^m$, the
monic rows up to sign have disjoint leading degree ranges
$$
      [m-1,m+J-2],\quad[L-1,L+\min(J,b)-2],\quad[b-1,J-2],
$$
with the last empty if $J\le b$. The normalized rows have
a unit triangular minor. This proves the formula.

## 5. Real weights against the true omission

There is an additional restriction directly at the ratio of
the two harmonics. With arbitrary real weights put
$Y=A_w-U_w=R_w(E)\Delta_G F$. The two step factors in each
$R$ kill the affine and periodic parts of $V$. Therefore
$$
                    (E-2)Y(t)=2R_w(E)g(t+1).
$$
If $e(Y)$ is constant, the right side is constant modulo one.
Take another first difference. By (1) applied on the interior
scan, $2x(x-1)R_w$ has integral coefficients. Monic division
gives $2R_w\in\mathbb Z[x]$.

Whenever this integrality holds, dropping the integer prefixes
of the half-totient series gives exactly
$$
            e(Y(t))=e\big(-2^{t-1}(2^G-1)(2R_w)(2)S\big).
$$
The special first two totients are multiplied by positive powers
of two in the dropped prefixes for these starts.
The phase doubles modulo one. Constancy is now equivalent
to integrality of the displayed angle at the first start.

In particular for a single trial the polynomial $R$ is
primitive. Every real multiplier outside $\tfrac12\mathbb Z$
gives a nonconstant ratio, so the two phases separate somewhere
on the scan even for multipliers arbitrarily close to one.
The exceptional lattice includes frequency one. Under rationality,
all half-integer multipliers would give ratio one on the whole
scan at every sufficiently large scale.
