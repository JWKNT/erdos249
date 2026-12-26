# Integer weights and small alternating sums

The [smooth alternating estimate](paired-smooth-alternating.md) saves
a power of $X$ in root mean square with real weights. Here we give
a family with unit signs saving a factor $\sqrt{\ln m}$ over the
general alternating bound. We also prove a lower bound for integer
weights in terms of their total variation after removing the alternation.
Sections 5 and 6 give a two-sided formula for a single interval and
show that the gain at long lengths requires more than any fixed
power of $m$ terms.

## 1. Results

Use the original [disjoint lists](paired-disjoint.md#1-the-statistic)
and the notation of [the alternating estimates](paired-alternating.md#1-statement).
In particular
$$
 t=3n-3+j\in I,\quad B=\ln m,\quad P=m/10,\quad N=\lfloor X^{.8}\rfloor,\quad h=3H.
$$
The same strict pair, signs and odd pairing are kept throughout.
The integer coefficients below combine readings at different starts.
They do not change the coefficients on the two original positions.

* For every strict pair and every permitted step there are
  $\gg N^{3/4}$ even lengths $N^{.7}\le M\le2N$ with
  $$
                        \|E_M\|_2\ll\frac1{\sqrt m\,B}.        \tag{1}
  $$
  The lengths can be chosen independently of the pair and step. This is
  an upper bound on the omitted tails. Rationality would give it for
  the actual labels $A_M$ as well.
* Fix any nonzero integer sequence $b_r$ supported in $N\le r<3N$,
  independent of $t$. Write $w_r=(-1)^rb_r$ and assume
  $\sum_r w_r=0$. Use
  $$
  \begin{aligned}
   K&=\sum_{r\in\mathbb Z}|b_r-b_{r-1}|,\\
   E_b(t)&=\sum_r w_r\big(D_m(2r)-D_\infty(2r)\big),\\
   A_b(t)&=\sum_r w_r\operatorname{ctr}\big(D_m(2r)-D_m(i)\big).
  \end{aligned}
  $$
  Here $i=0,1$ and $\operatorname{ctr}$ is the representative modulo
  one in $[-1/2,1/2)$. Uniformly for $K\le X^{.04}$ we have
  $$
                \|E_b\|_2\gg\frac1{m\sqrt{K\ln(Km)}}.          \tag{2}
  $$
  For $K\le c_0\sqrt m$ with a sufficiently small absolute $c_0>0$,
  the **actual labels** unconditionally satisfy
  $$
          \|\operatorname{ctr}(A_b)\|_2\gg\frac1{m\sqrt{KB}}.  \tag{3}
  $$
  Both norms average over $t\in I$. In particular (2) rules out
  power savings for the tails with integer envelopes of variation
  $X^{o(1)}$, even allowing the weights to vary with the scale.

The bound (2) concerns variation and need not apply when only the
individual weights are small. Neither result gives a contradiction to
rationality.

## 2. A simultaneous approximation for the length

Put $Y=c\,mB$ for a sufficiently small absolute $c>0$. For every
integer $0\le v\le N$ consider the point with coordinates $v/p\bmod1$
at primes $P<p\le Y$. Partition the unit interval in each coordinate
into $\lceil(Y/p)^2\rceil$ equal pieces. The logarithm of the number
of boxes is at most
$$
 \pi(Y)\ln2+2\sum_{p\le Y}\ln(Y/p)\ll Y/\ln Y,
$$
by integrating the prime counting upper bound against $du/u$.
Choose $c$ so that there are at most $N^{1/4}$ boxes. In a largest
box subtract its least index from each other index and double each
difference. Discard lengths below $N^{.7}$. This leaves $\gg N^{3/4}$
distinct even $M\le2N$ with
$$
       \left\|\frac M{2p}\right\|\le(p/Y)^2\qquad(P<p\le Y),   \tag{4}
$$
where this norm is distance to an integer.

Truncate the Möbius divisors at $Y$ by
[the alternating estimate (4)](paired-alternating.md#1-statement).
The error is $O(1/\sqrt{YB}+m\sqrt{N/X})$ in root mean square.
Only primes remain since $Y<P^2$. At each fixed slot $z=t+c'+2hr$
replace $z/2^m$ by $(t+c')/2^m$ at total cost
$O((Nh/X)\ln Y)$, by partial summation since the signed count for
each prime has absolute value at most one on every prefix.
The other factor $F_U(z)$, with $U=\Pi p_*$, is constant in $r$.
These bounded factors are common to the primes and may be removed
in an upper bound on the norm.

For an interval of even length $M$, the signed count
$$
  S_p(s)=\sum_{r=N}^{N+M-1}(-1)^r\mathbf1_{r\equiv s\bmod p}
$$
has mean zero and takes values $0,1,-1$. Exactly
$\ell_p=2p\|M/(2p)\|$ residues are nonzero. Indeed whole periods
of $2p$ contribute zero, and a remainder longer than $p$ can be
replaced by the negative of the missing part. As $t$ runs modulo $p$,
the class selected by $p\mid z$ runs through all residues since
$(p,2h)=1$. For distinct primes the complete cross term vanishes
by the Chinese remainder theorem. Replacing complete means by averages
on $I$ costs $O(pq/X)$ before the weights $1/(pq)$, including the
diagonal as an upper bound. Thus at a slot the resulting sum over primes
has mean square
$$
 \ll\sum_{P<p\le Y}\frac{\ell_p}{p^3}+O(Y^2/X)
                \ll\frac1{YB}
$$
by (4). The four shifts and summable geometric slot weights preserve
this order, proving (1).

## 3. A lower bound from the endpoints

Write $I^-$ for $I$ without its last point and $\bar t$ for the
midpoint of $I^-$. Put
$$
 s_{r,\delta}=m+1+2hr+\delta,\qquad
  (\epsilon_0,\epsilon_h,\epsilon_G,\epsilon_{G+h})=(1,-1,-1,1).
$$
The single slot entering on shifting $t$ to $t+1$ gives
$$
 \begin{aligned}
 W(t)&=E_b(t+1)-2E_b(t)\\
     &=2^{-m}\sum_{r,\delta}w_r\epsilon_\delta V(t+s_{r,\delta})\\
     &=-2^{-m}\sum_{r,\delta}w_r\epsilon_\delta
                              \varphi(t+s_{r,\delta}),\\
 A_b(t+1)-2A_b(t)&\equiv W(t)\pmod1.
 \end{aligned}                                                  \tag{5}
$$
Indeed shifting the finite and infinite sums drops identical first
terms. In $A_b$ these are integers and the repeated reference cancels.
For the last equality for $W$, the difference with step $h$ of
$V(z)+\varphi(z)$ is $h F_P(z)$ by
[the sieve identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
This is independent of $r$ at each side and $\sum_r w_r=0$.

Write $e(x)=\exp(2\pi i x)$ and use angle brackets for the mean on
$I^-$. For a prime $p$ and $1\le u<p$ let
$$
 L_p(u)=\sum_{r,\delta}w_r\epsilon_\delta
   \frac{\bar t+s_{r,\delta}}{2^m} e(us_{r,\delta}/p).
$$
Expansion of $\varphi(z)=z\sum_{d\mid z}\mu(d)/d$ gives
$$
 \left\langle W(t)e(-ut/p)\right\rangle
   =-c_p L_p(u)+O(KNpm/X),\qquad
 c_p=\sum_{\substack{d\le4X\\p\mid d}}\frac{\mu(d)}{d^2}
       =-\frac1{\zeta(2)(p^2-1)}+O(1/X).                       \tag{6}
$$
For $p\nmid d$ the exponential sum on a class of step $d$ costs
$O(p)$ by the geometric series, also with the bounded monotone
prefactor. For $p\mid d$ the phase is constant and the sum of that
prefactor differs from $1/d$ times the unrestricted sum by $O(1)$
by partial summation. Sum with weights $1/d$, use $|b_r|\le K$,
and extend the absolutely convergent sum for $c_p$.

Now multiply $L_p(u)$ by $1+e(2hu/p)$. Shifting the second index
by one gives
$$
 (1+e(2hu/p)) L_p(u)=
 \sum_{r,\delta}(-1)^r\epsilon_\delta(b_r-b_{r-1})
    \frac{\bar t+s_{r,\delta}}{2^m}e(us_{r,\delta}/p)
        +O(KNh/X).                                               \tag{7}
$$
The error comes from replacing $s_{r-1,\delta}$ by $s_{r,\delta}$
in the linear prefactor only. It is $o(1)$ because
$h=X^{.1/\ln 2+o(1)}$. The main sum has at most $4K$ terms by
integrality. Their positions are distinct even including the
possible right endpoint $r=3N$. On either side this follows from
the distinct integer indices $2r,2r+1$. Across sides it follows
from $p_*\mid h$ and $p_*\nmid G$.

Put $Y_0=C Km$ with a sufficiently large absolute constant $C$.
For each nonzero endpoint discard primes in $(Y_0,2Y_0]$ dividing any
difference of this position from another endpoint. The product of
the absolute differences has logarithm $O(Km)$, so the prime number
theorem leaves $\gg Y_0/\ln Y_0$ primes **for each endpoint**.
At each of its retained primes the coefficient occupies a residue
by itself. By Parseval modulo $p$ the sum over $u\bmod p$ of the
squares of the main sum in (7) is at least $p$ times the sum of
squares of the coefficients isolated at that prime. Thus summing
over all primes of the band gives a lower bound
$$
 \gg\frac{Y_0^2}{\ln Y_0}\sum_r|b_r-b_{r-1}|^2
 \ \ge\ \frac{c_1 Y_0^2K}{\ln Y_0},
$$
using integrality again. The squared error in (7) summed over these
frequencies is $o(Y_0^2/\ln Y_0)$. As $L_p(0)=0$ by the double
difference, the same lower bound up to constants holds for the sum
of $|L_p(u)|^2$ over the band with $1\le u<p$.

The error in (6) is $o(Y_0^{-2})$ since $KNmY_0^3/X=o(1)$.
Thus the sum of squared projections of $W$ at the distinct reduced
frequencies in this band is $\gg K/(Y_0^2\ln Y_0)$. By the
[additive large sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
in its dual form, since $Y_0^2=o(X)$,
$$
             \langle W^2\rangle\gg K/(Y_0^2\ln Y_0).
$$
Equation (5) gives $\langle W^2\rangle\ll\|E_b\|_2^2$, proving (2).

## 4. Transferring the lower bound to the actual labels

Decompose $b$ into at most $K$ signed interval indicators by writing
$b_r=\sum_{a=N}^r(b_a-b_{a-1})$ for $N\le r<3N$. These intervals
start at $a$ and end at $3N-1$. From every odd length remove its
last point. All the removed terms are at that same index and have
total coefficient zero, since $\sum_r w_r=0$ and each even piece
has vanishing weight sum. Thus the removal is exact.

On each nonempty even piece, the sign $(-1)^r$ differs by $(-1)^a$
from alternation starting with $+1$. The operator is precisely
[the translated alternating operator](paired-alternating.md#1-statement)
with initial index $a$, step one and length at most $2N$.
Consequently [the deviation bound](paired-alternating-deviations.md)
applies to each piece. Take $\lambda=D\sqrt B$ for a sufficiently
large absolute $D$. This is within its range and gives probability
$O(m^{-20})$ of exceeding $D/\sqrt m$ in magnitude on any one piece.
Use $K\le c_0\sqrt m$ with $c_0 D\le1/7$. A union bound gives
$\Pr_I(|E_b|>1/7)\ll m^{-19}$, while the uniform bound on the same
pieces gives $|E_b|\ll Km$.

The same exceptional probability applies at $t$ and $t+1$ for
$t\in I^-$, since both sets of arguments lie in $I$.
Thus $|W|>1/2$ has probability $O(m^{-19})$ on $I^-$.
Replacing $W$ by $\operatorname{ctr}(W)$ costs
$o(1/(m\sqrt{KB}))$ in root mean square. Now (5) gives
$$
       |\operatorname{ctr}(W(t))|
       \le |\operatorname{ctr}(A_b(t+1))|
                     +2|\operatorname{ctr}(A_b(t))|,
$$
proving (3).

## 5. A two-sided formula for one interval

For the single interval of length $M$, $2\le M\le2N$ even, the
remaining gap between (1) and (2) can be studied using just the
distances in (4), without any totient evaluations. In this section
all sums indexed by $p$ run over primes $P<p\le P^2$. Define
$$
 \xi=(G/X)^2+\sum_{\substack{q\le P,\ q\ {\rm prime}\\q\nmid G}}q^{-3},
 \qquad
 D(M)=\frac1{m^2 B}
       +\sum_{p\nmid G}\frac{\ell_p}{p^3}
       +\xi\sum_{p\mid G}\frac{\ell_p}{p^3}.
$$
Recall $\ell_p=2p\|M/(2p)\|$. For each strict gap and each even length,
$$
 \max_H\|E_M\|_2^2\asymp D(M),\qquad
 \max_H\|\operatorname{ctr}(A_M)\|_2^2\gg D(M),                 \tag{8}
$$
where $H$ varies only through the permitted auxiliary primes $p_*$.
All constants are absolute. The first estimate also holds with the
mean over $H$ instead of the maximum. The second is unconditional on
the actual labels, and would be two-sided under rationality.

To prove this, first fix $H$ and take $W$ from (5) with
$b_r=\mathbf1_{N\le r<N+M}$. Then
$\langle W^2\rangle^{1/2}\asymp\|E_M\|_2$. Indeed in (5) the two
norms of $E_M$ restricted to $I^-$ and $I^-+1$ differ from its norm
on $I$ by $O(m/\sqrt X)$ by the uniform bound, negligible by (2).
Use the reverse triangle inequality as well as the triangle inequality.
The argument of Section 4 gives
$\|\operatorname{ctr}(A_M)\|_2\gg\langle W^2\rangle^{1/2}$ as well.

Use the [Möbius truncation](paired-alternating.md#1-statement) at
$P^2$ on both terms $E_M(t+1)-2E_M(t)$. The error in root mean
square is $O(1/(m\sqrt B))$. In the truncated difference, all but
the first and last slots cancel. The last one costs
$O(2^{-m}N\ln X)$ pointwise by the harmonic sum bound. The first
slot has a minus sign, canceled by $\mu(p)=-1$. As in Section 2
replace each linear prefactor by $t/2^m$ or $(t+G)/2^m$ according
to side, at total cost $O((m+Nh)2^{-m}\ln X)$.

Put $v=t+m+1$, $a=t F_U(v)/2^m$, $b=(t+G)F_U(v+G)/2^m$ and use
bars for inverses modulo $p$. In the notation of Section 2 set
$$
 T_p(s)=S_p(s-\overline 2)-S_p(s),\quad
 s_p=-v\overline{2h},\quad d_p=G\overline{2h}.
$$
The resulting approximation to $W$ is
$$
                W_0(t)=\sum_p
         \frac{b T_p(s_p-d_p)-a T_p(s_p)}p.                    \tag{9}
$$
The shift $-\overline2$ comes from the difference of the two lists
at spacing $h$ in the argument, since the progression step is $2h$.

In computing $\langle W_0^2\rangle$ we can average the residues of
$v$ modulo $U$ and each prime independently, keeping a separate
uniform $t\in I^-$ for the two linear factors. The error is
$O(U P^4/X)$ by partial summation. Indeed for primes $p,p'$ the
product of the residue functions has period dividing $Upp'$ and
is bounded. The bounded quadratic prefactors give error $O(Upp'/X)$
before the weights $1/(pp')$. After division and summation this is
a power saving since $U=X^{.1/\ln2+o(1)}$. Each $T_p$ has mean zero,
so the cross terms at distinct primes vanish in this independent average.

With these independent variables write $\mathbb E$ for expectation.
For each prime the mean square of the numerator in (9) is
$$
 (\mathbb E[(a-b)^2])\frac1p\sum_{s\bmod p} T_p(s)^2
 +(\mathbb E ab)\frac1p\sum_{s\bmod p}
                    (T_p(s-d_p)-T_p(s))^2.                    \tag{10}
$$
In fact $\mathbb E ab\asymp1$ and
$\mathbb E[(a-b)^2]\asymp \xi+\mathbf1_{p_*\nmid G}p_*^{-3}$.
To see this, the second moment of either $F_U$ is
$\gamma=\prod_{q\mid U}(1-2/q^2+1/q^3)$ with prime indices.
Their mixed moment $\tau$ replaces the factor by $1-2/q^2$ at
$q\nmid G$. Both products are bounded away from zero and
$\gamma-\tau\asymp\sum_{q\mid U,\,q\nmid G}q^{-3}$ over primes,
by telescoping the product. Hence
$$
 \mathbb E[(a-b)^2]
   =2^{-2m}\big(\gamma G^2+2(\gamma-\tau)\mathbb E[t(t+G)]\big).
$$
The $p_*^{-3}$ contribution is negligible compared to $1/(m^2B)$
even after summation.

Also $\sum_s T_p(s)^2\asymp\ell_p$. Indeed $S_p$ is an alternation
on $\ell_p$ consecutive cyclic positions up to an overall sign. The
overlap with the translate by $\overline2$ occurs at distances
$(p-1)/2$ and $(p+1)/2$ in the linear ordering of that interval.
The counts are $(\ell_p-(p-1)/2)_+$ and $(\ell_p-(p+1)/2)_+$,
with opposite signs in the inner product. The inner product therefore
has magnitude at most one. Since $\ell_p$ is zero or at least two,
the assertion follows.

Combining (9), (10) and the error bound with (2) gives for fixed $H$
$$
 \|E_M\|_2^2\asymp\frac1{m^2 B}
     +\sum_p\frac1{p^3}
       \left(\xi\ell_p+
          \sum_{s\bmod p}(T_p(s-d_p)-T_p(s))^2\right).           \tag{11}
$$
In this step $\|W-W_0\|_2=O(1/(m\sqrt B))$ on $I^-$ need not be
small relative to $\|W_0\|_2$. The lower bound on $\|W\|_2$ by
that same scale makes $\|W\|_2^2$ comparable with
$\|W_0\|_2^2+1/(m^2B)$ by the triangle inequality in both directions.

The inner sum in (11) is zero for $p\mid G$ and $O(\ell_p)$
otherwise. For $p\nmid G$ its average over admissible $p_*$ is
$\gg\ell_p$. Indeed $d_p$ runs through a permutation of nonzero
residues as $p_*$ runs through those classes. Each class contains
$O(m^3/(pB))$ candidate primes. This follows from the
[progression sieve](paired-alternating-large.md#3-choosing-the-step-and-lengths)
with length $\asymp m^3/p\gg m$ and sieve level $m^{1/10}$.
There are $\asymp m^3/B$ admissible primes. For every nonzero
frequency $u\bmod p$ the fraction with $\|u d_p/p\|<\eta$ is
therefore $O(\eta+1/p)$. Fixing sufficiently small $\eta>0$
shows $\mathbb E_{p_*}|e(ud_p/p)-1|^2\gg1$. Apply Parseval to
the mean-zero function $T_p$ to prove the claim and hence (8).

### Spacing of nearly minimizing lengths

As one restriction on closing the gap, fix $L>0$ and take two
lengths with $D(M),D(M')\le L/(m^2B)$. Then
$$
                   |M-M'|\ll_L1\quad\text{or}\quad
                   |M-M'|\ge X^{c_L}                            \tag{12}
$$
for some $c_L>0$. Among the primes $2m<p\le4m$, at least
$\gg m/B$ do not divide $G$, by the prime number theorem and
$\ln G\le m\ln2$. On these primes the sum of
$\ell_p(M)+\ell_p(M')$ is $O_L(m/B)$. Thus $\gg m/B$ primes have
both residual lengths bounded by a constant $C_L$. Each divides
$M-M'+j$ for some integer $|j|\le2C_L$. If none of these integers
vanishes, their product in absolute value is at least $\exp(c m)$
for some absolute $c>0$. This proves (12). The same reasoning with
$M'=0$ shows that an individual length attaining this scale is either
bounded or at least a positive power of $X$. These estimates do not
exclude isolated long lengths at the lower scale.

## 6. The gain requires longer than polynomial intervals in $m$

In fact for every fixed $A>1$ and even $2\le M\le m^A$ we have
$$
         D(M)\asymp_A\frac{\min(M,m)}{m^2 B}.                    \tag{13}
$$
Thus (8) shows the saving in (1), uniform in the step, requires
lengths larger than every fixed power of $m$ once $M\ge m$.
For $M=2$ this also shows sharpness of (2) with bounded variation
if short intervals are included.

The upper bound follows from $\ell_p\le\min(M,p)$ and the prime
counting upper bound. For $M\le m$ use $\ell_p=M$ on the primes
$2m<p\le4m$ not dividing $G$. For $M>m$ we show that for a
sufficiently small $c_A>0$ there are $\gg m/B$ primes in that
band not dividing $G$ with $\|M/(2p)\|\ge c_A$.
This suffices since then $\ell_p\gg_A m$.

Put $T=M/m$ and fix a large integer $L$, to be chosen in terms of $A$.
For $1<T\le m^{1/4}$ the condition $\|M/(2x)\|<1/(4L)$ on
$2m<x\le4m$ defines $O(T)$ intervals of lengths $O(m/(LT))$
since the derivative has magnitude $\asymp T/m$.
Apply the [upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
with level $z=m^{1/10}$ to each interval. The total number of primes
there is $O(m/(LB)+T z^4)$.

For $m^{1/4}<T\le m^{A-1}$ we need a cancellation estimate.
For every integer $d\le m^{1/10}$ put $D=m/d$. Uniformly for integers
$1\le j<L$ there exists $\delta_A>0$, independent of the fixed $L$,
such that
$$
 \left|\sum_{2D<n\le4D}e\left(\frac{j M}{2dn}\right)\right|
                         \ll_{A,L}D m^{-\delta_A}.               \tag{14}
$$
To verify this choose $k=\lceil4A+4\rceil$, $\beta=1/(4A+4)$,
$R=\lfloor D/T^{(1-\beta)/k}\rfloor$, and $f(x)=j M/(2dx)$.
Here $R\gg m^{.6}$ and $R=o(D)$. Repeated van der Corput
differencing gives, for the sum $S$ on the left,
$$
 \left|\frac{S}{D}\right|^{2^k}
 \ll_k\frac1R+\frac1{R^k}
     \sum_{1\le r_1,\ldots,r_k\le R}
      \frac1D\left|\sum_n e(\Delta_{r_1}\cdots\Delta_{r_k}f(n))\right|,
$$
where $\Delta_r f(n)=f(n+r)-f(n)$ and all shifted arguments must
lie in the interval. For one step, extend the summands by zero,
average their shifts through $R$ and use Cauchy–Schwarz over
$O(D)$ positions. Expanding the square gives the diagonal $O(1/R)$
and correlations of shifts $1,\ldots,R-1$ with weights $O(1/R)$.
Iterating with Cauchy–Schwarz on the averages gives the displayed bound.

The fraction of tuples with any $r_i<R T^{-\beta/(2k)}$ is
$O_k(T^{-\beta/(2k)})$. Otherwise the derivative of the differenced
phase is monotone of constant sign, with magnitude
$$
 \asymp_{A,L} T D^{-k-1}\prod_i r_i
     \quad\text{between } c_{A,L} T^{\beta/2}/D
                 \text{ and } C_{A,L} T^\beta/D=o(1).
$$
Indeed integrate $f^{(k+1)}$ over the box of side lengths $r_i$.
The inner sum is $O_{A,L}(D T^{-\beta/2})$ by the first derivative
bound. For a phase $g$ this follows by writing
$e(g(n))=(e(g(n+1))-e(g(n)))/(e(g(n+1)-g(n))-1)$ and summing by
parts. The reciprocal denominator has magnitude and total variation
$O(1/\lambda)$ when the increments are monotone, of fixed sign, and
have magnitude in $[\lambda,1/2]$. These estimates prove (14).

Use the nonnegative trigonometric polynomial
$$
           Q(y)=\frac4{L^2}\left|\sum_{j=0}^{L-1}e(jy)\right|^2 .
$$
It majorizes one on $\|y\|\le1/(4L)$ by the sine formula and has
constant term $4/L$. With the upper sieve weights $\lambda_d$ in
[the same sieve proof](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
choose $z=m^{\min(.04,\delta_A/10)}$. The number of primes in our
band with $\|M/(2p)\|<1/(4L)$ is at most
$$
 \sum_{2m<n\le4m} Q(M/(2n))
       \left(\sum_{d\mid n,\,d\le z}\lambda_d\right)^2
      \ll_A\frac m{LB}+O_{A,L}(z^4 m^{1-\delta_A}),
$$
taking $\delta_A\le1$ if necessary. The constant term gives the
usual sieve bound $O(m/(L\ln z)+z^4/L)$. For other frequencies
expand the square and apply (14) with $d$ there equal to a least
common multiple of two indices through $z$, using
$\sum_{d\le z}|\lambda_d|\ll z^2$.

Thus in both ranges, by choosing $L$ sufficiently large in terms
of $A$ we discard fewer than half the available primes not dividing
$G$. This proves (13). The remaining question for the lattice
construction is how small $D(M)$ can get on longer intervals,
including the range of lengths achieved in Section 2.
