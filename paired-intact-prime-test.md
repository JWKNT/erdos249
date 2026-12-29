# Testing primality with one bit from each actual row mean

For every integer $50X/m\le d\le100X/m$ there is a
primality test using one bit at each of $\asymp m^2$ sites.
The test skips a whole physical input at each site and
uses totients only below $.8d$. It needs no factorization
of $d$. A single mistake forces total discrepancy
$\gg m\ln m$ in the original odd pairing at frequency one.

With fixed rotations the same bits also predict the
entire totient given the small prime part of $d$.
There is a separate test on a single row for smaller
targets. A statistical test in §4 can give a gain of
order $X$. We do not show that any test must fail.

## 1. The actual readings

Use the [disjoint trial](paired-disjoint.md) at any
legal gap $G$ and step $h$, with $m=1+\lfloor\log_2 X\rfloor$,
$B=\ln m$, $P=m/10$, $\Pi=\prod_{p\le P}p$ and
$L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor$.
Put $e(x)=\exp(2\pi\mathrm i x)$ and let $\|x\|$ denote
distance to the nearest integer. With $\Delta_h$ the
forward difference, write
$$
 \begin{aligned}
 f(n)&=\prod_{p\mid(n,\Pi)}(1-1/p),\qquad
 \chi(n)=\mathbf1_{(n,\Pi)=1},\\
 V(n)&=\sum_{\substack{1<u<n,\ u\mid n\\(n/u,\Pi)=1}}\varphi(u)
                =nf(n)-\chi(n)-\varphi(n),\\
 D_k(t)&=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(t+j),\\
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad
 U_i=A_i-Y_i,\qquad H_i(t)=\mathbb E_r\|Y_i(t,r)\|.
 \end{aligned}
$$
Products use primes. Take either reference $i=0,1$ and
all rows $\lfloor X^{.8}\rfloor\le r<2\lfloor X^{.8}\rfloor$
with equal weights. Take
$J=[2.56X,2.63X]$ and $J_1=[2.58X,2.60X]$ on the integers.
Write $\mathcal D_i=\sum_{t\in J} H_i(t)$.
By [Charge (1)](paired-intact-charge.md) the total signed
gain with its common weight and central plateau is at least
$2.45\mathcal D_i$ up to an exponentially small boundary
error. At reference zero, [Excess (1)](paired-intact-excess.md)
also bounds $\mathcal D_0$ by a constant times the total
positive gain common to both references for all but any
fixed small fraction of comparison steps at the gap.

Take all even $a$ with $da\in J_1$ and let $M_d$ be
their number. Put $k_d=\lfloor\log_2(X/d)\rfloor$.
Here $M_d\asymp m$, $k_d\asymp B$ and $1<a<P$.
For $1\le j\le m$ take the start $t=da-ih-j\in J$.
Calculate
$$
          G_{d,a,j}(r)=A_i(t,r)+2^{-j}V(da)
$$
by skipping $da$ entirely. It occurs once by disjointness.
All retained indices $u$ are below $40X/m\le .8d$ since
the complementary divisor exceeds $P$.
Give the bit
$$
       Z_{d,a,j}=\mathbf1\left\{
            \Re\mathbb E_r e(G_{d,a,j}(r)-2^{-j}\varphi(a))
                                                        <.60\right\}.
$$
The test calls $d$ prime precisely when
$\sum_{a,j} Z_{d,a,j}<M_d k_d/8$.

**Theorem.** Every mistake satisfies
$$
     \boxed{\displaystyle
         m B\ll\sum_{a,j}H_i(da-ih-j)\le\mathcal D_i.}         \tag{1}
$$
The number of mistakes is $O(\mathcal D_i/B)$.
Indeed the starts for one $d$ are distinct, and any
$t$ occurs at most $O(m)$ times across all targets
since each $a\asymp m$ allows $O(1)$ multiples in
$m$ positions. The theorem still holds with the cutoff
chosen separately in $[.50,.70]$ at each site.

## 2. Separation by low binary digits

Here is the counting argument used throughout. Let
$Y\to\infty$, $k=\lfloor\log_2Y\rfloor$, and let $\mathcal A$
consist of all integers, or all even integers, in an interval
of length $\asymp Y$ in $[Y,4Y]$. Retain
$a=c\ell$ where $\ell>Y^{1/3}$ is the largest prime factor
and occurs just once. For $w=\lfloor\log_2(Y/c)\rfloor$,
$$
     \frac1{k|\mathcal A|}\sum_{\rm retained} w
       \ \ge\ \frac23-\int_{1/3}^{1/2}\ln\frac{1-x}{x}\,dx-o(1)
       \ >\ .6100-o(1).                                       \tag{2}
$$
Indeed $w/k=\ln\ell/\ln Y+O(1/k)$. Counting multiples
of all primes $\ell\in(Y^{1/3},4Y]$ with this logarithmic
weight gives $2/3+o(1)$ by Mertens. Repeated factors cost
$o(1)$ by summing $O(Y/\ell^2)$. For a larger prime $p$
also dividing $a$ we lose at most
$$
     \sum_{Y^{1/3}<\ell\le 2\sqrt Y}
       \frac{\ln\ell}{\ell\ln Y}
                  \sum_{\ell<p\le4Y/\ell}\frac1p+o(1),
$$
giving the displayed integral by partial summation.
The total rounding cost before normalization is
$O(Y/\ln Y)$ by the prime counting bound on $p$ and
$\sum 1/\ell=O(1)$ over this range. The same counts
apply to even multiples because these primes are odd.

Suppose an integer $R(a)$ has one of a bounded number of
forms $D_c\ell+C_c$ for each $c$, with $D_c\ne0$.
For the form used take $z=v_2(D_c)$. In the window
$z<j\le z+w$, the fraction of sites, normalized by
$k|\mathcal A|$, satisfying
$$
                         \|2^{-j}R(a)\|\ge 2^{-l}
$$
is at least $.6100(1-2^{1-l})-o(1)$ for fixed $l\ge2$.
Indeed $\lfloor R(a)/2^z\rfloor\bmod2^w$ has bounded
multiplicity at fixed $c$, by the odd slope after division
and $\ell\le4Y/c$. Among uniform $w$-bit words the
proportion of length-$l$ blocks containing both digits is
$1-2^{1-l}+o(1)$ outside an exponentially small fraction
for every fixed tolerance. Group the blocks by the residue
of the starting bit modulo $l$ and use the binomial tail
bound on each disjoint group. The exceptions over all
$c$ cost $o(Y)$ since $w\gg k$ and $\sum_c 2^w\ll Y\ln Y$.
Any block whose bits are not all equal gives the stated
distance at its highest position. Apply (2) and let the
tolerance decrease.

### Proof of (1)

By [Signed Mean §2](paired-intact-signed-mean.md)
the uniform mean of $e(U_i(t,r))$ is $\rho+o(1)$ with
$\rho=\exp(-1/(8\ln2))$. Put $R(d,a)=V(da)-\varphi(a)$.
The real reading used for the bit differs from
$$
                        \rho\cos(2\pi\,2^{-j}R(d,a))           \tag{3}
$$
by at most $2\pi H_i(t)+o(1)$. For a prime $d$ we have
$V(da)=\varphi(a)$, so every one bit costs $H_i(t)\gg1$.

For a composite $d$ write $d=bg$ with $b$ its full
part supported on primes through $P$. Then
$V(da)=\varphi(ba)(g-\varphi(g))$. Take $Y=X/d$ and
$a=c\ell$ as above. The two forms of $R(d,a)$ are
$$
 \begin{gathered}
   D_c=\varphi(bc)(g-\varphi(g))-\varphi(c),\\
   D_c(\ell-1)\quad(\ell\nmid b),\qquad
   D_c\ell+\varphi(c)\quad(\ell\mid b).
 \end{gathered}
$$
Here $D_c\ne0$. For $g=1$ it equals $-\varphi(c)$.
For composite $g$, $g-\varphi(g)\ge2$. For prime $g$
we have $b>1$ and $c$ even, so $\varphi(bc)\ge2\varphi(c)$.
The window fits since $|D_c|\le dc$ gives $z+w\le m$.
Taking $l=2$ yields at least $.30 M_d k_d$ sites where
(3) is nonpositive. Every zero bit there costs $H_i(t)\gg1$.
This proves (1).

## 3. The same bit can recover the whole totient

One can fix rotations $\theta_{a,j}\in\{0,1/8,\ldots,7/8\}$
common to **all targets and trials at this scale** so that
the bits formed by adding $\theta_{a,j}$ inside $e$ in §1
allow both of the following tasks with bound (1) per error.

* Test primality without any factor data about $d$.
* Given the small part $b$ of $d$, recover $\varphi(d)$.

For a proposed list $W_a$ of target values define
$$
      Q_{a,j}(W)=\rho\cos(2\pi(\theta_{a,j}
                                      +2^{-j}(W_a-\varphi(a)))) .
$$
Count a conflict if $Q_{a,j}\ge.73$ and the supplied bit
is one, or if $Q_{a,j}\le.47$ and the bit is zero. The
true list $V(da)$ incurs a cost $H_i(t)\gg1$ at every
conflict, by the proof of (3).

Compare the prime proposal $\varphi(a)$ with each
$u\varphi(ba)$ for integers $b\ge1$, $u\ge0$, $b\le d$,
$bu\le d$, $(b,u)\ne(1,1)$. Also compare any two such
lists at a common $b$ with different $u$, now including
$(1,1)$. By §2 each pair has at least $.30 M_d k_d$
sites with distance in turns at least $1/4$ between
its unrotated angles. In the first comparison use the
same $D_c$ with $u$ in place of $g-\varphi(g)$. In the
second use $(u-u')\varphi(bc)$. These slopes are again
nonzero and bounded by $dc$ in modulus.

Choose the rotations independently and uniformly.
At any separated site, with probability at least $1/8$
the first angle is rotated to within $1/16$ of zero.
Then the second is at least $3/16$ from zero, so their
$Q$ values are respectively above $.73$ and below $.47$.
As the pairs $(a,j)$ are distinct in each comparison,
a binomial tail bound gives at least $M_d k_d/64$ such
sites except with probability $\exp(-\Omega(mB))$.
There are only $X^{O(1)}$ comparisons, so the rotations
exist. Their selection need not use the readings or
factor any target. Indeed every proposed list has the form
$$
       A a\prod_{p\mid a,\ p\notin S}(1-1/p)
$$
with $0\le A\le100X/m$ an integer and $S$ a mask on
the primes through $P$. Take $A=u\varphi(b)$ and the
prime divisors of $b$ through $P$ to obtain the listed
proposals. One can check all pairs from this larger
family with the required initial angular separation,
still only $X^{O(1)}$ comparisons.

Call $d$ prime when its prime proposal incurs fewer than
$M_d k_d/128$ conflicts. For the second task minimize
conflicts over $W_a=(g-v)\varphi(ba)$, $1\le v\le g$,
and return $\varphi(b)v$. The true and a rival list
together incur at least $M_d k_d/64$ conflicts. Either
type of mistake therefore gives (1). Both tasks use
the identical supplied bits even when the cutoffs vary
within $[.50,.70]$.

## 4. A statistical test on the scale of the full scan

Use any rotations depending only on $a,j$, including
the rotations of §3 or all zeros. Let $Z_{d,a,j}(x)$ denote
the bit with cutoff $x$. Put
$$
 \begin{aligned}
   \beta(x)&=1-\pi^{-1}\arccos(x/\rho),\\
   E_{d,a}&=\sup_{\substack{.50\le x\le.70\\
                J'\subseteq[1,m]\ {\rm interval}}}
       \frac1m\left|\sum_{j\in J'}(Z_{d,a,j}(x)-\beta(x))\right|.
 \end{aligned}
$$
Average uniformly over $d$ in §1, then over its $a$.
We have
$$
           \boxed{\displaystyle
             \mathbb E_{d,a} E_{d,a}^2\ll\mathcal D_i/X+o(1).} \tag{4}
$$
Thus a fixed positive lower bound on this statistic
would force a gain of order $X$. Primes themselves have
vanishing density in this test.

For fixed nonzero integer $h'$ and any interval $J'$
independent of $d$, the ideal angles satisfy
$$
   \mathbb E_{d,a}\left|\frac1m\sum_{j\in J'}
        e(h'(\theta_{a,j}+2^{-j}R(d,a)))\right|^2=o(1).        \tag{5}
$$
Indeed $M_d\asymp m$, so by nonnegativity we can use
equal weights on all admissible pairs, of which there
are $\asymp X$. At fixed $a$ the condition on $d$ is
an interval. Fix small $\delta>0$ and then a large integer
$D$. Restrict $d=u\prod_{\ell=1}^s p_\ell$ so that

* the full part $u$ supported on primes through $X^{1/D}$
  is at most $X^{\delta/4}$ and has a prime divisor above $P$,
* the remaining primes are distinct, increasing and $s\ge2$.

This loses $O(1/(D\delta)+1/\ln D)+o(1)$ of the pairs.
Over the full range of $d$ the mean logarithm of the
small part is $O(\ln X/D)$ by summing over prime powers.
A repeated large prime costs $o(1)$. The counts of prime
divisors in $(P,X^{1/D}]$ and $(X^{1/D},X^{1/5}]$ have
means tending to infinity and to $\ln(D/5)$ respectively.
Their variances are at most the corresponding means
plus $o(1)$ by counting multiples of pairs of primes.
Apply Markov and Chebyshev.

On this restriction
$$
 R(d,a)=au f(au)\prod_\ell p_\ell
               -\varphi(au)\prod_\ell(p_\ell-1)-\varphi(a).
$$
At fixed $a,u,s$ take dyadic boxes $p_\ell\asymp H_\ell$
meeting the restrictions, so $H_*=\prod H_\ell\asymp_D X/(mu)$.
Expand the square, discarding the diagonal and pairs
outside $[\delta m,(1-\delta)m]^2$ at cost $O(\delta)+o(1)$.
The coefficient of the full product in each remaining
phase is
$$
      \alpha=h'(2^{-j}-2^{-j'})(au f(au)-\varphi(au)).
$$
The last factor is a positive integer by the condition
on $u$. Hence
$X^{-1+\delta-o(1)}\le|\alpha|\le X^{-3\delta/4+o(1)}$
and $|\alpha|H_*\ge X^{3\delta/4-o(1)}$.
The box estimate after [Sublist (6)](paired-intact-sublist-law.md)
saves a fixed power relative to the box volume. Primality
is an individual weight, every coordinate cut at fixed
others is an interval, and $H_\ell\gg X^{1/D}$.
The rotations supply a constant factor only.
Summing over boxes and $u$ costs only logarithmic powers
relative to $X/m$ for each $a$. Sum over $a$ and let
$X$, then $D$, then $\delta^{-1}$ tend to infinity.
This proves (5).

By trigonometric approximation from both sides, (5)
gives mean absolute discrepancy $o(1)$ for any fixed
circle arc on any fixed slot interval, normalized by $m$.
The supremum $R_*$ over all arcs and all slot intervals
still has mean $o(1)$. First use a fixed fine mesh for
the four endpoints, then sandwich each arc and interval
and let the mesh size tend to zero.

Write $H_*'=m^{-1}\sum_j H_i(da-ih-j)$. For small
$\eta>0$ the band $|\rho\cos(2\pi y)-x|\le\eta$ has
length $O(\eta)$ uniformly in the displayed cutoff range.
By (3) with the rotation included, disagreement outside
that band costs $H_i(t)\gg\eta$ once $\eta$ exceeds twice
the uniform $o(1)$ in (3). Thus
$E_{d,a}\ll R_*+\eta+H_*'/\eta$.
Taking $\eta$ of order $\sqrt{H_*'}$ plus this vanishing
error, using the trivial bound for large $H_*'$, and
averaging proves (4) by the multiplicity bound in §1.

## 5. A single row with every multiple hidden

Fix a row $r$ and a reference $i$. Let $\nu$ run over
the eight column shifts in $A_i$. Fix $\epsilon>0$
and take $1<d\le X^{1-\epsilon}$ satisfying
$$
     d\nmid \nu-ih+l
       \quad (|l|\le3m,\quad(\nu,l)\ne(ih,0)).                 \tag{6}
$$
This excludes at most $X^{o(1)}$ integers by the divisor
bound since all displayed differences are nonzero.
Again write $d=bg$ with $b$ the part supported on primes
through $P$. Assume $g>1$, since otherwise $\varphi(d)$
is known from the small factors.

Take **all** $a$ with $da\in J_1$, omitting those with
$g\mid a$. Put $Y=X/d$, $k=\lfloor\log_2 Y\rfloor$.
Compute $G_{d,a,j}(r)$ as in §1, for $1\le j\le m$.
By (6) no remaining input or retained divisor is a
multiple of $d$. Give these angles to within $1/1000$
turn and the data $a,b,d$. For $1\le v\le g$ use
$$
 W_a(v)=da f(da)-\chi(da)-v\varphi(ba).
$$
Only the factors of $a,b$ are needed for this computation.
Define
$$
 \begin{aligned}
  C_d(v)&=\min_{0\le s\le m-k}
           \mathbb E_{a,\ s<j\le s+k}
            \mathbf1_{\|G_{d,a,j}(r)-2^{-j}W_a(v)\|\le1/64},\\
  H_d&=\frac1{mY}\sum_a\sum_{j=1}^m
                         \|Y_i(da-ih-j,r)\|.
 \end{aligned}
$$
The threshold tests only the first cosine against
$\cos(\pi/32)$. Uniformly in these parameters,
$$
    C_d(\varphi(g))\ge .81-O_\epsilon(H_d),\qquad
    \max_{v\ne\varphi(g)} C_d(v)\le .62+O_\epsilon(H_d).       \tag{7}
$$
Thus returning $\varphi(b)$ times a maximizing candidate
recovers $\varphi(d)$ unless
$\sum_{J}\|Y_i(t,r)\|\gg_\epsilon mX/d$, by disjointness
since $d>3m$. With $b=1$ one may test just $v=d-1$ at
cutoff $.70$ for primality.

### Large omissions on the multiplier intervals

On every rectangle of the displayed average,
$$
  \Pr_{a,j}(\|U_i(da-ih-j,r)\|>1/256)
                         \le 1/(8\ln2)+o(1).                 \tag{8}
$$
We can include the deleted $a$ at a cost $o(1)$
since $g>P$. Terms past $3m$ cost $o(1)$ uniformly.
For an omitted slot $L+l\le3m$ write
$n=da+\nu-ih+L+l-j$, $D_l=4X2^{-L-l}$.
By [Disjoint (4)](paired-disjoint.md) its absolute
contribution is at most
$$
           D_l\sum_{p>P,\ p\mid n}1/p .
$$
For $p\nmid d$ the hit probability is $1/p+O(1/Y)$
by counting in $a$. For $p\mid d$ it is $O_\epsilon(1/m)$
by counting in $j$. There are only $O(m/B)$ prime
factors of $d$ above $P$. Thus the expected sum of
reciprocals is
$$
   \ll_\epsilon \sum_{p>P}p^{-2}+Y^{-1}\sum_{p\le4X}p^{-1}
                     +1/(mB)\ll_\epsilon 1/(mB).
$$
The total for $l>\sqrt B$ therefore costs $o(1)$ in
mean. This covers every reference omission.

For $1\le l\le\sqrt B$, hits from prime factors of $d$
cost $O_\epsilon(1/B)$ in probability per slot.
Among remaining primes exclude every hit $P<p\le D_l$.
The remaining expected contribution per slot is
$$
      \ll D_l\sum_{p>\max(P,D_l)}p^{-2}
              +O(D_l B/Y)\ll 1/B
$$
by the prime counting bound. The total probability cost
of the exclusions for one remote column is at most
$$
      \sum_{l\ge1}\sum_{P<p\le D_l}1/p+o(1)
                 =1/(32\ln2)+o(1).
$$
Indeed $\ln(D_l/P)=\sqrt B/4-l\ln2+O(1)$, so Mertens'
estimate with $O(1/\ln P)$ error gives the sum of the
positive parts divided by $B$, up to $o(1)$.
Use all four remote columns and Markov's inequality
on the remainder to obtain (8).

### Distinguishing the candidates

The fraction of $a$ with $(a,g)>1$ is $O(1/B)+o(1)$
by summing $1/p+O(1/Y)$ over prime factors of $g$.
Otherwise $V(da)=W_a(\varphi(g))$. Except on at most
$1/(8\ln2)+o(1)+O_\epsilon(H_d)$ of each rectangle,
the tested angle therefore differs from
$2^{-j}(v-\varphi(g))\varphi(ba)$ by less than $1/64$.
Indeed use (8), discard $\|Y_i(t,r)\|>1/256$ and include
the rounding error. This gives the first bound of (7).

For a false candidate take $s=v_2((v-\varphi(g))\varphi(b))$.
Then $s+k\le m$. Use §2 on the full multiplier interval,
with $R(a)=(v-\varphi(g))\varphi(ba)$ and $l=5$.
Its slope $D_c=(v-\varphi(g))\varphi(bc)$ has
$s\le v_2(D_c)\le s+\lfloor\log_2 c\rfloor$ since
$\varphi(bc)/\varphi(b)$ is an integer at most $c$.
The entire window thus lies in $s<j\le s+k$.
The ideal distance exceeds or equals $1/32$ on at least
$.6100\cdot15/16-o(1)$ of this rectangle, so the
acceptance fraction is at most
$$
       1-.6100\cdot15/16+1/(8\ln2)+o(1)+O_\epsilon(H_d).
$$
This proves (7). The shifted readings can still carry
information about $d$. No independence of those readings
from the proposed value is assumed or proved.
