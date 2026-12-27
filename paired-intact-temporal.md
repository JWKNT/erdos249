# Negative projections and the simultaneous bound with one common exception

Use the [original disjoint test](paired-disjoint.md) with its
full scan $I$, both lengths $L,m$, the odd pairing, all $N$ rows
and frequency one. Put $B=\ln m$, $J=\lfloor c\sqrt m\rfloor$
for a sufficiently small absolute $c>0$. A mask $S$ deletes
any subset of the [bands](paired-intact-bands.md)
$(2^{j-1},2^j]$, $J\le j\le2J$, with the additional option
to delete $1<d\le2^{J-1}$. The empty mask keeps all the
original proper divisors. Here $I$ is the interval of consecutive
starts $t=3n-3+j$ from the disjoint test.

**Theorem.** There is an absolute $a>0$ such that at every
sufficiently large scale, apart from at most **one mask in the
entire cube**, the following hold for every legal strict gap
and every legal step.

* For each reference $i=0,1$ separately, at least $aX$ starts have
  $$
                  C_{i,S}(t)<-\exp(-4\sqrt B)/N .               \tag{1}
  $$
  At least $aX$ starts have $C_{i,S}(t)>\exp(-4\sqrt B)/N$.
* At least $aX$ starts have $\max_i C_{i,S}(t)<.8319$.

The starts may depend on the test. The same exception works
for all these assertions. The negative threshold in (1)
implies $C_{i,S}<-m^{-C}/N$ for every fixed $C>0$ at
sufficiently large scales. The [constant-margin theorem](paired-intact-negative.md)
gives a larger individual margin with its own possible exception.
Here we identify a common exception for (1) and the
[simultaneous bound](paired-intact-every.md). The empty mask
could still be that exception.

## 1. A path statement and the two kinds of failure

Write $e(x)=\exp(2\pi\mathrm i x)$, $\Delta_h f(t)=f(t+h)-f(t)$.
At gap $F$ and step $h=2p\Pi$, with $p$ the admissible step
prime, put
$$
 \begin{aligned}
 Y_{S,k}(t)&=\sum_{n=1}^k 2^{-n} V_S(t+n),&
 Y_S&=Y_{S,\infty},\qquad f_S=\Delta_h\Delta_F Y_S,\\
 A_S(t)&=e(\Delta_h\Delta_F Y_{S,L}(t)),&
 M_S(t)&=\mathbb E_{N\le r<2N} A_S(t+2rh),\\
 R_{i,S}(t)&=e(\Delta_h\Delta_F Y_{S,m}(t+ih)),&
 C_{i,S}(t)&=\Re(M_S(t)\overline{R_{i,S}(t)}).
 \end{aligned}
$$
Here $V_S$ is the retained proper-divisor table. By integrality
$f_S(t+1)=2f_S(t)\bmod1$. Set
$$
   \eta=\exp(-3.99\sqrt B),\quad k=16384,\quad
   d_0=2^{-k-30},\quad \lambda=10^9,\quad \delta=10^{-9}.
$$
In fact (1) follows from the stronger assertion that at
least $\delta X$ starts $z$ have, for **both** references,
$$
 \operatorname{conv}\left\{
   \frac{M_S(z+vh)\overline{R_{i,S}(z+vh)}}
        {\eta/N+|M_S(z+vh)|}:0\le v<2\lambda\right\}
                \supseteq \{w\in\mathbb C:|w|\le d_0\}.       \tag{2}
$$
Use only paths contained in the scan. Each successful path
gives both projection signs in every direction, with a
relative margin. Since $d_0\eta>\exp(-4\sqrt B)$ eventually
and a start occurs in at most $2\lambda$ paths, this gives
the first assertion with $a=\delta/(2\lambda)$.

Call a trial a path failure if fewer than $\delta X$ starts
satisfy (2). Call it a modulus failure if fewer than
$\delta X$ starts have $|M_S|<.8319$. We will prove that
**if any trial at $S$ is a path failure**, every trial at
every different mask satisfies (2) on at least $\delta X$
starts and has $|M|<.8319$ on at least $\delta X$ starts.
When there is no path failure, the simultaneous bound
follows from [the simultaneous theorem](paired-intact-every.md),
taking the smaller of the two count constants. This proves
the common-exception statement in both cases.

Suppose then that along a sequence of scales two distinct
masks $S,T$ have failing trials $(F,h),(G,h')$, with a
path failure for $S$ and either kind of failure for $T$.
Use the definitions above with $G,h'$ for the second trial.
We will describe four arrays of complete angles by too few
bits to allow the distribution of their signed differences.

## 2. Four arrays and ordinary time

Take $D=2000$ and use
$$
 b_*=k\lceil 6\log_2 m/k\rceil,\qquad
 K=k\lceil10^7\log_2 m/k\rceil,\qquad
 K_j=K+j b_*,\qquad K_*=K+Db_* .
$$
Thus $K_*=O(\ln m)$ and $K_*\le1.002K$ eventually.
Let $h_1,\ldots,h_e$ be the distinct steps among $h,h'$,
where $e=1$ or $2$. Use the same spatial grid as in
[the constant-margin proof, §1](paired-intact-negative.md#1-two-trials-and-a-fixed-grid).
The central offsets are
$$
       x=\sum_{a=1}^e (2N j_a+b_a)h_a,\quad
            0\le j_a<D,\quad 1\le b_a\le2\lambda .
$$
There are $W=(2\lambda D)^e$ of them. On the enlarged grid
allow $0\le b_a\le2\lambda+1$, giving $W'\le1.0001W$.
All offsets are $o(X)$ and distinct, with separation at
least $2\Pi$. Indeed after dividing by $2\Pi$ any relation
must split into separate relations on the $j_a$ and $b_a$,
since $N$ exceeds every fixed multiple of $m^3$. Two distinct
step primes admit no nonzero relation with bounded coefficients
at large scales.

Take $t$ uniform on an interval of length $.0025X+O(1)$
inside $I\cap(I-\max(F,G))$, with margins of fixed positive
relative size. This is possible since $|I|=.078X+O(1)$ and
$\max(F,G)\le.075X$. At every enlarged offset use the arrays
$$
        f_S(t+x+v),\quad v=0,G,\qquad
        f_T(t+x+v),\quad v=0,F .
$$
The starts used below, including ordinary advances and
remote translations, are legal. Giving these turns to
$K$ binary places determines each of the following $W$
turns to within $8\cdot2^{-K}$,
$$
 \begin{aligned}
 Z_x&=\Delta_{h'}\Delta_G f_S(t+x)-\Delta_h\Delta_F f_T(t+x)\\
    &=\Delta_h\Delta_F\Delta_{h'}\Delta_G(Y_S-Y_T)(t+x).
 \end{aligned}                                                   \tag{3}
$$
The difference of the two tails involves only the low
bands on which the masks disagree.

In either trial fix a patch $v$ and denote its step by
$h_a$, using $h_a=h$ and mask $S$ in the formulas. Fix all
grid indices except $b_a$. This gives one path at layer
$j_a=j$. At layers $0\le j\le D-3$ use the $2\lambda$ bases
$0\le b_a<2\lambda$, split into two parity lines. On either
line write $y_l=t+x_l+v$, $0\le l<\lambda$ and
$y_{l+1}=y_l+2h$. At ordinary time $1\le u\le K_*$ define
$\Sigma_l(u)=N M_S(y_l+u)$. Exactly,
$$
 \Sigma_{l+1}(u)-\Sigma_l(u)
          =A_S(y_l+4Nh+u)-A_S(y_l+2Nh+u).                    \tag{4}
$$
Both endpoint sites are in this array at layers $j+2,j+1$,
with the same $b_a$. At a physical endpoint $y$, advancement
from $u-1$ to $u$ squares the unit $A_S$ and multiplies by
$$
                   e(2^{-L}\Delta_h\Delta_F V_S(y+L+u)).       \tag{5}
$$
These identities use sliding and integrality. For a single
line the eight input labels per increment per time in (5)
are all distinct across increments and times. On the same
side of the gap the columns are spaced by at least $h$,
including the two remote blocks since $N\gg\lambda$.
Across sides a collision would imply $p\mid F+i$ for
$|i|\le K_*<3m$, contrary to legality. Use the identical
construction for the second trial. Labels on different
lines may coincide.

## 3. Side information for both trials

Split the sampling interval into cells of length
$\asymp X/m^A$ with $A=10^8$. Give the cell to the decoder
and let $t_0$ be its left endpoint. In each cell apply
[the record coupling, §2](paired-intact-information.md#2-coupling-all-the-short-records)
to the ordinary start $t$ with capped valuations at primes
through $2^{2J}$. Include the first $20J$ slots of all
columns in (3). Also include slots $L+u$,
$$
                1\le u\le U=K_*+\lceil20\log_2 m\rceil ,
$$
at the four columns of every edge on the four enlarged
arrays. Identify repeated input labels $t+z$. This uses
$O(W'J+W'U)=O(J)$ labels. Increasing the absolute truncation
constant in the coupling and then taking $c$ sufficiently
small gives total variation error $\exp(-\Omega(J))$
uniformly in the cell. The cell length is $X^{1-o(1)}$,
so the CRT rounding bound there still holds.

The side information $\mathcal R$ consists of the cell and
these records only through $m^A$, which is less than
$2^{.9J}$ eventually. At each incoming label put
$$
 T_z=2^{-L}(t_0+z)\left(
      \prod_{p\le P,\ p\mid t+z}(1-1/p)
       -\prod_{p\le m^A,\ p\mid t+z}(1-1/p)\right),
                       \qquad P=m/10 .                        \tag{6}
$$
Products are over primes. Uniformly at the actual starts,
$$
             |T_z-2^{-L}V_S(t+z)|\le m^{-80000000}
$$
eventually, also for $T$ in place of $S$. Indeed
[the proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives error $O(Ym^{1-A}+2^{-L}(1+2^{4J}))$ with
$Y=X2^{-L}\asymp m\exp(\sqrt B/4)$, by freezing the
prefactor, using $O(m)$ prime factors above $m^A$ and
bounding the deleted bands by their total weight.
The initial turn of $A_S(y)/e(f_S(y))$ is known from
the four-column differences of (6) with weights
$-2^{-u}$ through $U$, to error
$O(m^{-80000000}+Y2^{-U})$ using $V_S(n)\le n$.
All these errors are $o(m^{-5})$ even after multiplication
by $2^{K_*}$ and fixed grid constants. Thus the record
supplies every finite edge through time $K_*$ to this
precision given its initial complete turn, by (5).
Equivalently, the finite edge at time $u$ is
$e(2^u f_S(y))$ times a record-dependent unit, up to this
error.

## 4. Few tiny sums for typical records

On a line use (4)–(5) with $T_z$ in place of the scaled
entries. With probability $1-o(1)$ over $\mathcal R$, on
every such line and **for every choice** of the initial
unit endpoint values and complex base sums $\Sigma_0(u)$,
$$
 \#\{(l,u):0\le l<\lambda,\ 1\le u\le K_*,\ |\Sigma_l(u)|<5\eta\}
                         \le .13\lambda K_* .                 \tag{7}
$$
Consequently the same bound holds for the true sums with
$4\eta$ in place of $5\eta$, using §3 and the true initial
values. We prove (7) for one line, uniformly in the cell.
The number of lines is fixed.

### 4.1. A random prime in one incoming label

In the independent-prime model keep random the hit indicators
on this line at primes
$$
        m\exp(B^{1/4})<p\le m\exp(4.1\sqrt B)
$$
not dividing a difference of its distinct incoming labels.
Expose the other prime coordinates used in (6). The
difference exclusions have reciprocal mass
$O(K_*^2\exp(-B^{1/4})/\ln m)=o(B^{-1/2})$ by the number
and size of the differences. At a retained prime the
labels are mutually exclusive hits of probability $1/p$
each. In this line's marginal law we may replace them by
independent Bernoulli variables also across labels at
total variation cost $O(K_*^2\sum_{p>m}p^{-2})=o(1)$.

Use the nested ranges with the same lower endpoint and
upper endpoints $m\exp(a_j\sqrt B)$, where
$$
                         a_j=4.20-.10j,\qquad 1\le j\le27 .
$$
Flag at each label the presence or absence of hits in each
of the 27 disjoint prime bands given by these endpoints.
By the prime number theorem and partial summation the
reciprocal mass of nested range $j$ is
$(a_j+o(1))/\sqrt B$. Each disjoint band thus has hit
probability $\gg1/\sqrt B$. The prime choices remain
independent between labels and disjoint bands given all
flags.

Suppose a disjoint band within range $j$ is flagged present
at a label. Conditional on these flags the probability that
$2^v T_z$ lies modulo one in any prescribed arc of radius
$O(\eta)$ is at most
$$
                    \exp(-.10j\sqrt B)
             \qquad (0\le v<H=\lceil .18\sqrt B\rceil).       \tag{8}
$$
This holds even on fixing the choices in every other band
and label. To see it, before conditioning the designated
band to be present, remove one hit in that band and charge
its probability to the resulting configuration with ratio
$1/(p-1)$. Summing over all possible hits gives an upper
bound even with multiple hits. With the remaining configuration
fixed, restoring $p$ changes $2^v T_z$ by $b/p$, with
$$
                  2^v Y/B\ll_A b\ll 2^vY
$$
by (6) and $\prod_{p\le m^A}(1-1/p)\gg_A1/B$.

For $b/p<1$, the target restricts the integers $p$ to
at most two intervals of relative length
$O(\eta m\exp(a_j\sqrt B)/b)$, giving total reciprocal
weight $O(B\exp(-(.10j+.04)\sqrt B)+1/m)$.
For $b/p\ge1$, split by $n=\lfloor b/p\rfloor$.
There are at most $\exp(.4\sqrt B)$ such values since
$.25+.18\ln2<.4$. Each gives at most two intervals
of relative length $O(\eta/n)$ and reciprocal weight
$O(\eta/n+1/m)$ even counting every integer.
Sum these bounds and divide by the band hit probability.
This proves (8), also for a rotated or conjugated unit
phase required to meet a disk of radius $O(\eta)$.

### 4.2. Disjoint time windows

For $l\ge1$ and $H\le u\le K_*$ give site $(l,u)$
weight $.10j$ for the largest $j$ for which there is a
flagged hit in range $j$ at any of the eight labels of
increment $l-1$ during times $u-H+1,\ldots,u$. If there
is none give it weight zero. The probability of weight
below $.10j$ tends to $\exp(-1.44a_j)$ since $8H$ labels
are tested. The counts at two times separated by at least
$H$ are independent. Thus the total count below each
threshold has variance $O(\lambda^2 HK_*)$. As
$H=o(K_*)$, with probability $1-o(1)$ all 27 counts are
at most
$$
             (\exp(-1.44a_j)+.0005)\lambda K_* .
$$
Fix such flags.

Use a net of at most
$(100\lambda 2^{K_*}/\eta)^{2\lambda}$ initial endpoint
choices, sufficient to approximate all sums within $\eta$
for the same base sums since squaring at most doubles a
chord error. If (7) fails, for some net choice more
than $.13\lambda K_*$ positions have modulus below $6\eta$
for some base sums. Drop $l=0$ and $u<H$, leaving at least
$.1295\lambda K_*$ of these visits. Their total weight
is at least
$$
  .1\lambda K_*\sum_{j=1}^{27}(.129-\exp(-1.44a_j))
                                      >.263\lambda K_* .      \tag{9}
$$
The numerical factor before rounding is $.2640701\ldots$
by the geometric sum.

Select one residue class of $u\bmod H$ carrying at least
a $1/H$ share of this weight. At each selected time order
the visits by site and discard the first from the weight
count, losing at most $2.7(K_*/H+1)$ in total. This leaves
weight at least $.26\lambda K_*/H$. At every remaining
visit the difference from the previous visited partial
sum at that time has modulus below $12\eta$. These
conditions do not depend on the unknown base sums.

For a fixed net choice and fixed visits the cost of the
test at weight $w$ is at most $\exp(-w\sqrt B)$ conditionally
on the preceding tests. Process selected times in increasing
order. Their time windows are disjoint. At time $u$ first
expose all remaining labels through time $u-H$, then
process successive blocks of spatial increments between
visited sites. A block ending at $l$ contains increment
$l-1$. For positive weight choose its witnessing label
at time $u-v$ from the flags. Expose every other input
in this block throughout the window. The fresh input
now enters one endpoint by a factor $e(\pm2^v T_z)$ by
(5), with that endpoint added or subtracted once in the
tested difference. No earlier test involved this input.
Apply (8), then complete the exposure of the block, and
of each window before proceeding to the next.

Summing over the net, the choice of time progression and
all subsets of visits on that progression costs at most
$$
 (100\lambda 2^{K_*}/\eta)^{2\lambda}\,
 H\,2^{\lambda(K_*/H+1)}
       \exp\left(-.26\lambda K_*\sqrt B/H\right)=o(1).
$$
Indeed the logarithm divided by $\lambda K_*$ is at most
$2\ln2-.26/.18+o(1)<-.05$.
This proves (7) in the model, hence also on the actual
records by the two total variation bounds.

## 5. Describing an array at a path failure

For each such array specify the half-open dyadic cell of
the initial complete turn at each site of layer $j$ to
depth $1+K_j$. Start with the top two layers and proceed
downwards. Give the top two layers and the three boundary
indices $b_a=0,2\lambda,2\lambda+1$ in full. At each
remaining layer the endpoints on the right of (4) are already known to
depth at least $1+K_{j+1}$. By §3 the decoder therefore
knows the offsets
$$
                    P_l(u)=\Sigma_l(u)-\Sigma_0(u)
$$
to error $o(m^{-5})$ for $1\le u\le K_j$. Indeed the
additional error from the initial cells is
$O_\lambda(2^{-b_*})$. Write $\widehat P_l(u)$ for the
computed offsets.

### 5.1. Directions without specifying the base sum

At each time and on each parity line let the unknown
$z=\Sigma_0(u)$ range over the plane. At each center
$-\widehat P_l(u)$ draw the four lines bounding an
axis-parallel square of half-width $2\eta$, and all lines
through the center in directions that are multiples of
$2^{-k-20}$ turns. There are fewer than $2^{k+21}\lambda$
lines. An arrangement of $n$ lines has at most
$1+n(n+1)/2$ open regions, by inserting the lines one
at a time. Specify the region containing a point within
$m^{-6}$ of the true base sum and off the lines. This costs
at most $2(k+\log_2\lambda+30)$ bits.

Mark each site for which this region lies inside its square.
Every mark has true modulus below $4\eta$, and each unmarked
site has modulus above $\eta$. At the latter sites the
direction of $\Sigma_l(u)$ is known to chord error at most
$2^{-k-15}$, from the angular sector and the $o(m^{-5})$
error in the sum. The description length here is independent
of the size of $\eta$.

### 5.2. From paths to moving half-circles

At time $u$ the two lines form a path starting at the site
$b_a=0$ advanced by $u$. If (2) fails there, separation from
a point of the disk gives a reference $i$ and a unit $\xi$
such that throughout the path, at the corresponding starts $s$,
$$
             \Re(\xi N M_S(s)\overline{R_{i,S}(s)})
                         >-d_0(\eta+|N M_S(s)|).
$$
Give $i$ and $\xi$ on a $2^{k+20}$-point circle grid. This
choice may vary with the path and time. On a successful path
mark every site at that time and use a dummy choice.
The cost of the two regions, the reference choice and the
rotation for a path and time is less than $.001(2\lambda)$
bits with the stated constants.

There are $n=W' K_*$ site/time positions available per
array. Include a separate subset description for positions
on successful paths, with unused positions set to zero.
The expected number of members per array is at most
$(.0000004+o(1))n$, since every fixed translation of $t$
is injective, the sampling interval has length
$.0025X+O(1)$, and fewer than $\delta X$ starts succeed.
Use a single subset over all path-failure arrays. By Markov,
except with probability at most $.004+o(1)$ the subset
has density at most $.0001$. Supply it first, at cost
at most $.0015$ bits per available position by
$H_2(.0001)<.0015$, with $H_2$ binary entropy.
By (7) the total marked fraction is then at most $.1301$.

At a failing path transfer the marks and direction tests
from base index $b_a$ to reference site $b_a+i$. Every
interior index $1\le b_a\le2\lambda-1$ receives exactly one
test or mark, regardless of the reference selected.
Discard the one boundary index reached. At every unmarked
site the actual reference projects at least $-2d_0$ onto
the corresponding rotated remote unit direction. The
complete reference differs by $O(1/B)$ in chord distance
by [the reference tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation),
uniformly also under the negligible band deletions.
Consequently the doubled complete turn at that site,
$2^u f_S(t+x+v)\bmod1$, belongs to a known closed arc
of length at most $1/2+2^{-k-3}$ for sufficiently large
scales. This includes both direction rounding errors.
The reference approximation is used only after normalization.

### 5.3. Counting words with missing tests

Give the first binary digit freely at each interior site.
Split the next $K_j$ digits into chunks of $k$ bits.
A chunk with $r$ marked times costs at most $32+r$ bits.
Here is the count, extending the
[moving half-circle argument](paired-intact-clusters.md#1-a-short-list-of-possible-complete-angles).
Fix the final angle after the chunk and trace the doubling
tree backwards. At an unmarked level the parents allowing
both predecessors lie on an arc of length at most
$2^{-k-2}$, smaller than the spacing of the translated
dyadic grid of candidate parents. Thus the count increases
by at most one. At a mark allow both predecessors everywhere.
There are at most $(k+1)2^r$ words for the fixed final angle.
As it varies, admissibility of a word can change only
at the iterated images of endpoints of the unmarked arcs,
at most $2k$ points. Counting open pieces and endpoints
separately gives at most $10(k+1)^2 2^r$ possibilities,
and $10(16385)^2<2^{32}$.

The line data determine the marks and admissible words
in order. The free layers and boundary sites cost at most
$(2/D+3/(2\lambda+2))(1+K_*)W'$ bits per array. Thus the
total for all path-failure arrays, divided by their number,
is at most
$$
 n\left(.0015+.001+.1301+32/k+2/D+3/(2\lambda+2)+o(1)\right)
                                          <.136 n .           \tag{10}
$$
This includes the successful path positions and the first
digits. It holds on a set of probability at least
$.996-o(1)$ in the original sampling interval.

## 6. A modulus failure on the other two arrays

It remains to cover the case where the $T$ trial is a
modulus failure. We describe its two arrays using average
projections. This calculation uses the **unconditional**
distribution of $t$. In particular we do not condition on
any prescribed prime hits or on (7) before taking this average.

### 6.1. One preceding direction per line and time

Take $r$ uniform on $[N,2N)$ independently of $t$, using
one draw throughout. At each enlarged site $z=t+x+v$ of
the two arrays, and at each $0\le u<K$, let $d$ be the
unit direction of $M_T(z+u-2rh')$, with a fixed convention
at zero. Then
$$
   \mathbb E_{t,r}\Re(A_T(z+u)\overline d)
           =\mathbb E_t |M_T(z+u)|+o(1)\ge .8319-.000001 .
$$
Indeed translate the interval in $t$ for each $r$ by
$-2rh'$, costing $O(Nh'/X)=o(1)$ at the boundaries, then
average over $r$ to recover the remote mean. The lower
bound uses the modulus failure and the sampling length.

At every layer fix all indices except the one for $h'$,
and split its entire enlarged range into two parity lines
of length $\lambda+1$. At a given time replace every
preceding direction by the first one on that line,
rounded on an 18-bit circle grid. Where the first modulus
is at least $.8319$, sliding changes the complex mean by
at most $2\lambda/N$ and hence its direction by $o(1)$.
The remaining probability is at most $.0000004+o(1)$
by translation. Rounding costs at most $2\pi 2^{-18}$.
Thus the expectation of the average projection over both
arrays and all clocks still exceeds $.8318$ for large
scales. Since this average is at most one, it is at least
$.8305$ with probability greater than $.007$.

On this event supply just the rounded directions at cost
$18\cdot2W'K/(\lambda+1)$ bits. The auxiliary row itself
need not be supplied. Given these directions and $\mathcal R$,
the record approximation in §3 implies that the $q=2W'$
complete turns $y_1,\ldots,y_q$ satisfy
$$
       \sum_{l=1}^q\sum_{u=0}^{K-1}
       \cos(2\pi 2^u y_l+\theta_{l,u})\ge .830 qK              \tag{11}
$$
for specified real angles $\theta_{l,u}$.

### 6.2. Counting by inverse branches

Here is the needed exponential bound for arbitrary real
shifts $\theta_u$. Set
$$
 s=1.398,\quad a_0=.97,\quad
 g=\frac{s\tanh(sa_0)}{4a_0},\qquad
 f=\ln\cosh(sa_0)-(2a_0^2-1)g,\qquad b=s-g .
$$
Then
$$
    \int_0^1\exp\left(b\sum_{u=0}^{K-1}
                \cos(2\pi 2^u y+\theta_u)\right)dy
                                \le\exp(K f+2g).               \tag{12}
$$
To see this, replacing the shifts by zero can only increase
the integral. All Fourier coefficients of $\exp(b\cos x)$
are nonnegative by expanding the exponentials with arguments
$b e^{\pm\mathrm i x}/2$. Apply the triangle inequality to
the constant coefficient of the product.

For a doubling step the two inverse branches at $x,x+\pi$
with weights $Q(x)=\exp(s\cos x)/(2\cosh s)$ have sum
$\cosh(s\cos x)/\cosh s\le1$. Keep the dependence of this
sum on the next angle $2x$, using
$$
              \ln\cosh(s\cos x)\le f+g\cos(2x).
$$
This is the tangent inequality for the concave function
$y\mapsto\ln\cosh(s\sqrt y)$ at $y=a_0^2$, since
$\tanh(v)/v$ is decreasing for $v>0$.
Increase the first coefficient from $b$ to $s$ at cost
$\exp(g)$. Averaging the first two inverse branches now
costs $\exp(f)$ and adds $g$ to the next coefficient,
restoring $s$. Iterate, bounding the terminal factor by
$\exp(g)$, to obtain (12).

Varying a point within its depth-$K$ cell changes the
unnormalized sum in (11) by at most $2\pi q$ by geometric
summation. Integrate on all cells meeting (11), using (12)
at each coordinate. Their number is at most
$$
      2^{qK(1-(.830b-f)/\ln2)+O(q)}
                                       \le 2^{.352 qK+O(q)} .
$$
For the numerical bound one can use $b>1.08255$ and
$f<.44905$. These follow by expanding the exponential
through degree 30 at $\pm sa_0$ with error at most
$e^2 2^{31}/31!$, and using the series for $\ln z$ in
$(z-1)/(z+1)$ through degree 39 at $z=\cosh(sa_0)$.
Its tail is bounded by $2|v|^{41}/(41(1-v^2))$ with
$v=(z-1)/(z+1)$. Including the preceding directions, the
two modulus-failure arrays therefore cost at most
$.353\cdot2W'K$ bits together.

## 7. The conditional Fourier bound and contradiction

If both trials are path failures, use (10) on all four
arrays. In the mixed case combine (10) on two arrays
with §6 on the other two. Their success probabilities
overlap on a set of $(t,r)$ of probability at least
$.002$ for large scales. Thus at least this fraction of
starts $t$ admit a description, with direction data that
can depend on $t$.
In either case the cost in bits is below $.99KW$ since
$$
         2\cdot1.0001(.136\cdot1.002+.353)<.99 .
$$
Use fixed padding, with arbitrary decoding conventions
for invalid descriptions. By (3), given $\mathcal R$ the
resulting descriptions specify at most $2^{.99KW}$ boxes
of side $16\cdot2^{-K}$ on the $W$-torus covering the
tested vector on a set of probability bounded below.

We verify that this is impossible at the polynomial
resolution in use. There is a single event $\mathcal G$
on $\mathcal R$, with probability $1-o(1)$, such that
for every integral vector $n\ne0$ with
$\|n\|_\infty\le2^K$ and every complex function $g$ of
the side information bounded by one in modulus,
$$
    \left|\mathbb E\mathbf1_{\mathcal G}g(\mathcal R)
                         e(n\cdot Z)\right|
                                   \le\exp(-J^{.4}).           \tag{13}
$$

Indeed take the highest differing band index $j$, setting
$j=J-1$ for the initial band alone. Require at least $.05j$
slots of $[.25j,.4j]$ with compulsory part at most
$2^{.01j}$ at the initial column $t+x$ of **every** central
offset. This defines $\mathcal G$ on the capped records
through $P$. In the coupled model the expected log of the
compulsory part at one slot is
$\sum_{p\le P}(\ln p)/(p-1)=O(\ln m)$, so Markov gives
failure probability $O_W(B/J)=o(1)$. The same holds for
actual starts by §3. This exceptional event is discarded
just once.

For a test in (13) take the least central shift $x$ of
nonzero frequency. Its initial column occurs once, with
that frequency up to sign. Every other contributing early
column lies more than $20J$ later, since all increments
are positive and exceed $20J$, and later central shifts
differ by at least $2\Pi$. Other columns need no mutual
separation. Truncating the low phases after $20J$ slots
costs $O_W(2^K2^{-16J})=\exp(-\Omega(J))$.

Now apply [the least-column argument](paired-intact-cross.md#4-cancellation-after-differencing)
to the coupled records. A prime in $(2^{.97j},2^j]$
outside the divisors of nonzero label differences can
hit only one physical label. The excluded set has size
$m^{O(1)}$. A designated hit in the least column changes
only that column of the truncated low sum. The side
information is already exposed since $m^A<2^{.9J}$.
Coincidence with an incoming label causes no further term
in the low sum. Thus [the signed-band estimate, §§2–5](paired-intact-bands.md)
applies at the least column with its signed frequency
on the top band and the same signed combination below.
It gives $O(\exp(-J^{.5}))$ on imposing the compulsory
part condition. In this use the other record coordinates
act only as a bounded multiplier. After taking absolute
values one averages over the nonswitching primes, so
the product-supply estimate is needed in mean only.
For the initial band alone use
[(4) of the full-progression proof](paired-intact-gram.md#2-a-bound-for-all-separations-between-cutoffs)
at $j=J-1$ with lower cutoff one, giving $\exp(-\Omega(J))$.
The frequency range suffices since $2^K<2^{.01(J-1)}$
eventually. Averaging over the sampling cells and including
the coupling and truncation errors proves (13).

For each description the box center $a=(a_x)$ may depend
on $\mathcal R$. Majorize its indicator by
$$
    \prod_x \frac{\pi^2}{4}
       \left|n_0^{-1}\sum_{d=0}^{n_0-1}
                         e(d(Z_x-a_x))\right|^2,
                   \qquad n_0=2^{K-6}.
$$
The sine bound gives at least one throughout the box.
The constant coefficient is $(\pi^2/(4n_0))^W$ and the
sum of absolute Fourier coefficients is $(\pi^2/4)^W$.
The record-dependent phases of the coefficients are
allowed in (13). The probability covered on $\mathcal G$
therefore does not exceed
$$
      2^{.99KW}(\pi^2/4)^W
             \left(n_0^{-W}+\exp(-J^{.4})\right)=o(1)
$$
because $W$ is fixed and $K=O(\ln m)$. This contradicts
the positive covered probability and proves the theorem.
