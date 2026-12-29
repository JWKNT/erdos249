# Translated records and a common divisor set on every row

In the [disjoint comparison](paired-disjoint.md) combine a
uniform random subset of physical starts, using the same
subset on every row. With every term retained,
[§7](#7-simultaneous-signed-gains-with-every-term-retained)
gives a two-sided bound on the signed gains attainable
at frequency one. One common weight gives each row and
reference at least a constant times its root mean square
phase discrepancy divided by $\sqrt N$, without an
additive error. Section 8 constructs the weight using only
real finite actual turns, with a quadratic loss at very
small discrepancies. Both bounds permit zero discrepancy.

A fixed set of divisor indices supplies
jointly uniform actual and omitted phases in these aggregates,
up to summable errors and the necessary common reference
shifts. This holds even given every full aggregate slot total
to a depth much larger than the original cutoffs.

Deleting **one** of these indices changes the signed comparison
at frequency one. One bounded weight works on every row at
both references. On the same weighted sample the unmodified
signed gain is negligible. Thus the other terms can compensate
the uniform summands. This result concerns aggregates and
leaves separation on the untouched trial open.

## 1. The signed comparison

Take any legal step and strict gap in [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs).
In particular
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{p\le P}p,\quad N=\lfloor X^{.8}\rfloor,\\
 h=2p_*\Pi,\quad p_*\nmid G+e\quad(|e|\le3m),\quad
 L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor,\quad
 M=2^L,\quad Q=X/M .
 \end{gathered}
$$
Write $\Delta_a f(x)=f(x+a)-f(x)$ and put
$$
 \begin{aligned}
 L_d(n)&=\mathbf1_{1<d<n,\ d\mid n,\ (n/d,\Pi)=1},&
 V(n)&=\sum_d\varphi(d)L_d(n),\\
 D_s(y)&=\sum_{j=1}^s 2^{-j}\Delta_h\Delta_G V(y+j).
 \end{aligned}
$$
Use independent fair bits $\xi_x$ on $I=[2.56X,2.60X]\cap\mathbb Z$
inside the consecutive scan. For $N\le r<2N$ and $i=0,1$ set
$$
 \begin{aligned}
 A_{ri}&=\sum_{x\in I}\xi_x(D_L(x+2rh)-D_m(x+ih)),\\
 U_{ri}&=A_{ri}-\sum_{x\in I}\xi_x(D_\infty(x+2rh)-D_\infty(x+ih)).
 \end{aligned}
$$
Use subscripts $ri,d$ for these quantities with $V$ replaced
by $\varphi(d)L_d$. Put $c(y)=\cos(2\pi y)$.

**Theorem.** There is a fixed set $\mathcal J$ of
$\lfloor X/(Nm^3)\rfloor$ squarefree indices in $[M,1.001M]$.
Fix any one $d\in\mathcal J$, write $A'_{ri}=A_{ri}-A_{ri,d}$
and use the common weight
$$
 S=\sum_{r,i}c(A'_{ri}),\qquad
 W=1-\frac S{\max(N^{3/8},|S|)} .
$$
Then $0\le W\le2$, $\mathbb E W=1+o(1)$, and uniformly
at every row and reference,
$$
 \boxed{\begin{aligned}
 \mathbb E W(c(U_{ri})-c(A'_{ri}))
              &=\frac{2/\pi^{3/2}+o(1)}{\sqrt N},\\
 \mathbb E W(c(U_{ri})-c(A_{ri}))
              &=o(N^{-1/2}).
 \end{aligned}}                                                \tag{1}
$$
The first equality also holds with $U_{ri}-U_{ri,d}$ in
place of $U_{ri}$. All occurrences of the indicated index
are removed when taking either difference.

## 2. Conditional law

Put $K=\lfloor X/(Nm^4 e^{\sqrt B})\rfloor$.
Record all totals
$$
       \sum_{x\in I}\xi_x V(x+jh+vG+w),\qquad
             0\le j<4N,\quad v=0,1,\quad 1\le w\le K .
$$
Thus $A$ is known and $U$ is known to $O(X^2 2^{-K})$
by $V(n)\le n$. More generally we may include any prescribed
additive record
$$
       \sum_{x\in I}\xi_x g(x+jh),\qquad 0\le j<4N,             \tag{2}
$$
for a function into an abelian group of order at most
$2^{H}$, $H=\lfloor X/(N m^2 e^{\sqrt B/2})\rfloor$.
The full totals fit in $o(H)$ bits per translate using
cyclic groups large enough to avoid wrap. The set
$\mathcal J$ may depend on the prescribed record.

There is an enlarged report giving also
$$
 T_{i,d}=\varphi(d)\sum_{x\in I}\xi_x\!
       \sum_{m<w\le3m}2^{-w}\Delta_h\Delta_G L_d(x+ih+w)
                            \qquad(d\in\mathcal J).
$$
One can couple to independent uniform turns
$a_{r,d},b_{i,d},u_{r,d}$, jointly independent of the
enlarged report, such that simultaneously
$$
 \begin{aligned}
 \|A_{ri,d}-(a_{r,d}-b_{i,d})\|&\le X^{-1+o(1)},\\
 \|U_{ri,d}-(u_{r,d}+T_{i,d})\|&\le 2X^{-5/4}.
 \end{aligned}                                                 \tag{3}
$$
Here $\|\cdot\|$ denotes distance to the nearest integer.
The exceptions have probability $O(X^{-1/2})$ for the
second bound and $e^{-\Omega(q)}$ for the first,
where $q=\lfloor m e^{\sqrt B/8}\rfloor$. In fact the
first bound is $O(m^{2.5\ln2}/M)$, summable over the
entire array. Thus every submask sum is covered at once.

The report can also retain a complementary Möbius expansion.
For any $2M\le D\le4X$ put
$$
 f_d(n)=(n/d)\mathbf1_{d\mid n},\qquad
 M_c(n)=\mathbf1_{c\mid n,\, n/c>D}\mu(n/c)
$$
with value zero at nonintegral quotients. Then
$\varphi(n)=\sum_{d\le D}\mu(d)f_d(n)+\sum_c cM_c(n)$.
Include every $M_c$ total at the same slots as $V$.
There are $O(Q)$ relevant $c$, so this costs
$O(KQm)=o(H)$ bits per translate. The coupling can
simultaneously give the words
$$
 C_{ri,d}=-\mu(d)\sum_{x\in I}\xi_x\sum_{w=1}^m
  2^{m-w}\Delta_h\Delta_G
  \big(f_d(x+w+2rh)-f_d(x+w+ih)\big)\pmod{2^m}
$$
as $c_{r,d}-z_{i,d}$ for independent uniform $m$-bit
words, independent also of the report and the uniform
turns, with any mismatch probability $e^{-\Omega(q)}$.

## 3. Entropy on translated blocks

We give the probabilistic argument first. In each of
$q$ independent groups take vectors $B_{t,d}$ of
independent fair bits, independent over the blocks
$-3N\le t<5N$ and a common list of $n$ indices $d$.
Vector coordinates are indexed identically at every $t$.
In each group record
$$
        R_j=\sum_{t,d}\Psi_{d,j-3t}(B_{t,d}),
                      \qquad 0\le j<4N,                       \tag{4}
$$
in an abelian group of order at most $2^{2H}$. Functions
may vary with the group.

Process $0\le t<2N$ in increasing order. In each block
use one of two fixed orders on the indices, allowing
an order also to split vectors into two pieces and
process pieces separately. Call a vector or piece in
this order a label. A label's history in one group gives
all group records and all earlier processed bits.
For a fixed order option and label $d$ in it, let
$D_{t,d}$ be the expected relative entropy in bits
of its conditional law from uniform. There are bounds
$$
               D_{t,d}\le D_d^+,\qquad
                         \sum_d D_d^+\le14H                    \tag{5}
$$
at all blocks using that option.

Indeed use a comparison product sample on the core
$[-2N,5N)$, restricting (4) to that core and extending
the records to $0\le j<7N$. Process the entire core
with the fixed option. Its deficits $D'_{u,d}$ sum
to at most $14NH$ by the entropy chain rule, since
the total deficit is the record entropy. Translate
the original sample by $0\le s<N$ blocks and its
records by $3s$. The translated domain contains the core.
Giving all exterior bits and the core records recovers
the translated records by adding the exterior terms.
The preceding core blocks and earlier labels in block
$t+s$ recover all earlier conditioned bits. Exterior
bits are independent of the core. Thus conditional
entropy monotonicity gives $D_{t,d}\le D'_{t+s,d}$.
Average in $s$ and take $D_d^+=N^{-1}\sum_u D'_{u,d}$.
Earlier blocks' internal orders do not affect this argument.

Fix a sufficiently small constant $\varepsilon>0$.
Discard indices where the sum of (5)'s majorants over
groups, pieces and options exceeds $\varepsilon^2 q/100$.
This costs $O_\varepsilon(H)$ indices. At **each** remaining
label in **each** processed block, the expected number
of groups with conditional distance from uniform
$>\varepsilon$ in variation norm is at most $q/16$
by Pinsker. We use total mass of the variation, twice
total variation distance. Since groups are independent,
more than $q/8$ bad groups occur with probability
$e^{-\Omega(q)}$.

### Conditional convolution

Consider outputs at the retained labels given by a sum
of functions of that label's bits across the groups,
in a compact abelian group, with independent noise
per label. Allow translations known from the report
or independent outside data. Suppose that using any
at least $q/2$ groups with ideal uniform bits plus
the noise gives distance at most $e^{-.1q}$ from Haar.

Condition on all histories, outside data and earlier
noises. Group laws remain independent. Outside the
exception just bounded, at least $7q/8$ groups are
good. Expand each good conditional law as uniform
plus a signed error of norm at most $\varepsilon$.
For a term using $l$ signed errors subtract its mass
times Haar. The remaining norm is at most
$\varepsilon^l e^{-.1q}$ if $l\le3q/8$, by the ideal
estimate and convolution, and at most $2\varepsilon^l$
otherwise. The total is bounded by
$$
         (1+\varepsilon)^q e^{-.1q}
                   +2^{q+1}\varepsilon^{3q/8}
                        =e^{-\Omega(q)}.
$$
Thus the conditional error is exponentially small
in expectation. Conditioning instead on just earlier
outputs and records costs nothing by convexity.
Replacing outputs by independent Haar laws from last
to first proves joint variation error
$O(Nn e^{-\Omega(q)})$. One may include bits of
an initial segment of labels in the report and apply
this argument to the rest, since these bits already
belong to every later history. Discarded indices stay
in the underlying groups throughout.

## 4. Isolated divisor hits

In $[M,1.001M]$ there are $\gg M$ squarefree $d$ with
$\varphi(d)\ge M/2$ and $v_d=v_2(\varphi(d))\le2.5B$.
For detail condition a uniform integer there to avoid
all primes through a sufficiently large fixed $C$.
A prime $C<p\le M^{1/10}$ divides it with probability
$1/p+O_C(1/M)$ by periodicity, while larger primes
cost $O_C(1/p+1/M)$. Thus the mean of $\sum_{p\mid d}1/p$
and the probability of a square factor are each at most
$\sum_{n>C}n^{-2}+o(1)$, using periodicity also for
small squares. By [Prime Poisson (2)](prime-poisson.md#1-weighted-prime-sums),
with $v(p)=v_2(p-1)$,
$\sum_{2<p\le y}v(p)/p=2\ln\ln y+O(1)$.
Also $\sum_{2<p\le2M}v(p)=O(M B/m)$, splitting at
$3\log_2 m$ and bounding the high valuations by
counting all integers in the progression. Therefore
$\mathbb E\sum_{2<p\mid d}v(p)\le2B+O_C(1)$.
Markov's inequality gives the assertion.

Use the offsets
$$
 \mathcal A=\{(3t+b)h+vG+w:\ -3N\le t<5N,\quad
      b=0,1,2,\quad v=0,1,\quad1\le w\le3m\}.
$$
They are distinct by the step-prime exclusion, $h>3m$
and $G>3m$. Their differences number $O(Nm)$.
Discard indices dividing a nonzero difference at
cost $NX^{o(1)}$ by the divisor bound.

For each gap side $v$ take two lists of $2q$ quotients
$u$, of type $p$ or $3p$ respectively, with $p$
prime and $Mu-vG\in[2.575X,2.585X]$. There are
$\gg Q/\ln Q$ choices of each type by the prime number
theorem, enough since $Q/\ln Q\gg q$ with diverging
ratio. Every corresponding $x=du-a$, $a\in\mathcal A$
on that side, belongs to $I$ since $Nh=o(X)$.

Count collisions $du+\delta=d'u'$ with $d'\ne d$
in the block and $\delta$ an offset difference.
For fixed listed $u$ and $\delta$, the relevant $u'$
are $\asymp Q$. For each, at most $1+M(u,u')/u'$
indices $d$ work. The gcd is at most three unless
$p\mid u'$, which happens at boundedly many $u'$.
The total is $O(M)$ per $u,\delta$.
Sample each eligible index independently with probability
$\alpha=c_0/(Nm)$ and delete each with at least $q$
outgoing collisions with other sampled indices.
Expected deletions are $O(\alpha^2 MNm)$ compared
to expected size $\gg\alpha M$. For sufficiently small
$c_0>0$ fix a surviving pool of size
$n\gg M/(Nm)$, so $n/H\to\infty$.

For each surviving index number $q$ collision-free
quotients on each list. At their starts $x=du-a$
only that index at that offset can divide $x+a'$
among all pool indices and $a'\in\mathcal A$.
In particular these starts are distinct. Make a group
for each quotient number, using all its bits at all
offsets, types and indices. Use the records (2) in
each group separately and give all bits outside
the groups. The contribution from one bit is
$$
 \xi_{du-(3t+b)h-vG-w}\ g(du+(j-3t-b)h-vG-w).
$$
This has exactly the form (4). The extra group bits at
$t<0$ and $t\ge2N$ remain hidden except through
the records.

## 5. Proof of the conditional law

Use §3 with two options. At $t=0$ process the
$w>m$ bits first over all indices, then the $w\le m$
bits, in fixed index order in each part. Include that
initial part in the report, giving all $T_{i,d}$ by
isolation. At $1\le t<2N$ take whole vectors in
index order. After the discard of §3 trim the surviving
set to the stated size, possible since $n/H\to\infty$
and $H\gg X/(Nm^3)$.

At each retained label take three separate columns
$j=3t+b$, $b=0,1,2$. For each column the actual output
uses the single operator $\Delta_G$ at $x+jh$
on $\varphi(d)L_d$, with the original dyadic weights
through $m$ for $t=0$ and through $L$ otherwise.
Take the corresponding column low word on $-\mu(d)f_d$
through $m$. For $t>0$ take also the negative literal
tail from $L+1$ through $3m$. All sums use the same
bits $\xi_x$. Isolation makes them functions of the
label's bits and known outside data.

For the ideal estimate of §3 take any at least $q/2$
groups with uniform bits. The $p$ type contributes a unit
literal incidence while the $3p$ type contributes zero.
At each actual column the ideal sum before translation
is uniform on the grid of spacing $2^{v_d-s}$ for its
cutoff $s$. Indeed one group supplies one prime bit
on side zero for each $v_d<w\le s$, whose coefficients
$\varphi(d)2^{-w}$ give a bijection onto that grid.
Add an independent uniform jitter of this width to obtain
Haar measure. Independently, after fixing all prime bits,
the $3p$ bits at $1\le w\le m$ in one group give all
word valuations $m-w$ once on side zero, since $3p$
and $\mu(d)$ are odd. Thus the low words are independent
uniform residues.

The tails use separate prime bits. Put $F=\lfloor X^{7/4}\rfloor$.
For $1\le |l|\le 2F$ choose
$$
 w=\lfloor\log_2(|l|\varphi(d))\rfloor+2\in[L+1,3m].
$$
Then $2^{-w}|l|\varphi(d)\in[1/4,1/2)$, giving characteristic
modulus at most $1/\sqrt2$ per ideal group at this slot.
Add independent noise to each tail with density
proportional to $|\sum_{k=0}^{F-1}e^{2\pi i k y}|^4$.
The resulting density differs from one by $O(F2^{-q/4})$
uniformly by Fourier inversion. Noise exceeding
$X^{-5/4}/2$ in circular distance has probability
$O(X^{-3/2})$, since the normalizer is $\gg F^3$ by
integration near zero and the numerator is $O(\|y\|^{-4})$.

The three columns together thus satisfy the ideal
estimate with error $\le e^{-.1q}$. Apply §3 and
couple their smoothed outputs to independent uniform
coordinates, with any mismatch probability
$O(Nn e^{-\Omega(q)})=e^{-\Omega(q)}$.
Use column $2r+1$ minus column $2r$ in each remote pair.
Take the two adjacent differences of columns $0,1,2$
at the reference. These differences are jointly independent
uniform by conditioning on the middle column. The
actual jitters have the stated bound. A union bound
over $O(N|\mathcal J|)$ tails handles their noises,
and the remaining error beyond $3m$ for one index
is $O(X2^{-3m})$ since
$\varphi(d)\sum_{x\in I}L_d(x+a)\ll X$ at every offset.
This proves (3) and the assertion on the words.

## 6. Signed gain at frequency one

First
$$
 |\mathbb E e(A_{ri})|+|\mathbb E e(U_{ri})|
                   \le e^{-\Omega(X/B)},\qquad
                 e(y)=\exp(2\pi i y).                          \tag{6}
$$
For a binary aggregate of real values $f(x)$ the modulus
is $\prod_x|\cos(\pi f(x))|\le\exp(-2\sum_x\|f(x)\|^2)$.
For the original omission the mean cosine over $I$
is $\rho+o(1)$ with $\rho=\exp(-1/(8\ln2))<1$
by [Poisson (1)](paired-poisson.md). Indeed split $I$
by residues modulo $2h$ into chunks of $N$ successive
points in each class, losing $O(Nh)=o(X)$ points.
Each chunk is one original remote progression after
moving the first point back by $2Nh$, still in the scan.
The reference omission is uniformly $o(1)$ by
[Disjoint (5)](paired-disjoint.md).

For the original actual summand $f(x)$ the doubling
difference $2f(x)-f(x+1)$ is congruent modulo one to
$$
  -M^{-1}\Delta_h\Delta_G V(x+2rh+L+1)
             +2^{-m}\Delta_h\Delta_G V(x+ih+m+1).
$$
The reference term is $O(1/B)$ since
$V(n)\le n\sum_{p\mid n,\,p>P}1/p\ll X/B$
in this range. Put $n=x+2rh+L+1$.
At $\gg X/B$ interior starts the remote term has
norm bounded below by a positive constant.

To see this, choose $9Q<p\le10Q$ prime avoiding the
three offsets $h,G,h+G$. Their prime factors cost
$O(m/B)=o(Q/B)$ choices. Condition on $p\mid n$.
At the four remote inputs exclude all other hits by
primes in $(P,20Q]$, at probability cost $o(1)$ by
Mertens and counting on this progression. For primes
above $20Q$ the conditional expected sum of reciprocals
of hits at these inputs is
$O(1/(Q B)+p B/X)=o(1/Q)$ by prime counting and CRT.
Also $F_P(n)=\prod_{l\le P,\ l\mid n}(1-1/l)$ over
primes $l$ exceeds a fixed positive constant with
conditional probability at least $.9$, by bounding the
mean of $-\ln F_P(n)$ using $\sum_l l^{-2}$.
Thus on a positive conditional fraction the remote
term is $-n F_P(n)/(M p)+o(1)$ by [Disjoint (2)](paired-disjoint.md).
Its magnitude lies between a positive constant and $1/2$.
The events for different $p$ are disjoint, proving
the count by the prime number theorem. Consequently
$\sum_{x\in I}\|f(x)\|^2\gg X/B$, proving (6).

### A single weight for all rows

Use (3) for the fixed $d$. Conditional on the report
the ideal versions of $A'_{ri}$ can be written as
$Z_r-Y_i$ for independent uniform turns $Z_r,Y_i$.
Indeed $A$ itself is known and separates as a remote
minus a reference term, both known. The analogous
modified omissions have uniform marginals independent
of these ideal actual turns, using their known totals
through $K$. The untouched omissions are known to
$O(X^2 2^{-K})$.

Replacing $W$ by its ideal version in bounded
expectations costs at most
$O(N^{5/8}X^{-1+o(1)})+e^{-\Omega(q)}=o(N^{-1/2})$
by the Lipschitz constant $N^{-3/8}$ of the clipping.
The per-coordinate cosine replacements in (3) also
cost $o(N^{-1/2})$ including the exceptional probability.

Write $S_0=\sum_{r,i}c(Z_r-Y_i)$. It has symmetric
law, so the ideal weight has conditional mean one.
Thus (6) gives the second line of (1) and handles
the untouched omission in the first. The modified
omission also has zero ideal weighted cosine mean
by independence. By symmetry in the rows and references
each negative modified actual cosine has ideal weighted mean
$$
 \frac1{2N}\mathbb E
       \frac{S_0^2}{\max(N^{3/8},|S_0|)}
      =\frac{\mathbb E|S_0|+O(N^{3/8})}{2N}.
$$
Conditional on the two reference turns $S_0$ has the
law of $|e(Y_0)+e(Y_1)|\sum_r c(Z_r)$.
The first factor has mean $4/\pi$.
The sum has mean absolute value $(1+o(1))\sqrt{N/\pi}$
by the central limit theorem and uniform integrability
after scaling by $\sqrt N$. This proves (1).


## 7. Simultaneous signed gains with every term retained

Here the weight may depend on the full phases.
There is a two-sided description up to absolute constants,
with no additive error even for arbitrarily small discrepancies.
Use the original aggregates $A,U$ of §1 and put
$$
 Y_{ri}=A_{ri}-U_{ri},\qquad
 \delta_{ri}^2=\mathbb E|1-e(Y_{ri})|^2,\qquad
 G_{ri}=c(U_{ri})-c(A_{ri}).
$$

**Theorem.** For absolute constants $a,b>0$ and all
sufficiently large trials, the set of attainable vectors
satisfies
$$
 \boxed{\displaystyle
   a\,\mathbb B_2\ \subseteq\
     \left\{\left(\frac{\mathbb E W G_{ri}}{\delta_{ri}}\right)_{r,i}:
                      0\le W\le2,\quad \mathbb E W=1\right\}
              \ \subseteq\ b\,\mathbb B_2,}                    \tag{7}
$$
omitting all zero-discrepancy coordinates.
Here $\mathbb B_2$ is the real Euclidean unit ball.
In particular one common such weight gives
$$
         \mathbb E W G_{ri}\ge
                   \frac{a\,\delta_{ri}}{\sqrt{2N}}
                      \qquad\text{at every row and reference}.
$$
The weight in (7) is chosen anew. It is not required
to be the finite-list weight of (1).

For the physical single-start values $y_{ri}(x)$ defined
by $Y_{ri}=\sum_{x\in I}\xi_x y_{ri}(x)$,
$$
   \delta_{ri}^2\ge 2\left(1-\exp\left(
                      -2\sum_{x\in I}\|y_{ri}(x)\|^2\right)\right)
                                                               \tag{8}
$$
by the binary product calculation in §6.
Thus a nonintegral single-start discrepancy suffices
for a strictly positive gain on that coordinate. If every
$y_{ri}(x)$ is integral, the corresponding gain vanishes.

### Entering slots on several rows

Let $a_{ri}(x)$ be the single-start value of $A_{ri}$,
and use integer coefficients to form
$$
     f(x)=\sum_{r,i}\big(k_{ri} a_{ri}(x)+l_{ri} y_{ri}(x)\big),
        \qquad \sum |k_{ri}|\le4 .
$$
Suppose that some row sum $\sum_i k_{ri}$ or reference sum
$\sum_r k_{ri}$ is nonzero. We claim that
$$
                 \sum_{x\in I}\|f(x)\|^2
                         \gg X/(m^2 B).                        \tag{9}
$$
Indeed the complete terms disappear modulo one from
$2f(x)-f(x+1)$, since each entering first slot is integral.
For the rest use the entering formula of §6.

If some row sum is nonzero, there are at most sixteen
remote inputs with nonzero coefficients. They have
distinct offsets by legality and the disjoint column
pairs $2r,2r+1$. At a chosen one of them use the prime
argument of §6 with $100Q<p\le200Q$, excluding divisors
of differences to the other remote inputs. On $\gg X/B$
starts that single input contributes magnitude
between a positive constant and $1/2$, including its
nonzero integer coefficient of magnitude at most four.
All the other inputs together contribute $o(1)$ there,
including the reference terms uniformly. This proves
the stronger lower bound $\gg X/B$.

Otherwise only reference inputs remain, with nonzero
coefficient at some column since the two adjacent
differences on three columns are linearly independent.
There are at most six inputs. At one nonzero input use
$100m<p\le200m$ avoiding divisors of the at most five
differences to the others. These exclusions cost at most
$(5\ln 2+o(1))m/B$ primes by the size of the differences,
leaving $\gg m/B$ choices. As in §6 the other prime
hits in $(P,400m]$ can be excluded at conditional
cost $o(1)$, and hits above $400m$ contribute $o(1/m)$
on all but relative $o(1)$ by the reciprocal estimate.
The single contribution after scaling by $2^{-m}$
therefore has magnitude $\asymp1/m$ on $\gg X/B$
starts. In either case use
$\|2f(x)-f(x+1)\|\le2\|f(x)\|+\|f(x+1)\|$ to obtain (9).

### Relative estimates for products

Write $j=(r,i)$ for a coordinate retained in (7).
Set $H_j=e(A_j)(e(-Y_j)-1)/\delta_j$, so
$\Re H_j=G_j/\delta_j$ and $\mathbb E|H_j|^2=1$.
We have
$$
                     \mathbb E|H_j|^4\ll1 .                   \tag{10}
$$
Indeed this is immediate when $\delta_j\ge1/2$.
Otherwise (8) gives $\sum_x\|y_j(x)\|^2\ll\delta_j^2$.
Changing a bit moves $|1-e(Y_j)|$ by at most
$2\pi\|y_j(x)\|$, so the bounded differences inequality
gives fourth centered moment $O(\delta_j^4)$ by
integration. Its mean is at most $\delta_j$.

In a product of at most four $H_j$'s or their conjugates,
take $k_j$ to count occurrences with sign $+1$ for
unconjugated and $-1$ for conjugated factors.
If (9)'s row or reference sum condition holds, then
the expectation of the product is
$$
                          e^{-\Omega(X/(m^2 B))}
                        \quad\text{in modulus}.               \tag{11}
$$
For factors with $\delta_j\ge1/2$ expand the parenthesis
directly at bounded cost. For smaller ones telescope
$$
 \frac{e(-Y_j)-1}{\delta_j}
   =\sum_x \frac{e(-\xi_x y_j(x))-1}{\delta_j}\,
                  e\left(-\sum_{z<x}\xi_z y_j(z)\right).
$$
Each prefactor is $O(1)$ by (8). For one term in the
expansion condition on the at most four bits in these
prefactors. Their removal costs $O(1)$ in (9).
The added prefixes perturb $f$ on the remaining sites
by a function of circular $\ell^2$ norm $O(1)$, also
by (8). Thus the squared norm still has the same
order lower bound. Apply the binary product estimate
of §6 on those sites. The $O(X^4)$ terms cost a
negligible factor, proving (11).

### Attaining the whole ball

For real coefficients $u_0,u_j$ set
$Z=u_0+\sum_j u_j\Re H_j$. We have
$$
       \mathbb E Z^2=u_0^2+\tfrac12\sum_j u_j^2
                                  +o(\|u\|_2^2),\qquad
       \mathbb E Z^4\ll\|u\|_2^4 .
$$
For the second moment the only surviving pairs are
opposite signs at the same coordinate, by (11).
For the fourth moment first omit $u_0$. By (11) each
row in a surviving quadruple occurs an even number of
times. The sum of absolute coefficient products is thus
at most $3(\sum_r(\sum_i|u_{ri}|)^2)^2\ll\|u\|_2^4$,
and (10) bounds each expectation by Hölder.
The discarded terms in both estimates are negligible
even after summing over all tuples.

It follows by interpolation that
$\mathbb E|Z|\asymp\|u\|_2$. This is exactly the support
function of the compact convex set of vectors
$(\mathbb E F,(\mathbb E F\Re H_j)_j)$ with real $|F|\le1$.
By separation the set contains a fixed Euclidean ball
centered at zero and is contained in one of fixed radius.
Take the slice $\mathbb E F=0$ and put $W=1+F$.
The translation by $(\mathbb E\Re H_j)_j$ has norm
$o(1)$ by (11). This proves (7).

## 8. A weight determined by the finite actual turns

The simultaneous lower bound of §7 admits a weight
determined by the **real finite actual turns alone** on
the consecutive scan, with a quadratic loss only at
very small discrepancies.

More precisely one common $0\le W\le2$ with $\mathbb EW=1$
gives on every coordinate $j=(r,i)$
$$
 \mathbb E W G_j\gg \frac{1}{\sqrt N}
   \begin{cases}
     \delta_j,&\delta_j\ge 2^{-.001X},\\
     \delta_j^2,&\delta_j<2^{-.001X}.
   \end{cases}                                                \tag{12}
$$
The bound has no additive error. It applies also when
the discrepancy vanishes, a possibility not ruled out.

### The two reference columns

Write $a_j(x)$ for the actual single-start turn and
$F(x)=D_\infty(x)$. Fix any one remote row $r_0$. Then
$$
 R(x)=a_{r_0,0}(x)-a_{r_0,1}(x)
      =D_m(x+h)-D_m(x).
$$
Since $D_m(x)=F(x)-2^{-m}F(x+m)$, choose
$J=\lfloor .005 X/m\rfloor$ and use the finite estimates
$$
 \widehat y_j(x)=\sum_{s=i}^{2r-1}\sum_{k=0}^{J-1}
                          2^{-km}R(x+sh+km).
$$
For $x\in I$ all starts on the right remain in the
consecutive scan since $Nh=o(X)$. The estimates differ
from $y_j(x)=F(x+2rh)-F(x+ih)$ by $O(X 2^{-Jm})$
by telescoping twice, since $F=O(X)$ here.

Thus the corresponding $\widehat Y_j,\widehat G_j,
\widehat\delta_j$, using $\widehat U_j=A_j-\widehat Y_j$,
have errors $O(2^{-.004 X})$ uniformly, by the reverse
triangle inequality in $L^2$ for the last estimate.

Call a coordinate large if
$\widehat\delta_j\ge2^{-.002 X}$. There use the score
$\widehat G_j/\widehat\delta_j$ in constructing the
weight. This differs from $G_j/\delta_j$ by
$O(2^{-.001 X})$ in $L^2$ since $\|G_j\|_2\le\delta_j$.
On each remaining coordinate use two scores, with
$s(y)=\sin(2\pi y)$,
$$
          P_j=Z s(A_j),\qquad Q_j=-Z^2 c(A_j),\qquad
             Z=\sum_{x\in I}\xi_x 2^{x-\max I}.
$$

### A finite system of linear constraints

For this list of scores and the constant one, the
first absolute moment of every real linear combination
is comparable to the Euclidean norm of its coefficients.
Indeed by Cauchy we may first use the true normalized
scores at large coordinates, since the combined $L^2$
perturbation is exponentially small for a unit coefficient
vector. Repeat the second and fourth moment argument
in §7. The extra factors $Z^k$, $k\le8$, have polynomial
expansions in the bits with sum of absolute coefficients
at most $2^k$. Conditioning on at most eight extra bits
in the proof of (11) therefore preserves that estimate.
At any one small coordinate the two diagonal second
moments are $\mathbb E Z^2/2$ and $\mathbb E Z^4/2$
up to exponentially small error, with negligible cross
moment by the double-angle identity.
These are bounded below by positive constants since
the final bit is fair. The fourth moment bound still
holds since $Z\le2$ and there are at most four scores
per row. All score means are negligible by the
same argument.

The support function proof of (7) now gives a
weight with exact constraints $\mathbb EW=1$,
$\mathbb E W P_j=0$ on small coordinates, and
weighted means $c_0/\sqrt N$ for every large score
and every small $Q_j$, for a fixed sufficiently small
$c_0>0$. These are finite linear conditions on the
weight table using only the actual lists. For example
one can maximize the common target value under these
constraints and take a deterministic optimizer.
The large scores already give (12).

### Small complete phases

For a small coordinate (8) gives
$\|y_j(x)\|\ll\delta_j\ll2^{-.002X}$ for all $x\in I$.
Since $y_j(x+1)=2y_j(x)$ modulo one, its centered
representatives obey exact doubling throughout $I$.
Writing $\theta_j$ for the last representative, we
therefore have $Y_j=\theta_j Z$ modulo one and
$\delta_j\asymp |\theta_j|$. Thus
$$
     G_j=2\pi\theta_j P_j+
           2\pi^2\theta_j^2 Q_j+O(|\theta_j|^3).
$$
The first term has weighted mean exactly zero.
The second proves (12) since $\theta_j=o(N^{-1/2})$.
No knowledge of the sign of $\theta_j$ enters the
construction.
