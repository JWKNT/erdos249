# Four-term matches avoiding prescribed pairs

Write $a_j=\varphi(j)/2$ for $j\ge3$ and
$s_j=\sum_{\nu\ge1}2^{-\nu}a_{j+\nu}$. Let $X$ be large,
$X\le r\le5X$ and $X^{1/3}\le H\le X^{2/3}$. Take
$$
          h=\lfloor c\sqrt{\ln X}\rfloor,\qquad
          \lambda=Xe^{-100h}/10
$$
for a sufficiently small absolute $c>0$. Allow real observations
$z_i$ with $|z_i-s_{r+i}|\le\lambda$ for $0\le i<H$. On any
subset $A$ of these positions let $E=E_\tau(A)$ count ordered
quadruples in $A^4$ with
$$
          |z_i+z_j-z_k-z_l|\le\tau,\qquad
                    0\le\tau\le\lambda .                 \tag{1}
$$
This includes repetitions. Call a pair of slots forbidden if
their indices are different and, in either order, belong to a
specified subset of $[0,H)^2$.

**Theorem.** For every such window and observations, forbid the
union of at most $e^{h/20}$ affine lines in the index plane.
The lines may be chosen after seeing the data. The number of
quadruples in (1) with **any** of their six pairs forbidden is
$$
                    \ll H\sqrt E\, e^{-h/5}.               \tag{2}
$$
The number with a repeated index is at most $12H\sqrt E$.
All estimates hold simultaneously for every $A,\tau$.
Vertical and horizontal lines are allowed. Section 2 also allows
affine congruences modulo any $Q\ge H$ and narrow strips about
convex graphs.

Thus if $|A|\gg H$, the forbidden pairs account for a vanishing
fraction of (1), since $E\ge |A|^2$. Section 3 applies the
theorem to [the four-term matches](near-masks.md) at
width $\sqrt X/(\ln X)^{\ln2-o(1)}$, both for finite sums and
for the exact equalities forced by rationality. In particular,
one can avoid every pairwise distance $\le e^{h/20}$. The same
argument allows one to forbid the *most frequent* distances,
regardless of size. Section 4 gives an almost-everywhere version
for any prescribed graph of forbidden pairs.

## 1. Comparing sums along an arithmetic progression

Fix a sign $\sigma=\pm1$ and a progression of $P$ points
$(i,j)=(u+bn,v+b'n)$ in the index square, with integer steps
not both zero and $n$ in a consecutive interval. The steps need
not be coprime. Use the points with $i\ne j$. We claim
$$
 \#\{(i,j),(i',j'):\ |z_i+\sigma z_j-z_{i'}-\sigma z_{j'}|
              \le\tau\}\ll P^2 e^{-h/2}+P X^{1/24}.       \tag{3}
$$
There is nothing to prove for $P\le1$, or if the progression
lies in the line $i=j$. Otherwise we can
include a possible diagonal point of this parametrization for
an upper bound. In (3) let the second parameter be $n+d$. The
case $d=0$ costs $P$. For each nonzero $|d|<P$ the admissible
$n$ form an interval of length $N\le P$. Those with $N<X^{1/24}$
cost at most $2PX^{1/24}$ altogether.

Suppose $N\ge X^{1/24}$. Translate this interval to start at
zero. Let $L_1,L_2,L_3,L_4$ be the four affine forms
$r+i,r+j,r+i',r+j'$, with signs $\epsilon=(1,\sigma,-1,-\sigma)$.
All values lie in $[r,r+H)$ and all slopes have magnitude at
most $H$. A zero slope gives two identical forms with opposite
signs, which we delete. With $J=180h$, $Y=e^{128h}$ and
$$
       f(m)=\prod_{p\le Y,\ p\mid m}(1-1/p),\qquad
       Z(n)=\sum_a\epsilon_a\sum_{j=1}^J 2^{-j} f(L_a(n)+j),
$$
we have uniformly
$$
 \left| Z(n)-\frac2r\sum_a\epsilon_a s_{L_a(n)}\right|
       \ll 2^{-J}+(H+J)/X+(\ln X)/Y < e^{-105h}.
$$
Indeed the normalization by $r$ is common to all four terms.
The error uses $s_m\le(m+2)/2$ and $O(\ln X)$ prime divisors
per argument. Thus the event in (3) implies
$|Z(n)|\le 2e^{-100h}$, including the errors in all four $z$'s.

Merge identical affine arguments in $Z$. We can mark $h$
arguments with coefficient of absolute value at least
$2^{-4h-3}$ and rational root different from every other root.

* If only one slope is nonzero, mark the first $h$ shifts
  after the larger of its two forms. The other form differs by
  a nonzero constant $\Delta$ and cancels at most the fraction
  $2^{-|\Delta|}$ at each shift.
* For unequal nonzero slope magnitudes use the side of larger
  magnitude $b_0$ and the larger of its two forms. Among its first
  $4h$ shifts choose $h$ whose intercept is not divisible by
  $b_0/\gcd(|b|,|b'|)>1$. Equality of the roots would force this
  divisibility by cross-multiplication. On the chosen side the
  same coefficient bound as above applies.
* For opposite slopes a root on one side cannot be a root
  on the other, since adding the two arguments gives a positive
  constant. Use the first $h$ shifts on either larger form.
* For equal slopes use the first $h$ shifts after the
  largest of all four forms. Write $a=|u-v|>0$ and $b_1=|bd|>0$.
  Without truncation the coefficient at shift $j$ has magnitude
  $2^{-j}|1+\sigma 2^{-a}|(1-2^{-b_1})\ge 2^{-j}/4$.
  The omitted contributions there total at most $3\cdot2^{-J}$.
  Identical roots for equal slopes were already merged.

Now apply the prime comparison of
[the scattered estimate](scattered.md#2-vary-one-prime-factor)
as adapted to [affine arguments](affine-pairs.md#2-independent-residues-and-isolated-shifts).
For clarity, record full residues through $8J$ and at every
larger prime through $Y$ record the class hit among roots of
nonconstant reductions, or a blank. A constant reduction gives
fixed divisibility. With $s_p\le4J$ distinct root classes the
[one-sided bound](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records)
gives, for every event on these records,
$$
           \Pr(E')\ll \Pr_*(E')+e^{-h}
$$
with independent uniform residues in the starred model. Indeed
the small modulus is $\exp(O(J))\le N^{1/100}$, the mean log
bound uses $4J\ln Y\le a_0\ln N$ for the required small absolute
$a_0$, and $\ln N/(8\ln Y)\ge h$. All follow by choosing $c$
small. The proof uses the actual $s_p/p$ in the Selberg step,
omitting any prime with no root classes.

From $e^{8h}<p\le e^{16h}$ omit prime factors of nonzero
slopes and of nonzero determinants between the coefficient
pairs of the affine arguments. There are $O(J^2\ln X)$ such
omissions since the intercepts are $O(X)$. The surviving
reciprocal sum is $\ln 2+o(1)$, and each marked root is now
isolated. The model probability that none of these primes hits
any marked root is at most $e^{-h/2}$. For a hit at one marked
root, remove that prime from the record and put a blank there.
With the residual record fixed the change upon reinsertion is
$-b_*f_*/p$ where $b_*$ is the marked coefficient and
$f_*\gg1/\ln Y$ the residual product there. Distinct available
primes give changes separated by
$\gg 2^{-4h-3}e^{-32h}/\ln Y>4e^{-100h}$. At most one prime
can work, with probability ratio $1/(p-s_p)\le2e^{-8h}$
relative to the residual record. Summing over residual records
and the $h$ possible marks gives $O(h e^{-8h})$. This proves
the bound $O(N e^{-h/2})$ at each such $d$. Summing proves (3).

## 2. From two restricted pairs to one

Consider any specified pair of slots of (1), in a fixed order.
After reordering and possibly multiplying the expression by $-1$,
condition (1) compares two numbers of the form $z_i+\sigma z_j$.
Place them in half-open bins of width $\tau$, using exact values
as bins when $\tau=0$. Let $R$ be the count vector of all ordered
pairs in $A^2$ and $R_G$ the vector restricted to distinct pairs
on one progression. Then
$$
         \|R\|_2^2\le E,\qquad
         \|R_G\|_2\ll P e^{-h/4}+\sqrt P X^{1/48}
$$
by (3). A match in (1) requires equal or adjacent bins. By
Cauchy–Schwarz at most $3\|R_G\|_2\|R\|_2$ matches have the
specified pair on this progression. In particular one line
uses a single progression of length $P\le H$, or at most one
point. Summing over the six pairs, the two orders and the
lines proves (2).

For an opposite-sign repetition the number is at most $H$
times the number of pairs with $|z_i-z_j|\le\tau$. Splitting
these differences at zero shows there are at most $2\sqrt E$
such pairs, since the differences in either half have diameter
at most $\tau$. For a same-sign repetition, fix the repeated
index $i$. There are at most $2\sqrt E$ ordered pairs with
sum within $\tau$ of $2z_i$ by the same halving argument.
This proves the bound for repetitions.

### Other forbidden sets

More generally, one may cover the forbidden pairs by
$O(H^{3/4}e^{h/20})$ progressions of total length
$O(H e^{h/20})$. Indeed Cauchy–Schwarz bounds the sum of their
$\sqrt P X^{1/48}$ errors by
$O(H^{7/8}X^{1/48}e^{h/20})=o(H e^{-h/5})$. Two examples
of such covers follow.

* One may forbid $e^{h/20}$ arbitrary affine congruences
  $a i+b j\equiv d\bmod Q$, each with $Q\ge H$ and
  $\gcd(a,b,Q)=1$. For one congruence the homogeneous lattice
  has index $Q$. Its shortest nonzero vector $v$ in maximum
  norm has norm $D\le\sqrt Q$ by pigeonholing the square of
  side $\lfloor\sqrt Q\rfloor+1$ lattice points. The determinant
  of $v$ with a difference of two solutions is divisible by
  $Q$, since the vectors belong to this lattice. Thus only
  $O(1+HD/Q)=O(\sqrt H)$ lines parallel to $v$ occur. Each is
  a progression of step $v$ and length $O(1+H/D)$ by shortestness.
  Their total length is $O(H)$ by multiplying these bounds.
* One may forbid $|j-f(i)|\le T$ for any convex $1$-Lipschitz
  function $f$ on $[0,H-1]$, $0\le T\le e^{h/20}$. Set
  $R_0=\lceil\sqrt H\rceil$. Partition the integer domain into
  $O(R_0)$ intervals of length at most $R_0$ on each of which
  the successive slopes differ by at most $1/R_0$. Indeed these
  slopes are nondecreasing and lie in $[-1,1]$, so one can cut
  at changes of slope bin and then at multiples of $R_0$. On
  each interval the graph is within one unit of a line
  $j=\alpha i+\beta$. In this enlarged strip of width parameter
  $T+1$ there are $O(\sqrt{R_0}(T+1))$ possible integer values
  of $qj-pi$, by choosing $1\le q\le\lceil\sqrt{R_0}\rceil$
  and $|q\alpha-p|\le1/\sqrt{R_0}$ by Dirichlet approximation.
  In fact $qj-pi$ stays within $q(T+1)$ of
  $q\beta+(q\alpha-p)i$, which varies by at most $\sqrt{R_0}$.
  Each value gives a progression after clipping to the enlarged
  strip and interval. In total this uses $O(H^{3/4}(T+1))$
  progressions and $O(H(T+1))$ points, the latter by counting
  per abscissa. One can also use several such strips with
  $\sum (T+1)\le e^{h/20}$.

## 3. A consequence at the four-term width

Put $L=\ln\ln X$ and use the parameters of
[the two-power construction](near-masks.md#3-the-two-power-saving-for-singletons)
with $t=2$,
$$
 k_* =2L-50\sqrt{L\ln L},\quad k=\lfloor k_*\rfloor,\quad
 M=2^k,\quad H=\left\lceil128(XL2^{-k_*})^{1/2}\right\rceil,
 \quad w=\lfloor\log_2 L\rfloor .
$$
Use eligible offsets $i\ge k$ with
$M\mid a_{r+i-j}$ for $0\le j<k$. All but $o(H)$ qualify on
every such window by the translated lower-tail bound there.
The following estimates hold for **any** subset $A$ of at least
$H/2$ eligible offsets. In particular they persist as we greedily
remove disjoint choices of four positions.

First take the finite observations and threshold
$$
 \ell=\lceil\log_2 X\rceil-k+w,\quad
 z_i=\sum_{j=1}^{H-1+\ell-i}2^{-j}a_{r+i+j},\quad
 \tau=64M2^{-w}.
$$
Here $0\le z_i\le 4X$ and $|z_i-s_{r+i}|\le4X2^{-\ell}$, so
the theorem applies. Divide the pair sums in $[0,8X]$ into
bins of width $\tau$. Their number is at most
$$
       1+8X/\tau\le XL/(4M)\le H^2/32768
$$
eventually, using $H^2\ge8192XL/M$. Cauchy–Schwarz yields
$E\ge2048H^2$. Thus (1) gives $\gg H^2$ distinct signed choices
on four different offsets avoiding all the forbidden pairs,
and we can extract $\gg H$ disjoint ones. The forbidden fraction
among matches on four distinct offsets is $O(e^{-h/5})$.
These choices meet the divisibility and one-bit requirements
of [the near-mask test](near-masks.md) by eligibility.

For exact matches suppose $S=\sum_{j\ge1}2^{-j}\varphi(j)$
is rational with odd denominator part $q$. Take $z_i=s_{r+i}$
and $\tau=0$. For large $X$ all $q s_j$ in the window are
integers, and $M\mid q s_{r+i}$ on eligible offsets by iterating
$s_m=2s_{m-1}-a_m$ for $k$ steps. Thus there are only
$O_q(X/M)$ distinct pair sums. Now
$$
                 E\gg_q H^4M/X\gg_q L H^2.
$$
The forbidden pairs still account for $O(e^{-h/5})$ of all
matches, and the repetitions cost $O_q(L^{-1/2})$ of them.
So every window would contain $\gg_q LH^2$ distinct signed
four-term exact equalities avoiding the lines. Conversely, any
one exact equality of this form makes $S$ rational by uniqueness
of the binary moment of a two-element set and
$s_m\equiv2^{m-1}S\bmod 1$. The line exclusion does not preclude
these other equalities.

## 4. Arbitrary prescribed graphs on almost all windows

If the graph $G$ of ordered forbidden pairs $i\ne j$ is fixed
independently of $r$ and has at most $H e^{h/20}$ edges, the
same argument gives the bound
$$
                  O(H\sqrt E\,e^{-h/10})
$$
outside $O(Xe^{-h/5})$ exceptional $r$ in $[X,5X]$. This holds
simultaneously for all $A,\tau$ and allowed observations.

Indeed independently color each offset red or blue with equal
probability. Restrict $G$ to the ordered edges from red to blue.
For any fixed coloring and sign, two different surviving edges
give a nonzero **ternary** pattern when we subtract their signed
sums. Crossed repetitions are impossible and same-slot repetitions
cancel. For a violation the true signed sum has magnitude at
most $5\lambda$. The per-pattern real estimate in
[the scattered proof](scattered.md#2-vary-one-prime-factor)
is $O(Xe^{-h/2})$. For $H>X^{1/2}$ the proof is unchanged
with $X^{-1/3}$ in place of its truncation error term $X^{-1/2}$.
Average the count of ordered edge pairs meeting this true-sum
threshold over both $r$ and colorings, including identical edges.
It is at most
$$
              O(|G|+|G|^2e^{-h/2})\ll H^2e^{-2h/5}.
$$
Markov leaves a coloring average $O(H^2e^{-h/5})$ off the stated
exceptional set, for either sign. This bounds the coloring average
of $\|R_G\|_2^2$ for the restricted graph uniformly in $A,\tau,z$.
Use the Cauchy–Schwarz argument of Section 2 and then average over
colorings. Each forbidden ordered edge survives with probability
$1/4$, which proves the claim.
