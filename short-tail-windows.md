# How short can the average over endpoints be?

We use the notation of [the minimum signed sum theorem](tail-minimum.md).
All logarithms are natural unless marked otherwise. Put
$$
 L=\ln\ln\ln X,\qquad h=\lfloor c\sqrt{\ln L}\rfloor,\qquad
 a=\ln3,\qquad H_\pm=\lceil L e^{(a\pm\delta)h}\rceil ,
$$
for any fixed $0<\delta<1/2$ and a sufficiently small absolute
$c>0$. The scale $X$ tends to infinity. For a fixed positive odd
integer $q$ let
$$
 \Delta_q(r;h)=
 \min_{\substack{0\ne y\in\{-1,0,1\}^h\\ q\mid\sum_i2^i y_i}}
 \frac2r\left|\sum_{i=0}^{h-1} y_i t_{r+i}\right|,
 \qquad
 t_n=\frac12\sum_{j\ge1}2^{-j}\varphi(n+j).
$$

**Uniform estimate.** In **every** interval of $H_+$ consecutive
starts in $[X,3X]$, for each fixed $\epsilon>0$ all but $o(H_+)$
starts satisfy
$$
 e^{-(a+\epsilon)h}<\Delta_q(r;h)<e^{-(a-\epsilon)h}.
 \tag{1}
$$
The error proportion tends to zero uniformly in the interval.

**Failure on shorter intervals.** For every sufficiently large $X$
there is an interval of $H_-$ consecutive starts in $[X,2X]$
on which at least $\gg_\delta H_-$ starts satisfy
$$
 \Delta_q(r;h)<e^{-4h}.
 \tag{2}
$$
Thus $a=\ln3$ is the threshold in this family of lengths, up
to the slack $\delta$. The construction uses the freedom to place
large prime factors in a short interval. It does not use any
assumption on $S$. Section 4 improves the exceptional upper bound
to $\exp(-\kappa\sqrt{\ln X})$ for an absolute $\kappa>0$.

Section 3 turns (1) into a criterion for the original series.
It uses actual integer columns without rounding. At each start
$n$ it uses only $\lceil\log_2 n\rceil+(\ln\ln\ln n)^{1+o(1)}$
neighboring totients.

## 1. Uniform comparison with independent residues

Write $H=H_+$, $Y=e^{100h}$ and $J=\lceil100h/\ln2\rceil$.
Replace the actual normalized tail vector by
$$
 V_i=\sum_{i<j\le J}2^{i-j}f_j,\qquad
 f_j=\prod_{\substack{p\le Y\\p\mid r+j}}(1-1/p).
$$
The joint law of the hit records at primes up to $Y$ in any
interval of length $H$ differs in total variation by $o(1)$ from
the independent model in [the minimum proof](tail-minimum.md#1-a-finite-probability-model).
Indeed the [finite record estimate](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
bounds the error by $O(e^{-40h})+\exp(O(h^2))/H$. Its proof
uses just the error $1/H$ in counting each prescribed congruence,
independent of the location of the interval. Taking $c$
sufficiently small makes the second term $o(1)$ since $H\ge L$.
The minimum estimate for the independent model therefore applies
to $V$ with an arbitrarily small fixed slack in its exponent.

The pointwise estimate for primes above $Y$ in the earlier
argument is too expensive here. Instead use the following average
bound, for each $1\le j\le J$, on an arbitrary interval $I$
of length $H$ as above:
$$
 \frac1H\sum_{r\in I}\sum_{\substack{p>Y\\p\mid r+j}}\frac1p
 \ll \frac1Y+\frac{1+L}{H}.
 \tag{3}
$$
For $Y<p\le H$, count at most $H/p+1\le 2H/p$ hits per prime.
Each $p>H$ hits at most once, and all such primes divide a
product of size at most $(4X)^H$. There are at most
$H\log_2(4X)$ of them. Those exceeding $(H\ln(4X))^2$
have total reciprocal sum $o(1)$, and all smaller ones have
total reciprocal sum at most
$\ln\ln((H\ln(4X))^2)+O(1)=L+O(1)$ by the
[elementary product estimate](carry-density.md#2-an-exponential-sum-over-primes).
This proves (3).

In every signed combination the coefficient of each $f_j$
has absolute value at most one. Hence the mean of the maximum
absolute change over all such combinations on restoring the
true tails is
$$
 \ll h^2/X+2^{h-J}+J/Y+J(1+L)/H
   \ll h e^{-(a+\delta)h}.
$$
This includes the change from $r+j$ to $r$ and the omitted
tail after $J$. By Markov's inequality all but $o(H)$ starts
have change at most $e^{-(a+\delta/2)h}$. Applying the
independent estimate with slack $\min(\epsilon/2,\delta/4)$
proves (1).

## 2. Engineering unusually small differences

Put $H=H_-$, $\eta=\delta/(8a)$,
$h'=\lfloor(1-\eta)h\rfloor$ and retain the same $J$.
Start with an abstract block of integer offsets $1,\ldots,H+J$.
For each prime $p\le H^2$, choose independently a uniform residue
for the left endpoint $R$ of the block. Put
$$
 f_j=\prod_{\substack{p\le H^2\\R+j\equiv0\bmod p}}(1-1/p).
$$
For $0\le s<H$, define
$V_i(s)=\sum_{i<j\le J}2^{i-j} f_{s+j}$ for $0\le i<h'$.

For each individual $s$, with probability $1-o(1)$ there is a
nonzero ternary $y$ of length $h'$ with $q\mid U_y$ and
$$
 |y\cdot V(s)|\le e^{-(a-\delta/2)h}.
 \tag{4}
$$
Indeed the independent-model upper bound at length $h'$ with
slack $\delta/8$ has exponent
$(a-\delta/8)h'>(a-\delta/2)h+\delta h/8$ for large $h$.
Using more shifts only adds $O(2^{h'-\lceil100h'/\ln2\rceil})$.
The extra primes from $e^{100h'}$ through $H^2$ cost
$O(J e^{-100h'})$ in expectation for the maximum over all
patterns by summing $1/p^2$. Apply Markov's inequality.
This justifies (4) for the common products, since
$H^2>e^{100h'}$ eventually.

Select in advance anchor offsets $s$ spaced $2J$ apart,
starting at $h$ and ending before $H$. By linearity of expectation
we can fix the small-prime residues so that at least half the
anchors satisfy (4). Keep those anchors, each with a witness $y$.
Their sets of $J$ shifts are disjoint. We shall correct the signed
sum at each anchor by decreasing just one of its factors $f_{s+j}$.

Write $B_j=\sum_{i<\min(j,h')}2^{i-j}y_i$, summing from $i=0$.
The first nonzero digit gives one $|B_j|=1/2$.
Every $f_{s+j}\gg1/\ln H$ by the product estimate.
Since the total $\sum_{j=1}^J B_j f_{s+j}$ obeys (4), each
sign has a term of magnitude $\gg 1/(J\ln H)$.
If the sum is nonzero, take such a term of the sign of the sum.
Multiplying that term by $1-\theta_s$ for a suitable
$$
 0\le\theta_s\ll J\ln H\,e^{-(a-\delta/2)h}
$$
would make the sum exactly zero. A zero sum requires no change.

Use additional primes $H^2<p\le z=(\ln X)/4$.
Each can hit any one specified offset and no other in the whole
block, by one residue choice. Its contribution to the negative
logarithm of the factor is $-\ln(1-1/p)$, at most $2/H^2$.
The total available is
$$
 \sum_{H^2<p\le z}-\ln(1-1/p)
 =\ln\ln z-\ln\ln(H^2)+O(1)=(1+o(1))L.
$$
Allocate successive unused primes to each correction until the
sum of their contributions reaches $-\ln(1-\theta_s)$.
The total required, including overshoots, is at most
$$
 O\left((H/J)\left(J\ln H\,e^{-(a-\delta/2)h}+H^{-2}\right)\right)
 =o(L)
$$
since $\ln H=O_c(h^2)$. Thus all corrections can be made,
each with absolute error $O(H^{-2})$. At each unused prime
in the band choose a residue hitting none of the offsets.

The modulus for all these choices has natural logarithm
$(1+o(1))z$ by the [prime number theorem](https://dlmf.nist.gov/27.12).
The Chinese remainder theorem therefore supplies an actual
integer $R\in[X,2X-H-J]$ meeting them all. For each remaining
prime divisor above $z$ use the bound
$$
 \sum_{\substack{p\mid R+j\\p>z}}1/p
 \le \frac{\ln(3X)}{z\ln z}\ll \frac1{\ln\ln X}=e^{-L}.
$$
Restoring these factors, the omitted tail and the actual
numerators shows that at every kept anchor
$$
 \frac2{R+s}\left|\sum_{i<h'}y_i t_{R+s+i}\right|
 \ll H^{-2}+J e^{-L}+2^{h'-J}+h^2/X=o(e^{-4h}).
$$
The same witness padded with $k$ leading zeros works at $R+s-k$
for $0\le k\le h-h'$ after padding to length $h$. It has
binary moment $2^k U_y$ and changes normalization by a factor
$1+o(1)$. These intervals are disjoint across kept anchors and
give $\gg_\delta (H/J)(h-h'+1)\gg_\delta H$ starts in the
block. This proves (2).

## 3. A test using the median over short changes in the endpoint

At an integer start $n$ take $X=n$ in the definitions, put
$H=H_+$, $\ell=\lceil\log_2 n\rceil$, and vary the integer
depth $D$ over $\ell,\ldots,\ell+H-1$. Define
$$
 \begin{aligned}
 W_i(n,D)&=\sum_{j=1}^D 2^{D-j}a_{n+i+j},
       \qquad a_k=\varphi(k)/2,\quad 0\le i<h,\\
 g(n,D)&=\frac2{n+D}\min_{0\ne y\in\{-1,0,1\}^h}
                  \left|\sum_i y_i W_i(n,D)\right|_{2^D},\\
 G(n)&=\text{the entry of rank }\lceil H/2\rceil
      \text{ in the increasing list of the }g(n,D).
 \end{aligned}
$$
Ranks start at one and $|x|_M$ is distance to $M\mathbb Z$.
The greatest argument is at most $n+\ell+H+h-2$, with
$H+h=(\ln\ln\ln n)^{1+o(1)}$. The following are consequences
of (1).

* For every sufficiently large $n$, at all but $o(H)$ depths,
  $g(n,D)>e^{-(a+\epsilon)h}$ for any fixed $\epsilon>0$.
* If $S$ is rational, then at every sufficiently large $n$
  all but $o(H)$ depths also have $g(n,D)<e^{-(a-\epsilon)h}$.
  In particular $G(n)=3^{-h+o(h)}$ as $n\to\infty$.
* If $S$ is irrational then at unbounded $n$,
  $G(n)\gg 2^{H/2-h}$. At every $n$ one has
  $G(n)\ll 2^{H/2-h}$.

Thus irrationality is equivalent to $G(n)>1$ at unbounded starts.
The unconditional part places the lower bound at the exponential
rate $3^{-h}$, far below this last threshold.

**Lower bound.** Let $\epsilon>0$ be small. By (1) at $q=1$,
apart from $o(H)$ depths the normalized endpoint combinations
$2\sum y_i t_{n+D+i}/(n+D)$ all have absolute value greater
than $e^{-(a+\epsilon/2)h}$. On those depths, if the asserted
lower bound for $g(n,D)$ fails, the identity
$$
 \sum_i y_i W_i(n,D)\equiv
 2^D U_y t_n-\sum_i y_i t_{n+D+i}\pmod {2^D}
 \tag{5}
$$
forces
$$
 \tfrac14 n e^{-(a+\epsilon/2)h}\le
          2^D\|U_y t_n\|\le 3hn
 \tag{6}
$$
for at least one $0<|U_y|<2^h$. Here $\|\cdot\|$ is distance
to an integer. Indeed the signed endpoint combination has
magnitude at most $h(n+D+h+2)/2$. In initially deriving (6),
the distance on the middle expression can be to a specific
integer multiple of $2^D$. Discard $D<\ell+3h$ first, at
cost $O(h)=o(H)$, so that $3hn<2^{D-1}$ and that multiple
is necessarily nearest. For each fixed $|U_y|$, (6) permits
$O(h)$ values of $D$ since only $2^D$ changes. The total
$O(h2^h)$ is $o(H)$.

**Rational case.** Let $q$ be the odd part of the denominator.
For any $y$ with $q\mid U_y$ the first term on the right in
(5) vanishes modulo $2^D$ for large $n$. Thus
$g(n,D)\le\Delta_q(n+D;h)$ and (1) proves the assertion.

**Irrational case.** At unbounded starts $n$,
$$
 \min_{1\le u<2^h}\|u t_n\|\ge 2^{-h}/8.
$$
This is [the consecutive determinant argument](rounded-local.md#1-fewer-totients-by-rounding-each-column),
since $t_n\equiv2^{n-1}S\bmod1$ and $h(n+1)-h(n)$ is zero
or one eventually. On these starts, (5) gives
$$
 g(n,D)\ge 2^{D+1-h}/(8(n+D))-2h .
$$
For every $D\ge\ell+\lceil H/2\rceil-1$ the right side is
$\gg 2^{H/2-h}$, proving the median lower bound.
Conversely, $2^h$ subset sums on a circle of circumference
$2^D$ have a gap at most $2^{D-h}$ by averaging, including
the possibility of a collision. Taking the first $\lceil H/2\rceil$
depths proves the universal upper bound.

The construction in Section 2 explains where the uniform real
estimate fails. It makes no claim that every test involving
a median must use $H_+$ depths. The behavior of $G(n)$ for the
actual totients at unbounded starts remains undecided.
## 4. Reaching much smaller gaps in the exceptional intervals

In (2) the upper bound can be improved to
$$
 \Delta_q(r;h)<\exp(-\kappa\sqrt{\ln X})
 \tag{7}
$$
for an absolute $\kappa>0$. In fact one can arrange that a
specified witness at each kept anchor has **nonzero** absolute
value between $\tfrac12 e^{-T}$ and $2e^{-T}$ in normalized
coordinates, with $T=2\kappa\sqrt{\ln X}$. Padding these witnesses
still gives (7) at $\gg_\delta H_-$ positions. The difference
between (7) and (2) is large since $h=O(\sqrt{\ln\ln\ln\ln X})$.

The following details replace the prime assignment after (4).
We need to control more shifts, and to make a very accurate last
adjustment while keeping the modulus affordable.

### 4.1. Two preliminary bands

Keep $H=H_-$, $J,h'$ and the anchors of Section 2. Write
$$
 z=(\ln X)/4,\qquad J_*=\lceil 6T\rceil+h,\qquad R_*=H+J_* .
$$
We have $R_*=O(T)$ and $H=z^{o(1)}$. Introduce an intermediate
cutoff
$$
 J_0=\lceil4\log_2 H\rceil+h,
 \qquad J=o(J_0),\quad J_0=o(H).
$$
First work through $H+J_0$ with just the primes
$H^2<p\le z^{1/4}$. These have the same $(1+o(1))L$ reciprocal
mass. Use the anchors already selected using $J$ terms.
Process the anchors from **right to left**, now correcting the
sum through $J_0$ to zero but acting only on one of the first
$J$ terms as in Section 2. All unused primes in this band are
provisionally taken to hit none of the offsets through $H+J_0$.
After this stage, prescribe avoiding residues at all unused primes
of the band.

At the current anchor the first $J$ terms have not changed
since the selection, and the extra terms have total absolute
value at most $2^{h'-J}$ even with hits already assigned to
them for anchors farther right. This is negligible compared with
$e^{-(a-\delta/2)h}$ in (4). The same two signs and demand bound
therefore apply up to absolute factors. Each assignment can hit
just one offset through $H+J_0$ since $H^2>H+J_0$. The acted-on
offset precedes all previously processed anchors, so it cannot
change their sums. This yields error $O(H^{-2})$ **through $J_0$**
at every kept anchor, by the same overshoot estimate as in
Section 2. For $z^{1/4}<p\le z^{2/3}$ choose residues avoiding
these same $H+J_0$ offsets. All assignments through $z^{2/3}$
now determine factors through $R_*$ as well, even though they
may have additional hits beyond $H+J_0$.

Now use **all** shifts through $J_*$ in each anchor's signed
sum, still using the product approximation to the totient ratio.
The change from beyond $J_0$ is at most $2^{h'-J_0}\le H^{-4}$
regardless of the factors there. Primes above $z^{2/3}$ are
initially treated as having no hits. Process the anchors from right to left,
correcting the sum to the target $e^{-T}$ instead of zero.
Every prime used from now on exceeds $R_*$, so it can hit
just one offset in the entire extended block. At an anchor
$s$ all earlier corrections of this stage were to the right
of $s+J$. They may affect terms through $J_0$, but their
effect can be bounded as follows. The first $J$ terms are
unchanged, and **inductively** each processed anchor required
a total additional logarithmic change $O(J\ln H/H^2)$ at one
position. Each such position has weight at most $2^{h'-J}$
at the current anchor, and these weights sum to at most
$2^{h'-J}$ since the positions are distinct. Thus the total
effect on its sum is $O(2^{h'-J}J\ln H/H^2)=o(H^{-2})$.
For a uniform induction, take a fixed bound $C_6/H^2$ on the
first-stage error with $C_6\ge1$, allow twice this bound on
the discrepancy before treating each anchor, and take the
implied constant in the logarithmic change large enough for
that discrepancy. The last $o(H^{-2})$ is then uniform over
all the anchors. The absolute discrepancy from the new target at this moment is
$$
 O(H^{-2}+2^{h'-J_0}+e^{-T})=O(H^{-2}).
$$
Both signs among its first $J$ terms still have magnitude at
least $c_5/(J\ln H)$ at some position, for an absolute $c_5>0$,
by the first-digit argument in Section 2 and the small sizes of
the first corrections. Choose the sign that reduces the discrepancy.
The required additional negative logarithm of a multiplicative
factor is $O(J\ln H/H^2)$.

Use unused primes $z^{2/3}<p\le z$ for this adjustment until the
remaining logarithmic demand is at most $2/z^{2/3}$, always
stopping on the low side. This is possible since each step is
at most $2/z^{2/3}$, while the total demand across all anchors
is $O(\ln H/H)=o(1)$ and the reciprocal sum of this band tends
to $\ln(3/2)>0$. Complete the adjustment at this anchor as in
Section 4.2 **before** going on to the next one.

### 4.2. A few much larger primes

Let $u$ be the remaining logarithmic demand. While
$2/z<u\le 2/z^{2/3}$, one may first use smaller steps of size
comparable to $1/z$, from primes in $(2z,3z]$. Stop when
$u\le 2/z$. This costs $O(z^{1/3})$ primes per anchor,
strictly below the supply across all anchors since $H=z^{o(1)}$.
There is no overshoot. These extra primes together contribute
$O(H z^{1/3}\ln z)=o(\ln X)$ to the logarithm of the modulus.

For $e^{-2T}<u\le 2/z$ put $x=16/u$.
Choose 16 unused primes in $[x+x^{2/3},x+2x^{2/3}]$.
Each contributes
$$
 -\ln(1-1/p)=x^{-1}-O(x^{-4/3})\le x^{-1}
$$
for large $x$, where the loss is nonnegative and at most a
constant times $x^{-4/3}$. The total contribution is thus
at most $u$ with a remaining demand $u'\ll u^{4/3}$.
In particular $u'\le u^{5/4}$ for large $X$.

For the supply, the [Baker–Harman–Pintz prime interval theorem](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=1)
gives a prime in $[v-v^{0.525},v]$ for all large $v$.
Disjoint subintervals of length $3x^{0.525}$ give
$\gg x^{2/3-0.525}$ primes in the required range. They exceed
$3z$ since $x\ge8z$. Fewer than $O(H\ln T)=z^{o(1)}$
primes of this last stage are needed in total, since the
logarithm of the reciprocal demand grows at least geometrically
until the stopping threshold $e^{-2T}$. Each prime is below
$e^{3T}$, so together they contribute
$O(H T\ln T)=o(\ln X)$ to the log modulus.

After this operation the error at the anchor is at most $e^{-2T}$
in the product model. Corrections at subsequent anchors lie to
its left and cannot change it. At all unused primes up to $z$
from the second band choose residues avoiding the extended block.
Together with the selected primes above $z$ the modulus $M$
has $\ln M=(1/4+o(1))\ln X$.

### 4.3. Protecting the accuracy

It remains to keep every unassigned prime $z<p\le e^{3T}$
away from $R+1,\ldots,R+R_*$. Take the progression just
specified for $R$ in $[X,2X-R_*]$. It contains
$Z=X^{3/4+o(1)}$ candidates. For each such prime exactly
$R_*$ classes are forbidden, with $R_*/p=o(1)$ uniformly.
We give the error sizes for the
[block sieve](edge-bits.md#4-finding-both-centers).

Group these primes in bands
$(e^{3T 2^{-i-1}},e^{3T 2^{-i}}]$ for $i\ge0$,
intersecting with the allowed set. There are $O(\ln T)$
nonempty groups. In the independent model let $Y_i$ count
hits in group $i$. Its mean is $O(T)$ by the elementary
reciprocal prime bound, and $\pi_i=\Pr(Y_i=0)\ge e^{-O(T)}$.
For $B$ the least even integer at least $C T$ with sufficiently
large absolute $C$, put
$$
 U_i=\sum_{j=0}^B(-1)^j\binom{Y_i}{j},\qquad
 V_i'=\binom{Y_i}{B+1}.
$$
Then $0\le U_i-\mathbf1_{Y_i=0}\le V_i'$ and
$\mathbb E V_i'\le(e\mathbb E Y_i/(B+1))^{B+1}\le e^{-T}\pi_i$.
The product $\prod U_i$ less $\sum_i V_i'\prod_{k\ne i}U_k$
is a pointwise lower bound for no hit by telescoping.
Its independent expectation is at least
$(1-o(1))\prod\pi_i\ge e^{-O(T\ln T)}$ by independence of the
groups.

On expanding this expression, each prescription at distinct
primes differs in probability on the progression from its
independent value by at most $1/Z$, by the Chinese remainder
theorem. The number of terms with multiplicity is bounded by
$$
 (1+O(\ln T))\prod_{i\ {\rm used}}
 (B+2)(R_* e^{3T2^{-i}})^{B+1}=\exp(O(T^2)).
$$
Here $R_*\le 8T$ eventually, with absolute constants in the
estimates. Choosing $\kappa$ small makes the total error
$O(X^{-1/2})$. Thus there are suitable $R$.

For any such $R$ the cost of all primes above $e^{3T}$ per
argument is at most $O(\ln X\,e^{-3T})$. The remaining
numerator and series truncation errors at each anchor are
$O(h^2/X+2^{h'-J_*})$. Even after summing the prime errors
over $J_*$ positions these errors are $o(e^{-T})$. This proves
the nonzero interval stated above and hence (7). The bound is
relative to the starting index. It leaves unnormalized errors
of order $X e^{-T}$, which grow with $X$ and do not separate
the tails from an integer grid.
