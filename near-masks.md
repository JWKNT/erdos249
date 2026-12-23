# A one-bit test from nearby finite tail sums

Use the notation of [the modular masks](modular-masks.md),
$$
 a_j=\varphi(j)/2\quad(j\ge3),\qquad
 S=\sum_{j\ge1}2^{-j}\varphi(j),\qquad
 A_j(d)=\sum_{\nu=0}^{d-1}2^\nu a_{j-\nu}\pmod{2^d}.
$$
At each large integer $X$ we select two binary masks whose signed
difference matches at precision one. The selection also uses
finite sums **ahead** of the endpoints. Separation by a higher
precision at unbounded scales is equivalent to irrationality, for
any rule choosing among the eligible pairs. Some choices are

* $\log_2 X+\tfrac12\log_2\log_2 X+o(\log_2\log_2 X)$ consecutive
  positions with unrestricted masks,
* exactly four nonzero coefficients on width
  $\sqrt X/(\ln X)^{\ln2-o(1)}$,
* exactly $2t$ short groups of coefficients on width
  $\exp((\ln X-F+\epsilon L)/t)$ up to rounding, with fixed
  $t\ge1$, $\epsilon>0$, $L=\ln\ln X$ and
  $F=L(\ln L-\ln\ln L+C)$ from
  [the common divisor estimate](common-profile.md).

The sparse cases have a tradeoff. They use a higher maximum
precision. The starting bit is the only *backward* label required
in selecting the pair. It need not be the only bit on which the
chosen masks agree.

## 1. General test

Let $n=\lceil\log_2 X\rceil$, $w=\lfloor\log_2 L\rfloor$.
One can use any slowly growing integer $w\to\infty$ with bounded
successive changes and $w=o(\log_2 n)$ in the general test.
Fix a positive integer width $H=o(X)$ with
$|H(X+1)-H(X)|=O(1)$. Take $0\le a\le n$, and put
$$
        c=2X+3,\qquad D=H+a,\qquad b=c+D.
$$
The $H$ endpoints are $b+i$ for $0\le i<H$. For a binary mask
$\eta$ on these positions write
$$
 U(\eta)=\sum_i2^i\eta_i,\qquad
 R(\eta)=\sum_i R_i\eta_i,\qquad
 B_d(\eta)=\sum_i\eta_i A_{b+i}(d)\pmod{2^d},
$$
where $R_0=0$ and $R_{i+1}=2R_i+a_{b+i+1}$.
Fix an integer $1\le M\le2^a$. Put
$$
 \ell=n-\lfloor\log_2 M\rfloor+w,\qquad
 \widehat s_i=\sum_{j=1}^{H-1+\ell-i}2^{-j}a_{b+i+j},
 \qquad Z(\eta)=\sum_i\eta_i\widehat s_i .
$$
All these sums end at the same totient. The full test reads at
most $D+H+\ell-1$ successive totients from $c+1$, including
the high labels. For the examples below the choice of $M$ itself
uses no extra totients.

Select distinct masks with
$$
 \Delta B_1=0,\qquad M\mid\Delta U,\ \ M\mid\Delta R,\qquad
             |\Delta Z|\le64M2^{-w}.                     \tag{1}
$$
Ask whether $\Delta B_D\ne0$. Provided a choice always exists
eventually, this gives the claimed equivalence. In fact under
rationality every pair in (1) agrees through precision $X$
eventually. Under irrationality at unbounded scales every such
pair splits by $D$ simultaneously.

For the proof let $s_j=\sum_{\nu\ge1}2^{-\nu}a_{j+\nu}$, so
$0<s_j\le(j+2)/2$, $s_j\equiv2^{j-1}S\bmod1$ and
$s_{b+i}=2^i s_b-R_i$. Orient the pair by $U=\Delta U>0$,
possible by uniqueness of binary expansion. Write $R=\Delta R$.
Then
$$
 E=U s_b-R=\sum_i\Delta\eta_i s_{b+i},\qquad
 |E-\Delta Z|\le s_{b+H-1+\ell}\sum_{i<H}2^{i-H+1-\ell}
                    \le4X2^{-\ell}.
$$
Hence $|E|/M\le68\cdot 2^{-w}$. The geometric sum avoids paying
for $H$ truncation errors. Also
$$
 \Delta B_d\equiv 2^d U s_{b-d}-E\pmod{2^d}.              \tag{2}
$$
For rational $S$, let $q$ be the odd part of its reduced
denominator. Then $q s_j$ is integral for large $j$, so
$qE/M$ is an integer tending uniformly to zero. Thus $E=0$
eventually, and (2) after multiplication by $q$ gives the result
for $d\le X$.

Under irrationality the [moving denominator argument](modular-masks.md#3-simultaneous-high-precision)
gives at unbounded scales
$$
      \|u\,2^{c-1}S\|\ge\kappa/N\qquad (1\le u<N),
                  \qquad N=2^H                         \tag{3}
$$
for some fixed $\kappa>0$. Indeed the argument works whenever
$N\ge1$ and both $N'/N,N/N'$ are bounded by $A$, where primes
indicate the next integer scale. Otherwise choose violations
$|u\,2^{c-1}S-p|<\kappa/N$ at all large scales. Then
$|4pu'-p'u|<5A\kappa<1$ for sufficiently small $\kappa$,
making $p/(2^{c-1}u)$ eventually constant with limit $S$.
Since $1\le U<2^H$, at scales (3) equation (2) gives
$$
 |\Delta B_D|_{2^D}\ge \kappa 2^a-68M2^{-w}>0,
$$
with $|z|_m$ denoting distance to $m\mathbb Z$. In particular
the proof allows even $M$ without dividing a modular equation
by two.

At the first split $m$ the signed label is $2^{m-1}\bmod 2^m$.
If $H=O(X^{1-\delta})$ for fixed $\delta>0$, the
[parity argument](modular-masks.md#4-odd-parity-for-any-nonzero-mask-difference)
also gives a $K\in[0.95X,X]$ with
$\sum_i\Delta\eta_i a_{b+i-K}$ odd. For $H=o(X)$ and at most
$O(L\ln L)$ nonzeros the same conclusion follows by the
[sparse parity argument](short-split.md#4-returning-to-signs-of-magnitude-one).
Choose the first occupied position to have $b+i-K$ prime
congruent to $3\bmod4$. The upper sieve there permits a union
bound over the other shifts. All columns lie in $[K+3,2K+2]$,
and $m\le D<K$.

### Testing the denominator instead

As in [the shorter modular test](modular-masks.md#5-a-shorter-test-using-the-reduced-denominator),
one can omit the high labels. Recompute the whole selection with
$b=c$ and read just $H+\ell$ successive totients starting at $c$.
For any pair satisfying (1) compute
$$
    V=U/M,\qquad P=R/M,\qquad v=V/\gcd(V,P).
$$
Then $|V s_c-P|\le68\cdot2^{-w}$. Under rationality $P/V=s_c$
eventually, so $v=q$ since $s_c\equiv 2^{c-1}S\bmod1$.
Under irrationality take (3) with
$N=\lambda 2^w$ for a sufficiently small fixed $\lambda>0$,
so that $\kappa/\lambda>68$. The ratio bound $A$ is independent
of $\lambda$. At these unbounded scales every such choice has
$v\ge\lambda 2^w$, since $\|v s_c\|\le68\cdot2^{-w}$
after reducing the fraction.

## 2. Pigeonholing the real sums

Suppose there are $h$ nonempty pairwise disjoint binary masks
called groups, each with at most $J$ ones and both $U,R$
divisible by $M$. Take all unions of exactly $t$ groups,
$1\le t\le h$, or all unions without restriction, setting
$t=h$ in the unrestricted case. Put
$$
 P_0=\binom ht\quad\text{or}\quad P_0=2^h
$$
respectively. A sufficient condition for (1) at large $X$ is
$$
      P_0\to\infty,\qquad M P_0\ge 2^w X J\sqrt t .        \tag{4}
$$
For a uniform choice each group has a nonnegative real weight
at most $2XJ$ in $Z$. The variance of $Z$ is at most
$4X^2J^2t$, since inclusion indicators have nonpositive
pairwise covariances for sampling without replacement, and are
independent in the unrestricted case. Chebyshev puts at least
three quarters of the choices in an interval of length
$8XJ\sqrt t$. At least $3P_0/8$ there have the same $B_1$.
Two adjacent sums then differ by at most $32XJ\sqrt t/P_0$,
proving (1). The signed support in the fixed-size case has at
most $2tJ$ terms. When the groups are singletons and $M=1$,
the only inputs to the selection are the one-bit labels and
the forward sums.

For example take $M=1$, $a=0$, $J=1$ and use all $H=h$
positions as singleton groups. With unrestricted masks take
$$
      H=n+\lceil\tfrac12\log_2 n\rceil+w+2 .
$$
Then (4) holds, and the sample lengths in the split and
denominator tests respectively are
$$
 3n+\log_2 n+3w+O(1),\qquad
 2n+\tfrac12\log_2 n+2w+O(1).
$$
For fixed $t\ge2$ one may instead take
$H=\lceil 4t(XL)^{1/t}\rceil$ with $w=\lfloor\log_2 L\rfloor$,
using $\binom ht\ge(h/t)^t$. This gives at most $2t$ nonzeros
on width $X^{1/t+o(1)}$.

### Requiring exactly $t$ groups of each sign

The following refinement gives disjoint supports for the two
masks. Assume that the $h$ groups have the same $B_1$ value,
discarding at most half if needed. Set
$$
  \tau=\frac{64M2^{-w}}{t},\qquad
  Q=1+\frac{2tXJ}{\tau}.
$$
A sufficient condition for two disjoint $t$-subsets in (1) is
$$
                h^t\ge(4t^2)^t Q .                       \tag{5}
$$
For fixed $t$ this even gives $\gg_t h^t$ distinct signed vectors.

Indeed round the individual group weights $z_j$ by setting
$c_j=\lfloor z_j/\tau\rfloor$ and put
$$
 f(\alpha)=\sum_{j=1}^h e^{2\pi i c_j\alpha},
 \qquad E_r=\int_0^1|f(\alpha)|^{2r}\,d\alpha .
$$
The number $E_t$ counts equal sums of the rounded weights, with
ordered $t$-tuples on each side and repetitions allowed.
There are at most $Q$ possible sums since $0\le z_j\le 2XJ$.
Thus $E_t\ge h^{2t}/Q$ by Cauchy–Schwarz.

Fix any two of the $2t$ slots. The solutions using the same
index in both slots number at most $h E_{t-1}$. For slots on
opposite sides, cancel them. For slots on the same side,
orthogonality gives an integral bounded in absolute value by
$\int_0^1|f(2\alpha)|\,|f(\alpha)|^{2t-2}\,d\alpha$.
By Hölder the total number with a repeated index is therefore
at most
$$
          2t^2 h E_{t-1}\le 2t^2 h E_t^{1-1/t}
                         \le E_t/2
$$
by (5), including $t=1$ with $E_0=1$. Each remaining equality
gives (1) since the two real sums differ by less than
$t\tau$. At most $(t!)^2$ orderings give one signed vector.

## 3. The two-power saving for singletons

Take the same $w=\lfloor\log_2 L\rfloor$ and fixed $t\ge1$.
Set
$$
 k_* =2L-50\sqrt{L\ln L},\qquad
 k=\lfloor k_*\rfloor,\qquad a=k,\quad M=2^k,\qquad
 H=\left\lceil32t^2(XL2^{-k_*})^{1/t}\right\rceil .         \tag{6}
$$
In $H$ we use the *unrounded* $k_*$, so successive changes
are bounded. The derivative inside the ceiling is $O(H/X)=o(1)$.
This is important for (3). Also $H=o(X)$ even for $t=1$.

Use all singleton positions $i\ge k$ at which
$$
           2^k\mid a_{b+i-j}\qquad(0\le j<k).             \tag{7}
$$
Then $M\mid 2^i$ and $M\mid R_i$ as required. All but $o(H)$
positions qualify, uniformly for either anchor. Indeed apply
[the common two-power bound](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
with interval length $H$ as the scale parameter, $s=0$ and
centers $b+i+1$. Its integer proof uses only counts of residue
classes, $H/d+O(1)$ independently of the starting point, so
all cutoffs may be defined using $H$ although the endpoints are
of size $X$. With $L_H=\ln\ln H=L-\ln t+o(1)$ we have eventually
$$
 k+1\le\lfloor 2L_H-20\sqrt{2L_H\ln L_H}\rfloor,
           \qquad k<L_H^2 .
$$
This allows for $\varphi$ being divided by two. Each of the $k$
shifts thus loses $O(H L_H^{-40})$ positions. All eligible positions
have $B_1=0$. For any $h\ge H/2$ remaining positions,
$$
 \frac{h^t}{(4t^2)^t}
    \ge 4^t XL2^{-k_*}
    \ge 1+\frac{t^2 X2^w}{32M}=Q
$$
eventually, since $M\ge2^{k_*-1}$, $2^w\le L$, and $4^t>t^2/16$.
By (5) there are $\gg_t H^t$ signed vectors satisfying (1)
with **exactly $t$ plus signs and $t$ minus signs**.
Repeatedly removing the $2t$ positions used by one such vector
gives $\gg_t H$ pairwise disjoint choices. Under rationality
all these true signed tail sums would vanish exactly.

For $t=2$ this gives **four nonzeros** on width
$$
    H=\sqrt X\,\exp\big(-(\ln2)L+O(\sqrt{L\ln L})\big).
$$
It uses precision $D=H+k$, with at most $2H+n+w-1$
totients in the split test, or $H+n-k+w$ in the denominator
test. For $t=1$ we get two nonzeros and
$H=X/(\ln X)^{2\ln2-o(1)}$. In these cases the low agreement in
fact extends through $k$ bits automatically.

One can instead use the saving on the number of active positions
in an unrestricted family. Take $H=\lceil\exp((\ln X)/L)\rceil$
and keep $k,M,a$ from (6). Now $L_H=L-\ln L+o(1)$, still
sufficient for the same estimate. Use
$$
 h=n+\lceil\tfrac12\log_2 n\rceil-k+w+2
   =n-(2\ln2-\tfrac12-o(1))\log_2 n
$$
qualifying positions as unrestricted singleton groups. Condition
(4) holds since $2^{h+k}\ge4X\sqrt n\,2^w$. These positions
may all lie in one interval of length $h+\lceil h/L\rceil$.
Indeed the excluded proportion is $O(L^{-39})$, so partitioning
into intervals of that length gives one with at least $h$
qualifying positions. This saves free bits at the cost of
searching a wider window.

### Many odd pairings at a common depth

Use the singleton parameters (6), the anchor $b=c+D$ and fixed
$t$. At every large $X$ there are $\gg_t X$ depths $K$ in
$[0.95X,X]$ such that at least $\gg_t H^t/\ln X$ distinct vectors
satisfying (1) have odd current pairing at that **same** depth.
All use exactly $t$ entries of each sign. One can take a subfamily
of $\gg_t H/\ln X$ with disjoint supports.

Thus under irrationality, at unbounded scales every such depth
has that many disjoint halfway witnesses, with possibly different
precisions. At each of these depths one can also find
$\gg_t H^{t-1}/\ln X$ distinct witnesses sharing **one precision**
$m\in[k+1,D]$, without requiring disjointness for this last count.
This follows by pigeonholing the first split among the $D-k=H$
possibilities. Under rationality the initial matches persist.

To prove the assertion, use the preceding count on every subset
of at least $H/2$ eligible positions. It gives $\ge c_t H^t$
different vectors on any such subset. Greedily select distinct
vectors while forbidding any position already used $H^{t-1}$
times. We can select $\lfloor\delta H^t\rfloor$ vectors for any
sufficiently small fixed $0<\delta<\min(c_t,1/(8t))$. At each
step at most $2t\delta H$ positions are forbidden and there are
$(1-o(1))H$ eligible positions to start with.

Count for each $K$ those selected vectors whose first occupied
current index $b+i-K$ is a prime $3\bmod4$ and whose other
occupied current entries are all even. Each vector qualifies
at $\gg_t X/\ln X$ depths by the
[sparse parity argument](short-split.md#4-returning-to-signs-of-magnitude-one).
The average count per depth is therefore $\gg_t H^t/\ln X$.
The maximum is $O_t(H^t/\ln X)$. Indeed there are $O(H/\ln H)$
primes in any such interval of length $H$, by the
[one-residue upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
at scale $H$ with $Q=1$ and all primes through $H^\alpha$ for
a sufficiently small fixed $\alpha>0$. The progression counts
are uniform in the starting point and all the primes being
counted exceed the cutoff. Now use $\ln H\sim(\ln X)/t$ and
the cap $H^{t-1}$ per position. Comparing the average and maximum
proves the count of depths. Greedily taking disjoint supports
at each such depth costs a factor at most $2tH^{t-1}$.

## 4. Short groups and the common divisor

Fix $t\ge1$ and $\epsilon>0$. Put
$$
 H=\left\lceil\exp((\ln X-F+\epsilon L)/t)\right\rceil,
 \qquad a=J=\lceil2L\ln L\rceil .
$$
Again $H=o(X)$ and the derivative before rounding is $O(H/X)$.
We adapt [the common-pattern selection](short-split.md)
to $t$ groups on each side.

At the $H-J$ starts $b+i$, $0\le i<H-J$, use the truncated
common divisor $G_*$ in [the profile theorem](common-profile.md)
for the next $J$ normalized totients, using $H$ as scale in
the cutoffs. The lower estimate there gives, outside $o(H)$
exceptions, $\ln G_*\ge F-o(L)$. To justify the translated
window, its integer lower estimate only uses divisibility
records of primes between $\exp(L_H^4)$ and $H^{1/L_H^{10}}$.
In the proof of (2) there, counts of progressions and the
Selberg error are uniform in location. One may use the full
$H$ starts and then discard the last $J$. The model estimates
in the lower bound involve only these cutoffs and the number of
shifts $J\asymp L_H\ln L_H$. Since
$L_H=L-\ln t+o(1)$, replacing $L_H$ by $L$ in $F$ changes it
by $O_t(\ln L)$. Dividing $\varphi$ by two costs at most $\ln2$
in the logarithm.

Cap each divisor below $2^J$ by removing smallest prime factors
as needed. Each removed factor is at most $L_H$, so a changed
divisor remains at least $2^J/L_H$. Since $2\ln2>1$, all but
$o(H)$ capped divisors still exceed $\exp(F-\epsilon L/4)$.
There are only $\exp(o(L))$ possible values by the profile
count. Choose a most frequent surviving value $M$ and greedily
take disjoint groups of length $J$ at the corresponding starts.
This gives $h\ge H\exp(-o(L))$ groups, since each selected group
excludes at most $2J$ starts.

Use the binary digits $M=\sum_{j<J}\beta_j 2^j$ as the mask
of each group. A group beginning at $i$ has $U=2^i M$ and
$$
 \sum_{j<J}\beta_j R_{i+j}
    =M R_i+\sum_{\nu=1}^{J-1}
                     \lfloor M/2^\nu\rfloor a_{b+i+\nu}.
$$
Both labels are multiples of $M$ by construction. Finally
$$
    \ln\left(M\binom ht\right)
       \ge F-\epsilon L/4+t\ln H-o(L)
       \ge \ln X+3\epsilon L/4-o(L).
$$
This proves (4) because $\ln(2^w J\sqrt t)=o(L)$.
Condition (5) holds as well, even after halving $h$ to fix
$B_1$, since $h^t M/X\ge\exp(3\epsilon L/4-o(L))$.
For example $t=2$ uses exactly four identically patterned groups
and saves more than every fixed power of $\ln X$ compared with
width $\sqrt X$. This is a statement about the number and span
of the groups. It does not give four individual nonzero terms.

These equivalences leave the same obstacle as the other split
tests. One still needs an unconditional way to show separation
at unbounded scales.
