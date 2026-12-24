# Consecutive signs near the critical length

Fix a positive integer $q$. Put $a_i=\varphi(i)/2$ for $i\ge3$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and $S=\sum_{j\ge1}2^{-j}\varphi(j)$.
Write the [one-residue test](one-residue.md) on the circle as
$$
 Z_{n,d}=\frac{q}{2^d+1}\sum_{j=1}^d2^{d-j}a_{n+j}\pmod1,
 \qquad I=(1/8,1/2).
$$
Membership in $I$ means that the centered residue is between
$(2^d+1)/8$ and $(2^d+1)/2$.

Sample $n$ uniformly at $X\le n<2X$. Write $s=\lfloor\log_2(qX)\rfloor$
and let $w$ be any integer tending to infinity, however slowly,
with $w\le c\sqrt{\ln X}$ for a sufficiently small absolute $c$.
Consider lengths in
$$
                     s-w\le d\le s-15w/16.                    \tag{1}
$$
In particular one can start at $d=s-w$ and use its immediate
neighbors. All results below are unconditional.

## 1. Three tests and a one-length alternative

* For **any three distinct lengths** in (1), a proportion at least
  $1/64-o(1)$ of starts hit $I$ at one of those lengths. All three
  tests use the same $n$.
* For **any two lengths** $d<d'$ in (1), a proportion at least
  $1/128-o(1)$ hit $I$ in one of
  $Z_{n,d},Z_{n,d'},Z_{n+1,d}$. In particular two consecutive
  lengths suffice with one translated start.
* For a **single length** $d$ in (1), let $\tau$ be the proportion
  with $Z_{n,d}\in[0,1/2)$ and let $p$ be the proportion with
  $\{q s_n\}\in[1/4,1/2)$. With $h$ the binary entropy function,
  $$
             h(\tau)+h(\min(2p,1))\ge1-o(1).                  \tag{2}
  $$
  At least the fraction $p$ hit $I$ at the actual longer test
  $d_*(n)=\lceil\log_2(32qn)\rceil$. Thus any persistent bias
  $|\tau-1/2|\ge\epsilon>0$ at unbounded scales forces a
  positive proportion of long-test hits at those scales.

The long-test implication in the last part follows from
$$
  Z_{n,d}=\theta_n-E_{n,d}\pmod1,\qquad
  \theta_n=\{q s_n\},\qquad E_{n,d}=\frac{q(s_n+s_{n+d})}{2^d+1}.
                                                                  \tag{3}
$$
Indeed $\theta_{n+1}=2\theta_n\bmod1$ and
$0<E_{n,d_*(n)}<1/8$ for large $n$.

Under rationality, **at a single shorter length** every fixed word
of $k$ signs must have frequency $2^{-k}+o(1)$ at consecutive
starts. This works for every fixed $q$, including those not
containing the odd denominator part. More generally, every fixed
word of equal arc labels of the circle must have its uniform
frequency, even jointly with a fixed odd residue as in Section 5.
A nonvanishing discrepancy of one such word at unbounded scales
therefore suffices for irrationality. We have not proved that
discrepancy. The first two statements concern shorter lengths, at
which positive signs are compatible with rationality.

## 2. Finite Euler comparison and a small-ball bound

Set $T=2^w$, $N=12w$, $Y=T^{44}$. Use independent uniform prime
residues $U_p$ at $p\le Y$, and a real variable $u$ uniform on
$[1,2)$ independent of them. Put
$$
 f_v=\prod_{p\le Y,\ U_p=-v\bmod p}(1-1/p),\qquad
 F_b=\sum_{j=1}^N2^{-j}f_{b+j}.
$$
For any fixed number of shifts $b$ among $0,1,\ldots,k$ and
$d,d+1,\ldots,d+k$ for a single $d$ in (1) and fixed $k$,
we can couple
$$
       s_{n+b}/X=\tfrac12 u F_b+o_{\Pr}(T^{-1}).                \tag{4}
$$
Here $o_{\Pr}$ means the ratio tends to zero in probability.
We can simultaneously include individual observations
$a_{n+v}/X=\tfrac12u f_v+o_{\Pr}(T^{-1})$ for all shifts in
these two windows of length $N+k$. We will use this also for
linear combinations with uniformly bounded sums of absolute
coefficients.

To justify (4), apply the
[finite record comparison (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
with $t=T$ and $A=40$. Its budget is $44w$ shifts, more than
$2(N+k)$. For the two windows record one residue among the
distinct hit classes at a prime above twice the budget, or
a blank. Coincident classes count once. There are at most
$44w$ choices and hit probability at most $44w/p$, so the same
Bonferroni and Chinese remainder bounds apply. For smaller primes
record the full residue. On each of $T^{12}$ equal slices of $n/X$
the comparison gives error
$O(T^{-41})+O(T^{12}\exp(C(\ln T)^2)/X)=o(1)$ by choice of $c$.
The slice distribution is within $O(T^{12}/X)$ of uniform.
Match records and slices, drawing $u$ uniformly within the model
slice. Omitting larger prime factors costs, in mean per shift,
$$
  \ll\sum_{Y<p\le3X}p^{-1}(1/p+1/X)\ll Y^{-1}+(\ln X)/X .
$$
Even after summing over all the shifts this is $o(T^{-1})$.
The bound in mean is useful when $w$ grows very slowly.
Truncation costs $O(2^{-N})$ and replacing $(n+v)/X$ by $u$
costs $O(T^{-12}+\ln X/X)$, proving the coupling.

The following observation will be used to integrate in $u$.
Let $G=\sum_{v\in V} c_v f_v$, with $|V|\le 30w$.
Suppose, after possibly reversing all signs, that for every prime
$$
                       w^2<p\le T^{1/4}
$$
one can choose a residue of $U_p$ whose hit shifts in $V$
have all coefficients nonnegative and at least one coefficient
$\ge T^{-1/8}/4$. Then
$$
                     \Pr(|G|\le T^{-1/2})=o(1).               \tag{5}
$$
Indeed pair the selected class at each such prime with a class
hitting no shift. Independently the pair is chosen with probability
$2/p$. The expected number of selected pairs tends to infinity
by the prime reciprocal estimate, and their count tends to infinity
in probability by the variance bound for independent indicators.
Reveal this list and all unpaired residues. At the remaining primes
we have independent fair bits. Flipping one from blank to hit
decreases $G$ by at least
$$
       \frac{T^{-1/8}}{4p}\prod_{\ell\le Y,\ \ell\ {\rm prime}}(1-1/\ell)
                 \gg T^{-3/8}/w>2T^{-1/2}
$$
by the [prime product bound](carry-density.md#2-an-exponential-sum-over-primes).
This is uniform in the other bits. The subsets of hit choices in
the indicated small interval form an antichain. Among $b$ independent
bits an antichain has mass $O((b+1)^{-1/2})$ because a random permutation's
chain meets it at most once and each fixed subset of size $j$ occurs
with probability $1/\binom bj$. This proves (5).

Consequently for any $|\lambda|\gg T^{15/16}$ one has
$$
                   \mathbb E\,e^{2\pi i\lambda uG}=o(1),       \tag{6}
$$
by elementary integration outside (5). All choices of the residue
pairs used in this argument are made before drawing the model.

## 3. Differences at several lengths

For any fixed $r\ge2$ and distinct lengths $d_1<\cdots<d_r$
in (1), the vector
$$
               (Z_{n,d_j}-Z_{n,d_1})_{2\le j\le r}            \tag{7}
$$
converges in distribution to independent circle uniforms.
To prove this by the Fourier criterion, use fixed integers
$b_1,\ldots,b_r$ of sum zero, not all zero, and put
$t_j=d_j-d_1$, $h=t_r\le w/16$.
In (3) the common phase cancels. Replacing $1/(2^{d_j}+1)$
by $2^{-d_j}$ costs $O_{q,b}(T^2/X)=o(1)$. The identity
$$
 \sum_j b_j2^{-t_j}s_{n+d_j}
     =\sum_{\ell=1}^h 2^{-\ell}
                \left(\sum_{t_j<\ell}b_j\right)a_{n+d_1+\ell}
$$
follows by expanding the tails, whose common suffix cancels.
Thus by (4) the phase $\sum_j b_j Z_{n,d_j}$ on the circle
equals $-\lambda uG+o_{\Pr}(1)$, with
$$
 \lambda=\frac{qX}{2^{d_1+1}}\asymp qX 2^{-d_1},
 \qquad
 G=A F_0+\sum_{\ell=1}^h2^{-\ell}
                \left(\sum_{t_j<\ell}b_j\right) f_{d_1+\ell},
 \qquad A=\sum_j b_j2^{-t_j}.
$$
Here $T^{15/16}\ll\lambda\ll T$.
If $A\ne0$, then $|A|\ge2^{-h}$. At each prime in (5)
use a shift among $1,\ldots,h+1$ whose residue misses the
$h$ delayed shifts. Such a shift exists and hits no other
early shift since $p>N$. Its coefficient has the sign of $A$
and magnitude at least $2^{-2h-1}\ge T^{-1/8}/2$.
If $A=0$, some partial sum in the delayed list
is nonzero. That shift has coefficient of magnitude at least
$2^{-h}$ and no collision with another delayed shift. The
early shifts then have zero coefficient. In either case (6)
applies. Boundedness of the exponentials permits the error
in probability in the phase. This proves (7).

For $r=3$ the three points with the first translated to zero
therefore tend to $0$ and two independent uniforms. When all
three cyclic gaps are strictly below $3/8$, every translate
hits $I$. The probability of this gap event is $1/64$.
Indeed the three gaps have constant density on the unit
simplex, by ordering the two uniforms. Subtracting each gap
from $3/8$ leaves positive coordinates summing to $1/8$,
so the area ratio is $(1/8)^2$. This proves the first assertion.

This argument allows all three lengths to share a growing odd
divisor. For example take $B=\ln\ln X$, $w=\lfloor(\ln X)^{2/5}\rfloor$,
$t=\lceil B^{1/3}\rceil$, and choose the lengths
$d_j\equiv 3^{t-1}\pmod{2\cdot3^{t-1}}$ in (1).
For almost every $n$ the three centered **integer** residues
are equal and nonzero modulo $3^t$. Indeed $3^t\mid 2^{d_j}+1$,
and the first unmultiplied block has 3-adic valuation at most
$B^{1/5}$ by the [odd valuation theorem](odd-valuations.md#4-a-transition-for-the-actual-weighted-columns).
All subsequent totients between the endpoints have valuation
at least $t$ except at a negligible fraction of starts, by the
one-position bound (4), (9) there and the union bound
$O(w\exp(-B/2+t\ln B))=o(1)$. Extension multiplies by
$2^{d_j-d_1}\equiv1\pmod{3^t}$ and $v_3(q)$ is fixed.
Hence the positive proportion just proved can retain this
common nonzero class.

## 4. Two lengths and one extra start

Write $R=Z_{n,d}$, $R'=Z_{n,d'}$ and $R''=Z_{n+1,d}$.
Then
$$
          U=R'-R,\qquad V=R''-2R
$$
converge jointly to independent circle uniforms. Indeed $V$
is exactly $q(a_{n+1}+a_{n+d+1})/(2^d+1)$ modulo one, by
the recurrence. For a Fourier combination with nonzero
coefficient of $U$, the proof of Section 3 applies with $r=2$
and $A\ne0$. The extra two terms from $V$ only require
avoiding the shift 1 and the delayed list when marking.
There is a permitted shift in $2,\ldots,h+2$ with coefficient
of magnitude at least $2^{-2h-2}\ge T^{-1/8}/4$. With
just a nonzero multiple of $V$, both coefficients have the
same sign and (5) holds directly.

Translate the target so that its complement is $[0,5/8]$.
This leaves $U$ unchanged and translates $V$ by a constant.
Write $U=1/2+x$, $|x|<1/16$. To miss the target at both $R,R'$
the translated $R$ must belong to
$$
           [0,1/8-x]\ \cup\ [1/2-x,5/8] .
$$
Modulo one the doubles of these two intervals lie in a single
arc of length $1/4+2|x|$, since the two doubled intervals
$[0,1/4-2x]$ and $[-2x,1/4]$ overlap. A set of translated
$V$'s of length $1/8-2|x|$ therefore puts the entire arc
inside the target. Integrating over $|x|<1/16$ gives $1/128$,
proving the second assertion.

## 5. One length, consecutive starts

For one length $d$ in (1), and any fixed $k$, the $k$ variables
$E_{n+i,d}\bmod1$, $0\le i<k$, converge jointly to independent
circle uniforms. For integer Fourier coefficients
$(b_i)_{0\le i<k}$, not all zero, use (4) and the same denominator
approximation as before. In the model the relevant combination
after removing the common factor $qXu/2^{d+1}$ is
$$
                 \sum_{i=0}^{k-1} b_i(F_i+F_{i+d}).
$$
Write $j_0=1+\min\{i:b_i\ne0\}$. In each of the two lists of
shifts, the first active coefficient is $b_{j_0-1}/2$, at
$j_0$ and $d+j_0$ respectively. At every prime in (5), we
can mark at least one of these two shifts without meeting a
later active shift. Otherwise one would have
$d+j'\equiv j_0$ and $j''\equiv d+j_0\pmod p$ with
$j',j''>j_0$ and $j',j''\le N+k$. That is impossible since
$0<j'+j''-2j_0<p$. If the two first shifts coincide modulo
$p$, their coefficients have the same sign. This proves (5)
and hence the asserted joint limit by (6).

Write $H$ for Shannon entropy in bits under the sample of $n$.
Let $W_{n,k}$ consist of the first $k$ binary digits of $\theta_n$
using terminating expansions. Let $Y_{n,k}$ be the $k$ successive
labels $\lfloor b Z_{n+i,d}\rfloor$, using representatives in
$[0,1)$, with any fixed integer $b\ge2$. Then
$$
        \liminf_{X\to\infty} H(W_{n,k},Y_{n,k}\mid C_n)
                      \ge k\log_2 b.                          \tag{8}
$$
Here $C_n$ may be constant or any fixed finite-alphabet label
following $C_{n+1}=f(C_n)$ except at $o(X)$ starts, allowing
$f$ to depend on the scale. For example take the centered
integer residue modulo any fixed odd $m\mid 2^d+1$. Its
recurrence modulo $m$ is multiplication by two except when
$m\nmid a_{n+1}$ or $m\nmid a_{n+d+1}$. The one-position
estimate cited above at each fixed prime power gives $o(X)$
exceptions.

To prove (8), first fix a word length $l$. Prescribing $W_{n,l}$
confines $\theta_{n+i}$ to an interval of length $2^{i-l}$
for $0\le i<l$. Thus prescribing $Y_{n,l}$ too confines
each $E_{n+i,d}$ modulo one to an arc of length at most
$1/b+2^{i-l}$, by (3). The joint limit gives the upper bound
$$
         \prod_{i=0}^{l-1}(1/b+2^{i-l})+o(1)
             \le e^b b^{-l}+o(1)
$$
for every word probability. Hence
$H(W_{n,l},Y_{n,l}\mid C_n)\ge l\log_2 b-b\log_2 e-
\log_2|\mathcal C|-o(1)$, where $\mathcal C$ is the alphabet
of $C$. Now take $l=rk$ and split into $r$ consecutive blocks
of length $k$. By subadditivity the same conditional entropy
is at most $rH(W_{n,k},Y_{n,k}\mid C_n)+o(1)$ for fixed $r,k$.
Indeed one can replace conditioning on $C_n$ at offset $j$
by conditioning on $C_{n+j}$ in this upper bound with cost
at most $H(C_{n+j}\mid C_n)=o(1)$ by the deterministic rule
outside $o(X)$ positions, and translating the sample by $j$
changes fixed word laws by $O(j/X)$. Let $X$ and then $r$
tend to infinity to obtain (8).

If $S$ is rational, $W_{n,k}$ takes at most a fixed number
of values independent of $k$, because $s_n\equiv
2^{n-1}(S-3/4)\pmod1$. Thus (8), applied to arbitrarily long
words and then split into shorter blocks as above, gives
$H(Y_{n,k}\mid C_n)\to k\log_2 b$. Equivalently the joint
law approaches an independent uniform label word times the
law of $C_n$, by continuity and uniqueness of maximal entropy
on finite alphabets. This proves the word prediction.

Finally take $b=2$ and $C_n$ constant. The entropy of $Y_{n,k}$
is at most $kh(\tau)+o(1)$ by translation of the sample.
The frequency of a digit change in $W$ is $2p+O(1/X)$ since
$01$ has frequency $p$, and $10$ differs from this by at
most $1/X$. The word is specified by its initial bit and its
successive change indicators. Its entropy is thus at most
$1+(k-1)h(\min(2p,1))+o(1)$. Apply (8) and let $k$ tend to
infinity to obtain (2). In particular if almost every shorter
sign is negative along some scales, the doubling words themselves
are asymptotically uniform there by (8), and $p\to1/4$.
