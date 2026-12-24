# A rounded valuation shortfall on three copies of the same pair

Write $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$ for $i\ge3$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$ and
$$
 T_i=\sum_{j\ge0}2^{-1-j}a_{i+j},\qquad S=\sum_{i\ge1}\varphi(i)2^{-i}.
$$
Take the genuine pairs $n>v$ and notation
$$
 P=P_{n-1}-P_{v-1},\qquad T=T_n-T_v,\qquad A=a_n-a_v
$$
of [the rounded return](chen-rounding.md#1-one-pair), with its
parameters $R,h,\beta$. Choose any nonempty list of such pairs at
each large integer scale, with $n-v=o(X)$ uniformly as supplied
there. In particular
$$
 2^R\mid P,\quad 2a_n+a_{n+1}=2a_v+a_{v+1},\quad
       2^h\mid J,\quad |T-J|\le 2^{-\beta B}
$$
for an integer $J$. The individual valuations and the strict drop
are unchanged in this note.

## 1. An equivalence with a sparse odd multiplier

**Theorem.** If $S$ is irrational, then at unbounded integer scales
the following holds simultaneously for **every** listed pair.
For every integer
$$
       1\le D\le D_{\max}=\lfloor\log_2(X/128)\rfloor
$$
there are integers $t<t'$ with
$$
 \lfloor .04X\rfloor\le t<t'\le\lfloor .48X\rfloor,\qquad
 t'-t\le 2^{D+1},\qquad t'-t\ne n-v
$$
and an **odd** integer $N$ such that
$$
                  |(2^{t'}-2^t)T-N|\le 2^{-D}.                 \tag{1}
$$
Conversely if (1) holds even once per scale at unbounded scales
with $D\to\infty$, then $S$ is irrational.

In particular at those scales take $D\ge h+\lceil\beta B\rceil+2$.
For every $0\le j<h$, use the same pair of shifts to form
$$
   M_j=1+2^{j+t'}-2^{j+t},\qquad J_j=J+2^jN.
$$
Then
$$
        |M_j T-J_j|\le 2^{-\beta B}+2^{j-D},\qquad
        v_2(J_j)=j<h<R\le v_2(M_j P).                          \tag{2}
$$
Thus the desired shortfall can be forced under irrationality
with an odd multiplier having just three signed binary digits.
At the smallest indicated $D$ the two higher digits are only
$O(2^{h+\beta B})$ places apart. Multiplying the original two
coefficients by $M_j$ leaves their current odd pairing, strict
levels and exact recovery unchanged. The height of this multiplier
is large. Sections 3 and 4 use translates instead, with only bounded
coefficients.

For a rational $S$ the shortfall in (2) is impossible at large
scales. Indeed [the rational prediction](chen-rounding.md#4-what-the-rounded-integer-must-predict)
gives $T=J\in2^R\mathbb Z$, so rounding any integer multiple gives
a multiple of $2^R$. This argument also excludes (1).
The converse implication in (2) therefore needs only one
$j<h$ at unbounded scales. We have no proof of a shortfall for
the original $J$ itself infinitely often.

## 2. Proof by propagation of repeated words

Suppose instead that for each sufficiently large integer $X$
some listed pair and some admissible $D$ fail (1). Allow both
to vary with $X$. Write
$$
 a=\lfloor .04X\rfloor,\quad b=\lfloor .48X\rfloor,\quad
 g=2^D,\qquad z_i=\{2^iT\}.
$$
Record the state $s_i=\lfloor g z_i\rfloor$ and the preceding
bit $c_i=\lfloor 2z_{i-1}\rfloor$. If $a\le i<i+p\le b$,
$1\le p\le 2g$ and $p\ne n-v$, then
$$
                 s_i=s_{i+p}\ \Longrightarrow\ c_i=c_{i+p}.
$$
Indeed $\lfloor2^iT\rfloor\bmod 2=c_i$, even for negative $T$.
Distinct preceding bits would give (1) with the odd difference
of the two floors. Since $z_{i-1}=(c_i+z_i)/2$, equal states and
equal preceding bits imply $s_{i-1}=s_{i+p-1}$ as well.

In $[b-2g,b]$ some state occurs at least three times. Relative to
its first occurrence $i$, at least one of the two later occurrences
has an allowed distance $p$. Propagate that equality backwards to
$a$. At each step the real fractional difference halves exactly,
so
$$
 \|(2^p-1)2^aT\|\le |z_{a+p}-z_a|
          \le 2^{-(i-a+D)}<2^{-.42X}                          \tag{3}
$$
for large $X$. Here $\|\cdot\|$ denotes distance to the nearest
integer. This accounts for the short distance between translates
without needing a fixed predecessor map on the entire interval.

Now let $b_0=\lceil2.4X\rceil$ and $A_X=b_0-2+a$. The exact identity
$$
                P+T=(2^{n-2}-2^{v-2})(S-3/4)
$$
turns (3) into
$$
 \|q_X 2^{A_X}(S-3/4)\|<2^{-.42X},\qquad
 q_X=(2^p-1)(2^{n-b_0}-2^{v-b_0}),\qquad 1\le q_X\le 2^{.316X}.
$$
The resulting approximations at $X,X+1$ must be equal. Distinct
rationals with the indicated denominators would differ by at least
$1/(q_X q_{X+1}2^{\max(A_X,A_{X+1})})$, larger than the sum of the
two error bounds since $|A_{X+1}-A_X|\le4$. Passing to the limit
proves $S$ rational. This proves the theorem, including the simultaneous
quantifiers.

## 3. A test using only four translated sites

The shifts in (1) may be large, but the actual test uses just
$O(\log X)$ totients per translated site. Put
$$
 \begin{aligned}
  H_t &=\sum_{i=0}^{t-1}2^{t-1-i}(a_{n+i}-a_{v+i}),\\
  T(t)&=T_{n+t}-T_{v+t}=2^tT-H_t,\\
  P(t)&=P_{n+t-1}-P_{v+t-1}=2^tP+H_t .
 \end{aligned}
$$
In particular $H_t\bmod2=(a_{n+t-1}-a_{v+t-1})\bmod2$ for $t>0$.
Thus (1) asks whether $T(t')-T(t)$ is within $2^{-D}$ of an
integer $U$ for which
$$
           U+P(t')-P(t)\ \text{is odd}.                        \tag{4}
$$
One never needs to form the exponentially large integer $N$.
Take $D=D_{\max}$. Truncate the four tails after
$\lceil 2\log_2 X\rceil+10$ terms and test (4) with distance
at most $300/X$. This finite version remains equivalent to
irrationality at unbounded scales. Indeed each error is
$\le(4X+\lceil 2\log_2 X\rceil+12)2^{-\lceil 2\log_2 X\rceil-11}$
by $a_i\le i/2$, and $2^{-D_{\max}}\le256/X$.
Under rationality (4) with distance $o(1)$ cannot hold by the
even integer prediction for $(2^{t'}-2^t)T$.

## 4. A shortfall with boundedly many unit signs

Write $y_t=[n+t]-[v+t]$, with labels $P,T,A,W$ extended linearly
from a single center $[i]$ by $P_{i-1},T_i,a_i,2a_i+a_{i+1}$.
For $0\le j\le R$ take
$$
       y=y_{t'+j}-y_{t+j}+\epsilon y_0,\qquad \epsilon=0,1.
$$
There are four or six distinct sites with unit coefficients because
$t'-t\ne n-v$ and $t>n-v$ eventually. At a success in (1) with
$D=D_{\max}$ let
$$
             U_j=\epsilon J+2^j N-H_{t'+j}+H_{t+j}.
$$
Then $U_j=O(X)$ since
$$
 |T(y)-U_j|\le \epsilon 2^{-\beta B} +256\,2^j/X .
$$
We have the exact identity
$$
 P(y)+U_j=\epsilon(P+J)+2^jN+
                    (2^{t'+j}-2^{t+j})P .
$$
Hence $v_2(P(y)+U_j)=j$ whenever $\epsilon=0$ or $j<h$.
The integer $U_j$ can equivalently be obtained by rounding
$T(y)$ directly.

Assume this range of $j$. Fix any integer $j<m\le\lfloor\log_2 X\rfloor$.
Let $J^*$ be the representative of
$P(y)+U_j-2^m\bmod 2^{m+1}$ in $(-2^m,2^m]$. Then
$$
       v_2(J^*)=j,\qquad |J^*|\le 2^m-2^j.
$$
For $j\ge1$ there is also the separate option $J^*=0$, $m=j$.
In either case $P(y)+U_j-J^*\equiv2^m\bmod2^{m+1}$.

Use [the interpolation for integer corrections](chen-rounding.md#6-realizing-the-integer-correction-with-extra-positions).
Take the bounded integer coefficients $u_i$ on centers in
$[2.4X,2.7X]$ of that construction, forbidding each original site
of $y$ and its predecessor as indices $i$. Use the balanced version
there and put $F=U_j-J^*$. Prescribe
$$
     \sum_i u_i(a_i,a_{i+1},a_{i+2})
          =(-F,\ A(y)-2F-1,\ W(y)-4F).
$$
The targets are all $O(X)$. Adding $\sum_i u_i(2[i]-[i+1])$
to $y$ gives labels
$$
                   (P(y)+F,\ T(y)-F,\ 1,\ 0).
$$

Remove repetitions in the added terms by the
[one-sided replacement argument](strict-midpoint.md#3-one-sided-replacements).
Here are the details of the size bounds. Use the pool $[2.4X,2.6X]$
and let $U$ bound $\sum_i|u_i|$ from the interpolation theorem,
independent of the exclusions. Use the labels
$$
 \left(a_i,a_{i+1},P_{i-1}\bmod2^{m+1},\lfloor T_i/\delta\rfloor\right),
       \qquad \delta=X^{-2}/(48U).
$$
Eight-term sums have $O(X^6)$ possibilities. Thus with a fixed
blocking allowance $100(U+1)$ there are only $O(X^{3/4})$ bad
indices. Forbid them and their predecessors before interpolation,
which is allowed by [the balanced interpolation bound](strict-midpoint.md#4-balanced-interpolation-at-the-two-sets-of-shifts).
For each of at most $3U$ copies in the correction replace it by
at most $15$ distinct signed sites with that label sum and the
same coefficient sum. Block all original indices and those already
used, other than the index being replaced. The signed change to
$T$ per copy is at most $16\delta$ by the last coordinate.
Thus we obtain a balanced ternary row preserving each site of $y$,
the prefix congruence, and the values $A=1$, $W=0$.

Consequently the levels are precisely $m+1,1,m+3$.
Its entering error differs from $J^*$ by at most
$\epsilon 2^{-\beta B}+256\cdot 2^j/X+X^{-2}=o(1)$.
For $j<m$ the rounded integer of this row therefore has valuation
exactly $j$ and the prefix has valuation $m$. For the separate
option $m=j$ and $\epsilon=0$ the absolute endpoint errors are
$O(2^j/X)$ and the common normalized error is $O(1/X)$.

All sites lie between $2.4X$ and $3.2X$ eventually, as $R=o(X)$.
Use depths $K\in[1.08X,1.12X]$, for which $i-1-K$ is legal at
all three levels by $2K+3<i<3K$ with linear slack. At $\gg X/L$
depths one designated unit site is odd in the current pairing and
all other sites even by the [translated-prime bounds](parity-packing.md#1-a-bound-for-a-neighborhood-of-a-binary-subspace)
and a union bound over the bounded support. The interpolation
needs only an auxiliary good depth, independent of $K$.

## 5. A single translated pair with coefficients of height two

Allow a fixed error instead of vanishing error. At unbounded scales
under irrationality, simultaneously for every listed pair some
$a\le t\le b$ satisfies
$$
                 \operatorname{dist}(2^t T,2\mathbb Z+1)\le1/3. \tag{5}
$$
Indeed otherwise for every large $X$ there is some pair with
$\|2^{t-1}T\|<1/3$ throughout. These centered values double without
reduction since the discrepancy is integral and strictly smaller
than one. Hence $\|2^{a-1}T\|\le2^{a-b}/3$. The same argument
as in Section 2 applies, replacing $A_X$ by $A_X-1$ and dropping
the factor $2^p-1$ in $q_X$. Again this forces rationality.
The two conclusions (1) and (5) even hold on the same unbounded
scales by choosing either type of failing pair in the argument,
using the larger denominator bound and allowing a one-bit change
in $A_X$.

In particular $\operatorname{round}((1+2^t)T)$ is odd, since
$T=J+o(1)$ with $J$ even. But one can instead keep two sites and
use height at most two. Take $i=n+t$, $k=v+t$. If $P(t)$ is
even keep $[i]-[k]$. Otherwise exactly one of $a_{i-1},a_{k-1}$
is odd. Replace the corresponding site $[l]$ by $2[l-1]$ with
its original sign. The new prefix is even, and the change to the
real tail is the opposite of the change to the prefix. This follows
from $2P_{l-2}=P_{l-1}-a_{l-1}$ and $2T_{l-1}=T_l+a_{l-1}$.
In either case (5) gives an **odd** nearest integer with error at
most $1/3$ for this two-site comparison, since
$P(t)+T(t)=2^t(P+T)$. The sites are distinct for $n-v\ge2$,
automatic for the odd Chen centers. One coefficient is still a
unit, allowing the same current odd pairing argument as in Section 4.
The new two-site comparison need not preserve $W=0$.

For a finite test it suffices to read $a_{i-1},a_{k-1}$ and
$\lceil\log_2 X\rceil+8$ forward terms at each site, and allow
distance $3/8$ to an odd integer after the possible adjustment.
The total truncation error is less than $1/24$ by $a_l\le l/2$.
Under rationality $T=J$ eventually, so the new real difference
is exactly an even integer. This converse uses the provenance of
the pair in Section 1, since a fixed distance bound would not
exclude every rational denominator on arbitrary sites.

## 6. Four sites with vanishing error and height at most two

The same parity adjustment applies to (4) without an interpolation
step. To keep all sites distinct after a possible adjustment,
in Section 2 exclude the positive distances in
$\{1,n-v,n-v-1,n-v+1\}$. Use $D=\lfloor\log_2(X/512)\rfloor$
and $[b-5g,b]$ in that proof. Some state occurs at least six
times, leaving an allowed distance $p\le5g$. The bounds
$i-a>.42X$ and $q_X\le2^{.316X}$ still hold. Thus under irrationality
we can take $\operatorname{dist}(T(t')-T(t),\mathbb Z)\le1024/X$
with (4) at unbounded scales. The four sites have no two adjacent
when $n-v\ge2$. If $P(t')-P(t)$ is odd, choose one site whose
preceding half-totient is odd and replace it as in Section 5.
We obtain an even prefix and a real sum within $1024/X$ of an odd
integer, using four sites, at least three of them with unit
coefficients. Under rationality this test fails eventually by
the same even integer prediction.

We have not proved that these translated tests succeed infinitely
often, or that translations can be omitted.
