# One parity comparison at almost every digit from strict two-position returns

The [frequency theorem](chen-frequency.md) produces many strict
returns. Here we keep the three original visible levels and
use one more depth on the same two signed positions. A short
list of offsets suffices to test almost every digit. The
matching can depend on the offset. The added depth is a rounding
test, with no claim of a second strict drop there.

We only ask for one bit per comparison. Even allowing a free
bit for every gap at each offset, the equations on binary labels
have rank $(.3-o(1))X$ on an interval of length $.3X$. This is
a fixed system built from the totients. It does not show that
the totient sum violates an equation.

## 1. Statement

Use the fixed $D,\alpha,\beta,\gamma>0$, $0<\kappa<1$ of
[the strict-pair statement](chen-dense.md#1-statement), and
fix $\lambda>0$. Write
$$
 L=\ln X,\quad B=\ln L,\quad b=\sqrt{6B/\ln B},\quad
 R=\lfloor\kappa B\ln B/\ln 2\rfloor,\quad
 I=[2.4X,2.7X]\cap\mathbb Z.
$$
Let $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $T_i=\sum_{\ell\ge0}2^{-1-\ell}a_{i+\ell}$
and $W(i)=2a_i+a_{i+1}$. On a pair $n>v$ use
$$
 g=n-v,\quad P(t)=P_{n+t-1}-P_{v+t-1},\quad
 T(t)=T_{n+t}-T_{v+t},\quad A=a_n-a_v.
$$

There is a fixed $\epsilon>0$ such that at every sufficiently
large integer scale $X$ we can take at most $\lceil b^2\ln b\rceil$
distinct offsets in $3\le t\le H=\lfloor X^{1-\epsilon}\rfloor$.
At each chosen $t$ take a matching of pairs $n,v\in I$.
The following hold.

1. Each pair satisfies the full [strict conditions (2)](chen-dense.md#1-statement)
   and [both low valuations (2)](chen-frequency.md#1-the-result)
   at its original centers. In particular $W(n)=W(v)$, $A\ne0$,
   and the levels are $m,r,m+2$ with $m=1+v_2(P(0))>R$,
   $r=1+v_2(A)\le R-\gamma b$. We have $4\mid g$,
   $g\le X2^{-2Db}$, and each gap in each matching occurs
   at least $2^{Db}$ times.
2. At the additional depth
   $$
       P(t)\equiv0\pmod2,\qquad
       |T(t)-J_t|\le 2^{-\lambda b},\qquad J_t\in\mathbb Z.     \tag{1}
   $$
   The integer $J_t$ is allowed to be zero.
3. Both $k=n+t$ and $k-g=v+t$ lie in $I$. All larger
   translated sites $k$ are distinct, including across offsets.
   They exhaust $I$ up to $o(X)$ exceptions. Centers before
   translation need only be disjoint within each offset.
4. For any fixed gap the same two physical positions with
   coefficients $+1,-1$ give odd current pairing at every
   original return and every additional depth. There are
   $\gg X/L$ choices of the starting depth.

We can replace $\ln b$ in the list size by any divergent
factor at most $\ln b$. Up to this factor, the number of offsets
is necessary. By the [upper bound on sites](chen-frequency.md#4-counting-sites-with-two-low-valuations)
each offset contributes $O(X/b^2)$ larger sites under the two
low valuation conditions with fixed band constants.

**What would suffice.** One odd $J_t$ at arbitrarily large
scales forces irrationality of $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
In particular different parities for two copies of the same
gap and offset suffice. Indeed for $\theta_*=S-3/4$ we have
$$
       (2^{k-2}-2^{k-g-2})\theta_* = P(t)+T(t).
$$
If $S$ is rational with odd denominator part $q$, the left
side times $q$ is an even integer eventually. Once
$q2^{-\lambda b}<1$, (1) forces $T(t)=J_t$ and $J_t$ even.
An odd $J_t$ puts $T(t-1)$ within $2^{-1-\lambda b}$ of a
half-integer, by halving the identity and removing $P(t-1)$.

There is also an interpretation at the original depth, as in
[the two-digit multiplier test](chen-bracket.md). If $J$ is the
original nonzero even rounding, then
$$
  (1+2^t)T(0)=J+J_t+P(t)-2^t P(0)
                     +O(2^{-\beta b}+2^{-\lambda b}).
$$
The displayed integer has the parity of $J_t$. The common
multiplier is odd and thus preserves the strict levels and
odd pairing. The translated test (1) uses only the unit signs.

## 2. A common pool and a finite rounding rule

Use the [short-interval count](chen-local-count.md) for the
pool $\mathcal C$ of centers before discarding either prime
type or any small subclass. Decreasing $\epsilon$ to absorb
integer endpoints gives
$$
 |\mathcal C|\ll X/b^2,\qquad
         |\mathcal C\cap I'|\gg H/b^2                         \tag{2}
$$
in every interval $I'\subset I$ of $H$ consecutive sites.
We use the same pool at all offsets. We never need both ends
of a pair to be in the same short interval.

For an exact bit identity even at a rounding boundary take
$F=\lceil 4\log_2 X\rceil$ and truncate each $T_i$ on $I$ to
its first $2F$ terms, giving $T_i^*$. The omitted part is
$O(X2^{-2F})<2^{-F-2}$. Choose a single
$\eta\in\{0,2^{-F},\ldots,\lceil 4X\rceil 2^{-F}\}$ so that
$$
                \|T_i^*+\eta\|>2^{-F-1}\qquad(i\in I).
$$
Each $i$ forbids at most two choices. Thus $\eta=O(X^{-3})$
exists, and the shifted floors agree for true and truncated
tails on the whole interval.

For fixed $t$ include the following coordinates in
the [matching key](chen-dense.md#5-matching-and-size) at $i$
whenever $i+t\in I$.
$$
       P_{i+t-1}\bmod2,\qquad
       \left\lfloor 2^{\lceil\lambda b\rceil+1}
                    \{T_{i+t}^*+\eta\}\right\rfloor .          \tag{3}
$$
Equal keys give (1) with the exact identity
$$
       J_t=\lfloor T_{n+t}+\eta\rfloor-
                           \lfloor T_{v+t}+\eta\rfloor.       \tag{4}
$$
The bin width and twice the truncation error sum to less than
$2^{-\lambda b}$. The original tail bins can likewise use
truncations and half widths. Take $Y=X2^{-2Db}$ for the
size bins, with width $Y/2$ for the truncated tail.

## 3. Matching on an arbitrary subset

For every $t$ and **every** subset of eligible centers from
$\mathcal C$, we can pair all but $o(X/b^2)$ of that subset
with the conclusions in items 1 and 2. The absolute loss is
uniform, regardless of the subset's size.

Keep both types, in separate subclasses, in
[the line estimates](chen-frequency.md#3-recovering-the-line-estimates).
Small subclasses discarded there cost $o(X/b^2)$ in total.
Indeed the cost per group is $o(N_0)$ uniformly, where
$N_0=X\mathcal P/L^2$ for the group's harmonic mass $\mathcal P$.
The full pool has $\gg N_0$ members per retained group by
the individual center count, and its size is $O(X/b^2)$.
Use the subdivision based on the **full** pool throughout.

In a remaining subclass of full size $N_1$ let $N$ be
the key bound of [the gcd argument](chen-dense.md#5-matching-and-size)
multiplied by $O(2^{\lambda b})$ for (3), increasing the absolute
constant for the half widths. In its notation take
$$
           C>C_1+\alpha+\beta+\gamma+6D+\lambda+6.
$$
We still have $N=o(N_1)$ uniformly by the slack
$\kappa'>\kappa$ in the group deletion. The number of bad
pairs in the whole subclass is $o(N_1^2/N)$ uniformly.
Indeed in [bounds (9) and (10)](chen-dense.md#4-the-two-collision-estimates)
take the divisibility exponent $\lfloor R-\gamma b-s\rfloor$.
The first ratio to $N_1^2/N$ apart from power errors is
$$
 B^{O(1)}2^{(C_1+\alpha+\beta+\gamma+6D+\lambda+1-C)b+O(1)}=o(1).
$$
The second is $\exp(-B^2+O(B\ln B))$, with both power
errors still negligible as $2^{\lambda b}=X^{o(1)}$.
The bounds count all bad pairs before imposing (3), so they
are independent of the offset and subset.

Take a maximal matching within the subset using equal keys
and avoiding both bad classes. If $u$ vertices of this subclass
remain unmatched, every same-key pair of them is bad. Thus
$$
               u^2/N-u\le o(N_1^2/N).
$$
It follows that $u=o(N_1)$ uniformly. We can use finite tests
also for the lower bound on $4|T(0)|$. Discard truncated
values of $4T(0)$ of magnitude at most $1.5Xe^{-B^2}$.
These pairs have $4|T(0)|\le 2Xe^{-B^2}$, covered by the
[same real-window bound](chen-edges.md#2-a-real-window-on-a-prime-line)
at parameter $B^2-\ln 2$.

Sum the losses over the subclasses. As in
[the visibility deletion](chen-dense.md#repetitions-and-visibility)
remove pairs with $m>6Y$, at cost $O(B^2X/Y)=X^{o(1)}$
by the two-approximant argument. Discard gaps with fewer than
$2^{Db}$ copies at this offset, losing at most
$Y2^{Db}=o(X/b^2)$ pairs. This proves the uniform assertion.

## 4. Choosing the offsets

Let $U$ initially be $I$ minus its first $H$ sites. At a given
step an unused $t$ can use the centers
$$
                  \mathcal C_t(U)=\{i\in\mathcal C:i+t\in U\}.
$$
For each $k\in U$ at least $cH/b^2$ choices have $k-t\in\mathcal C$,
by (2) applied immediately before $k$, with a smaller constant
$c>0$ to omit $t=1,2$ and all previously used offsets. Indeed
$\lceil b^2\ln b\rceil=o(H/b^2)$. Sum over $k$ and average
over $t$. Some unused $t$ has $|\mathcal C_t(U)|\ge c|U|/b^2$.

Match this subset as in Section 3. Delete from $U$ just the
**larger** translated site of each pair. Writing the uniform
loss as $\delta_X X/b^2$ with $\delta_X\to0$, the new size is
at most
$$
          (1-c/(2b^2))|U|+\delta_X X/(2b^2).
$$
After $\lceil b^2 w\rceil$ steps the size is at most
$Xe^{-cw/2}+\delta_X X/c=o(X)$ for any $w\to\infty$ with
$w\le\ln b$. Empty steps can be omitted. This proves item 3.
In particular there is no assumption of independence among
the shifts or among the sites that survive deletion.

For each gap take its earliest original copy $n_0,v_0$ over
the whole list. By [the translated-prime bound](two-unit-return.md#6-returning-to-the-two-columns)
we have $\gg X/L$ choices $X\le K\le1.03X$ making
$a_{n_0-1-K}-a_{v_0-1-K}$ odd. Keep these positions unchanged.
A copy with $d=n-n_0=v-v_0$ uses depths
$K+d,K+d+1,K+d+2$ and $K+d+t$.
All depth increments are between zero and $.3X$, since
$n+t\in I$ and $t\ge3$. The two positions lie between
$1.37X-O(1)$ and $1.7X$, hence are legal throughout.
The pairing remains the same odd integer. This proves item 4.

## 5. Rank with a free bit per gap and offset

Freeze the data just chosen, including $\eta$. For a variable
phase $\theta\in[0,1)$ put
$$
 z_i(\theta)=\lfloor 2^{i-2}\theta+\eta\rfloor\bmod2
                      \quad (i\in I).
$$
There is one row per larger translated site $k$,
$$
             y_k=z_k+z_{k-g}\quad\text{in }\mathbb F_2 .       \tag{5}
$$
At the true phase $\theta_*\in(0,1)$, (1) and (4) give
$y_k=J_t\bmod2$ exactly. Indeed
$2^{i-2}\theta_*=P_{i-1}+T_i$. No approximation to $\theta_*$
is required once the tail bins have been computed. The range
of $\theta_*$ follows from $\varphi(i)\le i$ with strict
savings at $2$ and $4$.

Let $M$ denote the number of rows and $G$ the number of
nonempty groups $(g,t)$. Then
$$
 M=|I|-o(X),\qquad G\le \lceil b^2\ln b\rceil X2^{-2Db}=o(X).
$$
In increasing order of $k$, each row in (5) introduces the
new variable $z_k$. Thus the map from labels to rows is onto.
Requiring the rows to be constant within each group has
**exact rank $M-G$** on the labels. Compare each row except
the first to the first of its group. The $M-G$ comparisons
are independent since they are independent on the full row
space. Requiring all the rows to be zero instead has rank $M$.

### The labels really are free bits

For fixed binary digits immediately after the interval
$I-2=\{i-2:i\in I\}$, the map from the $|I|$ digits of that
interval to its labels is a bijection. Only the next $F$
digits after the interval need to be fixed. Indeed if $d_j$
is binary digit $j$ after the point, then
$$
 z_i=d_{i-2}+\mathbf1_{\{2^{i-2}\theta\}\ge1-\eta}
                             \pmod 2 .
$$
The indicator uses only $d_{i-1},\ldots,d_{i-2+F}$ since
$\eta$ is a multiple of $2^{-F}$. Take terminating expansions
at dyadic points. Recover the digits backwards. This is why
the same tiny shift of the rounding boundary was used at all
sites. The rank statement concerns the labels. The map from
ordinary binary digits to those labels need not be linear.

## 6. A quantitative comparison with other phases

Let $D_X(\theta)$ be the minimum fraction of the $M$ rows
that would have to change to become constant within each
$(g,t)$ group. It is the sum of the smaller of the two parity
counts in each group, divided by $M$. For $0\le p\le1/2$ put
$h_2(p)=-p\log_2p-(1-p)\log_2(1-p)$, with $0\log_2 0=0$.

At a single scale the number of words on $I-2$ that occur
for some $\theta$ with $D_X(\theta)\le p$ is at most
$$
        2^{F+|I|-M+G}\sum_{j\le pM}\binom Mj
                        \le 2^{|I|h_2(p)+o(X)}.              \tag{6}
$$
Choose the following $F$ bits, the $G$ group labels, the error
locations and one of the $2^{|I|-M}$ preimages of the resulting
row string. The binary entropy estimate follows by weighting
the sum with $p^j(1-p)^{M-j}$ and using the binomial theorem.
In particular $D_X(\theta)\to1/2$ for Lebesgue almost every
$\theta$, by summing the exponentially small probabilities for
each fixed $p<1/2$ and passing through a countable sequence.

The set of phases with $\limsup_X D_X(\theta)\le p$ has
Hausdorff dimension at most $h_2(p)$. For $p<1/2$ fix
$p<p'<1/2$ and an onset beyond which $D_X\le p'$. Take
$X_j=\lfloor(9/8)^j\rfloor$. The intervals $I-2$ at consecutive
scales meet to within $O(1)$ digits. Multiplying (6) over
these scales, even ignoring compatibility on overlaps, gives
at most $2^{Nh_2(p')+o(N)}$ prefixes through
$N=\lfloor 2.7 X_j\rfloor-2$. Take the countable union over
onsets and let $p'$ decrease to $p$. For $p=0$ the set also
has packing dimension zero. Indeed the next such endpoint
after any length $n$ is at most $(9/8+o(1))n$. This gives
upper box dimension at most $(9/8)h_2(p')$ per onset, and
packing dimension is countably stable.

These comparisons are for the **fixed** system. The actual
phase helped determine which sites were compared via the
true totient tails, and need not behave like a random phase.
The unproved step is to show that even one odd $J_t$ occurs
at unbounded scales, or to obtain a different contradiction
from the assumed rationality. The [examples for the unshifted
test](chen-normal.md) explain why an argument using only the
number of strict pairs can miss this issue.

## 7. Two common offsets on the same three copies

Keep the [three original returns](chen-frequency.md#6-three-observed-returns-on-one-fixed-pair)
at $X=2^{23}$, positions $+12540623,-12061823$, gap $478800$.
For each $3\le t\le100000$ require **all three** copies to
have even $P(t)$ and the same tail bin within each pair,
with bin index $\lfloor32\{T_{i+t}\}\rfloor$ and $\eta=0$.
The bins can differ between copies. Exactly two offsets pass
this selection before checking the rounded parities.

| Original depth | Original levels | $J_{2343}$ | $J_{75123}$ | Upper bound on $\lvert T(75123)-J_{75123}\rvert$ |
|---:|:---:|---:|---:|---:|
| 8388613 | 6, 4, 8 | −81886 | 116823 | 0.027300 |
| 8983614 | 7, 2, 9 | 47208 | 541445 | 0.016268 |
| 9978990 | 7, 5, 9 | 93156 | −163818 | 0.007336 |

Thus the first offset gives three even values and the second
gives a split. All six errors are less than $1/32$.
The [verifier](experiments/adjacent/returns/shift_rank.py)
enumerates the offsets with a segmented sieve. It floors
scaled tails at 64 binary places by backwards recursion,
using 128 extra terms. It checks that the resulting error
of less than two scaled units cannot change any tested bin.
For both offsets it independently checks the six sites by
trial division and 184-term integer sums with rigorous
remainder bounds. It also exhausts the label bijection on a
six-bit example. Run from the repository root with

~~~sh
python3 -B experiments/adjacent/returns/shift_rank.py
~~~

This checks the arithmetic of a small instance. The scale
and fixed tolerances give no asymptotic conclusion.
