# Two incompatible rows and lacunary binary expansions

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$,
$W_i=2a_i+a_{i+1}$ and $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
At an integer scale $X$ use $M=2^m$, $X<M\le X^2$. Write
$$
   p_i=P_{i-1}\bmod M\in[0,M),\quad
   \alpha_i=\frac{P_{i-1}+T_i}{M}=2^{i-2-m}(S-3/4).
$$
On a signed vector write $P,T,W,A,\alpha$ for the sums of
$P_{i-1},T_i,W_i,a_i,\alpha_i$ respectively. Use only balanced
ternary rows $y$ with
$$
  W(y)=0,\qquad A(y)=1,\qquad M\mid P(y).
$$
The [one-bit lift](strict-bit.md) asks whether the equations
$$
           \sum_i y_i z_i=\frac{\sum_i y_i p_i}{M}\pmod2          \tag{1}
$$
are consistent. We say the test **fails to lift** along a sequence
if $X\to\infty$, $M/X\to\infty$ and for a fixed support bound
the equations are inconsistent. A particularly simple certificate
consists of two rows with the same support and opposite right sides.

## 1. What the interval changes

Write $a=\lceil 2.4X\rceil$, $b=\lfloor 2.7X\rfloor$ and $I=[a,b]$.
All intervals of sites here are intersected with the integers.

* On the expanded interval
  $$
                  [m+\lceil\log_2(M/X)\rceil,b]                 \tag{2}
  $$
  the test fails to lift along some sequence if and only if $S$
  is irrational. In the irrational case **two rows with the same
  support** suffice, each of at most an absolute constant number
  of signs. No punctured systems or tests for isolated sites are
  needed. This expansion can prevent a common legal depth.
* On $I$, unless there is such a two-row certificate along a
  sequence, there is an odd integer $q\ge1$ such that
  $$
       q(S-3/4)=B+\sum_j r_j 2^{-n_j},\qquad
       n_{j+1}\ge\tfrac98 n_j+\tfrac14\log_2 n_j-O(1).         \tag{3}
  $$
  Here $B$ is an integer, the $n_j$ are strictly increasing
  positive integers, and the $r_j$ are bounded nonzero odd
  integers of either sign. A finite or empty sum is allowed.
  One absolute support bound suffices for this implication.
* Conversely, if (3) holds with a sufficiently large positive
  absolute constant in place of $-O(1)$ eventually, then for
  **every** fixed support bound, the full system on $I$ lifts
  along every such sequence for all large scales. In fact the lift
  may be chosen by changing at most one of the true next bits.
  Section 6 gives the exact threshold for every odd $q$, including
  a correction for common factors with the partial numerators.

Every failure on $I$ gives an actual row with
$P\equiv M\pmod{2M}$. Its three levels are $m+1,1,m+3$.
The [translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ legal depths with odd current pairing. The
normalized endpoint errors coincide and are $O(X/M)=o(1)$.
We have not proved that any of the failures occur unconditionally.

## 2. Two disjoint antipodal sums suffice

Suppose in either interval we have two disjoint balanced ternary
vectors $u,v$ of bounded support with
$$
       \|\alpha(u)-1/2\|_{\mathbb R/\mathbb Z},\quad
       \|\alpha(v)-1/2\|_{\mathbb R/\mathbb Z}\ \le C X/M          \tag{4}
$$
for some fixed $C$. Then for large $X$ there is a two-row
certificate of bounded support. The bound depends only on $C$
and the original support bound. In particular $C=1$ and a pair
of sites in each vector give an absolute bound.

Indeed $|T_i|\le2X$ at all sites used. Thus
$P(u)\equiv M/2+t_u\pmod M$ for some integer $t_u=O(X)$,
and likewise for $v$. Use
[the disjoint integer corrections](sparse-precision.md#3-many-copies-of-one-correction)
twice, at precision $m$, accuracy parameter one, and with
$D=0$ at any one of their allowed depths. All prescribed
coordinates are $O(X)$ and the size parameter there is bounded
because $M\le X^2$. Adding the first correction to $u$ changes
the prefix by $-t_u\bmod M$ and sets the sums of $a_i,a_{i+1}$
to $1,-2$. For $v$ make the corresponding change with final
sums $0,0$. The current coordinate of each correction may be
set to zero. Exclude the two original supports and previous
corrections, so the resulting $u',v'$ are disjoint. Corrections
lie in $I$ in either version of the test.

As in [the two-row criterion](short-certificates.md#1-two-rows-are-enough-at-the-common-level), $u'+v'$ and $u'-v'$ are both permitted rows. They have
identical support, and their right sides in (1) differ by
$2\sum_i v'_i p_i/M$, an odd integer since $P(v')\equiv M/2\bmod M$.
Exactly one combined row has $P\equiv M\pmod{2M}$.

## 3. The expanded observation interval

For rational $S$ write $S-3/4=B/(q2^\lambda)$ with $q$ odd
and $\lambda\ge0$. Eventually every $i$ in (2) satisfies
$i\ge m+\lambda+3$, by $M/X\to\infty$. Thus
$$
        q(P_{i-1}+T_i)=B2^{i-2-\lambda}\in 2M\mathbb Z .
$$
Each row with a fixed support bound and $M\mid P(y)$ then has
$M\mid qT(y)$ and $|qT(y)|=O_q(X)<M$, with constants also depending
on the support bound. Hence $T(y)=0$ and $2M\mid P(y)$. The actual
next bits solve (1).

For the converse let $b_n$ denote the binary digits of the fractional
part of $S-3/4$, numbered from one and terminating in zeros for dyadic
rationals. At $i=m+1+n$ the fractional part of $\alpha_i$ begins
with digit $b_n$. A conflict at word length $r$ means two distinct
indices $n,n'$ with different digits but identical following
$r$ digits. The corresponding pair of sites satisfies
$$
   \|\alpha_i-\alpha_{i'}-1/2\|_{\mathbb R/\mathbb Z}\le 2^{-r-1}.
                                                                  \tag{5}
$$
If $S$ is irrational, there are conflicts arbitrarily far out for
every fixed $r\ge1$. Otherwise each length-$r$ word in a suffix
determines its preceding digit. Reading backwards gives a deterministic
map on at most $2^r$ states, completed arbitrarily on unused words.
After $2^r$ backward steps one is on a cycle. Applying this from
arbitrarily far out shows all digits of the suffix repeat with period
$\operatorname{lcm}(1,\ldots,2^r)$, impossible.

Take $r\to\infty$ and at each $r$ choose two disjoint conflicts
beyond digit $r$. Choose an integer $X$ as large as necessary and
$m=\lfloor\log_2 X\rfloor+r$. Then $M\le X^2$,
$2^{r-1}<M/X\le 2^r$ and all four sites lie in (2). Apply (5)
and Section 2. This gives the promised equivalence.

## 4. One exceptional zone per proportional interval

Suppose there is no sequence of two-row certificates on $I$ with the
absolute support bound from Section 2 for two pairs and $C=1$.
By diagonal selection there is a fixed $H>1$ such that for all
sufficiently large $X$ and all powers $HX\le M\le X^2$, no such
certificate exists. Otherwise one can take $H\to\infty$ and choose
successes with successively larger $X$.

Take $m=\lceil\log_2(HX)\rceil$, $r=\lceil\log_2 H\rceil$,
$N=2^r$ and $d=\operatorname{lcm}(1,\ldots,N)$. Consider digits
$n\in[a-1-m,b-1-m]$. Two disjoint conflicts at length $r$ would
satisfy (4) by (5), since $M/X<2H$. Among these digits the
conflict graph is a disjoint union of complete bipartite graphs,
one for each following word, with sides determined by $b_n$.
Having no two disjoint edges means that deleting at most one index
$z$ removes all edges. The following word now determines the digit
everywhere except possibly at $z$.

On any consecutive segment $[A,B']$ of these indices avoiding $z$,
the deterministic backward map from Section 3 gives
$b_n=b_{n+d}$ for $A\le n\le B'-N-d$. Indeed the state at $n+d$
has already had at least $N$ backward steps. Therefore in
$$
           [a-1-m,\ b-1-m-N-d]                                 \tag{6}
$$
the set of nonzero $b_{n+d}-b_n$ has diameter at most $N+d$.
If nonempty it lies in $[z-N-d,z]$.

Put $q=2^d-1$. Up to an integer, $q(S-3/4)$ equals
$\sum_{n\ge1}(b_{n+d}-b_n)2^{-n}$. For each large nonzero digit
position $n$ of this signed sum take $X=\lfloor n/2.4\rfloor$ in
(6). Then every subsequent nonzero position up to
$(9/8)n-O(\log n)$ lies within $N+d$ of $n$. Starting at the first
sufficiently large such position, group the next $N+d$ positions
with it and continue greedily. Each group with last nonzero index
$n_j$ contributes $r_j2^{-n_j}$ with $r_j$ odd and
$|r_j|<2^{N+d+1}$. Any initial finite signed digits can be retained
individually. This gives (3) with the preliminary bound
$n_{j+1}\ge(9/8)n_j-O(\log n_j)$.

## 5. A logarithmic correction to the gap

For an integer $n$ define
$$
 \Gamma(n)=\max_{X:\ \lceil2.4X\rceil<n+2+\lfloor2\log_2 X\rfloor}
       \big(\lfloor2.7X\rfloor-\lceil2.4X\rceil\big).
$$
The maximum is over positive integers $X$. For large $n$,
$$
 \Gamma(n)=n/8+\tfrac14\log_2 n+O(1).                            \tag{7}
$$
Indeed at the last eligible $X$ the positive slack
$n+2+\lfloor2\log_2 X\rfloor-\lceil2.4X\rceil$ is at most three,
by considering $X+1$. Hence this $X$ equals
$(n+2\log_2 n)/2.4+O(1)$. The width is $.3X+O(1)$.
In particular every maximizing $X$ is within six of the last
eligible integer since $.3\cdot7>2$ and the width lies between
$.3X-2$ and $.3X$. At a maximizer the slack is between one and
$21$.

Suppose the preliminary expansion of Section 4 is infinite.
More generally consider any expansion there with an odd $q$
and $n_{j+1}-n_j\gg n_j$. Let $p$ be the order of two modulo
$q$, taking $p=1$ for $q=1$. Choose $X$ attaining $\Gamma(n_j)$
and put $m=\lfloor 2\log_2 X\rfloor$,
$$
            u_l=m+2+n_l,\qquad
 q\alpha_i=B2^{i-2-m}+\sum_l r_l 2^{i-u_l}.                     \tag{8}
$$
For $l=j,j+1$ consider the two sites $u_l-1,u_l-1+p$.
The differences of $\alpha$ on these pairs are half-integers
up to $O(2^{-cX})$ errors for some fixed $c>0$. In fact the
terms before $l$ in (8) contribute integers to the difference
after division by $q$, since $q\mid 2^p-1$. The term at $l$
contributes $r_l(2^p-1)/(2q)$ with odd numerator after cancellation.
Later terms are exponentially small by the proportional gaps.

Write $\Delta_j=n_{j+1}-n_j$. Since $1\le u_j-a\le21$, all four
sites are in $I$ and distinct for large $j$ whenever
$\Delta_j\le\Gamma(n_j)-21-p$. Then (4) holds with $C=1$ and
$M/X\to\infty$. Thus under the hypothesis of Section 4,
$\Delta_j\ge\Gamma(n_j)-O_q(1)$ eventually. This proves (3).

## 6. Exact threshold for every odd denominator

Consider any infinite expansion as in (3) with bounded odd $r_j$,
odd $q$, and gaps $\Delta_j\gg n_j$. Define
$$
 C_j=B2^{n_j}+\sum_{l\le j} r_l2^{n_j-n_l},\qquad
 g_j=\gcd(q,C_j),\qquad d_j=\frac{g_j}{\gcd(g_j,r_{j+1})},
 \qquad k_j=\lfloor\log_2 d_j\rfloor.
$$
The partial numerator $C_j$ is odd. The full system on $I$ lifts
eventually along **every** sequence with $M/X\to\infty$, $M\le X^2$
for every fixed support bound if and only if eventually
$$
                  \Delta_j>\Gamma(n_j)-k_j .                    \tag{9}
$$
When (9) fails infinitely often, two equal-support rows suffice
at unbounded scales, of size $O(1+\log q)$ with an absolute
implied constant. For $q=1$ or $g_j\mid r_{j+1}$ the correction
$k_j$ is zero.

The reason for the correction is that the smallest possible
nonzero integer multiplier of the next digit group that clears
the common divisor $g_j$ is $d_j$. Fitting this integer into
the interval costs $k_j$ extra binary places.

### Sufficiency

Assume (9). Use $u_l=m+2+n_l$ as in (8). For each $X$ let $j$
be the first index with $u_j>a$ and put $F=u_j-a\ge1$,
$G=u_{j+1}-b$. The current $X$ is eligible in the maximum for
$\Gamma(n_j)$ since $m\le\lfloor2\log_2 X\rfloor$. Thus
$$
                 G=F+\Delta_j-(b-a)>F-k_j.
$$
Choose lifted values
$$
                h_i=P_{i-1}-M\,1_{\{i=u_l\text{ for some }l\}}
                     \pmod{2M}.
$$
There is at most one changed bit if
$\Delta_l>\Gamma(n_l)+3$ eventually. Indeed if $u_l\in(a,b]$,
then $X$ is eligible in $\Gamma(n_l)$, so the next site is
beyond $b$. If $u_l=a$, use $X-1$ instead. Its left endpoint
drops by at least two, the maximum $m$ drops by at most one,
and its width is at least $b-a-3$.

Take any rows $y$ of bounded support with $M\mid P(y)$. From (8),
$$
 \frac{qh(y)}{M}\equiv
     r_j\sum_{i<u_j} y_i 2^{i-u_j}
     +r_{j+1}\sum_{i<u_{j+1}} y_i2^{i-u_{j+1}}+o(1)\pmod{2}.   \tag{10}
$$
Terms of positive exponent are even. At zero exponent the
odd $r_l$ is canceled modulo two by the bit change. Terms after
$j+1$ are exponentially small by proportional gaps, since
$n_j\gg X$ and $G$ is bounded below. Also $qT(y)/M=o(1)$.

Suppose this integer on the left is odd along a subsequence.
Pass further to fix $r_j,r_{j+1},g_j,d_j$ and have either
$F\to\infty$ or $F$ fixed. Each bounded sum of distinct signed
negative powers of two has a subsequential limit of the same
form, allowing terms to disappear at infinity. Each such limit
is dyadic of absolute value strictly less than one. An odd
multiple can be integral only if the limit is zero.

If $F\to\infty$, then $G\to\infty$ and the second sum tends
to zero. The preceding observation applied to the first sum
contradicts oddness. Now suppose $F$ is fixed. Pass to a limit
$t$ of
$$
              t_X=\sum_i y_i 2^{F+i-u_{j+1}} .
$$
The exponents are at most $F-G\le k_j-1$, so $t$ is dyadic
with $|t|<2^{k_j}$. This time use the exact partial numerator
before reducing modulo two. Equation (8) gives
$$
  2^F qP(y)/M-C_j\sum_i y_i 2^{i-a}
                       =r_{j+1}t_X+o(1).
$$
The left side belongs to $g_j\mathbb Z$. Thus $r_{j+1}t$ lies
in $g_j\mathbb Z$, so $t$ is an integer by oddness and then
$d_j\mid t$. Since $2^{k_j}\le d_j$, it follows that $t=0$.
No nonempty sum of distinct signed binary powers is zero,
so all the surviving terms were absent. In particular the
second sum in (10) tends to zero even with its upper cutoff.
The same argument for the first sum as in the preceding case
now contradicts oddness. Since $q$ is odd, $2M\mid h(y)$.
This proves consistency.

### Necessity

Suppose $\Delta_j\le\Gamma(n_j)-k_j$ infinitely often. Take $X$
attaining the maximum in Section 5 and $m=\lfloor2\log_2 X\rfloor$.
Then $1\le F\le21$ and $G\le F-k_j$. We construct two disjoint
balanced signed vectors satisfying (4). We will use sites near
the midpoint between $u_j$ and $u_{j+1}$ for balancing terms.
They lie well inside $I$ since $u_j=a+O(1)$,
$u_{j+1}\le b+O(1)$ and $\Delta_j\gg X$.

At those middle sites, and at all sites used below, we have
$$
   q\alpha_i=C_j2^{i-u_j}+r_{j+1}2^{i-u_{j+1}}+O(2^{-cX})
$$
for some fixed $c>0$, by the next gap. In the middle the second
term is also exponentially small. Thus we may correct any
phase in $1/2+(g_j/q)\mathbb Z$ up to exponentially small error
to a half-integer while making our vector balanced. First
balance with unused middle sites, which preserves this coset.
Then each fresh adjacent difference $[i+1]-[i]$ in the middle
adds $C_j2^{i-u_j}/q$ up to exponentially small error. These
generate all multiples of $g_j/q$ modulo one. More precisely
choose a multiplier of $C_j/q$ in $[0,q/g_j)$ giving the
desired correction, and realize its binary digits using distinct
disjoint pairs with $i-u_j$ in the required residue classes
modulo the order of two modulo $q$. This costs $O(1+\log q)$
sites. All needed residue classes occur arbitrarily often in
the middle as $X$ grows.

For the first vector use $[u_j-1]$. Its phase $C_j/(2q)$
up to exponentially small error lies in the desired coset,
since $C_j/g_j$ and $q/g_j$ are odd.

For the second vector use the one-bits of $d_j$ in positions
$u_{j+1}-F+l$ for bits $l=0,\ldots,k_j$. These are in $I$
since $G\le F-k_j$, and are separated from the first vector.
Choose $w$ satisfying
$$
             C_jw+r_{j+1}d_j\equiv 2^{F-1}\pmod{2^F},
                       \qquad |w|<2^{F-1}.
$$
There is a unique residue since $C_j$ is odd. It cannot be
$2^{F-1}$ because $r_{j+1}d_j$ is odd. Represent $w$ by the
binary digits of $|w|$ with its sign, using the positions
$a,\ldots,u_j-2$ starting at the low bit. This avoids $u_j-1$.
After multiplying the phase by $q$, the resulting value is
$$
          \frac{C_jw+r_{j+1}d_j}{2^F}
                     + g_j \cdot\text{integer}+O(2^{-c'X}).
$$
The contributions at the left sites from the next digit
group are exponentially small. The numerator in this display
is divisible by $g_j$ and congruent to $2^{F-1}$ modulo $2^F$.
Thus the fraction differs from $q/2$ by a multiple of $g_j$.
The same phase correction applies to the second vector on
fresh middle sites. This proves (4) with $C=1$ for both.

Finally use Section 2. All input coordinates for corrections
are $O((1+\log q)X)$, so split them into $O(1+\log q)$ pieces
of size $O(X)$ if necessary, taking fresh supports throughout.
The support bound follows. This proves the exact threshold for
the specified expansion. It leaves open whether the totient
series admits any such sparse expansion.

The [finite boundary check](experiments/adjacent/returns/gap_check.py)
tests the scale slack for $100\le n\le100000$ and the multiplier
and phase arithmetic for every odd $q\le63$, $1\le F\le21$,
odd $C_j$ in $[1,2q)$ and odd $|r_{j+1}|\le15$.
