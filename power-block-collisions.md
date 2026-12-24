# Power-sized collisions after a full logarithmic delay

At every sufficiently large scale $X$ there are **at least
$X^{1/20}$ disjoint pairs** with equal incoming totients, a
common first split, odd pairing at one depth and the same
earlier fractional part. We can take a block longer than
$\log_2 X$. At this length rationality would force all the
later differences to be **the same real number**. One unequal
pair of differences at unbounded scales suffices, even if
both are very large.

The tradeoff compared with [short collisions](short-marker-collisions.md)
is that the gaps vary and we do not prescribe the position of a
prime after the cut. We use the many multipliers available in
[the construction with prime predecessors](prime-fiber-levels.md).
Counting just ordered pairs would allow one center to occur in
many of the comparisons. A bound on the matching size below
handles even a highly nonuniform distribution of the late labels.

## 1. The theorem

Write $a_n=\varphi(n)/2$ for $n\ge3$, $P_2=0$, $P_n=2P_{n-1}+a_n$,
$s_v=\sum_{j\ge1}2^{-j}a_{v+j}$, $S=\sum_{n\ge1}2^{-n}\varphi(n)$.
Let
$$
  L=\ln X,\quad h=\lfloor\sqrt L/50\rfloor,\quad A=2^h,\qquad
  \lceil\log_2(8X)\rceil\le D\le\lfloor1.10\log_2 X\rfloor .
$$
For a pair $n<n'$ define
$$
  V_D(n,n')=\sum_{j=0}^{D}2^{-j-1}(a_{n+j}-a_{n'+j}),\qquad
  H_D(n,n')=s_{n+D}-s_{n'+D}.
$$
Fix $\delta\in[0,.10]$ and allow any such integer delay $D$
with $2^D\le 16X^{1+\delta}$. At every large integer $X$
one can select a common level $.15h<m\le h$ and a collection
of pairwise disjoint pairs $n<n'$ in $[2.4X,2.7X]$ with

* $\varphi(n)=\varphi(n')$ and both $n-1,n'-1$ prime,
* $d=n'-n$ a multiple of $\operatorname{lcm}(1,\ldots,\lfloor\ln h\rfloor)$,
* $m=v_2(d)$ and $v_2(P_{n-1}-P_{n'-1})=m-1$,
* $d\le XA^{-.10}$ and $|s_n-s_{n'}|\le XA^{-.10}$,
* common individual residues $P_{n-1},P_{n'-1}\bmod A$
  and a common signed residue
  $$
            P_{n+D}-P_{n'+D}\equiv r\pmod {2^{D+1+h}}.         \tag{1}
  $$

The equal totient is allowed to vary between pairs. At each
of $\gg X/L$ depths $K\in[X,1.03X]$ we may retain at least
$$
                  X^{.052-\delta/2}                            \tag{2}
$$
of the pairs with $a_{n-1-K}$ odd and $a_{n'-1-K}$ even. The
signs $+1,-1$ give first splits at levels $m,m+1$ at depths
$K,K+1$ on the same positions. Both differences double exactly.
For $D=\lceil\log_2(8X)\rceil$ use $\delta=0$, giving more
than the stated $X^{1/20}$. Even at $D=\lfloor1.10\log_2 X\rfloor$
the exponent in (2) is positive.

By the prefix recurrence
$$
          2^{D+1}V_D(n,n')=
          P_{n+D}-P_{n'+D}-2^{D+1}(P_{n-1}-P_{n'-1}).
$$
Consequently the fractions $\{-V_D(n,n')/2^b\}$ agree across
the collection **at every exponent $0\le b\le h$**.

**What rationality forces.** Take the representative
$-2^{D+h}\le r<2^{D+h}$ in (1). If $S$ is rational then at
every sufficiently large scale, simultaneously on the collection,
$$
                          H_D(n,n')=-r.                        \tag{3}
$$
In fact the odd part of the denominator eventually divides
$2^d-1$ and $s_v\equiv 2^{v-1}S\bmod1$. Thus
$s_{n-1-h}-s_{n'-1-h}$ is integral. Applying the identity
$P_{j+1}+s_{j+1}=2(P_j+s_j)$ for $D+1+h$ steps gives
$H_D(n,n')\equiv-r\bmod 2^{D+1+h}$. Since $|H_D|\le1.4X$
eventually, the congruence gives the exact value (3).

Conversely, if $S$ is irrational, **each** $H_D$ is irrational
and they are all distinct even modulo one. Indeed
$$
                H_D(n,n')\equiv
                    2^{D-1}(2^n-2^{n'})S\pmod1 .
$$
The multipliers are distinct, as seen by taking the power of
two dividing each. The challenge is to prove an actual failure
of (3) without assuming irrationality.

## 2. Many large sets with a common multiplier inside each set

We give the counts explicitly because fixing just one multiplier
at the start would lose the gain. Use Sections 1–3 of
[the prime predecessor construction](prime-fiber-levels.md#1-a-product-with-a-flexible-length)
with exactly the $h,A$ above. Its main inputs are
[Lichtman's Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
on shifted primes with small prime factors and the
[uniform progression estimate](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
for moduli below $X^{.41}$ after bounded exclusions.

Here is the data from that construction prior to fixing the
multiplier $u$.

1. There is a set $C'$ of odd integers $c\le X^{.4}$, with
   one common $\varphi(c)$, all in one unit class modulo an
   odd integer $M\le X^{.004+o(1)}$. In [equation (2)](prime-fiber-levels.md#2-keeping-many-residues-after-an-odd-congruence)
   the initial size is $N\ge X^{.259}$ and
   $$
      |C'|\ge N/(2\varphi(M)),\qquad
      \sum_{b\bmod A}|\{c\in C':c\equiv b\bmod A\}|^2
                         \ll |C'|^2 A^{-.68}.
   $$
2. A subset $C''\subset C'$ of size $\gg |C'|/L$ lies in
   $[Z,2Z)$ for $Z\le X^{.4}$. There is a fixed progression
   $u\bmod 4M$, $u\equiv2\bmod4$. For each $c\in C''$ there
   are $\gg X/(MZL)$ such $u$ with $(u,c)=1$ and
   $cu-1$ prime in $[2.45X,2.55X]$. For $n=cu$ we have
   [the exact congruences](prime-fiber-levels.md#3-a-single-multiplier-and-prime-predecessors)
   $$
                  P_{n-2}\equiv0,\qquad
                  P_{n-1}\equiv (u/2)c-1\pmod A .             \tag{4}
   $$

All possible $u$ lie in a set of size $O(X/(MZ))$. Counting
incidences before pigeonholing on $u$, at least
$\gg X/(MZL)\ge X^{.596-o(1)}$ of them each admit
$\gg |C'|/L^2\ge X^{.255-o(1)}$ choices of $c$. Indeed those
below a sufficiently small multiple of $|C''|/L$ account for
less than half the incidences and each remaining $u$ has
at most $|C''|$ incidences.

For each such $u$ work with these centers. They have equal
totient $\varphi(u)\varphi(c)$. By (4), the map from $c\bmod A$
to the label $b=P_{n-1}\bmod A$ is bijective on residue classes.
If there are $N_u$ centers and $N_{u,b}$ occurrences of each
label, then
$$
                  \sum_b N_{u,b}^2\ll L^4 N_u^2 A^{-.68}.
$$
Discard labels of multiplicity greater than $N_u A^{-.65}$,
losing $o(N_u)$ centers by this inequality.

Group the rest by the following records.

* Use bins of width $XA^{-.10}/2$ for $n$ and for the sum of
  the first $\lceil3\log_2 X\rceil$ terms of $s_n$. The omitted
  tail is $O(X^{-2})$.
* Fix $n\bmod\operatorname{lcm}(1,\ldots,\lfloor\ln h\rfloor)$
  and $b\bmod 2^{\lceil .15h\rceil}$.

There are at most $A^{.35+o(1)}$ groups by
$\ln\operatorname{lcm}(1,\ldots,\lfloor\ln h\rfloor)=O(\ln h)$.
Keep the largest group $\mathcal C_u$ for each $u$. Its size
$N'_u$ is still at least $X^{.255-o(1)}$. The largest label
multiplicity is at most $N'_u A^{-.30+o(1)}=o(N'_u)$.
Any two different labels in this group give all the initial
pair properties, since
$$
   P_{n-1}-P_{n'-1}\equiv(n-n')/2\bmod A .
$$
We have yet to make their late differences agree.

## 3. Matching with prescribed difference of late labels

Give each center a second label
$x(n)=P_{n+D}\bmod 2^{D+1+h}$ and put
$$
                 B_*=\lceil X^{.053-\delta/2}\rceil.
$$
In each group $\mathcal C_u$ consider the edges of equal
$x$ but different $b$. If in some group they have a matching
of size $B_*$, this gives (1) with $r=0$. Otherwise remove the
ends of a maximal such matching from each group. The loss is
less than $2B_*=o(N'_u)$ per group. Inside each remaining
group the label $x$ now determines $b$.

Call an $x$-class large within a group if it still has at least
$B_*$ centers. If two large classes in the same group have
different $b$, match them in $B_*$ disjoint pairs. At least
half give the same signed difference of $x$ after orienting
the pairs in increasing order.

The only remaining case is that **all large classes in a group
have the same early label** whenever there are any. Remove them.
They cost $o(N'_u)$ altogether by the maximum multiplicity
bound for $b$. In each group there are now $\gg (N'_u)^2$
increasing pairs of different $b$, all with $x$-multiplicities
below $B_*$. Summing over $u$ gives at least
$$
           X^{.596+2\cdot .255-o(1)}=X^{1.106-o(1)}
$$
pair occurrences. Some signed difference $r$ of the $x$ labels
occurs at least $X^{.106-\delta-o(1)}$ times since
$2^{D+1+h}\le X^{1+\delta+o(1)}$.

For this $r$ every center has fewer than $2B_*$ incident
occurrences per group, using the two possible partner labels
$x\pm r$. A center $n$ belongs to at most $\tau(n)=X^{o(1)}$
groups since $u\mid n$. Greedily keep an occurrence and remove
all occurrences meeting either endpoint. The resulting matching
has size at least
$$
                X^{.106-\delta-o(1)}/B_*
                         = X^{.053-\delta/2-o(1)} .
$$
The two earlier exits give the same bound. Among these disjoint
pairs fix the two oriented early labels at loss at most
$A^2=X^{o(1)}$. This fixes $m$ as well.

For each pair the [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths in $[X,1.03X]$ with $n-1-K$ prime
$3\bmod4$ and $a_{n'-1-K}$ even. The interval of translates
has length $.03X+O(1)$ and the sieve bound is uniform in
the nonzero gap. Double counting gives $\gg X/L$ depths each
retaining at least a constant times the matching size divided
by $L$. This gives (2). Both current positions lie in
$[K+3,2K+2]$ with ample margin for the next depth. The two
columns at depth $K$ reduce to $P_{n-1},P_{n'-1}$ modulo
$2^K$, and the equal incoming terms give exact doubling at
the next depth.

## 4. A finite test and what the collision count leaves open

For any integer $J\ge1$ put
$$
     H_{D,J}(n,n')=\sum_{j=1}^J 2^{-j}(a_{n+D+j}-a_{n'+D+j}).
$$
A failure of
$$
   |H_{D,J}(n,n')+r|\le
                 2^{-J-1}(n'+D+J+2)                            \tag{5}
$$
at unbounded scales proves irrationality. This is just the
geometric bound for the remainder in (3), using that both
tails are nonnegative. The same conclusion follows if the
closed intervals given by two such remainders are disjoint.
A useful target is a spread detectable with $J=o(\log X)$.
In particular, the target needs no lower bound on the distance
of a large real number from the nearest integer.

There is an equivalent version allowing $J$ as large as
$4X$. For irrational $S$, at unbounded scales $X$ and **every**
choice of the displayed collection, every pair violates (5)
at $J=4X$. To see this, put
$$
        b_X=\lfloor 2.4X\rfloor +D-1,\qquad
        Q_X=2^{\lceil .4X\rceil}.
$$
Here use a fixed choice of delays, for example
$D=\lceil\log_2(8X)\rceil$. More generally the proof only
requires $|D(X+1)-D(X)|=o(X)$. There are unbounded scales with
$$
                \min_{1\le v\le Q_X}\|v2^{b_X}S\|\ge2^{-X}.
$$
Otherwise there would be approximations $z/(2^{b_X}v)$ to $S$
with errors $<2^{-X-b_X}/v$ at all large scales. Distinct
successive fractions would differ by at least
$2^{-\max(b_X,b_{X+1})}/(v v')$, with $v'$ the next multiplier.
Both errors divided by this lower bound are
$O(2^{-.6X+o(X)})$, so the fractions eventually coincide,
forcing rationality. At a good scale take
$v=2^{n'-\lfloor2.4X\rfloor}-2^{n-\lfloor2.4X\rfloor}\le Q_X$.
Then $H_D$ is at least $2^{-X}$ from every integer, more than
twice the error in (5) at $J=4X$.

The construction of the pairs uses just finite sums, including
a short truncation to restrict the initial real differences.
It proves exact collisions in the earlier comparison and leaves
open whether the later differences ever separate at unbounded
scales. The [opposite tradeoff](short-marker-collisions.md)
gives a known sign and size for the later separation but has
a shorter delay that still leaves many possible integers.
