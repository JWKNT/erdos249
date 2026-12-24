# Common slopes give longer repetitions in the binary expansion

We strengthen [the long repetitions around most digits](close-copies.md#5-long-exact-repetitions-around-most-digits).
A collinear bin gives a periodic word. Several bins on comparable
index intervals have to use the **same rational slope**. This
restricts all their gaps to multiples of one period. A local
estimate for each gap then forces the period to be small
compared with the interval.

## 1. A bound in terms of disjoint triples

Write
$$
 \begin{aligned}
 S&=\sum_{i\ge1}2^{-i}\varphi(i),& a_i&=\varphi(i)/2,\\
 s_i&=\sum_{v\ge1}2^{-v}a_{i+v},&
 P_i&=\sum_{v=3}^i2^{i-v}a_v,\qquad A_k(i)=P_i\bmod2^k.
 \end{aligned}
$$
Use large integer $X$ and set
$$
 \begin{gathered}
 J=[2.4X,2.7X]\cap\mathbb Z,\qquad L=\ln X,\qquad B=\ln L,\qquad
 k=\lfloor2B\rfloor,\qquad E=2^k/B,\\
 h=\lfloor c_0\sqrt L\rfloor,\qquad T=\lfloor e^{h/4}\rfloor,
 \qquad N=\lceil X/E\rceil ,
 \end{gathered}
$$
where $c_0>0$ is the small absolute constant of the
[affine estimate](affine-pairs.md). Use the parameter
$G=k\lceil B^{18}\exp(\kappa\sqrt B)\rceil=L^{o(1)}$ of
[the gap estimate](jump-predictions.md#3-how-many-entries-are-needed),
with $\kappa$ as there.

Retain indices $i\in J$ with $A_k(i)=0$ and group them by
$\lfloor s_i/E\rfloor$. Let $\nu$ be the maximum number of
vertex-disjoint triples, each from a single bin, for which the
three points $(2^i,P_i)$ are not collinear. The bins used by
different triples may coincide.

**Theorem.** There is an absolute $c_1>0$ such that with
$$
              t=\lfloor c_1 L^{1/4}\rfloor,\qquad
              w=\lfloor e^{t/16}\rfloor
$$
the following holds for all but
$$
                    O\big(G(N+\nu)+X/L^5\big)                 \tag{1}
$$
digit positions $z\in J$. For some integer $p\ge T$ the word
on $[z-wp+1,z+wp]\subseteq J$ consists of $2w$ exact copies
of one word of length $p$. Digits are numbered after the
binary point, starting at one, with the terminating expansion
used for a dyadic rational.

In particular if $\nu=O(N)$ the exceptional count is at most
$X L^{-2\ln2+o(1)}$. The same conclusion holds under the
hypothesis of [close copies](close-copies.md), which allows
$T$ different full-order gaps. Indeed each noncollinear triple
contains a full-order pair by the
[triangle theorem](three-close.md#1-the-triangle-theorem).
Here and below, full order for $i<j$ means that the reduced
denominator $Q$ of
$$
                  U(i,j)=\frac{P_j-2^{j-i}P_i}{2^{j-i}-1}
$$
is greater than one and $\operatorname{ord}_Q(2)=j-i$.
Each prescribed gap has $O(Xe^{-h/2})$ pairs of tail
difference below $E$ by the
[single-gap estimate](forward-windows.md#2-proof-by-separating-the-possible-gaps),
since $E<Xe^{-100h}$. Thus $T$ such gaps give
$\nu\ll TXe^{-h/2}=o(N)$.

Conversely, failure of the word property at a fixed positive
fraction of positions gives $\nu\gg X/G$ and at least
$\gg e^{h/2}/G$ distinct full-order gaps. Each of these
disjoint triples gives a genuine midpoint with two unit
coefficients, as detailed in Section 5. We have no proof of
such a failure for the actual digits of $S$.

## 2. A single gap on shorter intervals

We need the following uniform form of the
[affine estimate, Sections 1–2](affine-pairs.md#1-truncation-on-a-line).
For $T/2\le Y\le X$, an interval of length at most $3Y$, and
**any** positive integer $g$, the count of $x$ in the interval
with $x,x+g\in J$ and $|s_{x+g}-s_x|<E$ is
$$
                             O(Y e^{-t/2}).                    \tag{2}
$$
The scale $X$ still governs the arguments of the totients.
Only the available length in the sampling argument shrinks.

Here are the details. Take $m=180t$ and $Z=e^{128t}$.
Partition $[X,5X]$ into intervals of width $Xe^{-110t}$,
allowing a shorter final interval. Classify both $x,x+g$
by these intervals, using the same grid. Each class is an
interval of integers before imposing the tail-difference test. Discard classes of size less than $Y^{9/10}$.
There are $O(e^{220t})$ classes, so the loss is
$o(Y e^{-t/2})$ since $\ln Y\ge h/4-O(1)$.

Fix a remaining class of size $n$ and write $R,R'$ for the
lower grid coordinates of the two arguments, $R'\ge R\ge X$.
Put
$$
 f(u)=\prod_{\substack{\ell\le Z\\ \ell\mid u}}(1-1/\ell),
 \qquad
 F(x)=\sum_{j=1}^m 2^{-j}
      \left(\frac{R'}X f(x+g+j)-\frac R X f(x+j)\right)
$$
with $\ell$ prime. The difference between $F(x)$ and
$2(s_{x+g}-s_x)/X$ is
$$
 O(2^{-m}+e^{-110t}+m/X+L/Z)<e^{-105t}
$$
eventually. This uses the geometric tail, the box widths,
and $O(L)$ prime divisors per argument. In particular the
pairs of interest satisfy $|F(x)|\le3e^{-100t}$.

In the model sample independent uniform residues at each
prime through $Z$. Record full residues through $2m$, then
which of the distinct residues hitting an argument occurs,
or a blank. For $\ell>2m$ the number $s_\ell$ of hitting
residues is between $m$ and $2m$. The
[one-sided comparison](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records),
with the varying local counts as in
[the affine version](affine-pairs.md#2-independent-residues-and-isolated-shifts),
bounds the probability of the event in the class by a constant
times its model probability plus $O(e^{-t})$. To verify
the parameters, choose $c_1$ sufficiently small depending
only on $c_0$ and the absolute comparison constant $a>0$.
Since $\ln n\ge(9/10)\ln Y\gg\sqrt L$, we can ensure
$$
      2m\ln Z\le a\ln n,\qquad \frac{\ln n}{8\ln Z}\ge t,
      \qquad \prod_{\ell\le2m}\ell\le n^{1/100}.
$$
In the large-product bound of that comparison one uses
$(2m)^{\omega(d)}$ for the number of hitting classes modulo a
squarefree product $d$ of the larger primes. In the remaining
records the Selberg bound uses the actual local proportions
$s_\ell/\ell$, with mean logarithm $O(m\ln Z)$. There are
$O(n^{0.51})$ assignments for the small residues and the hit
products at most $n^{1/4}$, since a product $d$ has at most $d$
assignments. Thus the error $O(n^{6/100})$ per assignment in
the count still costs $O(n^{-1/3})$ in proportion. The sizes
of the shifts and the starting point of the class do not enter
these progression counts.

For completeness, merge identical arguments in $F$. The $t$
positions $x+g+j$, $t\le j<2t$, have coefficients at least
$2^{-j}/2>e^{-4t}$, since if $g+j\le m$ the combined coefficient
is $2^{-j}(R'-2^{-g}R)/X$. Use primes $e^{8t}<\ell\le e^{16t}$
excluding divisors of any nonzero difference of two shifts.
At most $O(m^2 L)$ primes are excluded, so the remaining
reciprocal sum is $\ln2+o(1)$ by the prime reciprocal estimate.
Every chosen position is isolated at these primes. The probability
of no hit on any of them is at most $e^{-t/2}$.

Otherwise erase one hit on a chosen position, replacing it
by a blank. For a fixed residual record and chosen position,
reinserting a prime $\ell$ changes $F$ by $-b f/\ell$ where
$b$ is the coefficient and $f\gg1/\ln Z$ is the product before
reinsertion, by [the prime product bound](carry-density.md#2-an-exponential-sum-over-primes).
Distinct choices give results separated by
$\gg e^{-36t}/t>6e^{-100t}$. At most one works and its probability
relative to that residual record is
$1/(\ell-s_\ell)\le2e^{-8t}$. Summing over residual records
and $t$ positions costs $O(te^{-8t})$. This proves (2) after
comparison and summation over the classes.

## 3. Grouping the bins by location and span

Remove all vertices of a maximal family of disjoint noncollinear
triples, at most $3\nu$ vertices. All surviving triples in each
bin are now collinear. Remove also indices below $\min J+k+1$
and both endpoints of any within-bin pair of gap at most
$T e^t$. The latter deletion costs
$$
                  O(T e^t X e^{-h/2})=o(N)
$$
by the original single-gap estimate. There are $O(N)$ bins
since $s_i\le(i+2)/2$. Drop bins of size below eleven.
In all, $O(N+\nu)$ indices with $A_k=0$ have been lost.

For each remaining bin let $i,j$ be its first and last indices
and $g=j-i$. Its points lie on one line
$$
                         P_v+U=\gamma 2^v,                     \tag{3}
$$
with $U=U(i,j)$. Write $Q$ for its reduced odd denominator
and $r=\operatorname{ord}_Q(2)$, setting $r=1$ when $Q=1$.
Subtract (3) at two indices of the bin after scaling the
earlier equation by the relevant power of two. This shows
that every pair has this $U$, and every gap is a multiple
of $r$. There are at least ten successive gaps, so
$r\le g/10$. The denominator of $\gamma$ divides $2^i Q$
and has odd part exactly $Q$. Since
$P_v+s_v=2^v(S/2-3/8)$, we have
$$
         s_v-U=2^v(S/2-3/8-\gamma),\qquad
         |s_j-U|=\frac{2^g|s_i-s_j|}{2^g-1}<2E .              \tag{4}
$$

Use the dyadic $Y$ with $Y\le g<2Y$. Then $Y\ge Te^t$
by the ten-gap condition. Group these bins by $Y$ and by the
cell of length $Y/8$ containing their **first** index, using
a fixed partition at each scale. In a group the last indices
are all at least $7Y/8$ beyond the largest first index, and
every $Q$ is at most $2^{Y/5}$ since $Q\mid 2^r-1$.

**All bins in one group have the same slope $\gamma$.**
Indeed for two bins with first indices $i,i'$ the difference
of unequal slopes would have magnitude at least
$2^{-\max(i,i')-2Y/5}$ by the common denominator bound.
By (4) it is at most $4E\,2^{-\max(i,i')-7Y/8}$, smaller for
large $X$. Consequently the odd denominators $Q$ and periods
$r$ agree as well. The intercepts $-U$ can vary.

## 4. When the common period is large

All indices in a group are in an interval of length at most
$3Y$. If $r>Y e^{-t/4}$, there are at most $2Y/r<2e^{t/4}$
possible within-bin gaps across the whole group. Every member
of a bin in this group participates in a pair at one of those
gaps. The estimate (2) bounds the number of these members by
$$
                         O(Y e^{-t/4}).
$$
The list of gaps may depend on the bins since (2) holds
uniformly for each individual gap. At each scale there are
$O(X/Y)$ groups, and there are $O(L)$ scales. Discard all
these large-period groups at total cost $O(XL e^{-t/4})=o(N)$.

Consider any remaining group. Let $a$ be the least first
index and $d$ the greatest last index in it. We have
$$
                r\le Y e^{-t/4},\qquad d-a\ge Y .
$$
One periodic digit word works across the entire group.
In fact set
$$
 u=a-k-1,\qquad V=2^u S,\qquad
 W=2^{a-k}(\gamma+3/8).
$$
Use (3) in the bin starting at $a$. Its first and last labels
agree modulo $2^k$, and for its last index $j$ we have
$P_a+U=(P_j-P_a)/(2^{j-a}-1)$. Thus
$(P_a+U)/2^k$ has odd denominator $Q$ in lowest terms.
Adding the integer $3\cdot2^{a-k-3}$ gives $W$, with that
same denominator. Now use (4) in the bin ending at $d$.
The common slope gives
$$
           |V-W|<2E\,2^{a-k-d}
                         =\frac2B\,2^{-(d-a)} .               \tag{5}
$$
For $m=d-a-r$ we have $2^m|V-W|<1/(2^r-1)$.
If $W$ is nonintegral, $2^m W$ has distance at least
$1/(2^r-1)$ from every integer since $Q\mid 2^r-1$.
Thus $\lfloor2^m V\rfloor=\lfloor2^m W\rfloor$ and the
first $m$ fractional bits agree. Those of $W$ repeat with
period dividing $r$. If $W$ is integral the first $m$ fractional
bits of $V$ are constant, either zeros or ones. This proves
that the digits of $S$ in
$$
                        [a-k,d-k-1-r]                         \tag{6}
$$
have period $r$ in every case. Both endpoints are in $J$.

## 5. Covering digit positions and extracting pairs

Replace the period in (6) by its multiple
$p=r\lceil T/r\rceil$. Then $T\le p\le T+r\le2Y e^{-t/4}$.
For each remaining group ignore the first and last
$\lceil Y e^{-t/8}\rceil$ integer positions of $[a,d]$.
As in Section 4 this costs $O(XL e^{-t/8})=o(N)$ in total,
counting even positions that are not in any of the bins.
Consequently all but $O(N+\nu)$ of the original indices $v$
with $A_k(v)=0$ lie in remaining groups and outside those
end margins of their own group.

For any such $v$ and any $1\le j\le G$, put $z=v-k-1+j$.
The interval $[z-wp+1,z+wp]$ is contained in (6), since
$$
             (w+1)p+G\le Y e^{-t/8}
$$
eventually. Indeed $w\le e^{t/16}$ and $Y\ge T e^t$.
Such an interval consists of the claimed $2w$ exact copies.

For positions $z\in J$ omit $O(G+k)$ boundary positions
so $z+k+1$ and $z+k+1-j$ belong to $J$ for $1\le j\le G$.
The [gap estimate](jump-predictions.md#3-how-many-entries-are-needed)
gives $A_k(z+k+1-j)=0$ for some such $j$ except at $O(X/L^5)$
positions. Each excluded zero-label index can cost at most
$G$ digit positions. This proves (1).

Finally each noncollinear triple in a bin supplies a split
by the [determinant extraction](three-close.md#exact-extraction-on-a-noncollinear-triple).
Its first differing bit $m_0$ on the chosen pair $i,j$ satisfies
$$
        k<m_0<X,\qquad
        A_{m_0}(i)-A_{m_0}(j)\equiv 2^{m_0-1}\pmod{2^{m_0}},
        \qquad |s_i-s_j|/2^{m_0}<1/(2B).
$$
The pairs from disjoint triples are disjoint. Each has odd
current pairing at $\gg X/L$ legal depths by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
By averaging, at one common depth $K\in[X,1.05X]$ at least
$\gg\nu/L$ of them have odd current pairing simultaneously.
They give exact midpoints for the original columns, since
$i-K,j-K\in[K+3,2K+2]$ and the labels are read at
$m_0<K$. Thus a positive exceptional fraction in the digit
test at unbounded scales would imply irrationality.
