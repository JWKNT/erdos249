# Two positions with a prescribed prime near the midpoint

Put $a_n=\varphi(n)/2$ for $n\ge3$,
$S=\sum_{n\ge1}\varphi(n)2^{-n}$ and
$$
 W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j},\qquad
 L=\ln X,\quad B=\ln L,\quad r=\lceil\log_2(XB)\rceil .
$$
Use $|x|_M$ for distance to $M\mathbb Z$. The normalized error is
$$
 E_K(p,n;m)=2^{-m}|W_K(p)-W_K(n)-2^{m-1}|_{2^m}.
$$
Take $X\le K\le1.05X$ and **any** prime $p\equiv3\bmod4$ with
$K+p\in[2.55X,2.65X]$. A companion must have $a_n$ even
and $K+n\in[2.4X,2.7X]$. Both positions then lie in
$[K+3,2K+2]$ and the coefficients $+1,-1$ have odd pairing.

**Theorem.** If $S$ is irrational, at unbounded integer scales
$X$ the following two assertions hold.

1. At **every** such depth, **every** such prime has a companion
   with
   $$
           E_K(p,n;m)\ll 1/B,\qquad r+1\le m\le r+\sqrt L .       \tag{1}
   $$
   At each depth a common list of $O(B)$ even companions works
   for all the primes. One can restrict $m$ to a single interval
   of $O(B)$ integers inside the displayed range, chosen for
   the depth before choosing the prime.
2. At all but $O(X B/L)$ depths the same result holds with
   $r+1\le m\le r+\lfloor B\rfloor$.

Conversely, even one pair at unbounded scales with $m\in[r+1,K]$
and $E_K(p,n;m)=o(1)$ would imply irrationality. The necessary
direction makes no distribution assumption on the digits of
$S$. It works even if deviations from a periodic digit string
occur very sparsely.

The [exact first-bit experiment](experiments/adjacent/first_bit.md)
requires zero error at $m=r+1$. This note trades exactness for a
prescribed anchor. Section 4 gives a fixed-precision consequence
with a short change of depth.

## 1. The digit at a position

Let $s_e=\sum_{u\ge1}2^{-u}a_{e+u}$. Since
$s_e\equiv 2^{e-1}S\bmod1$ and
$W_K(p)=2^K s_p-s_e$ for $e=K+p$, we have
$$
    W_K(p)/2^m \equiv 2^{e-m-1}S-s_e/2^m \pmod1
                                               \qquad(m\le K).    \tag{2}
$$
If the odd part of the denominator of $S$ is $q$, then $q s_p$
is an integer for all sufficiently large $p$. Multiplying the
original identity by $q$ shows that
$$
               q E_K(p,n;m)\ge\tfrac12-q(1.35X+1)2^{-m}
$$
because $0<s_e\le(e+2)/2$ and $q$ is odd. This proves the
converse.

Write $b_i=\lfloor2^i S\rfloor\bmod2$ and
$v_i=(b_{i+1},\ldots,b_{i+d})$ with $H=2^d$.
If $v_i=v_{i'}$ and $b_i\ne b_{i'}$, the fractional parts
of $2^{i-1}S$ and $2^{i'-1}S$ differ from being antipodal
by at most $1/(2H)$. Thus at endpoints $e=i+m$, $e'=i'+m$
equation (2) gives
$$
        E_K(e-K,e'-K;m)\le 1/(2H)+(1.35X+1)2^{-m} .              \tag{3}
$$
It remains to find such positions and keep the companion even.

## 2. Walking backward from any endpoint

Suppose $S$ is irrational. At unbounded integer scales $X$
the digits on $[2.42X,2.50X]$ have no period of length
$\le X/100$. Indeed otherwise choose the least period on each
such interval. Successive intervals eventually overlap on more
than the sum of their periods. The two periodic extensions then
coincide. For example if the periods are $u,v$, check that the
first extension has period $v$ by testing $u$ consecutive
equalities at distance $v$ on the overlap. The two extensions
now have a common period and agree on that many consecutive
places. Iterating would give an eventually periodic expansion.

Fix such a scale. For now take any $H\le B$ a power of two,
$H\ge2$. In $I=[2.42X,2.66X]\cap\mathbb Z$ list for each word
$v_i$ the possible preceding digits $b_i$. For each of its
possible digits store one occurrence index in $I$.

From a word having only one preceding digit move backward to
the word obtained by prepending that digit and dropping the
last digit. Stop at a word with both preceding digits. For
every initial $v_j$ with $2.53X\le j\le2.65X$, this takes
$h=h(v_j)<H$ steps. Indeed if the first $H$ moves were forced,
among $v_j,\ldots,v_{j-H}$ there would be a repeated word.
The cycle thus entered has only forced moves, so the digits
all the way back to the beginning of $I$ repeat with period
at most $H$. This contradicts the choice of scale.

In particular $h$ and the terminal word depend just on the
initial word. The two stored indices $i'$ for that terminal
word give a choice opposite to $b_{j-h}$ regardless of the
initial occurrence. This uses at most $2H$ pairs $(h,i')$
for **all** initial positions together.

## 3. A single list of even companions

For any starting precision $m_0\in[r+1,r+\sqrt L]$ take
$j=K+p-m_0$. It is in the range of Section 2. Use
$$
             m=m_0+h,\quad i=j-h,\quad n=i'+m_0+h-K .         \tag{4}
$$
The two endpoints satisfy (3), as $K+p=i+m$ and $K+n=i'+m$.
If we ensure that all the possible $i'+m_0+h-K$ have even
half-totient, the same list works for every prime.

In any interval of $U$ consecutive integers in $[X,2X]$ with
$1\ll U\le X$, there are $O(U/\ln U)$ odd half-totients. By the
[parity classification](seven.md#1-prime-endpoints-with-even-current-entries)
it suffices to count prime powers and twice prime powers.
Powers of primes up to $U^\sigma$ for small fixed $\sigma>0$
cost $O(U^\sigma)$ since each prime has at most three powers in
$[X/2,2X]$. For larger prime bases the
integers avoid divisibility by every odd prime up to $U^\sigma$.
The [one-class upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with interval length $U$, all odd primes up to this cutoff,
and one forbidden class at each, gives $O(U/\ln U)$ by Mertens.
Only the counts of residue classes in an interval enter the
proof of that sieve.

Take $U=\lfloor\sqrt L/2\rfloor$ and $H$ the largest power
of two at most $c B$, for a sufficiently small absolute
$c>0$. For fixed $K$ and $r+1\le m_0\le r+U$, the number of
$m_0$ spoiling at least one companion in (4) is
$O(H U/\ln U)< U/2$. Here $\ln U\sim B/2$ and we counted
only the $2H$ pairs of Section 2. Choose any remaining
$m_0$ and use $m_0\le m<m_0+H$. This proves (1).
For the second assertion fix $m_0=r+1$ and vary $K$ instead.
The same union bound costs only $O(XH/L)$ exceptional depths. The precision is at most $r+H$.

## 4. Holding the first precision fixed

For the same unbounded scales, fix **any** prime $3\bmod4$
in $[1.56X,1.59X]$. In every interval of $\lceil\sqrt L\rceil$
consecutive depths inside $[X,1.05X]$ at least
$\gg\sqrt L/B$ depths have a companion for this prime at
**exactly** $m=r+1$, with $E_K(p,n;r+1)\ll1/B$.

Indeed use the last $U$ depths of the interval as base depths
$K_0$. Fix $m_0=r+1$. At least $U/2$ base depths make all
companions even, by Section 3 applied on that shorter interval.
For each use (4) with $K_0$ and then decrease both the depth
and precision by $h$, keeping $p,n$ unchanged. This keeps
$i,i'$ unchanged in (3) and leaves the endpoint bounds valid.
At most $H$ base depths produce the same final depth. This
proves the count. Consequently at some depth in **each** such
interval $\gg X/(LB)$ primes work at $r+1$, by summing over
the primes in the fixed interval.

This last error bound is $O(X)$ in absolute units because
$2^r<2XB$. It is still much larger than the unit accuracy
needed for an exact modular midpoint.

## 5. An exact consequence with nine correcting positions

The same argument supplies an **exact** midpoint at the first
precision for any prescribed prime in every sufficiently long
block of depths, with more positions. Specifically, there is an
absolute constant $C>1$ such that, if $S$ is irrational, on the
same unbounded scales the following holds. Take any prime
$p\equiv3\bmod4$ in $[1.56X,1.59X]$. In any interval of
$V\ge L^C$ consecutive depths inside $[X,1.05X]$ at least
$\gg V/B$ of the depths admit a representation
$$
    W_K(p)-W_K(n)+\sum_{j=1}^9 y_j W_K(n_j)
                    \equiv 2^r\pmod{2^{r+1}}
$$
with $y_j=\pm1$, all positions distinct in $[K+3,2K+2]$
and all entries except $a_p$ even. In particular one depth
in the interval works for $\gg X/(LB)$ primes. The reverse
implication is the same rational obstruction applied to at
most eleven positions.

Indeed now take $H$ the smallest power of two at least $B$,
so $B\le H<2B$. The proof of Section 2 still works since
$2B<X/100$ eventually. Use the last $\lfloor V/2\rfloor$ base
depths in Section 4. At most $O(HV/\ln V)$ of them have any
odd companion on the list by the uniform interval sieve.
Take $C$ large so at most a quarter of $V$ is lost.
After shifting back by $h<H$, (3) at the final precision gives
absolute error at most
$$
       2^r/H+1.35X+1<3.36K.
$$
The signed centered error is an integer. Use the
[nine-column even correction](odd-adjustment.md#4-nine-terms-with-the-same-three-initial-positions)
to represent its negative while avoiding $p,n$. Its modulus
condition holds since $2^{r+1}<4XB$. This proves the assertion.
It leaves the two-position **exact** question open.
