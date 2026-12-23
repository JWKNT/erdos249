# How close can the tails be at an exact two-position midpoint?

Write
$$
 a_n=\varphi(n)/2,\qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 A_m(i)=\sum_{v=0}^{m-1}2^v a_{i-v}\pmod{2^m}.
$$
At a scale $X$ put $J=[2.4X,2.7X]\cap\mathbb Z$,
$D=\lceil\log_2 X\rceil$, $B=\ln\ln X$ and
$$
             k=\lfloor 2B-20\sqrt{2B\ln B}\rfloor-1.
$$
For an endpoint $i$ a successful level $m\le D$ means that some
$j\in J$ satisfies
$$
 \begin{gathered}
  0<|i-j|\le H,\quad F\mid i-j,\quad
  |s_i-s_j|\le X/R,\\
               A_m(i)-A_m(j)=2^{m-1}\pmod{2^m}.                \tag{1}
 \end{gathered}
$$
Here $1\le F\le H\le X$ are integers, $R\ge1$ is real.
We use exactly the two coefficients $+1,-1$.

**Every large scale.** Let $U=H/F\to\infty$, fix $\epsilon>0$,
and let $b\ge k$, $w\ge1$ be integers satisfying
$$
           b-k+w+\log_2 R\le(1/2-\epsilon)\log_2 U.            \tag{2}
$$
For all but $o(X)$ integers $n\in J$, one of $i=n-1,n$ has
at least $w$ different successful levels $b<m\le D$. One can
choose $\gg X/\ln X$ depths $K\in[X,1.05X]$ at which $i-K$
is a prime $3\bmod4$ and at least $(1-o(1))w$ of the chosen
levels have even partners $a_{j-K}$, simultaneously. Both positions
are legal and the current pairing is odd. The partners can vary.

**A gain at scales with bounded ratios.** There are absolute
$\theta>1/2$ and $C>1$ such that for every sufficiently large $Z$
we can choose $X\in[Z,CZ]$ as follows. Let $U\ge X^\delta$ with
$\delta>0$ fixed. Either one of
$$
 \begin{aligned}
       b+w+\log_2 R &\le(\theta-\epsilon)\log_2 U,\\
       b+w+\theta\log_2(R(1+HR/X))
                             &\le(\theta-\epsilon)\log_2 U       \tag{3}
 \end{aligned}
$$
suffices for the same conclusion at $\gg X/(\ln X)^C$ distinct
endpoints $i$, allowing $b\ge0$. At each such endpoint at least
$w$ levels work. We can keep $X^{\epsilon\delta/4}$ even partners
per level at the same depth for **all** $w$ levels. The gain in
$\theta$ from the proof can be very small.

### Consequences

* With $H=\lfloor X^\eta\rfloor$, $0<\eta\le1$, $F=1$, at
  every large scale we obtain
  $$
    m>\mu\log_2 X,\qquad |s_i-s_j|\le X^{1-\rho}
    \quad\text{for any fixed }\mu,\rho>0,\quad \mu+\rho<\eta/2 .
  $$
  The first line of (3) replaces $\eta/2$ by $\theta\eta$
  along scales with bounded ratios. The second allows
  $\mu<\theta(\eta-\rho)$ if $\eta+\rho\le1$.
  In particular for unrestricted gaps, taking $\rho$ just below
  $\theta$ makes the **absolute** error $O(X^{1/2-c})$ for some
  $c>0$ even with $m\gg\ln X$. Taking $\mu+\rho$ just below
  $\theta$ makes $|s_i-s_j|/2^m=O(X^{1/2-c})$ as well.
* At $H=\lfloor(\log_2 X)^2\rfloor$, $F=1$, take
  $b=k$, $w=1$ and $R=(\ln X)^{1-o(1)}$ by diagonalization.
  This gives $|s_i-s_j|/2^m\le X/(\ln X)^{1+2\ln2-o(1)}$
  at about half the endpoints or more. This is a bound on
  how often one can find a pair. For the best single pair,
  [the fixed-gap result](doubling.md) already gives smaller
  errors in this short range.
* For rational $S=\sum_{n\ge1}\varphi(n)2^{-n}$ with odd
  denominator part $q$, any pair in (1) would eventually satisfy
  $|s_i-s_j|/2^m\ge1/(2q)$ by the
  [tail congruence](pair-split.md#2-when-the-equality-persists).
  Our upper bounds allow this. To prove irrationality one needs
  a relative error tending to zero along an unbounded sequence.

## 1. Local multiplicity of totients

In a partition of $J$ into intervals of length at most $H$,
we can discard $o(X)$ indices so that within every interval the
remaining $a_n\bmod 2^D$ have multiplicity at most $H^{o(1)}$
for $H\to\infty$. When $H\le\exp((\ln X)^{1/3})$ we can get
multiplicity one before reduction and at most two afterward. For use with a large $F$ we need a
slightly stronger statement. In each piece formed by also
restricting $n$ to one class modulo $F$, we can bound the
multiplicity by $U^{o(1)}$ whenever $U\to\infty$.

For $\ln U\ge(\ln X)^{1/3}$ this follows from the
[typical inverse totient bound](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient)
at the next dyadic scale. With parameter $2\ln\ln X$, the
multiplicity after $o(X)$ deletions is at most
$\exp(O(B^2\ln B))=U^{o(1)}$. Reduction modulo $2^D$ costs
at most a factor two by size.

Here are details for smaller $U$. Write $L=\ln X$,
$Z_0=\exp(L^{1/2})$. Almost every $n\in J$ has a prime divisor
$p\in[\exp(L^{3/4}),X^{1/5}]$ not dividing $F$ such that
$p-1$ has a prime factor $q>Z_0$. Indeed the sum of reciprocals
of primes in this interval tends to infinity by Mertens' theorem.
The primes dividing $F$ have negligible reciprocal sum there.
Those with $p-1$ supported on primes through $Z_0$ contribute
at most
$$
  O\left(e^{-L^{1/4}}\prod_{r\le Z_0}
        (1-r^{-1+1/\ln Z_0})^{-1}\right)=o(1),
$$
by summing over the possible $p-1$ and inserting the power
$1/\ln Z_0$. The product is $(\ln Z_0)^{O(1)}$ by Mertens,
since $r^{1/\ln Z_0}\le \mathrm e$. The mean count of the
retained primes dividing $n$ tends to infinity and its variance
is at most the mean plus $o(1)$ by counting multiples of $p$
and $pp'$ with $O(1)$ rounding errors. This proves the claim.

Fix one such $q$ for each eligible $p$. If
$0<|t|\le U$ and $n'=n+tF\in J$, then $p\nmid n'$ since
$p>U$. In order that $a_n=a_{n'}$ it is necessary that
$q\mid\varphi(n')$. This requires $q\mid n'$ or some prime
$r\equiv1\bmod q$ dividing $n'$. The first condition together
with $p\mid n$ costs $O(X/(pq)+1)$ choices of $n$. For
$r\le\sqrt X$ use $r\ne p$ and sum $O(X/(pr)+1)$, giving
$O(XL/(pq)+\sqrt X)$ by summing over $1+aq$. For larger $r$
write $n'=v r$, $v\le3\sqrt X$, $p\nmid v$. For each $v$ the
possible $r$ lie in a single class modulo $pq$, since
$vr\equiv tF\bmod p$. Summing $O(X/(vpq)+1)$ gives the same
bound. Summation over $p,t$ costs
$$
                  O\big(U(XL^2/Z_0+X^{7/10})\big)=o(X).
$$
Thus we have distinct integer values within each piece.
Again, reduction modulo $2^D$ costs at most a factor two.

## 2. Counting labels that have few opportunities

Partition $J$ into $O(X/H)$ consecutive intervals of length at
most $H$, and each interval by residue modulo $F$. There are
$O(X/U)$ pieces. Within one piece, partition the endpoints by
$\lfloor R s_i/X\rfloor$ and $A_b(i)$, taking $A_0=0$.
There are $O(R)$ possible real bins since $s_i<2X$.

In each resulting group make a binary tree of the **distinct**
$A_D(i)$, reading the bits in increasing order from level $b+1$
to level $D$. A split at level $m$ gives (1) with every endpoint
in the opposite branch. Count a level if that branch contains
at least $T$ distinct leaves. At most
$$
     2^w\quad(T=1),\qquad 2T(D+1)2^w\quad(T\ge2)             \tag{4}
$$
leaves have fewer than $w$ counted levels, as follows by induction.
For $T=1$ suppress nodes with only one child. For larger $T$
a node with two children of size at least $T$ charges a level
on both paths, while a smaller child can be discarded at a
cost below $T$ and we continue down the other side. A node with
two small children costs less than $2T$ leaves in total.
Call endpoints on leaves with fewer than $w$ counted levels bad.

For (2) take $T=1$ and first remove all endpoints with
$2^k\nmid A_D(i)$. Their number is $o(X)$ by the
[common power of two](prime-pair-candidates.md#1-large-classes-from-multiplicativity).
The number of distinct full labels on bad endpoints in a piece
is at most
$$
           O(R\,2^{b-k+w})\ll U^{1/2-\epsilon}.               \tag{5}
$$
When counting $n$ with both $n-1,n$ bad, group by the piece
containing $n$. Its predecessors lie in at most two pieces.
Here we use intervals of length $H$ except possibly the last.
There are $O(U^{1-2\epsilon})$ possible pairs of bad labels.
Each pair determines $a_n\bmod 2^D$ by
$$
                    A_D(n)-2A_D(n-1)=a_n\bmod 2^D .
$$
Section 1 therefore bounds the number of such $n$ per piece,
after its deletions, by $O(U^{1-2\epsilon+o(1)})$. Summing,
and allowing for $o(X)$ indices touching any deleted position,
gives $o(X)$ bad consecutive pairs as claimed.

## 3. Proportional neighbors and the two bounds in (3)

Use the [construction at consecutive integers](consecutive-growth.md#1-a-supply-of-consecutive-integers)
and its [projection bound](consecutive-growth.md#3-applying-the-projection-bound).
They give the scale $X$ and $\gg X/(\ln X)^{C_0}$ centers $n$
in the interior of $J$. On this family $a_n$ and $a_{n+1}$
are affine in $n$ with bounded fixed slopes. For every subset
of these centers the number of its members is
$O(N^{1/\theta})$, where $N$ is the number of distinct labels
$A_D$ over all three slots $n-1,n,n+1$ of that subset, and
$\theta=1/(2-\nu)>1/2$ is fixed.

Take $T=\lceil X^{\epsilon\delta/3}\rceil$ and apply (4) to
all endpoints without any deletions. Consider centers in one
piece for which **all three** slots are bad. Each slot ranges
over at most two pieces. Across all real bins there are
$O(R\,2^{b+w} T(D+1))$ distinct bad labels in the three slots,
giving at most
$$
               O((R\,2^{b+w} T(D+1))^{1/\theta})
$$
such centers in this piece. This is $o(U/(\ln X)^{C_0})$
by the first line of (3) if it holds.

Alternatively subdivide the interval of length $H$ further
into $O(1+HR/X)$ intervals of length at most $X/R$ and
classify by the real bin at slot $n$. The conditions (3)
ensure $R\le X$ when the corresponding bound is used.
Within each class both neighboring slots range over only
$O(1)$ bins, by the bounded affine slopes and the exact identities
$$
       s_{n-1}=(s_n+a_n)/2,\qquad s_{n+1}=2s_n-a_{n+1}.
$$
This time the total bound per original piece is
$$
          O(R(1+HR/X)(2^{b+w}T(D+1))^{1/\theta}) .
$$
It is $o(U/(\ln X)^{C_0})$ by the second line of (3).
In either case $T(D+1)\le U^{\epsilon/2}$ eventually. Summing
over the pieces leaves almost all centers with at least one
good slot. Each endpoint serves at most three centers, which
gives the stated endpoint count.

## 4. Keeping odd pairing at one depth

At a good endpoint $i$, select $w$ counted levels and $T$
distinct alternative endpoints per level before selecting $K$.
Take $K$ uniformly among the $\gg X/\ln X$ choices making
$i-K$ prime $3\bmod4$. For each fixed alternative $j\ne i$,
the probability that $a_{j-K}$ is odd is $o(1)$ uniformly
in $i,j$ by the [two-position estimate](pair-split.md#4-obtaining-the-odd-pairing).
With $T=1$, Markov's inequality shows that only $o(w)$ levels
are lost for almost every such $K$.

For the larger $T$ use the
[simultaneous sieve](prime-pair-candidates.md#2-uniform-control-in-the-depth-block)
before conditioning on the prime at $i-K$. For any prescribed
list of $T$ distinct alternatives the probability that more
than a quarter are prime or twice prime after translation is
$O((\ln X)^{-5})$ by the falling factorial bound with order
$\lceil B\rceil$. For each alternative the chance of a prime
power of higher exponent or twice one is $O(X^{-1/2}\ln X)$.
Markov bounds the chance of losing another quarter that way
by the same order. These exhaust the odd entries by the
[parity classification](seven.md#1-prime-endpoints-with-even-current-entries).
Conditioning on the prime at $i-K$ costs $O(\ln X)$ and a union
bound over $w\le D$ costs another $O(\ln X)$. Thus at least
$T/2\ge X^{\epsilon\delta/4}$ even partners per level survive
simultaneously at almost every such $K$.

Finally $i-K,j-K\in[K+3,2K+2]$ and
$W_K(i-K)=\sum_{u=1}^K2^{K-u}a_{i-K+u}$ reduces to $A_m(i)$
at any of these levels, and likewise at $j$. This proves
the assertions for the original columns.
