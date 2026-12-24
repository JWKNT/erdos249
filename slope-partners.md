# Many prescribed nonzero differences at one endpoint

Use $a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$P_n=\sum_{v=3}^n 2^{n-v} a_v$. Write $A_k(n)=P_n\bmod 2^k$,
with the residue in $[0,2^k)$, and put
$$
     L=\ln X,\qquad B=\ln L,\qquad J=[2.4X,2.7X].
$$
Under rationality, close tails with equal low digits must eventually
coincide. There is a complementary family in which the differences
must be **nonzero**, with a prescribed formula varying over a
power-sized set of integer slopes. The same endpoint is used at all
these slopes. The number of distinct predicted differences can even
exceed $X^{1/2+c}$ at selected scales. Section 6 gives more than
$\sqrt X$ predictions at every large scale while keeping two
prescribed local midpoint levels.

## 1. A family of tests

For any of the three samples below, use $D=2^k$ and define
$$
        Y_i=(s_i+A_k(i))/D.
$$
All but $o(N)$ of the $N$ centers $n$ can be assigned a slot $i=n+u$
and a common prime $R=X^{1-\theta+o(1)}$, such that the following
holds. Write $b_n=n\bmod R$ for the residue in $[0,R)$ and
$T=\lfloor X/(D R)\rfloor=X^{\theta-o(1)}$. Here the slot can depend
on the center and $R$ is common to the sample. For each of these
centers and a proportion $1-o(1)$ of the primes
$t\in[T/2,T]$, there is a different center $n'$ assigned the same
slot $u$, with $i'=n'+u$, such that $b_n\ne b_{n'}$ and
$$
 \left|s_i-s_{i'}-d(i,i',t)\right|<D/B,\qquad
 d(i,i',t)=Dt(b_n-b_{n'})-A_k(i)+A_k(i').                    \tag{1}
$$
All partners are chosen from a fixed pool containing the starting
center. Only the starting center needs the
almost-all-slopes guarantee. The near matches may be chosen using
$\lceil3\log_2 X\rceil$ forward terms and $k$ low digits only.

For each $i$ we get $X^{\theta-o(1)}$ different partners with
$X^{\theta-o(1)}$ distinct *integer predictions* and real differences
mutually separated by at least $D/2$ after thinning by a constant.
For every prescribed list of one or more integer slopes in $[3,T]$ we can
instead have (1) on a proportion $1-o(1)$ of that list, with the
starting centers allowed to depend on the list.

Here are the samples.

* At every large $X$ take all integers $n$ with $n-1,n\in J$,
  use $\theta=1/2$, $u\in\{-1,0\}$ and
  $k=\lfloor 2B-20\sqrt{2B\ln B}\rfloor-1$. Both low labels in
  (1) are zero.
* At every large $X$ take all primes $n$ with $n-1,n\in J$, using
  the same parameters. The low labels in slot $-1$ are zero.
  In slot $0$ use $A_k(n)=(n-1)/2\bmod D$.
* At one of the 53 scales of the [affine entropy estimate](affine-entropy.md)
  take its $N\gg X/L^{930}$ centers. Use $u\in\{-1,0,1\}$,
  $\theta=1/2+1/3{,}300{,}000$ and
  $k=\lceil 940\log_2 L\rceil$. Use the actual low labels.

**Rationality consequence.** Write $S=\sum_{j\ge1}2^{-j}\varphi(j)$.
If $S$ is rational, at every sufficiently large scale **every**
match in (1) is exact. In particular at the ordinary integer centers
there would be $X^{1/2-o(1)}$ different nonzero tail differences
divisible by $D$, at least one for almost every prime
$t\in[T/2,T]$, each with exact specified quotient $b_n-b_{n'}$
after division by $Dt$. The differences use the same anchor and
a common prime $R$ for almost the whole sample.

For the proof let $q$ be the odd part of the reduced denominator.
Then $qY_i$ is integral eventually by
$D s_{i-k}=s_i+\sum_{v<k}2^v a_{i-v}$. Thus
$q(Y_i-Y_{i'}-t(b_n-b_{n'}))$ is integral of magnitude $<q/B<1$.
Conversely, exactness of **one** match forces rationality since
$s_i-s_{i'}\equiv (2^{i-1}-2^{i'-1})S\pmod1$.

## 2. Finding a slot with few unshifted neighbors

Screen the first two samples for the low labels stated above by the
[block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block),
using it at $2X$ with the negative shifts at primes and at center
$n+1$ for the integer sample. The loss is $o(N)$. For the integer
sample also discard the $o(X)$ exceptions in the
[ordered factorization estimate](joint-edges.md#1-a-dense-graph-at-every-scale)
so that the multiplicity of $a_n$ is $X^{o(1)}$.

Obtain $\widehat Y_i$ from $Y_i$ by replacing $s_i$ by the sum
of its first $\lceil3\log_2 X\rceil$ terms.
Take $Z_i=\lfloor \widehat Y_i\rfloor$. For every subset of the screened
sample, if there are at most $H$ distinct $Z_i$ over all its slots,
the size of the subset is
$$
                       \le X^{o(1)}H^{1/\theta}.               \tag{2}
$$
Here and below the losses are uniform in subsets. In the first two
samples the two integers determine $a_n=2s_{n-1}-s_n$ to within
$O(D)$, enough by the multiplicity bound or primality.

For the third sample there are fixed positive integers $r,s$ and
a fixed integer $c$ such that $s a_{n+1}=r a_n+c$, with $a_n$
injective in the sample. These are the parameters of the cited
affine entropy estimate. The quantities
$$
     x=(2s+r)Z_n,\qquad y=-2rZ_{n-1}
$$
have $\le H$ values each. Since $Z_i=s_i/D+O(1)$,
$$
    x+y=sZ_{n+1}+c/D+O(1),\qquad
    r x+(2s+r)y=-r(2s+r)a_n/D+O(1).
$$
Thus $x+y$ has $O(H)$ values and the second expression has
multiplicity $O(D)$. Keep one center per distinct output and
apply [the same graph estimate](affine-entropy.md#1-a-graph-inequality)
in the integers to obtain (2).

For each slot consider all centers within distance $2$ of $\widehat Y_i$ in
that slot, using the screened sample. Except at $o(N)$ centers one
slot has at most $V=X^{1-\theta+o(1)}$ such neighbors. Indeed in
a slot with more neighbors some integer bin among
$Z_i-2,\ldots,Z_i+2$ has more than $V/5$ points. Hence $Z_i$ belongs
to a set of $O(N/V)$ integers. Applying (2) on the subset bad in
all slots gives the assertion by taking the subpower in $V$
sufficiently large. Explicitly if the factor in (2) is $C_X=X^{o(1)}$
with $C_X\ge1$, take $V=N^{1-\theta}(C_X L)^{\theta}$.
Assign any one good slot to each surviving center.

## 3. Choosing one prime and the slopes

Choose $R$ among primes in $[V L^4,2V L^4]$. Each nonzero
difference of centers is divisible by $O(1)$ such primes, by size.
There are $O(NV)$ ordered pairs of distinct neighbors in the assigned
slots. By the prime number theorem and averaging, some $R$ divides
the differences in at most $O(N/L^3)$ of these pairs. Delete both
ends of these pairs. This gives fixed pools, one per slot. No two
remaining centers in a pool can have both $b_n=b_{n'}$ and
$|Y_i-Y_{i'}|\le1$.

For each $t$ group each pool by bins of width $1/(2B)$ in the
real number $Y_i-tb_n$, using the stated truncation in the
calculation of $Y_i$. The omitted tail divided by $D$ is
$O(X^{-2})$. The range is $O(X/D)$ by definition of $T$.
Thus at most $O(XB/D)=o(N)$ centers are singletons, uniformly
in $t$. Every other center has a partner giving (1) and the
residues $b_n,b_{n'}$ differ by construction. Double counting
the singletons and applying Markov's inequality gives the
almost-all-slopes assertion for any one list. Finitely many
such lists can be used at once.

For fixed $n,n'$ at most one $t$ works by (1). Moreover every
interval of width $D$ on the real line meets the differences
from at most $O(1)$ prime slopes in $[T/2,T]$. Indeed, upon
division by $D$ there are only $O(1)$ possible nonzero integers
$t(b_n-b_{n'})$ in the enlarged interval, each of size $O(X)$
and divisible by at most $O(1)$ primes in this range. Keeping
one partner in every third occupied bin (ordered by bin index)
therefore gives the separation and count claimed in Section 1.
The same argument uses only the finite approximations.

## 4. A finite bit prediction and an odd denominator

In the ordinary sample take any fixed list of dyadic slopes
$t=2^j$ between $4$ and $T$. Each match predicts the exact
midpoint level
$$
        m=1+k+j+v_2(b_n-b_{n'})\le 1+\log_2 X .               \tag{3}
$$
Indeed $d=Dt(b_n-b_{n'})$ in this sample. If $S$ is rational
then $s_i-s_{i'}=d$ eventually, so $P_i-P_{i'}\equiv-d\pmod{2^m}$
by the odd denominator congruence. Thus a failure of the
prediction at unbounded scales proves irrationality. A correct
prediction gives two unit coefficients at the midpoint with
$$
         \frac{|s_i-s_{i'}|}{2^m}
          =\frac{|b_n-b_{n'}|}{2^{1+v_2(b_n-b_{n'})}}+O(1/B)
          \le R/2+O(1/B).
$$
Odd current pairing at $\gg X/L$ depths follows from the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
Even a correct prediction with the least possible leading term
$1/2$ does not give a vanishing normalized error.

In all three samples, orient the partners as $i<i'$ and set
$g=i'-i$. For
$$
       U=\frac{P_{i'}-2^g P_i}{2^g-1}
        =s_i+\frac{s_i-s_{i'}}{2^g-1},\qquad
       Q=\operatorname{den}(U),
$$
rationality implies
$$
                  Q\ge \frac{2^g-1}{q |d|}.                   \tag{4}
$$
Indeed the nonzero fraction $d/(2^g-1)=U-s_i$ has denominator
at most $qQ$ and at least $(2^g-1)/|d|$. In particular for the
prime slopes, discarding the $O(X^{\theta/2})$ partners with
$g<X^{\theta/2}$ at each anchor costs a negligible proportion.
The remaining partners must all have
$Q\ge 2^g/X^2$ and $\operatorname{ord}_Q(2)=g$, since $Q$
divides $2^g-1$ and every proper divisor of the order bound $g$
is at most $g/2$. This near-maximal denominator requirement
concerns the whole family of prescribed differences. We do not
know how to force a violation of (3) or (4).

## 5. Restricting to the simultaneous signed targets

Fix $0<\eta<1/12$. Use the full sample from
[the two adjacent midpoints](both-sides.md#1-result)
at any of its signed targets, choosing the single successful
pair of forms as at the end of its proof. We have $N\ge X^{1-\eta}$,
and $a_n$ is injective since $n=u p$ for a fixed multiplier $u$
on this sample and primes $p>u$. The interval $[X,8k_0X]$ in
that result, where $k_0$ denotes its fixed tuple size, suffices
for all size estimates here.

Take the two slots $n-1,n$, with
$k=\lceil 2\eta\log_2 X\rceil$ and $D=2^k$. Then (2) is replaced by
$O(DH^2)$ by injectivity. We may use
$$
 V=\sqrt{DN}\,L,\qquad R\in[VL^4,2VL^4],\qquad
 T=\lfloor X/(D R)\rfloor\ge X^{1/2-3\eta-o(1)}.
$$
The count of centers bad in both slots is $O(D(N/V)^2)=o(N)$.
In Section 3 the singleton count stays $O(XB/D)=o(N)$, and
every integer of magnitude $O(X)$ still has $O(1)$ prime
factors above $T/2$. This proves (1) with the actual $A_k$,
including the count $\gg T/\ln T$ of separated differences
per typical anchor. Every partner belongs to the same signed
sample as its anchor, at the same two prescribed midpoint levels
of that construction. The numbers of bits $k$ used for the corrections
here are larger than those levels. Nothing in this restriction
reduces the error at the original adjacent midpoints.

## 6. More than the square root with prescribed local levels

Take the [family with prescribed bits and both real targets](cross-centers.md#1-statement)
at any sufficiently large scale with
$$
 H=\lfloor\lambda L^{1/3}\rfloor,\qquad F=L/H,
 \qquad m_0\le m\le H,\quad 1\le G\le H .
$$
For sufficiently small absolute $\lambda,\gamma>0$, almost
every one of the $N$ centers from the single prime pair in
[the sample bound](cross-centers.md#2-the-size-of-the-family)
has at least
$$
                       \sqrt X\exp(\gamma F)
$$
distinct integer predictions in (1), with the same separation
and rationality consequence. Each partner has the same two
local levels and satisfies both real window conditions.
The slot is one of $n-1,n,n+1$. We use the actual low digits
and $k=\lceil\gamma F/\ln 2\rceil$, so $D=2^k$ is much larger
than the two local moduli.

Here is the counting argument. Let $c_2$ be the absolute
exponent constant from [the three-slot bound](cross-centers.md#3-counting-distinct-labels-on-every-subset),
decreasing it if necessary. On any subset of size $N'$ let
$Z$ count the distinct rounded values $Z_i$ across all three
slots. The real-variable argument in Section 2 gives
$$
        \ln(2Z)\ge (1/2+c_2/H)\ln(N'/D)-O(H).                  \tag{5}
$$
Indeed now $r,s\le\exp(O(H))$. The sum $x+y$ has at most
$Z\exp(O(H))$ choices, as the error in approximating it
by $sZ_{n+1}+c/D$ is $\exp(O(H))$. The output
$r x+(2s+r)y$ determines $a_n$ to within $D\exp(O(H))$,
so its multiplicity is at most this large up to an absolute
factor. Keep one edge per output and use the same entropy
inequality with $O(H)$ additions and doublings. This proves
(5) with constants independent of $\lambda$.

First choose $0<\gamma<\min(c_2/20,1/100)$, then take
$\lambda$ small enough that the sample bound gives
$N\ge X\exp(-\gamma F/4)$. This is possible since
$H^2/F\le\lambda^3$ and $\sqrt L=o(F)$.
For $N'\ge N/L$, (5) gives
$Z\ge\sqrt X\exp(6\gamma F)$ for all sufficiently large $X$.
Set $V=\sqrt X\exp(-4\gamma F)$. If at least $N/L$ centers
had more than $V$ neighbors in every slot, their rounded
values would occupy only $O(N/V)$ bins by Section 2, a
contradiction.

Thus the prime selection in Section 3 works with this $V$.
It gives $T=\lfloor X/(DR)\rfloor\ge\sqrt X\exp(2\gamma F)$.
There are $O(XB/D)=o(N)$ singleton bins for each slope.
The separated count $\gg T/\ln T$ gives the claim. We may
also discard all partners within distance $\sqrt X$ of an
anchor, so (4) under rationality gives full order at gaps
exceeding $\sqrt X$. This argument leaves open how to
force a failed prediction.

## 7. Full order and odd pairing without assuming rationality

On each separated list from the prime slopes in Sections 1,
5 and 6, we can unconditionally keep all but a negligible
fraction of the partners with
$$
       Q>2^{(1/2-1/L)g},\qquad \operatorname{ord}_Q(2)=g .
$$
Here $g$ is the distance between endpoints. This is weaker
than the near-maximal denominator in (4).

To see this, remove the $O(L^3)$ partners with $g<L^3$.
On each side of the anchor group distances in intervals
$[v,(1+1/L)v)$ starting at $L^3$, then subdivide by distance
modulo $\lceil L^3\rceil$. There are $O(L^5)$ parts. The
[fixed endpoint argument](full-order-errors.md#2-a-fixed-endpoint-on-either-side)
applies with $\delta=1/L$ and spacing $\lceil L^3\rceil$.
Its size estimates hold since $\delta L^3\gg\log_2 X$,
and all tails are $O(X)$. In each part at most three
partners have the indicated denominator size and smaller
order. All partners with smaller or equal denominators
have the **same** rational estimate $U$ in that part.

For a fixed earlier endpoint $i$ the common estimate has
$$
       |U-s_i|=|s_i-s_{i'}|/(2^g-1).
$$
The numerator is between $D$ and $O(X)$ by (1) for the
prime slopes and $b_n\ne b_{n'}$. Thus estimates cannot
coincide at gaps differing by at least $L^3$. For a fixed
later endpoint, the estimates are within $O(X2^{-g})$ of
the respective partners' tails, which are $D/2$ separated.
Again at most one partner in the part has small denominator.
Hence only $O(L^5)$ deletions are needed.

We may also require odd pairing. In the binning in Section 3
first group centers by intervals of length $X/L^{1/5}$.
The new singleton bound $O(XBL^{1/5}/D)$ is still $o(N)$,
even in the prime sample where $D=L^{2\ln 2+o(1)}$.
Consequently every retained partner is at distance $o(X)$
from its anchor. For a fixed anchor endpoint $i$ take depths
$0.38i\le K\le0.40i$ with $i-K$ prime $11\bmod20$.
All positions are legal. Each partner has odd current entry
at only $O(X(\ln L)^2/L^2)$ of these depths by
[the two-position sieve](halfway.md#2-two-positions-within-42k-of-the-target).
Averaging shows that at $\gg X/L$ depths per typical anchor
we retain at least half its list with odd pairing. Counting
incidences gives $\gg X/L$ common depths, each working for
$\gg N/L$ anchors. This keeps the lower bounds on the
number of predictions up to the stated subpower losses in
Section 1 and the spare exponential factor in Section 6.
The conclusion is about proximity to prescribed integers.
It does not bound the tail differences themselves near zero.
