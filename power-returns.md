# Exact nonconstant returns with a power saving

The [positive-density construction](exact-returns.md) loses little
in the number of pairs. Here we get larger savings on the
differences of the real tails. The idea is to make a large **common
odd divisor** of consecutive totients by prescribing coprime
factors with the same totient. Two of the remaining cofactors
determine the original integer. This prevents the resulting
weighted cancellation from being entry by entry.

## 1. Results

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$.
For $n>v$ put $\Delta f_j=f_{n+j}-f_{v+j}$ and
$M_j=1+v_2(\Delta P_j)$. A return of length $h$ means
$$
 \sum_{j=0}^{h-1}2^{h-1-j}\Delta a_j=0,
 \qquad
 \Delta P_{h-1}=2^h\Delta P_{-1},\quad
 \Delta s_{h-1}=2^h\Delta s_{-1}.                              \tag{1}
$$
The sum implies both identities. In particular $M_{h-1}=M_{-1}+h$
and the signed errors $\Delta s_j/2^{M_j}$ at the endpoints
are identical.

Let $\theta_0=15/(32\sqrt{\mathrm e})=0.28431\ldots$.
For $h=2,3$ put $\theta=\theta_0$. There is also a version for
**every fixed $h\ge2$** with $\theta=0$ assuming Theorem 1.2 of
[the smooth-predecessor preprint](equal-fibers.md). We have
not independently verified that preprint. Fix any
$$
          0<\rho<1/h-\theta,\qquad \eta>0 .
$$
At every sufficiently large scale $X$, for each of $\gg X/\ln X$
depths $K\in[X,1.03X]$ we get at least $X^{1-\theta-\eta}$
disjoint pairs $n,v\in[2.4X,2.7X]$ satisfying (1), with
$$
 \begin{gathered}
 a_{n-1-K}\text{ odd},\qquad a_{v-1-K}\text{ even},\\
 |\Delta s_{-1}|,\ |\Delta s_{h-1}|\le X^{1-\rho}.
 \end{gathered}                                                  \tag{2}
$$
At most one of the $h$ differences $\Delta a_j$ is zero. For
$h=2$ neither vanishes. All $h$ differences are multiples of
one odd integer $G\ge X^{1/h-\eta}$, common to the whole sample.
Some slot $-1\le j<h$ gives a visible midpoint with
$$
 c\log_2 X\le M_j\le(1-1/h+\eta)\log_2 X                         \tag{3}
$$
for a fixed $c>0$. The slot and level can be common to all pairs.
The same signs $+1,-1$ are used at the two positions in (2)
at depths $K+1+j$. We do not assert that it is an endpoint that
splits in (3).

One can instead require **all** $|\Delta s_j|\le X^{1-\rho/h}$
for $-1\le j<h$, retaining (3). For example at length two
one can take $\rho=.215$, giving endpoint errors at most
$X^{.785}$, or errors at all three slots at most $X^{.8925}$.
With the additional prime input those bounds become
$X^{1/2+o(1)}$ and $X^{3/4+o(1)}$ by diagonalization.

## 2. Coprime products in a single totient class

Choose fixed $A>h$, $\delta<1/h$ sufficiently close to
$1/\theta$ and $1/h$ from below, interpreting the first
limit as infinity for $\theta=0$. In particular require
$$
 \delta>1/h-\eta/2,\qquad h\delta/A<\theta+\eta/2,\qquad
             \sigma=\delta(1-h/A)>\rho.
$$
Put $L=\ln X$ and $y=L^A$. We use $y^{1-o(1)}$ primes
in $[y,5y]$ with all factors of $p-1$ at most $y^\beta$
for fixed $\theta<\beta<1/A$. This follows for
$\theta=\theta_0$ from [Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
and in the other version from the additional input above.

Take squarefree products of $t=\lfloor\delta L/\ln(5y)\rfloor$
distinct such primes. The sizes are $X^{\delta+o(1)}\le X^\delta$,
and the number of products is $X^{\delta(1-1/A)+o(1)}$
by the binomial coefficient. Their totients take only $X^{o(1)}$
values, since their prime factors are at most $L^{A\beta}$,
each with exponent $O(L)$. Keep one largest family with
constant totient.

Here is the extra step needed for simultaneous divisibility at
consecutive integers. As long as some prime occurs in at least
a fraction $1/(2ht)$ of the family, retain its multiples and
divide it out of every retained member. The new family still
has constant totient by squarefreeness. Only $o(t)$ steps are
possible. Indeed after $j$ removals we have at least
$$
      X^{\delta(1-1/A)-o(1)}(2ht)^{-j}
$$
members. If the pool size is $Y$, the binomial upper bound is
$$
 \binom{Y}{t-j}\le\binom{Y}{t}
              \left(\frac{t}{Y-t}\right)^j .
$$
We have $\ln(2ht)=\ln L+O(\ln\ln L)$ and
$\ln((Y-t)/t)=(A-1+o(1))\ln L$. Since $A>2$, comparison
gives $j\ln L=o(L)$ as needed.

The final family $\mathcal C$ has size $X^{\delta(1-1/A)+o(1)}$.
At each step of choosing an ordered pairwise coprime $h$-tuple
$(c_0,\ldots,c_{h-1})$, fewer than $ht$ primes need to be
avoided, costing at most half the family by the stopping rule.
Thus we have $\gg_h|\mathcal C|^h$ such tuples.
Write $F=\varphi(c)$ on $\mathcal C$. We have $F=X^{\delta+o(1)}$
since $\sum_{p\mid c}1/p\le t/y=o(1)$. We may require
$$
               G=F/2^{v_2(F)}=X^{\delta+o(1)}.                 \tag{4}
$$
Indeed at the very start omit primes with
$2^{v_2(p-1)}>y^{\varepsilon_y}$, choosing $\varepsilon_y=o(1)$
so slowly that $O(y^{1-\varepsilon_y})$ integers discarded are
$o(Y)$ relative to the original pool. Then
$v_2(F)\le t\varepsilon_y\log_2 y=o(L)$. No assertion about
the odd part follows merely from the size of $F$.

## 3. Two coordinates determine the center up to subpower loss

For every retained tuple take
$$
         n+j=c_j u_j\quad(0\le j<h),\qquad 2.4X\le n\le2.7X.
$$
By the Chinese remainder theorem we have one progression and
$\asymp X/\prod_j c_j\ge c_h X^{1-h\delta}$ choices on it.
At each $p\mid c_j$ the step of $u_j$ is coprime to $p$.
We may therefore impose $(u_j,c_j)=1$ at every slot, losing
a proportion at most $O_h(t/y+tX^{h\delta-1})=o(1)$.
We can keep a fixed positive fraction with
$\omega(u_j)\ll_{h,\delta}\ln L$ at all slots. For primes
$p\le X^{(1-h\delta)/2}$ not dividing the progression modulus,
count a single class and sum $1/p+O_h(X^{h\delta-1})$.
Primes of the modulus cannot divide $u_j$, since those of
$c_j$ have been excluded and the others exceed $h$. Larger
primes contribute only $O_{h,\delta}(1)$ distinct factors.
Mertens' bound and Markov's inequality give the claim.

The number of retained incidences is at least
$X^{1-h\delta/A-o(1)}$. Each center occurs $X^{o(1)}$ times at
most by the divisor bound. We have the exact formula
$$
                      \varphi(n+j)=F\varphi(u_j).
$$
For each fixed totient there are only $X^{o(1)}$ possibilities
for a cofactor with $O_{h,\delta}(\ln L)$ distinct prime divisors
by the [ordered factorization bound](double-fiber-count.md#3-counting-and-keeping-the-middle-argument-simple).
To recall the estimate, assign the prime powers of the totient
to the factors $u/\operatorname{rad}(u)$ and $p-1$ for $p\mid u$.
At primes through $\sqrt L$ there are at most
$(O(L))^{O_{h,\delta}(\sqrt L\ln L)}$ choices. The
$O(L/\ln L)$ larger prime occurrences have $O_{h,\delta}(\ln L)$
slots each. These data recover $u$.

For any two distinct slots $i,j$, fixed $u_i,u_j$ determine
$n$ modulo their least common multiple. Since their gcd divides
$|i-j|$ and both are $\gg X^{1-\delta}$, that modulus exceeds
$3X$ for large $X$ by $\delta<1/2$. Thus any two specified
totients occur together at most $X^{o(1)}$ times. Greedily
discarding repetitions for all $\binom h2$ choices leaves a set
$\mathcal N$ of at least $X^{1-h\delta/A-o(1)}$ centers on which
every two-coordinate map is injective.

## 4. Matching and visible levels

The weighted sum $W_h(n)=\sum_{j=0}^{h-1}2^{h-1-j}a_{n+j}$
is a multiple of $G$ of size $O_h(X)$. Hence it has at most
$X^{1-\delta+o(1)}$ values. We may spend any fixed exponent
below $\sigma$ on further grouping before pairing off all but
$o(|\mathcal N|)$ centers.

Precisely, use $b>0$ and $r_{-1},\ldots,r_{h-2}\ge0$ with
$$
                   hb+\sum_{j=-1}^{h-2}r_j<\sigma .
$$
Group by $W_h(n)$, the low $\lfloor b\log_2 X\rfloor$ bits
of $P_{n+j}$ at these $h$ slots, and bins of width
$2^{-h}X^{1-r_j}$ for the corresponding $s_{n+j}$.
This gives $o(|\mathcal N|)$ groups. Pairing within groups
gives (1), the specified real bounds and $M_j>b\log_2 X$
including the final slot by the return. At most one entry
of the block can have zero difference by joint injectivity.
Take $r_{-1}=\rho$ and the other $r_j=0$ for (2), or
$r_j=\rho/h$ for the uniform version.

Whenever $\Delta a_i\ne0$, divisibility by $G$ gives
$$
       2^{\min(M_i,M_{i-1})-1}\,G\mid\Delta a_i,
       \qquad
       \min(M_i,M_{i-1})\le1+\log_2(2X/G).
$$
This uses $\Delta a_i=\Delta P_i-2\Delta P_{i-1}$ and the
oddness of $G$. It proves (3). Keep a most frequent slot and
level, at cost $O_h(\ln X)$. The [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ favorable depths per pair, hence
$\gg X/\ln X$ common depths retaining
$X^{1-h\delta/A-o(1)}$ pairs each. All positions are legal
and a level in (3) lies below $K$, so the corresponding
finite column difference is exactly $2^{M_j-1}\bmod2^{M_j}$.

## 5. What the large odd divisor costs

For $h=2$ the divisibility bound has a useful converse effect.
Write $e_j=\Delta s_j/2^{M_j}$. At both steps $i=0,1$ we have
$$
 \max(|e_{i-1}|,|e_i|)
 \ \ge\ \frac{G}{2(1+2^{|M_i-M_{i-1}-1|})}.                   \tag{5}
$$
Indeed $\Delta a_i$ is a nonzero multiple of
$G2^{\min(M_{i-1}+1,M_i)-1}$ and equals
$2\Delta s_{i-1}-\Delta s_i$. In particular if the levels
go up by one at each step, at least one of the two different
error magnitudes is $\ge G/4$. A large common divisor helps
produce returns while also limiting simultaneous small errors.

As in [the two-term dichotomy](exact-returns.md#6-a-drop-or-many-visible-choices-on-the-same-anchor),
a stronger statement holds for the starting levels. In the
endpoint version, for any $w>0$ with $w+\rho<\sigma$ take $b$
small enough that $w+\rho+2b<\sigma$. Match strict drops first.
Either we keep $X^{1-h\delta/A-o(1)}$ disjoint pairs with
$M_0<M_{-1}$, or as many anchors admit at least
$\lfloor w\log_2 X\rfloor$ different **visible** starting
levels, each with a partner giving (1) and (2). The binary
tree proof there applies with $G$ from (4) and at most
$X^{1-\delta+2b+\rho+o(1)}$ groups. In the drop alternative
the interior split is visible. The endpoints may be hidden.

In the many-level alternative each partner gives odd pairing
at many depths separately. If either sign is allowed at the odd
position, we can make the anchor odd at $\gg X/\ln X$ depths,
retaining all but $o(\ln X)$ levels at each. Group also by parity
at the outset and use the two-prime upper bound as in the cited
argument. The expected fraction lost is $O(\ln\ln X/\ln X)$.
Markov's inequality gives the claim.

For rational $S=\sum_{i\ge1}\varphi(i)2^{-i}$ with fixed odd
denominator part $q$, the identity
$P_j+s_j=2^{j-1}(S-3/4)$ gives $|e_i|\ge1/(2q)$ at every
visible split for large $X$. Establishing even one visible
split with $|e_i|=o(1)$ on unbounded scales would suffice.
The power savings above leave this open.
