# Two primes at the same offset and smaller errors at short gaps

Write
$$
 a_n=\varphi(n)/2,\qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 A_m(i)=\sum_{v=0}^{m-1}2^v a_{i-v}\pmod{2^m},\qquad A_0(i)=0.
$$
Use $J=[2.4X,2.7X]\cap\mathbb Z$, $L=\ln X$, $B=\ln L$ and
$$
 k=\lfloor 2B-20\sqrt{2B\ln B}\rfloor-1,\qquad
             2^k=L^{2\ln2-o(1)}.
$$
A pair of endpoints $i,j\in J$ succeeds at level $1\le m\le X$ with
gap bound $H$ and absolute error $E$ if
$$
 0<|i-j|\le H,\qquad |s_i-s_j|\le E,\qquad
 A_m(i)-A_m(j)\equiv2^{m-1}\pmod{2^m}.                        \tag{1}
$$
The coefficients are $+1,-1$. All the results below hold at
**every sufficiently large scale**. Section 5 gives the odd
current pairing.

## 1. Bounds

**Powers of $X$.** Fix $\eta,\rho>0$ and $\mu\ge0$ with
$$
             \rho+2\mu<\eta,\qquad \eta+\rho\le1 .             \tag{2}
$$
Take $H=\lfloor X^\eta\rfloor$. For a positive proportion of
integers $n$ in $J$, one of $i=n-1,n$ succeeds with
$$
 \begin{gathered}
  k+\lfloor\mu\log_2X\rfloor<m\le\lfloor\log_2 H\rfloor,
  \qquad E=X^{1-\rho},\\
   |s_i-s_j|/2^m\le X^{1-\rho-\mu}/2^k .
 \end{gathered}                                                \tag{3}
$$
The same holds for **all but $o(X/L)$ primes** $n=p$ in $J$,
with partner $j=q-1$ if $i=p-1$, and $j=q$ if $i=p$, for a
second prime $q$. In both assertions the chosen slot has at
least $\lfloor\omega\log_2 X\rfloor+1$ successful levels in
(3) for any fixed $\omega\ge0$ with
$\rho+2\mu+2\omega<\eta$. Partners may vary.

In particular for $\eta\le1/2$ the absolute error exponent
can approach $1-\eta$ from above while retaining a positive
multiple of $\ln X$ bits. For a given saving $\rho$ and
lower precision exponent $\mu$, one can choose any gap exponent
in $(\rho+2\mu,1-\rho]$ when this interval is nonempty.
Larger gap allowances can always use a smaller gap bound.
The [general endpoint estimate](power-pairs.md) gives
$\rho+\mu<\eta/2$ at every scale with a stronger frequency
conclusion for integer centers. Its improvement at selected
scales also remains useful for larger gaps.

**Prime bounds with logarithmic factors.** There are $\gg X/L$
prime centers with the following bounds, separately for each row.
The implied constants in the gap bounds can be taken sufficiently
large and fixed.

| Lower bound on $m$ | Gap bound | Absolute error | Normalized error |
|---|---|---|---|
| $m\ge1$ | $O(\sqrt{XL})$ | $O(\sqrt{XL})$ | $O(\sqrt{XL})$ |
| $m>k$ | $O(\sqrt{XL2^k})$ | $O(\sqrt{XL2^k})$ | $O(\sqrt X\, L^{1/2-\ln2+o(1)})$ |

In each row $m$ is at most the base-two logarithm of the gap
bound. The second row gives a normalized error $o(\sqrt X)$.

**Short gaps.** For integers $H\to\infty$ with $H\le L^C$, $C>0$
fixed, we obtain $\gg X/\ln H$ distinct endpoints $i$ succeeding
in (1) with
$$
 \begin{gathered}
  k<m\le\log_2(X\ln H/H)+O(1),\qquad
  |s_i-s_j|\ll X\ln H/H,\\
  |s_i-s_j|/2^m\ll \frac{X\ln H}{H\,2^k}.
 \end{gathered}                                                \tag{4}
$$
Here the centers are integers without prime factors through $H$.
For instance $H=\lfloor L^2\rfloor$ gives normalized error
$\le X/L^{2+2\ln2-o(1)}$. This is a frequency estimate.
For a single pair, the [fixed-gap construction](doubling.md)
already permits much smaller absolute errors in this range.

## 2. A loop with two prime arguments

Take distinct primes $p,q$ with $p-1,p,q-1,q\in J$. The
[translated edge](translated-loops.md#1-a-loop-test-using-only-the-forward-shifts)
from $p-1,q-1$ shifted by one and the return from $q$ to $p$
at shift zero give
$$
 \Delta=a_p-a_q=(p-q)/2
          =2(s_{p-1}-s_{q-1})-(s_p-s_q).                       \tag{5}
$$
The two prime arguments have the **same offset**.
Their difference is nonzero as an integer even if the
[opposite-offset test modulo three](two-prime-loops.md) is
unavailable. We can also restrict both primes to $2\bmod3$
in the prime assertions by using the
[prime number theorem in that progression](https://dlmf.nist.gov/27.12.E8).

More generally take distinct primes $p,q$ and a positive integer
$d$ coprime to both, with $n=dp$, $n'=dq$ and all four slots
in $J$. The same loop on $n-1,n'-1,n,n'$ has
$$
 0<|\Delta|=|a_n-a_{n'}|=\frac{\varphi(d)}2|p-q|
               \le |n-n'|/2 .                                \tag{6}
$$
Suppose $|n-n'|<H$, $|s_n-s_{n'}|\le E$ and $H\le E$.
Then $|s_{n-1}-s_{n'-1}|\le(E+H/2)/2\le E$.
Put $D=\lfloor\log_2 H\rfloor$. Since $0<|\Delta|<2^D$,
the ordered pairs of labels at precision $D$ must differ, by
$$
      A_D(n)-2A_D(n-1)\equiv a_n\pmod{2^D}.                   \tag{7}
$$
If both slots agree with their respective partners at precision
$b$, the first differing bit in either differing slot gives
(1) at some $b<m\le D$. Thus control of just **one** real
coordinate, together with the physical interval, controls both
edges of the loop.

## 3. Counting centers and levels

Take $2\le H\le E\le X$, $0\le b<D$ and $w\ge1$ with $H,b,w$
integral. Use centers $n=dp$ as above with $n-1,n\in J$.
Group them by $d$, by an interval of $H$ consecutive integers
from a fixed partition,
by $\lfloor s_n/E\rfloor$, and by the two labels
$A_b(n-1),A_b(n)$. For each $d$ there are at most
$$
                 O\left(\frac{X^2}{HE}\,2^{2b}\right)          \tag{8}
$$
groups, since $s_n\le(n+2)/2$. Within a group the ordered pairs
of full labels $(A_D(n-1),A_D(n))$ are distinct by (6)–(7).

For a single slot form the binary tree of its distinct full
labels in this group, reading bits from $b+1$ to $D$ in
increasing order. Every branch point on the path to a label
gives a successful level with any center from the other branch.
At most $2^w$ labels have fewer than $w$ branch points on their
paths. Indeed, suppress all vertices having just one child and
count leaves at depth below $w$. Consequently at most $2^{2w}$
centers in a group fail to have $w$ levels at either slot.

For primes use $d=1$. By the
[prime-center divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block),
$A_k(p-1)=0$ with $o(X/L)$ exceptions. Apply the estimate at
scale $2X$, where the two-power exponent for $\varphi$ is
at least $k+1$ for large $X$, and use the shifts $-1,\ldots,-k$.
Thus the first label in (8) has at most $2^{b-\min(k,b)}$
possibilities on the retained primes. For an absolute constant
$C_1$, the count of unsuccessful prime centers is at most
$$
      o(X/L)+ C_1\frac{X^2}{HE}\,2^{2b-\min(k,b)+2w}.        \tag{9}
$$
The same count works within the primes $2\bmod3$ by grouping
only those primes. In (3) set $b=k+\lfloor\mu\log_2 X\rfloor$,
$w=\lfloor\omega\log_2 X\rfloor+1$. The strict inequality with
$2\omega$ makes (9) $o(X/L)$. For the two rows of the table
take $w=1$ and $b=0,k$ respectively, with
$H=E=\lceil C_2\sqrt{XL2^b}\rceil$. A sufficiently large fixed
$C_2$ makes (9) less than half the prime population in question.
More generally for $b=0$ or $k$ and $w=1$ the same conclusion
holds whenever $H\le E\le X$ and $HE\ge C_2^2 XL2^b$.

To get positive density in (3), choose fixed
$$
 0<\epsilon<\min(1/2,\eta-\rho-2\mu-2\omega)
$$
and allow $1\le d\le X^\epsilon$. For each $d$ the
[prime number theorem](https://dlmf.nist.gov/27.12.E5)
gives $\gg X/(dL)$ primes with $dp-1,dp\in J$, uniformly
since $X/d\ge X^{1-\epsilon}$ and the interval has fixed
relative length. These primes exceed $d$ and $\sqrt{3X}$,
so each $n=dp$ occurs once. Summation gives $\gg_\epsilon X$
centers. Summing (8) times $2^{2w}$ over $d$ costs at most
$$
           X^{1+\epsilon+\rho+2\mu+2\omega-\eta+o(1)}=o(X).
$$
This proves (3), including the normalized estimate since
$2^m\ge2^k X^\mu$. Each endpoint serves at most two centers.

## 4. Short intervals using rough integers

In this section $H\to\infty$, $H\le L^C$ and $H$ is integral.
The following quantitative local distinctness estimate is useful
because the centers now have vanishing density.

### Local distinctness

After deleting $O(X/B^2)$ integers from $J$, no two remaining
integers at distance at most $H$ have equal totients. We give
the fourth moment version of the
[local multiplicity argument](power-pairs.md#1-local-multiplicity-of-totients).

Put $Z=\exp(L^{1/2})$. Use primes
$\exp(L^{3/4})\le p\le X^{1/5}$ for which $p-1$ has a prime
factor $q>Z$. Their reciprocal sum $T$ is $B/4+O(1)$ by
Mertens' theorem. Indeed, the omitted reciprocal mass is at most
$$
 O\left(e^{-L^{1/4}}\prod_{r\le Z}
             (1-r^{-1+1/\ln Z})^{-1}\right)=o(1)
$$
with $r$ prime. This follows by summing over the possible $p-1$
with all factors at most $Z$ and using
$(p-1)^{-1/\ln Z}\ll e^{-L^{1/4}}$. The product is a power
of $\ln Z$ at most, since $r^{1/\ln Z}\le \mathrm e$.

For uniform $n\in J$, let $V(n)$ count the retained primes
dividing $n$. Then
$$
         \mathbb E(V-T)^4\ll T^2+T+X^{-1/5}.
$$
In fact each ordered quadruple in the centered expansion agrees
with its independent Bernoulli model of means $1/p$ up to
$O(1/X)$ by counting multiples of products of distinct primes.
This also holds with repeated indices. There are at most
$X^{4/5}$ quadruples. In the independent model only one
index four times or two pairs contribute, giving the bound.
Thus $V(n)=0$ costs $O(X/B^2)$ deletions.

For each retained $p$ fix a corresponding $q$. If $p\mid n$ and
$n'=n+t\in J$ with $0<|t|\le H$, then $p\nmid n'$ since $p>H$.
Equality of the totients would require $q\mid\varphi(n')$.
Either $q\mid n'$ or a prime $r\equiv1\bmod q$ divides $n'$.
The first case costs $O(X/(pq)+1)$ choices for $n$. For
$r\le\sqrt X$ sum $O(X/(pr)+1)$ over $r\ne p$, giving
$O(XL/(pq)+\sqrt X)$ by summing reciprocals of $1+jq$.
For $r>\sqrt X$ write $n'=v r$ with $v\le3\sqrt X$ and
$p\nmid v$. For each $v$ the prime $r$ belongs to a single
class modulo $pq$, since $vr\equiv t\bmod p$ and $q<p$.
The sum over $v$ of $O(X/(vpq)+1)$ gives the same bound.
Summing over $p,t$ costs
$$
            O\big(H(XL^2/Z+X^{7/10})\big)=o(X/B^2).
$$
Deleting these $n$ proves the estimate.

### A large family with one real coordinate to control

There are $\gg X/\ln H$ centers with $n-1,n\in J$ and no prime
$p\le H$ dividing $n$. For completeness, apply
Bonferroni through the first odd order $h\ge100B$ to exclude
the multiples of primes through $H$. The total counting error
is $O((h+1)H^h)=X^{o(1)}$. With $N$ the original interval
length in integers, the main term differs from
$N\prod_{p\le H}(1-1/p)$ by at most
$$
                 N\frac{(\sum_{p\le H}1/p)^{h+1}}{(h+1)!}
                 =o(X/\ln H)
$$
by the next Bonferroni term for independent events. Here
$\ln H\ll B$ and Mertens' theorem gives the required lower
bound on the product.

For these rough centers,
$$
  \sum_n (1-\varphi(n)/n)
       \le\sum_{H<p\le3X}\frac1p\left\lfloor\frac{3X}{p}\right\rfloor
       \ll X/H.
$$
Let $E=C_3 X\ln H/H$ with $C_3$ sufficiently large.
Discard centers with $n-2a_n>E/2$. This costs $O(X/(C_3\ln H))$
by the sum above. Also require $A_k(n-1)=A_k(n)=0$, at a cost
of $O(X/B^{30})$ by the
[common two-power estimate](prime-pair-candidates.md#1-large-classes-from-multiplicativity).
Discard the exceptions to local distinctness. Both latter costs
are $o(X/\ln H)$.

Group the remainder by the interval of $H$ consecutive integers
and by $\lfloor s_n/E\rfloor$. The number of groups is
$O(X^2/(HE))=O(X/(C_3\ln H))$, so $\gg X/\ln H$ centers
have another member $n'$ in their group. The two nonnegative
deficits $n-2a_n,n'-2a_{n'}$ are at most $E/2$. Since
$H=o(E)$, this gives
$$
          0<|a_n-a_{n'}|\le H/2+E/4<E.
$$
Thus $|s_{n-1}-s_{n'-1}|\le E$ as well. Use (7) with
$D=\lceil\log_2 E\rceil$ to force a split in at least one
slot, necessarily above $k$. This proves (4).

## 5. Odd pairing and the remaining problem

For each pair in (1) there are $\gg X/L$ choices of
$K\in[X,1.05X]$ with $i-K$ a prime $3\bmod4$ and $a_{j-K}$
even, by the [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
For the many-level assertion select one partner per level first.
Among the depths with $i-K$ a prime $3\bmod4$, the exceptional
fraction for each partner is $o(1)$ uniformly. By averaging
and Markov's inequality, at almost every such depth at least
$(1-o(1))w$ of the selected levels work simultaneously.
Both positions lie in $[K+3,2K+2]$ and $m<K$, so
$W_K(i-K)=\sum_{t=1}^K2^{K-t}a_{i-K+t}$ reduces to $A_m(i)$,
and likewise for $j$. The current difference is odd and the
weighted difference is exactly halfway modulo $2^m$.

If $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational with odd
denominator part $q$, the
[tail congruence](pair-split.md#2-when-the-equality-persists)
would force $|s_i-s_j|/2^m\ge1/(2q)$ for every such pair at
all large scales. The estimates above leave this possible.
They allow the successful bit to vary and do not give
vanishing normalized error.
