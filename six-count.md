# Six signed columns give linearly many odd-pairing residues

Let $K+3\le n\le 2K+2$, $a_n=\varphi(n)/2$ and
$$
 W(n)=\sum_{j=1}^K 2^{K-j}a_{n+j},\qquad
 N_d(K,M)=\#\left\{\sum_n y_nW(n)\bmod M:
 \ y_n\in\{-1,0,1\},\ \sum_n|y_n|\le d,\ \sum_n y_n a_n\text{ odd}\right\}.
$$

**Theorem.** At every sufficiently large $K$, uniformly over powers
of two $K\le M\le 2^K$,
$$
                         N_6(K,M)\gg K .
$$
One can require exactly one odd current entry with sign $+1$,
at a prime $3\bmod4$ or twice such a prime. One may exclude
$K/(\ln K)^3$ positions in advance. For $M=2^K$ this reduces the
[seven-column bound](seven.md) by one, allowing the odd entry to vary.

In fact let $A$ be the set of labels of the available **even**
positions. For some absolute $\sigma>0$ either
$$
                |A-A|> K\exp(\sigma(\ln K)^{1/9})             \tag{1}
$$
or the claimed six-column solutions give $\gg K$ residues
represented by integers of size $\le 2K$, even at $M=2^K$.
In (1) adding just one positive odd column gives more than the
required number with at most three positions. Thus infinitely
many occurrences of (1) would already prove irrationality by the
[rational upper bound](seven.md#3-the-two-growth-laws).
The theorem does not establish (1) or a superlinear six-column
count. Both may fail under rationality.

The two ingredients are a way to remove a doubled label when
the difference set is small, and a source of odd entries whose
endpoint totients have controlled concentration modulo small primes.

## 1. Removing a doubled label in a group of arbitrary dyadic order

Write $L=\ln K$ and suppose (1) fails. Apart from at most $K/L^4$
even positions $n$, we can write $2W(n)$ as a sum of two distinct
even positions avoiding $n$ and **any ten** other positions,
all among those still available. Here and below sums of labels
are taken modulo $M$.

Indeed take for each bad position a list of at most ten blockers
witnessing failure. Among the bad positions, join a pair when
one blocks the other. Each induced subgraph has average degree
at most 20, so greedy deletion of a minimum-degree vertex and
its neighbors gives an independent set of size at least a
$1/21$ fraction. On this set no label occurs three times.
The set $B$ of distinct labels has no three distinct elements
in arithmetic progression modulo $M$. If the claim fails,
$|B|\ge K/(42L^4)$.

Put $C=|B-B|/|B|$. We have $|2B-2B|\le C^4|B|$,
where $2B=B+B$. For a short proof choose a nonempty $X\subseteq-B$
minimizing $c=|X+B|/|X|$. For every finite set $T$,
$|X+B+T|\le c|X+T|$. Add translates $X+t$ one by one. If the
overlap with previous translates is $Y+t$ for $Y\subseteq X$,
the extra contribution after adding $B$ is at most
$|X+B|-|Y+B|\le c(|X|-|Y|)$. Taking $T=B$ gives
$|X+2B|\le c^2|X|$. For each difference $d=u-v$ in $2B-2B$
fix one such pair in $2B$. The map $(d,x)\mapsto(u+x,v+x)$
is injective, giving the bound since $c\le C$.

For a random odd multiplier $u\bmod M$ and any nonzero
$b\in2B-2B$, the probability that $\|ub/M\|<2/N$ is at
most $16/N$. Indeed the fractional part is uniform on the
odd numerators at the reduced dyadic denominator, and no such
numerator works if that denominator is $\le N/2$.
Take $N=\lceil 32 C^4 |B|\rceil$. A union bound gives an odd
$u$ avoiding all these short distances. Consequently
$b\mapsto\lfloor N\{ub/M\}\rfloor$ on $B$ is injective,
and any three-term progression in the image gives one in $B$
by the rounding error bound $<2/N$. Apply
[Bloom and Sisask's progression bound](https://arxiv.org/pdf/2309.02353#page=1)
to the image translated into $[1,N]$. We get
$$
 |B|/N\ll\exp(-c_0(\ln N)^{1/9}).
$$
But $\ln N\sim L$ and $C\le42 L^4\exp(\sigma L^{1/9})$.
Choosing $4\sigma<c_0/2$ gives a contradiction. This proves
the claim, with no factor in the estimate depending on $M$.

For an endpoint $e$ with current position $n=e-K$ we have
$$
                W(n)-2W(n-1)\equiv a_e\pmod M .              \tag{2}
$$
Hence if $n-1$ is available, even and good, this value can
be made using $W(n)$ and two negative even positions. We will
use two such endpoints in disjoint intervals, avoiding both
current positions and all previously used columns during replacement.

## 2. Endpoints with an odd current entry

Take $d=1$ for even $K$ and $d=2$ for odd $K$. Use
$$
     e=K+dp\in(2.1K,2.3K),\qquad p\equiv3\bmod4\text{ prime}.
$$
Thus $e$ is odd and $a_{dp}$ odd. Write
$$
   H_K=\prod_{\substack{r\mid K\\r>2\ {\rm prime}}}(1-1/r)^{-1}.
$$
For a sufficiently small absolute $\delta>0$, we can retain a
family $\mathcal E$ of
$$
                     N\asymp H_K K/L^2                         \tag{3}
$$
such endpoints with the following properties.

* $e$ is squarefree with every prime factor $\ge K^\delta$.
* $dp$ is available and $dp-1$ is available, even and good.
* For every odd prime $\ell\le L^3$ and residue $b$,
  $$
           \#\{e\in\mathcal E:a_e\equiv b\bmod\ell\}
                                      \ll N/\ell .             \tag{4}
  $$

Here are the sieve details. First sieve the prime variable $p$
in its specified progression, removing $r\mid K+dp$ for odd
primes $r<K^\delta$ coprime to $K$. Primes $r\mid K$ in that
range cannot divide $e$. Each active $r$ excludes one reduced
class out of $r-1$. For squarefree products $b$ of active
primes this gives density $1/\varphi(b)$, using one reduced
class modulo $4b$. By
[Bombieri–Vinogradov, Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
the total absolute remainder through $b\le K^{1/3}$ is
$O(K/L^{10})$ by applying the theorem at both interval ends,
using half the unrestricted prime count as the initial mass.
The product of $1-1/(r-1)$ over the active primes is
$\asymp H_K/L$, by Mertens' product and comparison with
$1-1/r$. The omitted factors for $r\mid K$ above the cutoff
have bounded product. The dimension-one hypothesis follows
from the same comparison on every subinterval of primes.
Thus the [fundamental lemma of the sieve, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)
gives (3) on taking $1/(3\delta)$ sufficiently large.

Squares of primes above the cutoff cost $O(K^{1-\delta})$.
Failure of evenness at $dp-1$ costs $O(\sqrt K L)$ for higher
powers and doubles, and otherwise requires a prime or twice a
prime there. For the latter use the sieve on the three forms
$p,dp-1,K+dp$ through $K^\delta$, ignoring 2, 3 and the
divisors of $K(K+1)$. At each other prime there are three distinct
excluded residues. The upper bound is
$O(K(\ln L)^3/L^3)$ as in the
[three-form sieve](even-nine.md#1-prime-pairs-with-four-even-current-entries).
Indeed the omitted prime factors cost $O((\ln L)^3)$ by splitting
at $L$, and one may decrease $\delta$ for this sieve.
Finally the prescribed exclusions and Section 1 discard $O(K/L^3)$
endpoints. All these losses are $o(K/L^2)$.

## 3. The distribution modulo one small prime

Write $e=mq$ with $q$ its largest prime factor, so
$m\le 3K^{1-\delta}$ and $2a_e=\varphi(m)(q-1)$.
For fixed $m$, count possible primes $q$ for which
$(mq-K)/d$ is prime as well. There are at most
$$
                   \ll_\delta \frac{H_K K}{m L^2}              \tag{5}
$$
possibilities, and imposing any single class on $q\bmod\ell$
saves another factor $\ell$ in this upper bound.
To see this, put $Y=K/m\gg K^\delta$ and sieve $q$ in its
interval of length $\asymp Y$, optionally in the prescribed class.
Use primes $r>2$ up to $Y^\tau$ with sufficiently small fixed
$\tau>0$, omitting $\ell$. There are two forbidden roots
for $q(mq-K)$ at $r\nmid mK$ and one at $r\mid K$. We have
$(m,K)=1$ since $e$ is odd and $p$ cannot divide $K$.
Indeed either $p>K$ or $K/2<p<K$. Primes dividing $m$ can be ignored, as $m$ has
only $O_\delta(1)$ prime factors, all large.
The [fundamental lemma](rough-endpoint.md#2-a-sieve-in-one-residue-class)
with dimension two gives the bound. In detail, the local product
is $\ll_\delta H_K/L^2$, since replacing $1-2/r$ by $1-1/r$
at $r\mid K$ costs $\le H_K$ times an absolutely bounded product.
With level $Y^{1/3}$ the sum of rounding errors is
$O(\sum_{b\le Y^{1/3}}2^{\omega(b)})\ll Y^{1/3}\ln(2Y)$,
absorbed even after restriction to the progression since
$\ell\le L^3$. The sieved primes are smaller than either required
prime.

Over these rough squarefree $m$ we have
$$
  \sum_m\frac1m\ll_\delta1,\qquad
  \sum_{\ell\mid\varphi(m)}\frac1m\ll_\delta1/\ell .
$$
The first bound follows by expanding
$\prod_{K^\delta\le r\le3K}(1+1/r)$ over primes.
For the second, at least one prime factor $r$ of $m$ is
$1\bmod\ell$. The reciprocal sum over these primes in the
same interval is $O_\delta(1/\ell)$ by
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
and partial summation, using $\ell\le L^3$.
If $\ell\nmid\varphi(m)$, the target congruence in (4)
prescribes one class of $q$. Otherwise use the unrestricted
bound (5) and the second reciprocal estimate. This proves (4).

## 4. Combining two triples

Take prime endpoints $f\in(2.6K,2.9K)$ with both current
positions $f-K,f-K-1$ available and even and the latter
good. There are $\asymp K/L$ such primes by the
[two-form sieve](seven.md#1-prime-endpoints-with-even-current-entries)
and Section 1. Equation (2) gives each difference
$$
                 a_e-a_f=a_e-(f-1)/2
$$
on six distinct columns with exactly one odd current entry.

For a nonzero integer $t$ put
$G(t)=\prod_{r\mid t,\ r>2\ {\rm prime}}(1-2/r)^{-1}$.
The pair sieve bounds the number of prime pairs with
$f-f'=2t$ by $O(K G(t)/L^2)$ for $|t|\le2K$.
We claim
$$
           \sum_{e,e'\in\mathcal E,\ a_e\ne a_{e'}}
                         G(a_e-a_{e'})\ll N^2 .
$$
Indeed factors above $L^3$ have bounded product by the size
of the nonzero difference. Insert the remaining factors in
increasing order. The product up to $\ell$ is
$O((\ln(2\ell))^2)$ by Mertens, so the increase at $\ell$ is
$O((\ln(2\ell))^2/\ell)$ if $\ell$ divides the difference,
and zero otherwise. By (4) this happens for $O(N^2/\ell)$
pairs, giving a convergent sum of upper bounds. Equal values
$a_e=a_{e'}$ occur in at most $O(N^2/L^2)$ ordered pairs by
using just one prime between $L^2$ and $2L^2$ in (4).
They require $f=f'$.

The total number of equalities $a_e-a_f=a_{e'}-a_{f'}$ is
therefore $O(N^2 K/L^2)$. There are $\gg NK/L$ ordered choices,
so Cauchy–Schwarz gives $\gg K$ distinct integer differences.
They all have magnitude at most $2K$. Reduction modulo any
$M\ge K$ has bounded multiplicity on this interval. This proves
the theorem.
