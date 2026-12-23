# Five columns with odd pairing, or six with any prescribed odd entry

Use $W(n)$, $a_n$ and $N_d(K,M)$ from the
[six-column result](six-count.md), counting distinct residues
with odd pairing from at most $d$ signed positions in
$[K+3,2K+2]$. Put
$$
        L=\ln K,\qquad T=\lceil(\ln L)^2\rceil .
$$

**Theorem.** For all sufficiently large $K$, uniformly over
powers of two $K\,2^{2T+6}\le M\le 2^K$,
$$
                        N_5(K,M)\gg K .                        \tag{1}
$$
We can require exactly one odd entry with positive sign, at a
prime $3\bmod4$ or twice one. Alternatively at most five positions with
**all entries even** give $\gg K$ residues. Consequently with
any one prescribed positive odd position and five further even
positions we still obtain $\gg K$ residues. All versions allow
a fixed bounded number of exclusions of the other positions.

This includes the quadratic and full dyadic moduli. It saves one
position from each of the [six](six-count.md) and [seven](seven.md)
column counts in this range. Under rationality the count would
still be $O_S(K)$. We need an unbounded gain over this order.

The proof adds a prime value on three columns to a difference on
two. Two differences taken at the same gap might cancel too
frequently modulo many small primes. We force divisibility along
short runs and vary the gap. For each fixed pair of endpoints,
a troublesome small prime then restricts the gap to a single
class modulo the order of two, apart from a controlled exception.

The [gap audit](experiments/support/gap_audit.py) verifies the modular
step (5) on actual labels at $T=3$, $K=128,512,2048,8192,32768$,
$M=2^{12}K$. At the largest depth there are 157,812 pairs of
close gaps across the endpoint pairs, including eleven that require
wraparound. It also checks 1,506 cases of the order restriction.
This checks finite identities separately from the asymptotic sieve.

## 1. Preparing the two-column differences

Take $d=1$ when $K$ is even and $d=2$ otherwise. Fix the class
$p\equiv3\bmod4$ for odd pairing or $p\equiv1\bmod4$ for the
all-even version, always with $p$ prime. Take
$$
     e=K+dp\in(2.1K,2.3K),\qquad n=e-K,\qquad Y=L^{1/10}.
$$
Choose a prime $r_*\in[L^{10},2L^{10}]$ with
$\operatorname{ord}_{r_*}(2)>T$. Indeed the product of $2^j-1$
for $1\le j\le T$ has $O(T^2)$ distinct prime factors.
Let $\mathcal R$ consist of $r_*$ and all odd primes up to $Y$,
and let $P$ be their product.

We claim a family $\mathcal E$ of size $N=K^{1-o(1)}$ with
all $n,n-1,\ldots,n-T$ available, and
$$
 \begin{aligned}
    &a_{n-i}\ \text{even},\quad P\mid a_{e-i}
                                  &&(1\le i\le T),\\
    &\#\{e\in\mathcal E:a_e\equiv b\bmod r\}\ll N/r
                                  &&(r\in\mathcal R,\ b\bmod r).
 \end{aligned}                                                \tag{2}
$$

### Prescribed divisors

Use the [progression estimate with an exceptional list](experiments/pair_translation/README.md#1-short-intervals-outside-exceptional-conductors)
at scale $K$, with exponent $1/4$ and relative error $O(L^{-10})$.
Its list consists of at most $L^{C_0}$ conductors $\le K^3$,
each having radical larger than every prescribed fixed power of
$L$ for large $K$.

Choose $3T$ distinct primes of size between $Z/2$ and $Z$,
$Z=\exp(L^{1/3})$, all $1\bmod P$ and avoiding every prime factor
of any listed conductor and of
$\prod_{1\le i\le T}i(K-i)(K+i)$.
This is possible by the [subpower-modulus prime estimate](experiments/support/power-loss.md#5-the-only-remaining-prime-input)
at scale $Z$ with interval length $Z/2$, since $\ln P=O(Y+\ln L)$
and only $L^{O(1)}$ primes are forbidden.
For each $i$ allocate three fresh primes, one to divide $e-i$
and the other two to divide $n-i$. These impose reduced classes
on $p$ by the exclusions. They force the first line of (2) by
the totient formula. In each allocated class $e$ is nonzero
modulo the allocating prime, by the same exclusions.

Let $D$ be four times the product of these primes. We have
$D=K^{o(1)}$ and $\varphi(D)\asymp D$. The conditions on $p$
give one reduced class modulo $D$. For any listed conductor $f$,
$$
                         f/(f,D)>L^{C_0+20}                  \tag{3}
$$
eventually, since $(f,D)\le4$.

### Sifting in the prescribed class

Take a sufficiently small absolute constant $\delta>0$.
We retain $e$ squarefree with all prime factors at least $K^\delta$.
With $H_K=\prod_{r\mid K,\ r>2\ {\rm prime}}(1-1/r)^{-1}$, the
number retained satisfies
$$
                      N\asymp H_K K/(D L^2).                 \tag{4}
$$
Here are the details of the change from the
[earlier sieve](six-count.md#2-endpoints-with-an-odd-current-entry).
Give $p$ weight $\ln p$ and put $U=h/\varphi(D)$ where $h\asymp K$
is the length of its interval. Sift by primes below $K^\delta$
coprime to $DK$, at level $K^{1/8}$. At a squarefree product $b$
of such primes the condition $b\mid e$ gives one reduced class
modulo $Db$ and expected mass $U/\varphi(b)$. Off the exceptional
list the total absolute error is $O(U L^{-9})$ by the stated
progression estimate and $\sum_{b\le K^{1/8}}1/\varphi(b)\ll L$
over squarefree $b$, from the Euler product up to $K^{1/8}$.
For $f\mid Db$ on the list the actual and expected masses are
$O(UL/b)$ by counting integers and using Mertens' product.
The sum over all these $b$ and $f$ is $O(UL^{-18})$ by (3),
since $f/(f,D)\mid b$.

The fundamental lemma now applies exactly as in that sieve.
Omitting the additional odd factors of $D$ costs a bounded
factor in the local product. These factors cannot divide $e$,
and $e$ is odd. Division by weights of order $L$ gives (4).
Repeated prime factors cost $O(K^{1-\delta})$ possibilities
and bounded exclusions cost $O(T)$, both negligible here.

For the second line of (2) write $e=mq$ with $q$ its largest
prime factor. For fixed $m$ the variable $q$ is in one class
modulo the odd part of $D$ since $(e,D)=1$. As in the
[distribution estimate](six-count.md#3-the-distribution-modulo-one-small-prime)
the upper sieve on $q,mq-K$ gives
$$
          \ll H_K K/(mD L^2)
$$
choices, with an additional factor $1/r$ if one class of $q\bmod r$
is imposed. Indeed $r\in\mathcal R$ is coprime to $D$, the interval
has length comparable to $K/m\gg K^\delta$, and $Dr=K^{o(1)}$.
Thus the same sieve level $(K/m)^{1/3}$ absorbs every rounding
error. Omitting the primes dividing $D$ changes the local
product by a bounded factor. The two harmonic bounds for $m$ in
that estimate apply unchanged to all $r\le2L^{10}$, since
$\ln r=o(\ln K^\delta)$. As $2a_e=\varphi(m)(q-1)$, either
$r\mid\varphi(m)$ at harmonic cost $O(1/r)$ or a single class of
$q$ is required. This proves (2).

## 2. Eliminating the unknown label

For $1\le j\le T$ put
$$
       B_j(e)=W(n)-W(n-j)\bmod M,\qquad
       C_j(e)=\sum_{i=0}^{j-1}2^i a_{e-i}.
$$
Iteration of the label recurrence gives
$$
           2^j B_j(e)\equiv(2^j-1)W(n)+C_j(e)\pmod M.
$$
Fix $e,e'\in\mathcal E$ and use $\Delta$ for the difference of
their values. Call $j$ close if $\Delta B_j$ has an integer
representative $t_j$ with $|t_j|\le K$. For any two close gaps
$j,k$ we have the **integer** equality
$$
 (2^k-1)(2^j t_j-\Delta C_j)=(2^j-1)(2^k t_k-\Delta C_k).
                                                               \tag{5}
$$
Indeed eliminating $\Delta W$ gives a congruence, and each
side has size at most $3K\,2^{2T}$ since $|\Delta C_j|\le2K\,2^j$.
Our lower bound on $M$ makes their difference smaller than $M$.

For each $r\in\mathcal R$ we have $\Delta C_j\equiv\Delta a_e\bmod r$
by (2), where $\Delta a_e=a_e-a_{e'}$. Thus if $r\nmid\Delta a_e$,
all close gaps with $r\mid t_j$ lie in a **single** class
modulo $\operatorname{ord}_r(2)$. This follows by reducing (5)
when both $t_j,t_k$ are divisible by $r$. No label modulo the
power of two was directly reduced modulo an odd prime.

## 3. Nonzero and zero differences

Use $G(t)=\prod_{r\mid t,\ r>2\ {\rm prime}}(1-2/r)^{-1}$
for $t\ne0$. Then
$$
  \sum_{e,e'\in\mathcal E}\sum_{\substack{1\le j\le T\ {\rm close}\\ t_j\ne0}}
                        G(t_j)\ll T N^2 .                      \tag{6}
$$
For primes above $Y$ the product is bounded uniformly. Up to
$L^2$ this follows from Mertens' product since $\ln(L^2)/\ln Y=20$.
Above $L^2$ use the size bound $|t_j|\le K$. Insert the primes
up to $Y$ in increasing order as in the
[earlier energy estimate](six-count.md#4-combining-two-triples).
The increase at $r$ is at most $O((\ln r)^2/r)$ when $r\mid t_j$.
The fraction of triples $(e,e',j)$ where $j$ is close and
$r\mid t_j$ is at most
$$
            O(1/r)+1/T+1/\operatorname{ord}_r(2)
$$
by (2) and (5). The first contribution is summable after
weighting. The second contributes $O((\ln Y)^2/T)=O(1)$ by
partial summation over primes. For the third use
$$
             \sum_{r>2\ {\rm prime}}
                   \frac{(\ln r)^2}{r\operatorname{ord}_r(2)}<\infty .
$$
Indeed on $[R,2R)$ the primes of order below $R^{1/3}$ divide
$\prod_{j\le R^{1/3}}(2^j-1)$, giving $O(R^{2/3})$ possibilities.
The other primes contribute $O((\ln R)^2/R^{1/3})$ even counting
all integers. This proves (6).

For each $j$ delete all classes of $B_j$ of size greater than
$N/L^2$, and let $\mathcal E_j$ be the endpoints left.
At most $L^2$ classes are deleted at each gap. A class deleted
at $j$ and another at $k\ne j$ have intersection of size
$O(N/L^{10})$. For two members of the intersection both
$t_j=t_k=0$, so (5) and the order of $2\bmod r_*$ give equal
$a_e\bmod r_*$, and (2) bounds the size. Consequently the sum
over gaps of the deleted sizes is at most
$N+O(T^2 L^4 N/L^{10})$, by bounding the union by $N$ and
adding all pairwise overlaps. In particular
$$
 \sum_{j\le T}|\mathcal E_j|\ge(T-2)N,\qquad
 \#\{(e,e')\in\mathcal E_j^2:B_j(e)=B_j(e')\}\le N^2/L^2 .
                                                               \tag{7}
$$

## 4. Adding a three-column value

If the even difference set has size at least $K$, its differences
already suffice for the all-even count. Adjoining one available
odd position gives the odd count. Otherwise use
[the doubling argument](six-count.md#1-removing-a-doubled-label-in-a-group-of-arbitrary-dyadic-order)
as in [the two-triple construction](six-count.md#4-combining-two-triples).
We obtain $\asymp K/L$ prime endpoints $f\in(2.6K,2.9K)$ with
$(f-1)/2$ represented by three signed even columns, avoiding any
particular two positions in the first interval on demand.

At each $j$ count the expressions
$$
                 B_j(e)+(f-1)/2\bmod M,\qquad e\in\mathcal E_j .
$$
By (7) some $j$ has $|\mathcal E_j|\ge N/2$ and inner sum in (6)
over $e,e'$ at most $O(N^2)$, since the first condition fails
for at most four gaps. Fix such a $j$. A collision forces a close
difference with $f'-f=2t_j$. When $t_j\ne0$ the prime pair upper
bound gives $O(KG(t_j)/L^2)$ choices of $(f,f')$. When $t_j=0$
there are $O(K/L)$ choices. By (6) at our selected gap and (7)
there are $O(KN^2/L^2)$ collisions among $\gg KN/L$ expressions.
Cauchy–Schwarz gives $\gg K$ distinct residues. We used the
positive position $n$, the negative even position $n-j$ and three
additional even positions. This proves both forms of (1).
