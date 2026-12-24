# Shifted totient ratios and the two separate cancellations

At gap two an exact return means
$$
          2\varphi(n)-\varphi(n-1)
                =2\varphi(n-2)-\varphi(n+1).
$$
The [four-prime family](gap-two-return.md) makes both sides zero.
The [count of all other returns](short-return-count.md) has an
upper bound of $X/(\ln X)^{5-o(1)}$. Here we give a much smaller
bound when both sides vanish separately.

## 1. Statement

Let $a,b$ be fixed positive integers and $h$ a nonzero integer. Write
$f(m)=\varphi(m)/m$. A solution of
$$
                 a\varphi(n)=b\varphi(n+h)                      \tag{1}
$$
is called diagonal if it admits a representation
$$
  n=u p,\qquad n+h=v q,\qquad v-u=h,\qquad a f(u)=b f(v),       \tag{2}
$$
with primes $p,q$ satisfying $p\nmid u$, $q\nmid v$.
Indeed then $u(p-1)=v(q-1)$, giving (1) by multiplicativity.

**Claim.** Put $L=\ln X$, $B=\ln L$ and $H=L\ln B/B$.
Uniformly in $1\le |h|\le X/2$, the number of solutions
of (1) in $[X,2X]$ outside (2) is
$$
                        \le X\exp(-(1-o(1))H).                  \tag{3}
$$
The [large sieve refinement](shifted-large-sieve.md) replaces
the constant $1$ in (3) by $3/2$ throughout the same range of
shifts. A [further estimate](shifted-pascadi.md) gives $13/8$
for fixed shifts. All three upper bounds apply to *all* solutions of
$\varphi(n)=\varphi(n+1)$ since (2) would require $u$ and
$u+1$ to have the same prime support. Equal Euler products
have the same support by taking the largest prime in the
symmetric difference after cancelling the common factors.
This excludes (2) for every odd $h$ when $a=b$.

For comparison, see
[Graham, Holt and Pomerance on equal shifted totients](https://math.dartmouth.edu/~carlp/phi.pdf)
and [Li, Corollary 1.5](https://arxiv.org/pdf/2606.23681#page=3).
The latter gives the unit-shift bound
$X\exp(-(1/2-o(1))\sqrt{LB})$. The use of a small-prime part
of a totient is also related to
[Banks, Friedlander, Pomerance and Shparlinski](https://arxiv.org/abs/1809.01214).
This is a working proof. It uses none of these quantitative
bounds as an input.

The idea is to factor each argument into a bounded number of
coprime pieces. Unless the largest primes already permit counting
via the complementary factors, every pair of pieces across the
two sides has product at most $X^{1+\delta}$ for small fixed
$\delta$. The large primes of the common totient must concentrate
enough on one such pair to pay for the rounding loss in the Chinese
remainder theorem. If a single prime consumes almost the whole
range on one side, a linear equation for the other totient
provides a separate count.

## 2. Most totients retain a large part above a logarithmic cutoff

Fix $0<\epsilon<1/10$ throughout the proof. Write
$$
               y=L^{1+\epsilon},\qquad
               \sigma=\frac{(1-\epsilon)\ln B}{(1+\epsilon)B}.
$$
Write $m_{\le y}$ for the entire part of $m$ supported on primes
at most $y$, and $m_{>y}=m/m_{\le y}$. Write $\omega(m)$ for
the number of distinct prime factors and $\Omega(m)$ for the
number counted with multiplicity. Discard integers $m\le 3X$ with
$$
     \omega(m)>N=\lceil 3H/B\rceil
         \quad\text{or}\quad
                  \varphi(m)_{\le y}\ge X^{1-\epsilon}.         \tag{4}
$$
The number discarded is at most
$$
 X\exp\left(-\left(\frac{(1-\epsilon)^2}{1+\epsilon}-o(1)\right)H\right).
                                                                    \tag{5}
$$

For the first condition use $z=\sqrt L$ and expand
$z^{\omega(m)}$ as a divisor sum with squarefree weights
$(z-1)^{\omega(d)}$. Its sum over $m\le3X$ is at most
$$
             3X\prod_{\ell\le3X}(1+(z-1)/\ell)
                         \le 3X\exp(O(zB))
$$
by Mertens' estimate. Products over $\ell$ run over primes.
Division by $z^N$ gives $X\exp(-(3/2-o(1))H)$.

For the second condition let $G(m)=(\varphi(m)_{\le y})^\sigma$,
a nonnegative multiplicative function. First,
$$
 \begin{aligned}
 S_0=\sum_{p^j\le3X,\ j\ge1}\frac{G(p^j)}{p^j}
 &\ll \sum_{p\le3X}\frac{((p-1)_{\le y})^\sigma}{p}\\
 &\le\sum_{d:\ d=d_{\le y}}d^\sigma
         \sum_{\substack{2\le r\le3X\\ r\equiv1\bmod d}}\frac1r\\
 &\ll L\prod_{\ell\le y}(1-\ell^{\sigma-1})^{-1}
      \le L\exp(o(B)).
 \end{aligned}                                                     \tag{6}
$$
Indeed higher powers cost a geometric factor bounded by
$(1-2^{\sigma-1})^{-1}$. In the second line retain at least
$d=(p-1)_{\le y}$ and allow all integers $r$. In the last
line use $\ell^\sigma\le B^{1-\epsilon}$ and
$\sum_{\ell\le y}1/\ell=O(\ln B)$.

Restricting to $\omega(m)\le N$ now matters. Each $m$ with
$s$ distinct prime factors occurs in $s!$ orders of its prime
power components. Ignoring the product cutoff after taking out
$3X$ gives
$$
     \sum_{\substack{m\le3X\\\omega(m)\le N}}G(m)
          \le 3X\sum_{s=0}^N S_0^s/s!\le X\exp(o(H)).
$$
For the last inequality use a majorant $S_*\ge L$ from (6)
with $\ln S_*=B+o(B)$. The sum is at most
$(N+1)(e S_*/N)^N$, and $\ln N=B+o(B)$.
Dividing by $X^{(1-\epsilon)\sigma}$ proves (5).

## 3. Divisors shared between two pieces

Let $1<d\le3X$ have every prime factor greater than $y$. Then
$$
 \sum_{\substack{V\le3X,\ \omega(V)\le N\\d\mid\varphi(V)}}
          \frac1V
        \le X^{o(1)} d^{-\epsilon/(1+\epsilon)}.                \tag{7}
$$
To see this, for any positive integer $e$ we first have
$$
                \sum_{\substack{p^j\le3X\\e\mid\varphi(p^j)}}
                    p^{-j}\ll L/e .
$$
For $p\nmid e$ we need $p\equiv1\bmod e$, so the sum is
bounded by twice a harmonic progression sum starting at $1+e$.
If $p\mid e$, the prime $p$ must be the largest prime factor of
$e$, since all other factors divide $p-1$. For this one $p$,
the smallest allowed $p^j$ is at least $e$, and the remaining
geometric series costs at most $2/e$.

For $s=\omega(V)$ take an ordered list of its prime power
components. Assign each of the $\Omega(d)$ labelled prime
occurrences to a component supplying it in its totient. A valid
assignment exists by multiplicativity, including for repeated
primes. There are at most $s^{\Omega(d)}$ assignments. If the
assigned products are $e_1,\ldots,e_s$, the sum of reciprocal
products for this assignment is at most $(CL)^s/d$, allowing
all component choices independently. Consequently the left
side of (7) is bounded by
$$
    \sum_{s=1}^N s^{\Omega(d)}(CL)^s/d
    \le \exp(o(L))d^{-1+1/(1+\epsilon)}
$$
since $N\ln(CL)=o(L)$, $N\le L$ and
$\Omega(d)\le\ln d/((1+\epsilon)B)$.

Fix $\eta>0$ and $0<\delta<\eta\epsilon/(1+\epsilon)$.
There is a power saving in the count of $n$ in (1) after
excluding (4) on both sides, if we can find
$$
 U\mid n,\qquad V\mid n+h,\qquad UV\le X^{1+\delta},\qquad
        \gcd(\varphi(U),\varphi(V))_{>y}\ge X^\eta .            \tag{8}
$$
First discard $\gcd(n,n+h)>X^\delta$. This costs at most
$O(X^{1-\delta}\tau(|h|))=X^{1-\delta+o(1)}$ since the gcd
divides $h$ and we can count multiples of every such divisor.
Here $\tau$ is the divisor count. For given $U,V$ the Chinese
remainder theorem now costs at most
$1+2X\gcd(U,V)/(UV)\ll X^{1+\delta}/(UV)$ possibilities.
At fixed $U$ the common part in (8) is one
of at most $X^{o(1)}$ divisors $d$ of $\varphi(U)$ by the
ordinary divisor bound. For each such choice sum over $V$ by
(7), then over $U$ with harmonic weight. The count is at most
$$
              X^{1+\delta-\eta\epsilon/(1+\epsilon)+o(1)}.     \tag{9}
$$

## 4. Large primes and the complementary factors

Let $p,q$ be the largest prime divisors of $n,n+h$ respectively,
and put $u=n/p$, $v=(n+h)/q$. Interchange the sides, changing
$h$ to $-h$, if necessary so that $p\ge q$. Both arguments
lie in $[X/2,3X]$ for large $X$.

Discard integers on either side divisible by a prime power
$r^j>X^{.1}$ with $j\ge2$. This costs $O(X^{.95}\ln X)$.
Indeed for each $j\le\log_2(3X)$ the reciprocal sum is at most
$X^{-.1}+\int_{X^{.1/j}}^\infty t^{-j}\,dt\ll X^{-.05}$,
even allowing integer bases.

Whenever $p\nmid u$ and $q\nmid v$, we have the two equations
$$
       vq-up=h,\qquad
       a\varphi(u)(p-1)=b\varphi(v)(q-1).
$$
For fixed $u,v$ they determine $p,q$ uniquely unless the
solution is diagonal. Indeed in $p-1,q-1$ the first right side
becomes $h+u-v$. Proportional left sides require $a f(u)=b f(v)$
and consistency then gives $v-u=h$. Outside (2), pairs with
$uv\le R$ therefore cost $O(R\ln(2R))$ under these coprimalities.

First dispose of $p>X^{.9}$. Here $u\le3X^{.1}$ and $p\nmid u$.
If $q>X^{1/3}$, we also have $q\nmid v$ and the preceding
count applies with $R=9X^{.1+2/3}$. Otherwise write $m=n+h$.
At fixed $u$ the equation is
$$
           bu\varphi(m)=a\varphi(u)(m-h-u).                     \tag{10}
$$
If $h+u=0$ then $u$ and $f(m)$ are fixed at this shift, so
all such $m$ have one fixed prime support. This gives only
$X^{o(1)}$ possibilities uniformly. Indeed any support has
$s=O(L/B)$ primes by the factorial bound $s!\le3X$. Their
positive exponents sum to $O(L)$, giving at most
$\binom{\lceil 3L\rceil}{s}=\exp(o(L))$ lists.

For $h+u\ne0$, take a divisor $D$ of $m$ in
$[X^{1/3},X^{2/3}]$, which exists by multiplying prime factors
one at a time up to the first crossing. Put $m=Dw$.
Since $\varphi(D)\mid\varphi(m)$,
$$
           a\varphi(u)Dw\equiv a\varphi(u)(h+u)
                                 \pmod{bu\varphi(D)} .
$$
If soluble the gcd of the coefficient and the modulus divides
the nonzero right side, hence divides $a\varphi(u)\gcd(D,h+u)$.
Thus $w$ lies in one progression of modulus at least
$$
     \frac{bu\varphi(D)}{a\varphi(u)\gcd(D,h+u)}
                 \gg_{a,b} \frac{\varphi(D)}{\gcd(D,h+u)} .
$$
For $M=h+u\ne0$, summing $\gcd(D,M)$ over $T\le D<2T$
costs at most $2T\tau(|M|)$ by summing the divisors of $|M|$
over their multiples. Hence for fixed $u$ the count is at most
$$
 \ll_{a,b} \sum_{X^{1/3}\le D\le X^{2/3}}
             \left(1+\frac{X\gcd(D,h+u)}{D\varphi(D)}\right)
       \le X^{2/3+o(1)}
$$
by dyadic summation, $\varphi(D)=D^{1-o(1)}$ and
$|M|\le 2X$. There are $O(X^{.1})$ choices of $u$.
This treats $p>X^{.9}$.

We can now assume $p,q\le X^{.9}$. If $pq>X^{1+\delta}$,
then both primes exceed $X^{.1}$ and occur only once.
The complementary count with $R=9X^{1-\delta}$ applies.
Thus, at a power saving outside (2), we have reduced to
$$
                 q\le p\le X^{.9},\qquad pq\le X^{1+\delta}.    \tag{11}
$$

## 5. Finding compatible pieces

Set $\eta=\epsilon/2000$ and $\delta=\eta\epsilon/3$.
Assuming (11), put
$$
          C_1=\max(\sqrt X,p),\qquad C_2=X^{1+\delta}/C_1 .
$$
Both capacities are at least $X^{.1}$. Every full prime power
component of the first argument is at most $C_1$, and of the
second at most $C_2$. For primes occurring once this follows
from (11), and for the others from the prime power exclusion.

On each side partition the prime power components greedily,
in any order, ending a piece just before the next component
would make it exceed the capacity. We obtain
$$
           n=\prod_i U_i,\qquad n+h=\prod_j V_j
$$
with pairwise coprimality on each side and at most 24 pieces
per side. Indeed the product of each consecutive pair of
pieces exceeds $X^{.1}$, whereas the whole product is at most
$3X$. Every pair $U_i,V_j$ has product at most $X^{1+\delta}$.

For large $X$ every prime factor of $ab$ is at most $y$.
By (1), multiplicativity and the exclusions (4),
$$
         \prod_i\varphi(U_i)_{>y}
           =\prod_j\varphi(V_j)_{>y}
           =\varphi(n)_{>y}\ge X^{\epsilon/2}.
$$
Here $\varphi(n)\ge X^{1-o(1)}$. Match the occurrences of
each prime on the left bijectively to its occurrences on the
right. The matched product for each pair $i,j$ divides
$\gcd(\varphi(U_i),\varphi(V_j))_{>y}$. The product over all
pairs is at least $X^{\epsilon/2}$, so some pair satisfies
(8) with our choice of $\eta$.

Thus (9) and Section 4 give power savings for fixed $\epsilon$.
The cost (5), applied twice, dominates them. Taking $\epsilon$
arbitrarily small proves (3).

## 6. Application to gap two

Suppose
$$
           2\varphi(n)=\varphi(n-1),\qquad
           2\varphi(n-2)=\varphi(n+1).                          \tag{12}
$$
Apply (3) twice with $a=2,b=1$ and offsets $-1,3$. Outside
$X\exp(-(1-o(1))H)$ exceptions both identities are diagonal.
Changing the lower endpoint by two does not affect this bound.

For each offset, the largest odd prime in the multipliers $u,v$
of (2) must be shared, since otherwise it persists in just one
denominator of $2f(u)=f(v)$. For offset $-1$ this excludes all
odd primes, and $u-v=1$ forces $(u,v)=(2,1)$. In particular
$n=2r$ with $r$ prime, so $4\mid n-2$ for large $n$.

At offset three there can be no odd prime other than three.
It divides both multipliers or neither. Without three the
smaller multiplier must be even by the slope equation and
the larger one would have to be one. With three, the slopes
and parity force $u=2^\alpha 3^\gamma$, $v=3^\beta$ with all
exponents positive. Hence
$$
            2^\alpha 3^{\gamma-1}+1=3^{\beta-1}.
$$
We have $\gamma=1$, and $\alpha\ge2$ since $4\mid n-2$ and
the prime cofactor of $u$ is odd by (2). Now $\beta-1$ is
even, and factoring $3^{\beta-1}-1$ into two powers of two
differing by two gives $\beta=3,\alpha=3$.

Consequently the only simultaneous diagonal at large $n$ is
$$
            (n,n+1,n-2,n-1)=(2r,27q,24p,s)
$$
with all four cofactors prime. This is exactly the
[gap-two family](gap-two-return.md#1-two-separate-cancellations).
In particular (3) bounds **all** hits of (12) outside that
family. This is an upper bound. It leaves open whether the
exceptional hits, or the family itself, recur infinitely often.

## 7. Other gaps and a finite check

For $v=n-g$, $2\le g\le X/3$, the same argument with shifts
$1-g$ and $1+g$ shows that all but $X\exp(-(1-o(1))H)$
solutions of
$$
                2\varphi(n)=\varphi(v+1),\qquad
                2\varphi(v)=\varphi(n+1)
$$
per gap have both representations (2). For the second equation
the proof of (3) applies directly with $n$ replaced by $v$ on this translated
interval. It only uses that both arguments are in $[X/2,3X]$
and the interval has length $O(X)$.

For any diagonal of $2\varphi(w)=\varphi(w+h)$, the relation
$2f(u)=f(v')$ between the two multipliers forces exactly the
same odd prime support by the largest unmatched prime argument.
Then $u$ is even and $v'$ odd, so $h$ is odd. In particular,
for odd $g\ge3$ the estimate bounds **all** simultaneous
cancellations. For every fixed $0<\rho<1$ even the union over
odd $g$ up to $\exp(\rho H)$ therefore costs at most
$X\exp(-(1-\rho-o(1))H)$ centers. These arguments concern
the two separate equations only.

For $101\le n\le10^8$ the [list outside the family](experiments/adjacent/returns/outside.tsv)
has 84 gap-two returns. Its last column is $2\varphi(n)-\varphi(n-1)$.
Seven rows satisfy (12). Among the 33 strict rows, the following
three satisfy (12), with $d=(\varphi(n)-\varphi(n-2))/2$.

| $n$ | $d$ | $K$ | Levels |
|---:|---:|---:|---|
| 566414 | 68163 | 188812 | 2, 1, 4 |
| 4774598 | 403089 | 1591552 | 2, 1, 4 |
| 5369018 | 451374 | 1789728 | 4, 2, 6 |

For example $5369018=2\cdot2684509$ and $5369017$ is prime.
The other equation comes from
$5369019=3\cdot233\cdot7681$ and
$5369016=24\cdot349\cdot641$.
The [checker](experiments/adjacent/returns/check.py) verifies
the totients, all three levels and odd pairing at the same two
positions for **every** row independently by trial division.
From the repository root run

~~~sh
cd experiments/adjacent/returns
c++ -std=c++17 -O3 -Wall -Wextra short.cpp -o /tmp/erdos249-shortscan
/tmp/erdos249-shortscan --outside | cmp - outside.tsv
python3 -B check.py
~~~
