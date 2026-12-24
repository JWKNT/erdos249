# A further half in the exponent for shifted totient ratios

Use the notation of [shifted ratios](shifted-ratios.md), in
particular $L=\ln X$, $B=\ln L$, $H=L\ln B/B$ and the diagonal
there. For fixed positive $a,b$, uniformly in $1\le |h|\le X/2$,
the number of nondiagonal solutions of
$$
              a\varphi(n)=b\varphi(n+h),\qquad X\le n\le 2X,
$$
is at most
$$
                      X\exp(-(3/2-o(1))H).                      \tag{1}
$$
In particular the same bound holds for the unit shift with
$a=b=1$, and for the exceptions in the separate cancellations
at gap two by [Section 6](shifted-ratios.md#6-application-to-gap-two).

For fixed $h$ a [three-factor estimate](shifted-pascadi.md)
improves the constant to $13/8$.

The extra saving comes from a divisor of $n+h$ just below
$\sqrt X$. We retain the scarcity of the possible values of $n$
and also nearly the full saving for this divisor. For characters
of small conductor this requires applying the large sieve to
**two small factors** of $n$. For larger conductors we instead
use two nearly equal factors.

## 1. The part supported on primes above a logarithmic cutoff

Fix $0<\epsilon<10^{-6}$, put $T=\sqrt\epsilon$, and take
$$
 y=L^{1+\epsilon},\qquad
 \sigma=\frac{(1-\epsilon)\ln B}{(1+\epsilon)B},\qquad
 N=\lceil 3H/B\rceil .
$$
Call a positive integer $m\le3X$ eligible if
$$
        \omega(m)\le N,\qquad \varphi(m)_{>y}\le X^\epsilon.
$$
Here the subscript $>y$ takes the whole part supported on
primes above $y$. Divisors of eligible integers remain eligible
since $u\mid m$ implies $\varphi(u)\mid\varphi(m)$.

For both $n,n+h$ the first condition holds outside
$X\exp(-(3/2-o(1))H)$ exceptions by the first estimate in
[Section 2](shifted-ratios.md#2-most-totients-retain-a-large-part-above-a-logarithmic-cutoff).
Among the remaining nondiagonal solutions the second condition
holds on both sides outside $O(X^{1-c_\epsilon})$ exceptions
for some $c_\epsilon>0$. Indeed the two parts above $y$ coincide
for sufficiently large $X$. If they exceed $X^\epsilon$,
[Sections 3–5](shifted-ratios.md#3-divisors-shared-between-two-pieces)
give the claimed power saving directly. In that argument the
second exclusion in (4) there is used only to lower-bound the
common part by $X^{\epsilon/2}$ in Section 5. Here the stronger
lower bound is already assumed in the case being discarded.

For a real $1\le U\le 3X$ write $\lambda(U)=\ln U/L$.
The count of eligible integers in $[U,2U)$ satisfies
$$
           \#\mathcal E(U)
                \le U\exp(-(\lambda(U)-4\epsilon-o(1))H) .      \tag{2}
$$
Indeed the moment argument of the same Section 2 gives
$$
  \sum_{m\le\min(2U,3X),\ \omega(m)\le N}
                (\varphi(m)_{\le y})^\sigma
          \le 2U\sum_{s=0}^N S_0^s/s!\le U\exp(o(H))
$$
uniformly, with exactly the same $S_0$ as in its (6).
For eligible $m\ge U$ we have
$\varphi(m)_{\le y}\ge U X^{-2\epsilon}$ by the elementary
totient lower bound. This proves (2).

## 2. Small prime factors and the choice of divisors

Outside a further power saving all prime factors of the two
eligible integers are at most $X^T$. Indeed every prime
$p>X^T$ dividing either must have $(p-1)_{>y}\le X^\epsilon$.
For $R\ge X^T$ the number of these primes in $[R,2R)$ is
at most
$$
  \sum_{b\le X^\epsilon}\ \sum_{d=d_{\le y},\ d\le 2R/b}1
     \le (2R)^{1/2}\sum_{b\le X^\epsilon}b^{-1/2}
                       \prod_{\ell\le y}(1-\ell^{-1/2})^{-1}
     \le R^{1/2}X^{\epsilon/2+o(1)},
$$
where the product is over primes. We used $p-1=bd$ and
$\sqrt y=o(L)$. Summing $O(X/p)$ over these primes suffices.

We may also require the product of all prime powers of $n+h$
on primes dividing $h$ to be at most $X^{2T}$. First exclude
$\gcd(n+h,h)>X^T$ by counting multiples of divisors of $|h|$,
at cost $O(X^{1-T}\tau(|h|))$. Next exclude
$(n+h)/\operatorname{rad}(n+h)>X^T$ at cost $O(X^{1-T/2})$.
Indeed the latter case gives a square divisor $j^2$ with
$j>X^{T/2}$ by rounding each exponent down to an even number.
The claimed product is at most this gcd times the radical
quotient.

Hence there is a divisor $d\mid n+h$, coprime to $h$, with
$$
                X^{1/2-2T}\le d\le X^{1/2-T}.
$$
Multiply prime factors outside $h$ one at a time, allowing
repetitions, until the lower threshold is met. Likewise write
$n=u v w z$ with
$$
   X^T\le u,v\le X^{2T},\qquad
   X^{1/2}\le uw\le X^{1/2+T},\qquad
   X^{1/2-T}\le vz\le 2X^{1/2}.
$$
First select $u,v$, then build $w$ until $uw\ge\sqrt X$.
All four factors and $d$ are eligible.

Group these five variables into dyadic intervals with lower
ends $U,V,W,Z,D$ respectively. There are $O(L^5)$ boxes.
Take only boxes meeting the indicated ranges, so
$UVWZ\asymp X$. We can now count all choices in the box
with the five eligibility restrictions, $(d,h)=1$, and
$$
                            uvwz\equiv-h\pmod d,                 \tag{3}
$$
dropping all other constraints.

## 3. Character estimate

We give the details to keep track of the smaller conductors.
For complex coefficients $c_j$ supported on $1\le j\le J$,
the elementary multiplicative large sieve is
$$
 \sum_{Q\le q<2Q}\sum_{\chi\bmod q}^{*}
   \left|\sum_j c_j\chi(j)\right|^2
       \ll (Q^2+J)\sum_j|c_j|^2,                                \tag{4}
$$
where the star takes primitive characters, including the
character of conductor one. For completeness put
$F(x)=\sum_j c_j e^{2\pi i j x}$. For primitive $\chi$,
$$
       \sum_{a\bmod q}\overline{\chi(a)} e^{2\pi i ja/q}
                 =\chi(j)\tau(\bar\chi),\qquad
                       |\tau(\bar\chi)|=\sqrt q .
$$
For units this follows by substitution with $\tau$ the sum
at $j=1$. For nonunits the sum vanishes by multiplying $a$
by a unit congruent to one modulo $q/(j,q)$ on which $\chi$
is nontrivial, which exists by primitivity. Parseval gives the
norm. Thus character orthogonality bounds the left side of
(4) by the sum of $|F(a/q)|^2$ at reduced fractions. These
points are spaced by at least $1/(4Q^2)$ on the circle.
Integrate $|F|^2$ on disjoint intervals of this length centered
at them. At each center its value is at most its interval
average plus the integral there of $2|F F'|$. Summing, using
Cauchy–Schwarz and Parseval, proves (4).

For each box, expand (3) by character orthogonality modulo $d$.
Bound each character term by its absolute value and group
according to primitive conductor $q\mid d$ in dyadic ranges
$Q\le q<2Q$. Since $(d,h)=1$ the character factor from the
target has modulus one. Use $1/\varphi(d)\ll L/D$.

For two of the character sums write their coefficients
$\alpha_m,\beta_l$, supported in $[M,4M)$ and $[J,4J)$ with
absolute values $\le K_0$. Below they are either individual
variables or products of two variables. Suppose the remaining
character sums have product at most $R_0$. For each fixed $q$
and primitive $\chi$ modulo $q$, the induced sums include
conditions $(m,d)=(l,d)=1$. Expand these by Möbius inversion,
using $r\mid d$, $s\mid d$ for the two conditions. The terms
with $(rs,q)>1$ vanish, and otherwise the first sum becomes,
up to a coefficient of modulus at most one,
$$
                        \sum_j\alpha_{rj}\chi(j)
$$
and similarly for $\beta_{sj}$. Put $t=[r,s]$, the least
common multiple. Thus $qt\mid d$. Suppose we have a bound
$$
   \#\{d\in\mathcal E(D):qt\mid d\}\le \frac D{qt} F_0            \tag{5}
$$
for all the $q,r,s$ at this step. The coefficient sequences
after inversion are independent of $d$.

For fixed $r,s$, Cauchy–Schwarz and (4) bound the sum over
$q,\chi$ of the absolute products by
$$
 \ll K_0^2
  \sqrt{(M/r+Q^2)(M/r)(J/s+Q^2)(J/s)}
 \ll K_0^2 MJ\sqrt{(1+Q^2/M)(1+Q^2/J)} .
$$
Only $r\le4M,s\le4J$ need be considered. Multiplying by
$R_0(L/D)D F_0/(Qt)$, we can sum over all $r,s$ since
$$
    \sum_{[r,s]\le 2D}1/[r,s]
         \le\sum_{t\le2D}\tau(t)^2/t\ll L^4 .
$$
The last inequality follows by bounding $\tau(t)^2$ by the
number of ordered factorizations of $t$ into four factors.
In total this conductor range contributes at most
$$
 \ll L^5 K_0^2 MJ R_0 F_0
       \left(\frac1Q+\frac1{\sqrt M}+\frac1{\sqrt J}
                         +\frac Q{\sqrt{MJ}}\right).            \tag{6}
$$

## 4. Two choices of variables

For $Q\le X^{T/3}$ use the two small variables, so $M=U$,
$J=V$, $K_0=1$. The remaining two variables have at most
$$
 R_0= WZ\exp(-(\lambda(W)+\lambda(Z)-8\epsilon-o(1))H)
$$
choices by (2). Here $qt\le 2X^{T/3}(4U)(4V)\le X^{5T}$
eventually. Every $d/(qt)$ in (5) is eligible, so (2) gives
$$
 F_0=\exp(-(1/2-8T-4\epsilon-o(1))H)
$$
since $D/(qt)\ge X^{1/2-8T}$. The parentheses in (6) are
bounded. As $\lambda(W)+\lambda(Z)\ge1-4T-o(1)$, the cost
of this range is
$$
                  \ll X\exp(-(3/2-12T-12\epsilon-o(1))H).      \tag{7}
$$
This includes the principal character.

For $Q>X^{T/3}$ pair the variables as $uw$ and $vz$, so
$M=UW$, $J=VZ$, $K_0\le X^{o(1)}$ by the ordinary divisor bound
and $R_0=1$. We may take $F_0=2$ by counting all multiples
of $qt$ in $[D,2D)$. Here $M,J\gg X^{1/2-T}$, $MJ\asymp X$,
$Q\le2D\le2X^{1/2-T}$, so (6) is $O(X^{1-T/3+o(1)})$.

Summing all boxes and conductor ranges costs $\exp(o(H))$.
All power savings are for fixed $\epsilon$. Combining (7) with
the exceptional sets and then taking $\epsilon$ arbitrarily
small proves (1).
