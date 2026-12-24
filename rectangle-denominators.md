# Denominators after combining transposed rectangles

Can a sum of the [two signs](strict-rectangles.md), taken before
the final sign comparison, cancel the large denominators? There
are two obstructions.

* If the net coefficient is nonzero, even signed combinations
  of rectangles of comparable sides retain the full
  [multiplication-table order](mersenne-denominator.md) of
  denominator growth.
* Even at net coefficient zero the transposed family retains at
  least a cubic number of denominator bits up to logarithms, unless
  the coefficients cancel separately at every size and orientation.
  This power is sharp.

The bounds allow different centers and gaps in every summand.
They concern exact cancellation in the rational numbers.
They do not exclude small nonzero centered residues.

## 1. Results

For positive integers $A,D$ let
$$
 W(A,D)=\sum_{d\le D}\frac{\mu(d)2^d}{(2^d-1)^2}
          -\sum_{a\le A,\ d\le D}\frac{\varphi(a)\mu(d)}{2^{ad}-1}.
$$
Write $\operatorname{den}$ for the positive reduced denominator.
It is odd here, so integer translations, centering modulo one
and multiplication by a common nonnegative power of two leave
it unchanged. Use
$$
 \Delta=1-\frac{1+\ln\ln 2}{\ln 2},\qquad
 F(Y)=(\ln Y)^\Delta(\ln\ln Y)^{3/2}.
$$

**Comparable rectangles.** Fix $0<\alpha<\beta$ and
$0\le\eta<\alpha^2$. For integer weights $\lambda_{A,D}$ on
$\alpha Y\le A,D\le\beta Y$ satisfying
$$
          \sum_{A,D}\lambda_{A,D}\ne0,\qquad
          \sum_{A,D}|\lambda_{A,D}|\le 2^{\eta Y^2},
$$
one has, uniformly for large $Y$,
$$
 \log_2\operatorname{den}\left(\sum_{A,D}\lambda_{A,D}W(A,D)\right)
                        \asymp_{\alpha,\beta,\eta} Y^4/F(Y).    \tag{1}
$$

**Transposed rectangles.** For odd squarefree $u$ put
$$
 W_u^+=W(2u-1,u-1),\qquad W_u^-=W(u-1,2u-1)
$$
using $u>1$. Take any nonzero finitely supported integer weight
system $\lambda_u^\pm$, and let $y$ be the largest index with
at least one nonzero weight. There is an absolute $c>0$ such
that for large $y$,
$$
 \begin{aligned}
 \log_2\operatorname{den}\left(
        \sum_u (\lambda_u^+W_u^++\lambda_u^-W_u^-)\right)
 \ \ge\ \frac{c y^3}{\ln y\,\ln\ln y}
                 -\log_2(|\lambda_y^+|+|\lambda_y^-|).          \tag{2}
 \end{aligned}
$$
There is no bound required on any earlier weight.

**Varying shifts.** Take any integer combination of the centered
residues from [the strict test](strict-rectangles.md#1-the-test)
at one scale $X$, with total absolute coefficient at most $2^X$.
For each occurrence include its own factor
$H=2^{n-2}-2^{v-2}$ in its weight, then divide all weights by
$2^{\lceil 2.4X\rceil-2}$ and collect equal rectangles. These
are integers of total absolute value at most $2^{1.3X}$.
All sides lie in $[1.2\sqrt X,4\sqrt X]$ eventually. The denominator
is the same as that of the original combination. Thus if the
collected weights have nonzero total, (1) gives
$\asymp X^2/F(\sqrt X)$ bits. Whenever at least one collected weight
is nonzero,
(2) gives $\gg X^{3/2}/(\ln X\,\ln\ln X)$ bits.

In particular no such nontrivial combination can be a dyadic
rational. For example, at total absolute coefficient $2^{.3X}$
the [error bound](strict-rectangles.md#3-opposite-errors) still gives
$2^{-.009X}$ by the triangle inequality. This bound does not stay
small on clearing a denominator with $X^{3/2-o(1)}$ bits.
The larger coefficient allowance $2^X$ in the denominator
argument requires no small-error conclusion.

## 2. Surviving orders

For a combined sum, write $C_m$ for the collected coefficient
of $1/(2^m-1)$ in the second sum defining $W$, before its minus
sign. Define
$$
        H_m=\prod_{\operatorname{ord}_p(2)=m}
                       p^{v_p(2^m-1)}
$$
over odd primes. These products are pairwise coprime and
$\log_2 H_m=\varphi(m)+O(\ln(2m))$ by the
[cyclotomic calculation](mersenne-denominator.md#1-cancellation-at-each-order).
If $m$ exceeds every active side and
$C_{km}=0$ for all $k\ge2$, then
$$
           H_m/\gcd(H_m,C_m)\mid
                      \operatorname{den}\left(\sum\lambda_{A,D}W(A,D)\right).
                                                               \tag{3}
$$
Indeed at a prime of order $m$, among the Mersenne denominators
only multiples of $m$ can contribute. None of the squared
denominators has index this large.

## 3. The common part of comparable rectangles

For the upper bound in (1), the divisor indices of all products
$ad$ lie in the multiplication table of side $\lfloor\beta Y\rfloor$.
Taking the product of $\Phi_j(2)^2$ over that table clears every
denominator by cyclotomic factorization. The
[table bound of Ford](https://arxiv.org/pdf/math/0607473#page=1)
and $\log_2\Phi_j(2)\ll j$ give the result.

Choose constants $0<l<r<\alpha$ with $l^2>\eta$. We need
$\gg Y^2/F(Y)$ squarefree products $j$ satisfying all of the
following for a fixed $\epsilon>0$.

* They have exactly one factorization $j=ab$ up to order with
  both factors at most $\beta Y$.
* These factors lie in $(lY,rY]$ and have unequal totients.
* $\varphi(j)>(\eta+\epsilon)Y^2$.

Here are the details extending the
[isolated-divisor construction](mersenne-denominator.md#2-the-order-of-growth).
Take a sufficiently large fixed $P_0>\max(3,\beta r/l^2,\beta/l)$.
For squarefree $f\le Y^{1/10}$ supported on primes above $P_0$,
let $I(f)$ count divisors $d$ with no other divisor in
$(d/P_0,P_0d]$. By
[Ford, equation (5.5), page 395](https://arxiv.org/pdf/math/0401223#page=29)
with $g=1$, $\alpha$ there equal to $1/10$, $y=Y$ and
$\sigma=\eta$ there equal to $\ln P_0$,
$$
                V=\sum_f I(f)/f \gg_{P_0}(\ln Y)^2/F(Y).
$$
The fixed positive parameter is in the stated range for large
$Y$. For $p\nmid b$ we have $I(pb)\le 2I(b)$ by separating the
two kinds of divisors. Hence
$$
          \sum_f\frac{I(f)}f\sum_{p\mid f}\frac1p
                            \le 2V\sum_{p>P_0}\frac1{p^2}.
$$
Choose $\epsilon>0$ with $\eta+3\epsilon<l^2$, and $P_0$
large enough that at least half this mass has
$l^2\varphi(f)/f>\eta+2\epsilon$. This uses
$\varphi(f)/f\ge1-\sum_{p\mid f}1/p$.

For each retained $f$ and counted $d$, write $e=f/d$ and take
distinct primes $p,q$ with
$$
     lY<dp,eq\le rY,\qquad \varphi(dp)\ne\varphi(eq).
$$
Both primes exceed $lY^{9/10}$, and the inequality removes
at most one $q$ per $p$. The prime number theorem gives
$\gg Y^2/(f\ln^2Y)$ choices uniformly. Then $j=fpq$ has
the required totient. Any factorization under consideration
separates $p,q$, hence has a factor $pd'$ with $d'\mid f$.
Since $l^2Y/\beta<pd'\le\beta Y$, the ratio $d'/d$ is
strictly between $1/P_0$ and $P_0$. Therefore $d'=d$.
The two large primes are identifiable and the factorization
is unique up to order, so each $j$ was counted at most twice.
This proves the supply.

For each such $j=ab$ we have
$$
    C_j=(\varphi(a)\mu(b)+\varphi(b)\mu(a))
                                 \sum_{A,D}\lambda_{A,D}\ne0 .
$$
The two factors fit every rectangle. Take the **largest multiple**
$m=kj$ with $C_m\ne0$. Here $k\le\beta^2/l^2$ and hence each
$m$ arises only a bounded number of times. We have
$\varphi(m)\ge\varphi(j)$ and
$|C_m|\ll_\beta Y^3 2^{\eta Y^2}$ by summing absolute weights.
Thus (3) gives at least $\epsilon Y^2/2$ denominator bits per
distinct $m$ for large $Y$. Multiplying the coprime contributions
proves (1).

## 4. Separating the two orientations at the largest index

Let $s$ be the previous odd squarefree integer before $y$.
The [density of odd squarefree numbers](strict-rectangles.md#1-the-test)
gives $s/y\to1$. Write $a=\lambda_y^+$ and $b=\lambda_y^-$.

First suppose $a\ne b$. Choose primes $.91s<q<.98s$ and put
$m=2sq$. For large $s$, $q$ cannot divide $s$ since
$1<s/q<2$. The only factorizations contributing in either
orientation are $(2s,q),(2q,s)$ and their transposes, all
at $y$. Indeed $3q>2y$ and $2q>y$, so the factor containing
$q$ is $q$ on the short side or $2q$ on the long side.
In the first case the partner is $2s$, and in the second case
the partner is $s$. Both require an index strictly greater
than $s$. Also $2m>2y^2$, excluding higher multiples.
The totients at $s,2s$ agree and the Möbius signs are opposite,
as they are at $q,2q$. Thus
$$
          C_m=(\mu(s)(q-1)-\varphi(s))(a-b).
$$

When $a=b\ne0$, take primes $1.8s<q<1.95s$ and put $m=sq$.
Here $q>y$ and $2q>2y$, so the only possible factorization is
$(q,s)$ and its transpose. Both fit at $y$, only there,
and again $2m>2y^2$. Hence
$$
                    C_m=(\mu(s)(q-1)-\varphi(s))a .
$$
In both cases drop the at most one prime where the first factor
is zero. The prime number theorem leaves $\gg y/\ln y$ orders
with $\varphi(m)=\varphi(s)(q-1)\gg y^2/\ln\ln y$.
The last estimate follows from Mertens' product bound through
$\ln s$, since there are $O(\ln s/\ln\ln s)$ larger prime
divisors of $s$.

Now multiply (3) over these orders. The first factors of the
$C_m$ cost $O(\ln y)$ bits each. The common nonzero factor,
either $a-b$ or $a$, costs at most $\log_2(|a|+|b|)$ bits
**in total** by coprimality. This proves (2).

Finally there are infinitely many odd $y$ with both $y$ and
$y-2$ squarefree. Among odd integers up to $T$ the fraction
excluded by odd prime squares is at most
$2\sum_{j\ge3}j^{-2}+O(T^{-1/2})<1$ by the union bound.
For such $y$, $W_y^+-W_{y-2}^+$ contains only $O(y)$ boundary
terms and two possible new squared denominators. All their
indices are $O(y^2)$, so its denominator has $O(y^3)$ bits.
This gives the asserted sharpness of the power in (2).
