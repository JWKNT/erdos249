# The reduced denominator of the Mersenne square

Let $Q_Y$ be the positive reduced denominator of the
[finite square](mersenne-square.md)
$$
 B_Y=\sum_{a,d\le Y}\frac{\varphi(a)\mu(d)}{2^{ad}-1}.
$$
Write
$$
 N=Y^2,\qquad
 \delta=1-\frac{1+\ln\ln2}{\ln2},\qquad
 F(Y)=(\ln Y)^\delta(\ln\ln Y)^{3/2}.
$$

**Theorem.** Even after all cancellations,
$$
                  \log_2 Q_Y\asymp\frac{Y^4}{F(Y)}.               \tag{1}
$$
Already the primes for which the order of two is squarefree
and exceeds $Y^2/2$ give this order of magnitude. Orders with
any bounded number of prime factors contribute a vanishing
fraction. In particular the lower bound survives removal of
all terms with $ad\le Y$.

We first give a formula with additive error $O(Y^2\ln Y)$.
The last section shows a limitation for the continued fraction
test. The exact denominator and even the local numerator data at
all but one order allow either outcome.

## 1. Cancellation at each order

Collect the integer weights and define rational numbers
$$
 A_m=\sum_{\substack{ad=m\\a,d\le Y}}\varphi(a)\mu(d),\qquad
 C_j=\sum_{k\le N/j}\frac{A_{jk}}k .
$$
Then
$$
          \log_2 Q_Y=\sum_{\substack{j\le N\\C_j\ne0}}
                              \varphi(j)+O(N\ln(2N)).             \tag{2}
$$

For each $j$ let $H_j$ be the product of the full prime powers
in $2^j-1$ coming from primes $p$ of order $j$ for two.
These products are pairwise coprime. As in
[the denominator calculation for the Möbius square](mobius-square.md#7-the-predicted-denominator-has-a-definite-size),
$$
         H_j\mid\Phi_j(2),\qquad \frac{\Phi_j(2)}{H_j}\mid j,
         \qquad \log_2 H_j=\varphi(j)+O(\ln(2j)).                 \tag{3}
$$
Indeed an odd prime $p$ of order $j$ occurs in $\Phi_j(2)$
to the full exponent $v_p(2^j-1)$ and once more at each
cyclotomic index $jp^i$, $i\ge1$. This follows by summing
valuations over divisors using
$v_p(2^{jk}-1)=v_p(2^j-1)+v_p(k)$. The cyclotomic logarithm
differs from $\varphi(j)$ by $O(1)$ since
$\sum_{m\ge1}|\log_2(1-2^{-m})|<\infty$.

Orders $j\le Y$ can be ignored in (2) at cost $O(N)$.
Their $H_j$ together have $O(N)$ bits, and the possible excess
valuation at a prime $p$ of order $j$ is at most
$\lfloor\log_p(N/j)\rfloor$. The latter contributions together
cost at most $\log_2\operatorname{lcm}(1,\ldots,N)=O(N)$
by Chebyshev's estimate.

For $j>Y$ and $p\mid H_j$ we have $p>j>N/j$. Put
$v=v_p(2^j-1)$. Only multiples of $j$ contribute $p$ to the
denominator, and
$$
        (2^j-1)B_Y\equiv C_j\pmod {p^v}.
$$
This congruence in rationals with denominator prime to $p$
follows from
$(2^{jk}-1)/(2^j-1)\equiv k\bmod p^v$.
If $C_j=0$, no prime of $H_j$ survives. Otherwise the loss
from $H_j$ divides the numerator of $C_j$ in lowest terms.
Its absolute value is at most
$Y^3\operatorname{lcm}(1,\ldots,\lfloor N/j\rfloor)$,
since the sum of absolute weights in the square is at most
$Y^3$. Thus the cost over the larger orders is
$O(\sum_{Y<j\le N}(\ln(2N)+N/j))$. Together with (3)
this proves (2).

For $j>N/2$ there is an exact rule. Then $C_j=A_j$ and
$|A_j|\le Y\tau(j)=Y^{1+o(1)}<j$ for large
$Y$, by the elementary divisor bound. Thus either $A_j=0$
or every prime power of $H_j$ survives intact.

## 2. The order of growth

Every $j$ contributing to (2) divides a product $ad$ with
$a,d\le Y$. It is therefore itself a product of two positive
integers at most $Y$. By
[Ford's multiplication table estimate](https://arxiv.org/pdf/math/0607473#page=1)
there are $O(Y^2/F(Y))$ such products. Since $\varphi(j)\le N$
this proves the upper bound in (1).

For the lower bound take squarefree $a\le Y^{1/10}$ with
all prime factors $>3$. Call $d\mid a$ isolated if $d$ is the
only divisor of $a$ in $(d/3,3d]$, and let $I(a)$ count
these divisors. We use
[Ford, Annals of Mathematics 168 (2008), (5.5), p. 395](https://arxiv.org/pdf/math/0401223#page=29)
with $y=Y$, $\alpha=1/10$, $g=1$ and $\sigma=\eta=\ln3$.
Here $u=\eta/\ln Y$ and the fixed $\eta$ is in the required
range for all large $Y$. This gives
$$
                W=\sum_a\frac{I(a)}a\gg\frac{(\ln Y)^2}{F(Y)}.    \tag{4}
$$
At least half this mass has $\varphi(a)\gg a$ with an absolute
implied constant. Indeed $I(pb)\le2I(b)$ for $p\nmid b$, by
separating divisors according to divisibility by $p$. Hence
$$
 \sum_a\frac{I(a)}a\sum_{p\mid a}\frac1p
 \le 2W\sum_p\frac1{p^2}.
$$
Retain the terms with $\sum_{p\mid a}1/p$ bounded by a large
absolute constant and use $-\ln(1-1/p)\le2/p$.

For each retained $a$ and isolated $d$, put $e=a/d$. Choose
distinct primes $p,q$ with
$$
      4Y/5<dp\le Y,\qquad 4Y/5<eq\le Y,\qquad
                     \varphi(dp)\ne\varphi(eq).
$$
Both primes exceed $4Y^{9/10}/5$, so the last condition removes
at most one $q$ for each $p$. The prime number theorem gives
$\gg Y^2/(a(\ln Y)^2)$ choices uniformly.

Now $j=apq$ is squarefree and exceeds $16N/25$. Every
factorization into two factors at most $Y$ separates $p$ and
$q$, so it takes the form $pd',q(a/d')$ up to order.
The first factor lies in $(16Y/25,Y]$, whence
$16/25<d'/d<5/4$. Isolation gives $d'=d$. Consequently
$$
        A_j=\varphi(dp)\mu(eq)+\varphi(eq)\mu(dp)\ne0
$$
by the unequal totients. Each $j$ was counted at most twice,
as its two large primes are identifiable and the factorization
is unique up to order. Moreover $\varphi(j)\gg Y^2$.
Equation (4) now supplies $\gg Y^2/F(Y)$ such orders, each
giving $\gg Y^2$ bits by (3) and the exact rule. This proves (1).

## 3. How much do two primes supply?

For $j=pq>N/2$ with both primes $\le Y$ the weight is
$-(p+q-2)$ if $p\ne q$, and $-(p-1)$ if $p=q$. These are all
the products of two primes in this upper range that can occur
in the table. By the exact rule their total bit contribution is
asymptotic to
$$
 \frac{Y^4}{2(\ln Y)^2}\int_{1/2}^1 u
                  \int_{1/(2u)}^1 v\,dv\,du
       =\left(\frac3{32}-\frac{\ln2}{16}\right)
                            \frac{Y^4}{(\ln Y)^2}.
$$
Indeed the prime number theorem gives the integral by
approximating the domain by rectangles, with the diagonal
and the errors in replacing $\log_2 H_{pq}$ by $pq$
costing $O(Y^3)$.

More generally for fixed $k\ge1$ the number of integers up to
$Y$ with $\Omega(a)\le k$ is
$O_k(Y(1+\ln\ln Y)^{k-1}/\ln Y)$. Above $\sqrt Y$ remove
one prime exceeding $Y^{1/(2k)}$, count that prime by
Chebyshev's estimate and sum the reciprocals of products
of at most $k-1$ primes by Mertens' estimate. If an order
$j$ from the table has $\Omega(j)\le k$, so do both factors.
Squaring this count and multiplying by $N$ gives
$o(Y^4/F(Y))$ for their total bits, including the harmless
error of (2). This also holds with $\omega(j)\le k$ in place
of $\Omega(j)\le k$. In that case write each factor as a
squarefree integer times a powerful integer, possibly with
common factors. For powerful parts $b\le\sqrt Y$ use the
previous count at $Y/b$ and $\sum_b1/b<\infty$. The larger
parts cost $O(Y^{7/8})$ since
$\sum_b b^{-3/4}<\infty$, as is seen by writing
$b=s^2t^3$.

## 4. Where the critical jump would have to occur

Use $U_Y,P_Y,E'_Y,C$ from
[the two strips](mersenne-square.md#1-two-finite-strips), and put
$$
  d_Y=\operatorname{den}(U_Y+P_Y),\quad
  s=\min\{d>Y:\mu(d)\ne0\},\quad
  J_Y=\frac{2^{(Y+1)s}}{\varphi(Y+1)} .
$$
The [reduced denominator estimate for $U_Y$](mobius-square.md#7-the-predicted-denominator-has-a-definite-size)
gives $\log_2 d_Y=(C+o(1))N$, $C<.4285$, since $U_Y$ has
odd denominator and $P_Y$ has dyadic denominator at most $2^Y$.
We have $s=(1+o(1))Y$ by the positive asymptotic density of
squarefree integers. The first nonzero term of the corner gives
$$
               E'_Y=\frac{\mu(s)}{J_Y}(1+O(Y2^{-Y})).             \tag{5}
$$
Indeed at $a=Y+1+i,d=s+k$ the exponent exceeds the initial
one by at least $(Y+1)(i+k)$, and the weight in absolute value
is at most $Y+1+i$. The replacement of the first Mersenne
reciprocal by $2^{-(Y+1)s}$ also fits this bound.

If $S$ is rational with reduced denominator $q$, then
$U_Y+P_Y-S$ has reduced denominator $b$ with
$d_Y/q\le b\le qd_Y$. It is a convergent of $B_Y$ eventually
by (5) and Legendre's criterion. By (5) there is a successor.
Its denominator satisfies
$$
    b_{\rm next}=\frac{J_Y}b\left(1+O(Y2^{-Y}+b^2/J_Y)\right),   \tag{6}
$$
since $1/(b|E'_Y|)$ lies between $b_{\rm next}$ and
$b_{\rm next}+b$. Thus the expected jump under rationality
lies well before the final denominator in (1).

For any positive sequence $h_Y\to\infty$ with
$\log_2 h_Y=o(N)$, it follows that **$S$ is irrational if and
only if** at unbounded $Y$ some convergent of $B_Y$ has
denominator in
$$
                    [h_Yd_Y,\ J_Y/(h_Yd_Y)].
$$
Rationality excludes this whole interval by (6). Conversely
the interval contains the narrower one of the
[finite continued fraction criterion](mersenne-square.md#2-the-finite-continued-fraction-criterion)
eventually, so irrationality supplies the hits.

## 5. A limitation of information about the denominator

For every sufficiently large $Y$ we can change just **one**
collected weight $A_m$ at a prime square so the reduced
denominator remains exactly $Q_Y$ and the continued fraction
misses the interval
$$
                  [2^{N/2-2Y-1},2^{N/2+2Y+1}].                  \tag{7}
$$
Another change at the same order gives a hit. Both changes
preserve the numerator modulo the full part of $Q_Y$ at every
other order. They keep the sign of $A_m$. The new rationals
are within $2^{-(C+1/2+o(1))N}$ of each other and within
$2^{-(C+o(1))N}$ of $B_Y$. The replacements use large integer
weights outside the original arithmetic bounds.

Let $p$ be the largest prime at most $Y$, $m=p^2$, $Z=H_m$.
Then $p\sim Y$ and $\log_2 Z=(1+o(1))N$. The exact rule
gives $Z\mid Q_Y$ and $\gcd(Z,Q_Y/Z)=1$ since $A_m=-(p-1)$.
An additive change $t/Z$ to the rational corresponds to adding
$t(2^m-1)/Z$ to the weight. The numerator over $Q_Y$ changes by
$tQ_Y/Z$.

For any prescribed real target we can achieve error
$Z^{-1+o(1)}$ with this change while retaining the exact
denominator. For each prime of $Z$ one residue of $t$ must be
avoided. In any interval of length $H$ the admissible count is
$H\varphi(Z)/Z$ up to an error at most $2^{\omega(Z)}$ by
inclusion-exclusion. Taking $H=10\cdot4^{\omega(Z)}=Z^{o(1)}$
suffices, since $\varphi(Z)/Z\ge2^{-\omega(Z)}$ and
$Z\ge\omega(Z)!$.

Put $b=d_Y$ and choose a coprime numerator $a$ with
$1/b\le B_Y-a/b\le b^{-1+o(1)}$ by the same interval
argument. Use the two targets
$$
                \frac ab,\qquad \frac ab+\frac1{b\,2^{N/2}} .
$$
The required $t$ are negative. Both resulting rationals have
$a/b$ as a convergent by Legendre's criterion since
$C<1/2$. Neither has this convergent as its last, by (1).
For the first target the next denominator is at least
$2^{(1-C-o(1))N}$ by the continued fraction error bound.
For the second the distance from $a/b$ is
$(1+o(1))/(b\,2^{N/2})$, so the next denominator is
$(1+o(1))2^{N/2}$ by the same bound. This proves both claims.

The example leaves the genuine square undecided. A proof based
on its local residues would need to use more information, such
as the small size of each genuine weight.

## 6. A two-weight change with linear size

There is also an obstruction using weights of the original order
of magnitude, at the price of restricting to a subsequence and
allowing a change at one lower exponent. Suppose $S$ is rational.
For every sufficiently large prime $p$ there is a $Y$ with
$p\le Y<\sqrt2 p$ for which the square
$$
              B_Y^*=B_Y+\frac1{2^p-1}-\frac p{2^{p^2}-1}        \tag{8}
$$
hits (7), whereas $B_Y$ misses it. The weights at $p,p^2$
change from $p-2,-(p-1)$ to $p-1,-(2p-1)$, preserving both
signs. The reduced denominator stays $Q_Y$, and the numerator
over $Q_Y$ is unchanged modulo $Q_Y/H_{p^2}$. Thus the only
local data that can change are at the single order $p^2$.

First check these arithmetic assertions for any $Y$ in the
stated range. An odd prime divisor $r$ of $2^p-1$ has order $p$,
so $r>p$. With $w=v_r(2^p-1)$ we have
$$
       \frac{2^{p^2}-1}{2^p-1}\equiv p\pmod {r^w}.
$$
Thus the difference in (8) is integral at $r$. Its denominator
divides $H_{p^2}$ since the only possible orders in $2^{p^2}-1$
are $p$ and $p^2$. At order $p^2>N/2$ the full powers survive
both before and after the change, as both nonzero weights have
magnitude less than $p^2$. This proves the denominator and
numerator assertions without using rationality.

Now write $b_Y=\operatorname{den}(U_Y+P_Y-S)$. For every prime
$r$ above, $U_Y$ has just one term contributing $r$ to its
denominator, the one at $p$. Its valuation is $-2w$.
Since $r>p$ exceeds the fixed denominator of $S$ and $P_Y$
is dyadic, adding $1/(2^p-1)$ to this approximant leaves its
reduced denominator exactly $b_Y$. The difference of the
modified square and the modified approximant is
$$
                       E'_Y-\frac p{2^{p^2}-1}.
$$

To select $Y$, put $x=p^2-\log_2 p$ and $f_Y=N/2+\log_2 b_Y$.
We claim we can arrange
$$
                      |f_Y-x|\le 2Y+1-1/8.                       \tag{9}
$$
Indeed $f_Y=(1/2+C+o(1))Y^2$, so the crossing takes place
at $Y\sim p/\sqrt{1/2+C}$, strictly between $p$ and $\sqrt2p$.
The increment of $U_Y+P_Y$ has denominator dividing
$2^{Y+1}(2^{Y+1}-1)^2$. In particular
$$
     f_{Y+1}-f_Y<Y+1/2+3(Y+1)=4Y+7/2.
$$
The two successive radii in (9) sum to $4Y+15/4$. Hence
at the first crossing from below one of the two indices
satisfies (9), without any assumption of monotonicity.

At this choice of $Y$, $x=(1/2+C+o(1))N$. Equation (5) gives
$|E'_Y-p/(2^{p^2}-1)|=(1+o(1))2^{-x}$.
This is $o(b_Y^{-2})$, so the modified approximant is a
convergent of (8). Its successor denominator has logarithm
to base two $x-\log_2 b_Y+o(1)$, in (7) by (9).
This proves the claimed contrast under rationality. In
particular the original arithmetic identity at a prime and
its square matters even when their joint effect at every
lower order is held fixed.
