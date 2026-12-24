# Matching with a common divisor of the two totients

The [earlier matching argument](chen-windows.md) used a single
totient value for all multipliers. Here only a common divisor is
needed. Three extra primes let us prove the collision estimate
even for an arbitrary selection of multiplier pairs. This allows us
to group pairs with similar ratios before matching.

## 1. Setup and supply

Write $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$. Fix $V,G$ with
$1\le G\ll V\le\exp(O(B^2))$, $G\to\infty$. Consider any set
of $P$ distinct multiplier pairs $(c,d)$ satisfying
$$
 \begin{gathered}
 c\asymp d\asymp V,\quad c\text{ odd},\quad 2\Vert d,\quad (c,d)=1,
 \qquad \varphi(c)=GC,\quad \varphi(d)=GD,\\
 C,D\text{ odd},\qquad (C,D)=(C,c)=(D,d)=1,\quad
 C\asymp D\asymp V/G,\qquad
 \sum_{\substack{p\mid cd C\\ p>2}}\frac1p=o(1).
 \end{gathered}                                                     \tag{1}
$$
Here $p$ in a prime divisor sum denotes a prime, and the estimates
are uniform. Exclude the possible prime from the [individual Chen
estimate](chen-large-uniform.md) from $cd$ at scale $2X$, with
roughness parameter $.09$. Use intervals
$$
 Z_i<z_i\le Z_i^2,\qquad
 Z_i=\exp(B^{2i+1}),\quad i=1,2,3,
$$
where $z_i$ is prime and $z_i\equiv9\bmod16$. Omit the same
exceptional prime, and at each step forbid $z_i\equiv1\bmod p$
for odd primes dividing $Cd\prod_{h<i} z_h$. The reciprocal sum
over the remaining $z_i$ is $\asymp1$ uniformly. Indeed the
unrestricted sum tends to $(\ln 2)/8$ by the prime number theorem
in the fixed progression. For each forbidden $p$ the reciprocal
cost is $O(1/p)$ by [Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
on dyadic intervals, since $p\le Z_i^{o(1)}$.

There are
$$
                   \gg \frac{XP}{V^2L^2}                        \tag{2}
$$
distinct centers in $[2.4X,2.7X]$ of the form
$$
 n=cp,\qquad n+1=dz_1z_2z_3 w
$$
with $p$ prime, $w$ prime or a product of two distinct primes above
$X^{.09}$. In the latter case we can insist that the smaller prime
is at most $X^{1/2-\delta}$ for some fixed $0<\delta<.01$.
Indeed apply the individual estimate with multipliers $c,dz_1z_2z_3$,
whose logarithms are $O(B^7)$. For each fixed choice the cost
of removing large smaller factors is
$O((\delta+o(1))X/(cdz_1z_2z_3 L^2))$ by the
[upper band calculation](two-unit-return.md#2-many-prime-and-almost-prime-blocks).
Its constant is uniform by (1). The bound follows on summing the
reciprocal weights. Factor sizes recover the representation uniquely,
since all prime factors of $cd$ are below $Z_1$.

Put $a_j=\varphi(j)/2$, $P_2=0$, $P_j=2P_{j-1}+a_j$ for $j\ge3$,
$s_j=\sum_{h\ge1}2^{-h}a_{j+h}$. We may further require
$$
                  2^{r_0}\mid P_{n-1},\qquad
                  r_0=\lfloor2B-B^{4/5}\rfloor .
$$
Use the [predecessor calculation](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
at fixed $c,d,z_1,z_2,z_3$, omitting prime divisors of $cdz_1z_2z_3$
from the independent tests above $L^{20}$. Their total cost in the
first two moments is $O(B^{21}L^{-20})$ since there are $O(B^7)$
and each logarithm is $O(B^7)$. CRT rounding still costs
$X^{-1+o(1)}$. The exceptional count is therefore
$o(X/(cdz_1z_2z_3 L^2))$.

## 2. A uniform collision bound

Keep just one type, meaning that either every $w$ is prime or every
$w$ is a semiprime. If $w$ is prime put $t=z_3$, $q=w$, $j=2$.
Otherwise put $w=tq$ with $t<q$ and $j=3$. Define
$$
 Z_*=\prod_{i=1}^j z_i,\quad u=d Z_*,\quad
 b=D\prod_{i=1}^j(z_i-1),\qquad
 A=2Cu+cb,\quad H=At-cb .
$$
Thus $cp+1=utq$, and with $W(n)=2a_n+a_{n+1}$,
$$
   2W(n)/G=T=2C(p-1)+b(t-1)(q-1).
$$
Here $(Cu,cb)$ has no odd prime factor by (1) and the exclusions,
$v_2(u)=1$, $v_2(b)=3j$, $v_2(A)=2$ and $(A,cb)=4$.

Use primes on symbols for a second representation. Let $k\ge0$
be integral and $\lambda\ge0$ real, with $k,\lambda=O(Q)$. The
number of ordered pairs of distinct centers of the chosen type with
$$
       T=T',\qquad 2^k\mid C(p-1)-C'(p'-1),\qquad
                 |s_{n+1}-s_{n'+1}|\le X\exp(-\lambda)
$$
is at most
$$
 \boxed{\displaystyle
           \frac{X G P^2}{V^4 L^4}2^{-k}\exp(-\lambda+o(B)).}    \tag{3}
$$
We need no distribution hypothesis on which $P$ pairs were chosen.

At fixed $(c,d,z_1,\ldots,z_j,t)$ the solutions of $cp+1=utq$
have steps $(ut,c)$, so $T$ has step $H$. In particular
$$
 Hp=ut(T+2C)+b(t-1)(ut-1),\qquad
 Hq=c(T+2C+b(t-1))+2C.                                        \tag{4}
$$
For $g=(H,H')$ the common step is $HH'/g$. The extra congruence
multiplies it by $2^k/J$, where
$$
 E=Cut\,c'b'(t'-1)-C'u't'\,cb(t-1),\qquad J=(2^k,E/g).
$$
Indeed the change in $C(p-1)-C'(p'-1)$ on the common step is $E/g$.
Since $T\ll X/G$ and $H\asymp V^2 Z_*t/G$, the resulting interval
of integer parameters has length at most
$$
            \ll \frac{XG}{V^4\,2^k}
                       \frac{gJ}{Z_*Z_*'tt'}                    \tag{5}
$$
when nonempty. The bound before rounding exceeds $X^{2\delta-o(1)}$.

**Distinct roots.** In the $T$ variable the two prime roots in (4)
have common integer term $-2C-b(t-1)$ before the respective
corrections $b(t-1)/(ut)$ and $-2C/c$. These are nonzero, of
opposite sign and $O(1/G)$. Thus there is no mixed coincidence.
Equal $q$ roots give $C/c=C'/c'$, hence $c=c'$, $C=C'$ by
coprimality, and then $b(t-1)=b'(t'-1)$. Now $Hq=H'q'$ forces
$q=q'$ and $H=H'$ because both primes exceed both steps
$H,H'\le X^{1/2-\delta+o(1)}$. Therefore $ut=u't'$, recovering
all factors by their sizes. Equal $p$ roots give
$b(t-1)/(ut)=b'(t'-1)/(u't')$. The prime $t$ survives in the
reduced denominator and exceeds $u',b'$, so $t=t'$. Thus $b/u=b'/u'$,
and $(u,b)=(u',b')=2$ gives $u=u'$, $b=b'$. The integer terms
give $C=C'$, and (4) yields $Hp=H'p'$ so again the prime sizes
force $H=H'$ and $c=c'$. Both cases are diagonal. In particular
the affine functions $n,n'$ are distinct on every contributing line.

## 3. A fixed determinant and its zero set

At fixed $(c,d,z_1,\ldots,z_j)$ put
$$
              R=2C(1+1/c)-\frac{2Cub}{A}.
$$
By (4) we have $AHq=cA(T+R)+cbH$. Consequently
$H\mid cA(T+R)$, and any common value of $T$ requires
$$
            g\mid (cA)(c'A')(R-R').                            \tag{6}
$$
The integer on the right is independent of $t,t'$ and has size
at most $\exp(O(B^{2j+1}))$. We show that it vanishes exactly
when the fixed tuples are identical.

Write $a=A/4$. The reduced denominator of $R$ is
$U=ca$. Indeed $a$ is odd and coprime to $Cucb$ by Section 2.
Over the denominator $ca$ the numerator is
$2C(c+1)a-cCub/2$, coprime to both $c$ and $a$ since
$(C,c)=1$ and $c$ is odd. Thus $R=R'$ gives $U=U'$.

Separate the largest fixed prime $z=z_j$ by writing
$$
 u=u_0z,\quad b=b_0(z-1),\quad A_0=2Cu_0+cb_0,\qquad
 \xi=c^2b_0,\quad \eta=2cCu_0.
$$
Then $cA_0z=4U+\xi$ and $cA_0(z-1)=4U-\eta$. Hence
$$
 R=2C(1+1/c)-K\left(4U+\xi-\eta-\frac{\xi\eta}{4U}\right),
 \qquad K=\frac{\xi\eta}{c^4 A_0^2}.                          \tag{7}
$$
The two Laurent expressions for $R,R'$ must coincide identically
in $U$. Indeed after multiplying their difference by $4U$ and
clearing coefficient denominators we obtain an integer polynomial
of degree at most two, with coefficients of size
$\exp(O(B^{2j-1}))$. All inputs to those coefficients are bounded
by this quantity and the degrees are fixed. A nonzero such
polynomial has all roots of modulus at most
$1+\exp(O(B^{2j-1}))$ by the elementary root bound, whereas
$U\gg z>\exp(B^{2j+1})$.

Comparing the linear and reciprocal coefficients gives $K=K'$
and $\xi\eta=\xi'\eta'$. By positivity,
$$
       c^2 A_0=c'^2 A'_0,\qquad
       c^3 C u_0 b_0=c'^3 C' u'_0 b'_0.                         \tag{8}
$$
Now put $v=z_{j-1}$, $u_0=u_1v$, $b_0=b_1(v-1)$ and likewise
on the primed side. The first identity in (8) expresses $v'$
as an affine function $\alpha v+\beta$ of positive slope.
The second makes $v'(v'-1)$ a positive constant times $v(v-1)$.
This is again a polynomial identity after substitution. Indeed
the cleared integer coefficients have size
$\exp(O(B^{\max(2,2j-3)}))$, using only the multipliers and
primes of index at most $j-2$, while $v>\exp(B^{2j-1})$.
The increasing affine map must therefore send the roots $0,1$
to $0,1$ in order. Thus $v'=v$ and the first identity in (8)
holds identically in $v$.

The constant terms in (7) give
$$
       2C(1+1/c)-K(\xi-\eta)
       =2C'(1+1/c')-K'(\xi'-\eta').
$$
With $v'=v$ this too holds identically in $v$. Multiply through
by $c^4 c'^4 A_0^2 A_0'^2$ and apply the same root bound, since
the degree is bounded and the cleared coefficients satisfy the
same estimate. At $v=1$ we have $b_0=b'_0=0$, so $K=K'=0$,
and neither denominator vanishes. We obtain
$C(1+1/c)=C'(1+1/c')$. These fractions have reduced denominators
$c,c'$ by (1), giving $c=c'$ and $C=C'$.

Finally at $v=1$ the first identity in (8) gives $u_1=u'_1$
since $A_0(1)=2Cu_1$. This recovers $d$ and all primes of index
at most $j-2$ by their separate size ranges. We already have
$v=v'$, so $u_0=u'_0$ and $b_0=b'_0$. The equation
$cA_0z=4U+\xi$ now recovers $z=z'$. This proves the assertion
about (6).

## 4. Summing the progression weights

At fixed data as in Section 3 on both sides with $R\ne R'$, put
$D_0=(cA)(c'A')(R-R')$. Then $\ln(2|D_0|)=O(B^{2j+1})$. We claim
$$
                 \sum_{t,t'}\frac{gJ}{tt'}\le\exp(o(B)).       \tag{9}
$$
Only contributing pairs are included. Indeed $4\Vert H,H'$.
Sum over odd $m\mid D_0$ with $m\mid H,H'$ and over $0\le i\le k$
with $2^{i+2}\mid E$, giving weight $4m2^i$. This majorizes $gJ$.
Both $t,t'$ have prescribed classes modulo $m$ if consistent,
since $(A,cb)=(A',c'b')=4$. Also
$$
 E/(tt')=Cu c'b'(1-1/t')-C'u'cb(1-1/t).
$$
For fixed $t'$ this prescribes $t$ modulo
$2^{\max(0,i+2-1-3j)}$, since $2^{1+3j}\Vert C'u'cb$ and $t$
is odd. Thus at most a constant factor is lost at two.

All moduli here have logarithms $O(B^{2j+1})$, whereas the log of
the lower endpoint of the $t$ range is $B^7$ for $j=2$ and $.09L$
for $j=3$. The upper endpoint has log at most a constant times the
lower log. By Brun–Titchmarsh on dyadic intervals the sum of
reciprocals of primes in any one allowed class modulo $h$ is
$O(1/\varphi(h))$. Nonunit classes cannot contribute. The cost
per $m,i$ after weighting is therefore $O(m/\varphi(m)^2)$.
Since $k=O(Q)$ and
$$
 \sum_{m\mid D_0}\frac m{\varphi(m)^2}
    \le\prod_{\ell\mid D_0,\ \ell\text{ prime}}(1+O(1/\ell))
    \le B^{O(1)}
$$
by Mertens, splitting at $B^{10}$, this proves (9).

If $R=R'$ all fixed data agree. Drop every restriction
except primality, $t\ne t'$ and the size ranges, and use $J\le 2^k$.
We claim
$$
                 \sum_{t\ne t'}\frac{g}{tt'}\le L^{1+o(1)} .    \tag{10}
$$
Take $t<t'$ by symmetry. The odd part $m=g/4$ divides $t'-t$.
For fixed $t$ sum over all $m\mid H/4$, and for each use the
[one-form sieve on the progression](chen-collision.md#7-two-active-slots-with-the-same-multipliers)
$t'=t+mh$, $h\ge1$. On $h\asymp U$ the cost in reciprocal
weight is $\ll L^{o(1)}/(m\ln(2U))$. Summing dyadically gives
$L^{o(1)}/m$. It remains to sum $\tau(H/4)/t$. On $T_1<t\le2T_1$
a divisor $m\le\sqrt{2AT_1}$ of $H/4$ requires one class of $t$
modulo $m$ if possible, since $(A/4,cb/4)=1$.
Here $A=T_1^{o(1)}$ uniformly. By Brun–Titchmarsh, counting
the smaller divisors and doubling costs
$\ll(\ln T_1)^{-1}\sum_{m\le\sqrt{2AT_1}}1/\varphi(m)=O(1)$
in reciprocal weight. There are $O(L)$ intervals, proving (10).

In (5) the equal-data case has weight $1/Z_*^2$. Summation over
the fixed auxiliary primes gives $O(1/Z_1)$ even using just the
first prime. Thus (10) makes its contribution to (3) negligible
even with no sieve in the parameter and ignoring the real window,
since $2^k L^{5+o(1)}\exp(\lambda)=\exp(O(Q))=o(Z_1)$.
In (9) the two weights $1/Z_*,1/Z_*'$ each sum to $O(1)$.

## 5. The real window on the lines

We finish (3) by saving $L^{-4}\exp(-\lambda+o(B))$ relative to
the length bound (5) on all but negligible lines with $R\ne R'$.
There are $\le X^{1-2\delta+o(1)}$ lines, so discard intervals
of fewer than $X^\delta$ integer parameters at total cost
$X^{1-\delta+o(1)}$. Start each progression at its least positive
$T$. All affine coefficients are polynomially bounded by (4) and
the step formula, with positive slopes. On a contributing interval
$n,n'$ lie in $[2.4X,2.7X]$ and the four distinct-root forms must
give primes above $X^\delta$.

Apply [the real window estimate on a line](chen-windows.md#1-a-window-on-one-line)
with the following two enlargements.

* Its window exponent may run through $O(Q)$, since $Q=o(B^2)$.
  The errors $O(2^{-\lceil B^2\rceil}+L\exp(-B^3)+\exp(-B^2))$
  are still negligible. The early roots there need only
  $O(\ln |w|)=o(B^2)$ shifts at frequencies
  $\exp(\sqrt B)\le |w|\le\exp(O(Q))$. The bound on the chance
  of excess hits, $\ll\exp(-\lceil B^2\rceil)$, still beats
  $|w|^{-4}$. The dyadic prime sum in that proof needs only
  fixed power relations to $|w|$, and all marked primes are below
  $\exp(B^3)$. The transfer and upper sieve are unchanged.
* Allow $B^{18}$ exceptional primes in its determinant condition
  instead of $B^{10}$. The new term in
  [its equation (4)](chen-windows.md#2-fourier-estimate-with-excluded-primes)
  is $O(B^{18}|w|^{-\alpha})\ll |w|^{-\alpha/3}$ as before.

For $j=2$ all coefficients after changing variables in (4)
have logarithmic size $O(B^7)$, so the condition holds even
by counting all prime divisors of the slopes and the $O(B^4)$
nonzero determinants.

For $j=3$ use the [polynomial count of exceptional lines](chen-windows.md#4-how-many-lines-can-fail-the-determinant-test)
at fixed multiplier and auxiliary data. In detail, express
$n+h,n'+h$ in the variable $T$ for $2\le h\le\lceil B^2\rceil+1$
using $n=cp$ and (4). Include the product $HH'$ and all slopes
and pairwise determinants of the numerator forms. These are
$O(B^4)$ polynomials in $t,t'$ of bounded degree with coefficient
sizes $\le\exp(O(B^7))$. Only nonzero values need be used.
Outside $2HH'$ the substitution of the progression for $T$ is
invertible modulo a prime, so this list covers every required
exceptional prime.

Omit zero polynomials. There are $O(B^{11})$ primes dividing
every coefficient of some remaining polynomial. At any other
prime $\ell$ the proportion of residue pairs where any polynomial
vanishes is $O(B^4/\ell)$. Failure of the enlarged condition
requires at least $m=\lceil B^{12}\rceil$ such primes through
$L^2$. Since $L^{2m}=X^{o(1)}$, CRT bounds the proportion of
all integer pairs failing the test on each full dyadic box of
side lengths at least $X^{.09}/2$ by
$$
     \frac4{m!}\left(O(B^4)\sum_{\ell\le L^2,\ \ell\ {\rm prime}}
                     \ell^{-1}\right)^m \le \exp(-B^{11}).
$$
Using (5) with $g\le|D_0|\le\exp(O(B^7))$, $J\le2^k$ and
$O(L^2)$ boxes, these failures cost a negligible amount in (3).
Indeed the sum of $1/(tt')$ over them per box is
$O(\exp(-B^{11}))$ and the fixed prime weights sum to $O(1)$.
On the remaining lines multiply (5) by the window saving and
sum using (9). This proves (3).

## 6. Two finite checks

The [standalone verifier](experiments/adjacent/returns/variable.py)
checks the algebra with different totients and both cofactor types.
The examples use smaller auxiliary primes with
$(v_2(z_1-1),v_2(z_2-1),v_2(z_3-1))=(2,1,1)$, retaining $4\Vert A,H$.
They illustrate the identities separately from the asymptotic size
and congruence choices.

| $w$ | $n$ | $v$ | $K$ | Levels |
| --- | ---: | ---: | ---: | --- |
| Prime | 4827416201914901 | 4488688027321861 | 1839626240705741 | $7,6,9$ |
| Semiprime | 11639241579514461154693 | 11292689914441613911573 | 4628151604279349963765 | $8,7,10$ |

The first example uses $(c,d)=(7,6),(11,14)$ with totient pairs
$(6,2),(10,6)$, common divisor $G=2$ and $W=4885196310931852$.
The two increments are $28579918271776$ and $-57159836543552$.
The second has $G=2$ and $W=13109057706457386767500$.

Run from the repository root with

~~~sh
python3 -B experiments/adjacent/returns/variable.py
~~~

The check verifies each factorization, proves primality by trial
division or multiplicative orders, checks the determinant and odd
pairing, computes the exact low prefix bits and bounds the omitted
tails to certify that the real differences are nonzero.
