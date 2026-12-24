# A shorter Fourier test on both sides of the prime hits

We use the [growing gain construction](growing-extra-bits.md)
to localize the [earlier-translate test](earlier-translates.md)
to *individual* short intervals. The new modulus exceeds every
fixed power of the logarithm. We use a polynomial expansion on
a progression and the classical Vinogradov mean value argument,
including its degree dependence below.

Write $a_i=\varphi(i)/2$, $s_i=\sum_{h\ge1}2^{-h}a_{i+h}$,
$P_i=\sum_{j=3}^i2^{i-j}a_j$ and $e(x)=\exp(2\pi i x)$.
Set
$$
 L=\ln X,\quad B=\ln L,\quad R=\ln B,\quad
 z=B^{1/4}/R^{10},\quad
 r_p=\lfloor(1-1/R)B/(p-1)\rfloor,\quad
 Q=\prod_{3\le p\le z}p^{r_p}
$$
with primes in the product. Define
$$
 H=\lfloor\exp(B/(100zR^2))\rfloor,\quad
 F=\left\lceil\log_2(X L^6)- (1-1/R)\log_2 Q\right\rceil,
 \qquad V_i=\sum_{h=1}^{F}2^{-h}a_{i+h}.
$$
By the prime sums in [the common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block),
$$
 \ln Q=(1/4+o(1))B\ln B,\qquad
 F=\log_2 X-(1/4+o(1))B\log_2 B.
$$

## 1. A test on selected centers

Fix any allowed real windows and parity in the growing gain theorem.
Use its parameter $X$ and decrease its absolute gain constant if
necessary. For a suitable integer $X/3\le Y\le X L^4$, at least
$\gg X/(L^k B)$ of its centers $n$ lie in $[2.45Y,2.55Y]$.
Here $k$ is the fixed prime tuple size. In fact for a fixed pair
of successful forms the centers range over a factor of at most
three, so even the factor $B$ could be omitted by taking a
bounded geometric cover.

As in the earlier-translate test, select any pair $u,u+d$ in
$[2.65Y,2.69Y]$ satisfying
$$
 d\ge L^{12},\qquad
 P_{u+d}\equiv P_u\equiv0\pmod{2^b},\qquad
 |s_{u+d}-s_u|<2^b/B,\qquad b=\lfloor1.9B\rfloor .            \tag{1}
$$
Such pairs exist. Use the same bins of width $2^b/(2B)$ in the
**true** tails at the zero labels. There are $O(YB/2^b)=o(Y)$
bins and $\gg Y$ endpoints by the common divisor estimate.
To exclude short gaps, the [uniform single-gap estimate](forward-windows.md#2-proof-by-separating-the-possible-gaps)
discards at most $O(Y L^{12}\exp(-c\sqrt L))$ pairs for
these gaps. The selection can instead use $\lceil\log_2 Y\rceil$
forward terms at each endpoint, with omitted tails $O(1)$.
The shorter length $F$ applies to the following test.

For all but $o(X/(L^k B))$ of the centers, uniformly for the
chosen gap (the exceptions may depend on it), put
$W_i=V_{i+d}-V_i$. Unless **this same selected pair** splits,
we have for every fixed $A>0$ and fixed polynomial degree bound
$$
 \sup_{f}\left|\frac1H\sum_{v=0}^{H-1}
    e\left(f(v)+\frac{W_{n+1+v}-W_{n-1-v}}{Q}\right)\right|
               \le B^{-A},                                     \tag{2}
$$
where $f$ is any real polynomial up to that degree. Section 6
gives a variant reading just the right side of the center. The good
centers can be identified by the divisibility tests in Section 2,
before evaluating (2). A split means
$$
 P_{u+d}-P_u\equiv 2^{m-1}\pmod{2^m},\qquad
 b<m\le u-\lceil2.4Y\rceil,\qquad
 2^{-m}|s_{u+d}-s_u|<1/(2B).
$$
It gives coefficients $+1,-1$ and odd pairing at $\gg Y/\ln Y$
depths by the [pairing sieve](pair-split.md#4-obtaining-the-odd-pairing).
Under rationality the close tails in (1) coincide and no such split
is possible for large $X$.

There is also a test **without selecting a pair**. If the series
is rational, (2) holds with
$$
              W_i=D_B V_i,\qquad
 D_B=\operatorname{lcm}(1,\ldots,\lfloor\sqrt B\rfloor).
$$
One can use $W_i=D_B(V_i-a_i)$ instead, omitting $v=0$ from (2).
Thus these tests concern the real adjacent errors
$s_i-a_i=2(s_i-s_{i-1})$ on both sides of the centers. We do not
know how to force a violation or make the error at $n+1$ itself
small compared with its dyadic modulus.

## 2. Screening the centers

Use the variable $t=Wv+t_0$ and multiplier pair
$n=(t+h_i)/g=u_i p_i$, $n+1=(t+h_j)/g=u_j p_j$ from
[Sections 4–6 of the construction](growing-extra-bits.md#4-balancing-and-extending-the-classes).
Here $X\le v\le2X$ and every one of the $k$ forms is free of
primes below $X^\delta$ for some fixed $\delta>0$. We retain
two conditions.
$$
 \begin{aligned}
 &Q\mid a_{n+l} &&(-H\le l\le H+1,\ l\ne0,1),\\
 &Q\mid a_{n+d+l} &&(-H\le l\le H+1).
 \end{aligned}                                                   \tag{3}
$$
$$
               v_3(2a_n+a_{n+1})\le B/8.                         \tag{4}
$$
Only the translated line of (3) may be dropped for the test
without a pair. Condition (4) is still used.

For a fixed argument in (3), write it as
$(t+h_i+lg)/g$ using the appropriate translated $l$.
Its offset is distinct from all $k$ offsets by the
[reserved-prime condition](extra-bits.md#3-which-factors-survive-division-by-the-gap).
For the translated list $d>2H$ eventually. Use sieving primes
$L^{10}<\ell\le X^{1/B^2}$, omitting those dividing any of the
offset differences. The omitted reciprocal sum is $O_k(L^{-9})$
by size, and the remaining primes do not divide any slopes or
denominators. At each prime give zero weight to the $k$ form
roots and, when $\ell\equiv1\pmod p$, weight $\exp(-1/R)$ to
the extra root. Other residues have weight one.

The [Bonferroni calculation](growing-extra-bits.md#5-enough-prime-hits-with-the-preceding-block-divisible)
gives total weight over the interval at most
$$
 X\exp\left(-kB+O_k(R)-
         (1-\exp(-1/R))\frac{B}{p-1}\right)+O(Xe^{-(k+2)B}).
$$
Indeed the reciprocal sum in the class $1\bmod p$ is
$B/(p-1)+O(R)$ uniformly. For this use
[the prime reciprocal estimate](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
from $\exp(B^2)$ upwards, the Mertens bound below, and the change
of the upper cutoff to $X^{1/B^2}$ costing $O(R)$. The same
upper Bonferroni order $O_k(B)$ suffices. A failure at $p$ on
the rough sample has weight at least $\exp(-r_p/R)$. Since
$1-\exp(-1/R)\ge1/R-1/(2R^2)$, summing over $O_k(zH)$ tests
costs $o(X/(L^k B))$.

On the successful pair the integer $2a_n+a_{n+1}$ is affine
in $v$, with slope
$$
          \frac{W}{2g}\left(2\frac{\varphi(u_i)}{u_i}
                                  +\frac{\varphi(u_j)}{u_j}\right).
$$
Its 3-adic valuation is at most $v_3(W)+\log_3(3u_i u_j)$.
The first term is bounded for fixed initial data by the
construction of $W$ (take no excess powers at three).
The product is $\exp(O_k(G))$, $G=\lfloor cB\rfloor$,
so decreasing $c$ makes this upper bound $\le B/16$.
Consequently a failure of (4) restricts $v$ to at most one
class modulo $3^{\lfloor B/16\rfloor}$ by subtraction. This
argument only compares values at successful hits, so does not
require integer coefficients on all parameters. The progression
cost is $O(X3^{-\lfloor B/16\rfloor})$ even before sieving. To
retain the factor $L^{-k}$, apply the same Bonferroni calculation
on this class using just the $k$ excluded roots. The main term
scales by the reciprocal modulus, with loss $\exp(O_k(R))$, and
the CRT rounding cost remains $X^{o(1)}$. This proves the
asserted exception bounds.

## 3. An explicit moment estimate for growing degrees

Here are details of the classical Vinogradov method so no estimate
with an unspecified degree-dependent constant is needed. For
integer $b\ge2$ let $D_b=b(b+1)/2$, and put
$$
 J_{s,b}(N)=\int_{[0,1]^b}\left|\sum_{x=1}^N
      e(\alpha_1 x+\cdots+\alpha_b x^b)\right|^{2s}d\alpha .
$$
For all sufficiently large $b$ and some $s\ll b^2\ln(2b)$ we have for every integer $N\ge1$
$$
 J_{s,b}(N)\le \exp(O(b^3\ln^2(2b)))
                    N^{2s-D_b+b^{-2}}.                         \tag{5}
$$
Use stages $s=jb$ starting with $j=1$, and replace $b^{-2}$ in
the exponent by $\delta_j=(D_b-b)(1-1/b)^{j-1}$.
At the start Newton's identities give $J_{b,b}\le b!N^b$.
Take $j$ up to $1+\lceil6b\ln(2b)\rceil$.

For the induction to $s+b$ we may assume $N>b^{10b}$, since
otherwise the trivial bound costs at most $\exp(O(b^3\ln(2b)))$.
By orthogonality we count two tuples of $s+b$ numbers with
matching power sums. Tuples with a repeated variable among the
first $b$ on either side contribute at most
$b^2J_{s+b,b}^{1-1/(2(s+b))}$, by Hölder applied to one sum
at $2\boldsymbol\alpha$ and $2(s+b)-2$ ordinary sums.
If this is at least half the moment the result follows at
this stage with cost $(2b^2)^{2(s+b)}$.

Otherwise select $O(b^3)$ primes $p\in[N^{1/b},2N^{1/b}]$,
enough that for each remaining solution some such prime makes
the first $b$ variables distinct modulo $p$ on both sides.
Indeed the product of their two Vandermonde determinants has
magnitude at most $N^{b(b-1)}$, and the prime number theorem
supplies the list for large $b$, which suffices here. For fixed
$p$ write $U(\boldsymbol\alpha)$ for the sum over one such
$b$-tuple with distinct residues, and $f_\xi$ for the original
one-variable sum restricted to $x\equiv\xi\pmod p$.
The count for this prime is bounded by
$$
     p^{2s-1}\sum_{\xi\bmod p}\int |U|^2 |f_\xi|^{2s}.
$$
For each $\xi$, after centering all variables at $\xi$, the first
two $b$-tuples have matching $i$th power sums modulo $p^i$
for $1\le i\le b$. Given the first tuple, the second has
at most $b!p^{b(b-1)/2}$ possibilities. Indeed extend each
power-sum residue to modulus $p^b$ at this cost without the
factor $b!$. Modulo $p>b$ Newton's identities give at most $b!$
ordered tuples, each lifting uniquely at each stage because the
Jacobian is a Vandermonde times $b!$ and is invertible.
Finally $N\le p^b$. Given these two tuples the remaining
inhomogeneous system on one class has at most
$J_{s,b}(\lceil N/p\rceil)$ solutions by orthogonality and
the triangle inequality, translating and scaling that class.

The induction thus costs a factor $O(b^3)b!$ times
$$
       p^{2s+b(b-1)/2} N^b J_{s,b}(\lceil N/p\rceil).
$$
After substitution the net power of $p$ is $b^2-\delta_j$,
giving precisely $\delta_{j+1}$ in the exponent of $N$.
Rounding $N/p$ up and using $p\le2N^{1/b}$ cost
$\exp(O(b^2\ln(2b)))$ per step. The constants accumulate
to at most the factor in (5), including either stopping case.
The last $\delta_j\le b^{-2}$, proving (5).

## 4. Short rotations with a smooth modulus

Put $D=\lceil zR^4\rceil$. Suppose $c_+,c_-$ are integers with
$$
     v_*:=\min(v_3(c_+),v_3(c_-))\le B/5,
$$
allowing either to vanish. For any real polynomial $f$ of
degree $<D$ we claim
$$
 \left|\frac1H\sum_{v=0}^{H-1}e\left(f(v)+
          \frac{c_+2^v+c_-2^{-v}}Q\right)\right|
              \ll_A B^{-A}                                    \tag{6}
$$
for each fixed $A$. Negative powers in the numerator use
modular inverses.

Choose the stride
$$
 k_3=\left\lceil\frac{r_3-v_*}{D+1}\right\rceil,\qquad
 k_p=\lceil r_p/D\rceil\ (p>3),\qquad
 K=\operatorname{lcm}_{3\le p\le z} (p-1)p^{k_p-1},
$$
with odd primes understood. Then
$\ln K\le (\ln Q)/D+O(z)=o(\ln H)$, since the lcm of the
$p-1$ divides the lcm of the integers up to $z$.
For all these primes $p^{k_p}\mid2^K-1$. Moreover
$v_3(2^K-1)=k_3$ since $k_3\asymp B/D\gg\ln z$ and
$v_3(4^a-1)=1+v_3(a)$.

On the class $v=\rho+Kx$, $0\le\rho<K$, $x\ge0$, expand
$(1+(2^{\pm K}-1))^x$ by the binomial formula modulo $Q$.
All terms of degree above $D$ vanish after the corresponding
multipliers are included. The coefficient of $\binom{x}{D}$
in the phase is $A_\rho/Q$ where
$$
 A_\rho=c_+2^\rho(2^K-1)^D+c_-2^{-\rho}(2^{-K}-1)^D\pmod Q .
$$
All prime powers in $Q$ except the power of three divide
$A_\rho$. Set $s_*=r_3-v_*-D k_3\asymp B/D$ and
$\nu=\lfloor s_*/3\rfloor$. The last comparison follows from
$(r_3-v_*)/(D+1)-D\le s_*\le(r_3-v_*)/(D+1)$ and $D^2=o(B)$.
After removing $3^{v_*+Dk_3}$ and multiplying by $2^\rho$,
the remaining residue modulo $3^\nu$ is of the form
$A4^\rho+B'$ with at least one of $A,B'$ a unit. Its
vanishing requires at most one class of $\rho$ modulo
$3^{\nu-1}$ by the order of four. This period divides $K$,
so outside a fraction $O(3^{-\nu})$ of classes the reduced
denominator $q$ of $A_\rho/Q$ satisfies $\ln q\asymp B/D$.

Here is the polynomial sum estimate on such a class. With
$N=H/K+O(1)$ integer, the phase is a real polynomial $P(x)$
of degree $D$ with leading coefficient $A_\rho/(Q D!)$,
up to an integer-valued polynomial. Use a representative with
this leading coefficient and translate $x$ to $[1,N]$.
Write $b=D-1$ and take $s$ as in (5). Average the sums over
shifts $1\le h\le q$ at cost $O(q)$ by the end effects.
The shifted coefficients of $x^b$ have successive differences
$A_\rho/(Q b!)$ and are thus distinct modulo one, separated
by at least $1/(q b!)$. Denote the shift sums by $S_h$.
We have
$$
      \sum_{h=1}^q |S_h|^{2s}
       \ll (2s)^b N^{D_b} J_{s,b}(N).                           \tag{7}
$$
Indeed in the $s$th power the coefficient array, after removing
a phase of modulus one, is
$$
      a(\mathbf v)=\sum_{x_1,\ldots,x_s}
            e\left(\frac{A_\rho}{Q D!}\sum x_i^D\right),
   \qquad \sum_i x_i^j=v_j\ (1\le j\le b),
$$
where $1\le x_i\le N$. Its squared norm is bounded by the
moment counting matching power sums. Use Cauchy on
$v_1,\ldots,v_{b-1}$ at cost at most $(2s)^{b-1}N^{D_b-b}$.
For each fixed choice the sum over $v_b$ has frequencies
in $[0,sN^b]$. Its squared values at the $q$ separated
coefficient points sum to at most $O(sN^b)$ times the
squared coefficient norm. For instance use duality and
expand the dual square. Each diagonal geometric sum costs
$O(sN^b)$ and each off-diagonal at most $q b!$, so the
absolute row sums are $O(sN^b+q^2 b!)=O(sN^b)$.
This proves (7).

Hölder and (5) now give
$$
 \frac1N\left|\sum_{x=1}^N e(P(x))\right|
 \ll q/N+
      \left(\frac{\exp(O(D^3\ln^2 D)) N^{1/b^2}}{q}\right)^{1/(2s)} .
$$
Here $\ln N\sim B/(100zR^2)$, $\ln q\asymp B/D=o(\ln N)$,
$D^3\ln^2 D=o(B/D)$ and $(\ln N)/b^2=o(B/D)$.
Thus the second term is at most
$\exp(-c B/(D^3\ln D))$, smaller than every inverse power of
$B$. The same holds for $q/N$ and the proportion of exceptional
classes. This proves (6).

## 5. Applying both sides

If (1) does not split, the [earlier-translate identity](earlier-translates.md#2-integer-trajectories)
with scale $Y$ makes $s_{i+d}-s_i$ exponentially close to an
integer $C_i$ throughout $[2.4Y,2.61Y]$. Its exact recurrence is
$$
                  C_i=2C_{i-1}+a_i-a_{i+d}.
$$
By (3), $C_{n+1}-4C_{n-1}\equiv2a_n+a_{n+1}\pmod Q$,
so (4) ensures that $c_+=C_{n+1}$ and $c_-=-C_{n-1}$
satisfy the hypothesis of (6). The two flanks in (3) give
$$
      C_{n+1+v}-C_{n-1-v}\equiv c_+2^v+c_-2^{-v}\pmod Q
                         \qquad(0\le v<H).
$$
The truncation errors in (2) divided by $Q$ cost
$O(XL^4 2^{-F}/Q)=O(Q^{-1/R})$. This proves (2) by (6)
with the saving exponent increased.

For the test without the pair, rationality makes $C_i=D_B s_i$
integral on this interval for large $X$, since $D_B$ eventually
contains the fixed odd denominator part. The recurrence gives
$C_{n+1}-4C_{n-1}=-D_B(2a_n+a_{n+1})$. The additional valuation
is $O(R)$, so the same argument applies. Even the multiplied
truncation cost is negligible since $\ln D_B\ll\sqrt B$.
For $1\le v<H$ the subtraction of $D_B a_i$ on either flank
has no effect by (3), and omitting $v=0$ costs $1/H$.

The arithmetic behind (6) also works on the prefix side with
no assumption on the series. In (2) one can unconditionally
take $W_i=P_i$ or $P_{i+d}-P_i$ on the screened centers, since
their recurrences give the same divisibility and valuation
statements up to sign. The open issue for the real tails is
whether they must deviate from the integer-orbit estimate.

## 6. A test using only the higher side

Put $J_n=2a_n+a_{n+1}$. At a screened center form, for every
integer $0\le h\le 3^{B/20}$,
$$
 \mathcal C(h)=\sup_f\left|\frac1H\sum_{v=0}^{H-1}
   e\left(f(v)+\frac{W_{n+1+v}-h2^v J_n}{Q}\right)\right|.
$$
Use the same $W$ and polynomial degree as in (2). Thus apart
from the two known entries making up $J_n$, the observations
start at $n+1$ on the high-bit side. The term $h2^v J_n$
can be reduced modulo $Q$ exactly, with no amplification of
the truncation error.

Under the hypotheses giving (2), **at most one** $h$ has
$\mathcal C(h)>B^{-A}$. In fact (6) applies with $c_-=0$ and
$c_+=C_{n+1}-hJ_n$ unless that coefficient has valuation above
$B/5$. Two such exceptions would imply
$v_3((h-h')J_n)> B/5$, whereas (4) bounds this valuation by
$B/20+B/8<B/5$. If the possible exception exists it must satisfy
$$
    C_{n+1}\equiv hJ_n\pmod{3^{\lfloor B/5\rfloor+1}} .
$$
This is a statement about the whole family at once. With the
pair test, two excesses at **one** screened center force the unit
split on the selected pair. In the version $W_i=D_B V_i$, two
excesses at unbounded scales suffice for irrationality, without
any selection of pairs. The same holds with the adjacent errors
in place of the tails upon omitting $v=0$ as in Section 1.

There is a complementary lower bound if one is willing to use
all $Q$ templates. Under either hypothesis of Section 6, use
$W$ there without subtracting the adjacent entries. For
$$
 T(h)=\frac1H\sum_{v=0}^{H-1}
             e\left(\frac{W_{n+1+v}-2^vh}{Q}\right),
                  \qquad 0\le h<Q,
$$
the residue $h=C_{n+1}\bmod Q$ gives
$\operatorname{Re}T(h)\ge1-O(D_B Q^{-1/R})$. This follows
term by term from the same truncation argument. All residues
with $v_3(h-C_{n+1})\le B/5$ have $|T(h)|\le B^{-A}$ by (6).
In particular the high peak has a single possible residue
modulo $3^{\lfloor B/5\rfloor+1}$. Orthogonality alone gives
much less. The powers $2^v$ for $0\le v<H$ are distinct modulo
$Q$ by the order modulo $3^{r_3}$, so the exact second moment
$Q^{-1}\sum_h|T(h)|^2=1/H$ only gives a general lower bound
$H^{-1/2}$ on the largest peak.

## 7. Whole-interval version

The shortened length $F$ also works in the
[original earlier-translate theorem](earlier-translates.md#1-a-test-with-two-unit-coefficients),
with the present $Q$ and $0<\|w\|_\infty\le 3^{B/20}$. Keep its
selection and gap condition $d\ge2L$, using the **old** length
for selection only. This applies to its unconditional integer
projections, its conditional single-tail statement, and the
two-position test.

Here are the changes. In Section 4 allow any fixed list of
distinct positive integer exponents $a'_j$ in place of the
two exponents $+1,-1$, and use $\min_j v_3(c_j)\le B/5$.
In the choice of stride replace $v_*$ by
$$
       v_{**}=\min_j\{v_3(c_j)+D v_3(a'_j)\}.
$$
This is $\le B/5+O(D)$ and
$v_3(2^{K a'_j}-1)=k_3+v_3(a'_j)$. The terms with degree
above $D$ therefore still vanish, and after removing
$3^{v_{**}+Dk_3}$ the coefficient at degree $D$ is a polynomial
in $2^\rho$ with a unit coefficient. Write $a=\max_j a'_j$.
The roots modulo $3^\nu$ occupy at most $a$ classes modulo
$3^{\lfloor\nu/(2a)\rfloor}$ by the interpolation argument in
[the rotation proof](earlier-translates.md#3-rotation-at-powers-of-three).
The period of two modulo this smaller power divides $K$,
giving an exponentially small exceptional fraction in $\nu$.
Use $v_{**}$ throughout the formula for $s_*$.
The rest of the proof of (6) is unchanged.

For integer trajectories on the full interval use
[the same valuation bounds](earlier-translates.md#2-integer-trajectories)
to discard $O_A(X/B^A)$ points with valuation above $B/10$,
using a larger moment order as needed. Multiplication
by any nonzero $w_j$ adds at most $B/20$ to that valuation.
For the long run of divisible increments, the argument of
Section 2 with **no form exclusions** counts
$\ll X\exp(-B/(3zR^2))$ exceptions to $Q\mid a_i$ on
$[2X,5X]$, even after summing over $p\le z$. This remains
negligible after $O(H)$ translates. The sliding average in
[the earlier test](earlier-translates.md#4-applying-the-estimate)
now uses this $H$ and the generalized (6). Finally the
truncation error, even multiplied by $3^{B/20}D_B$, is
$O(3^{B/20}D_B L^{-6}Q^{-1/R})=o(B^{-A})$ after division
by the modulus.
