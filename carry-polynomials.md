# Polynomial constraints on simultaneous totient carries

The [cubic constraint](chen-vertical-cubic.md) compares two observations
which multiply by the same factor when the underlying index advances.
Here the observations can be **all monomials through any fixed degree**
in a fixed list of carries. Different integer slopes can have arbitrary
intercepts. In particular the increments can share arguments or contain
many multiples of the same integer, even at different steps.

We give a direct application to the [two-position scan](earlier-translates.md)
in Section 5. If the selected pair never splits in the indicated range,
then the rounded forward differences at earlier positions pass all the
polynomial tests below. No denominator is needed for that application.
The estimates do not prove that the tests fail.

## 1. The bounds

Let $X$ be a large integer, $L=\ln X$, $B=\ln L$, and
$I=(X,2X]\cap\mathbb Z$. Write $v=v_3$, with $v(0)=+\infty$.
For fixed $m$ consider distinct affine forms
$$
 f_i(n)=r_i n+b_i,\qquad 1\le i\le m,\qquad
 X\le f_i(n)\le C X\quad(n\in I),
$$
with fixed positive integer slopes and arbitrary integer intercepts.
Assume only that
$$
              |b_i-b_j|\ge L^{2/3}\quad(i\ne j,\ r_i=r_j).
              \tag{1}
$$
For $a_z=\varphi(z)/2$ and a fixed integer $\nu\ge0$, take any
trajectories in $\mathbb Z_3$ satisfying
$$
 C^{(i)}_{z+1}=2C^{(i)}_z+3^\nu\epsilon_{i,z}a_z,\qquad
 \epsilon_{i,z}\in\mathbb Z_3^\times,\qquad
 Y_i(n)=C^{(i)}_{f_i(n)} .
 \tag{2}
$$
The recurrence is needed only between the first and last indices
sampled in each trajectory. These can all be the same trajectory.

**Valuation bound.** For any fixed positive integers $D,k$, uniformly
for $t\ge1$ and polynomials $F\in\mathbb Z_3[y_1,\ldots,y_m]$ of total
degree at most $D$ having at least one unit coefficient,
$$
 \frac1X\#\{n\in I:v(F(Y(n)))>t\}
                 \ll t^{-k}+B^{-k/2}.                         \tag{3}
$$
Constants may depend on $C,m$, the slopes, $\nu,D,k$ and any
other fixed parameters explicitly indicated.

**Fourier bound.** Put $e(x)=\exp(2\pi i x)$ and
$$
 p=\lfloor B/20\rfloor,\quad Q=3^p,\quad N=\lfloor L^{1/4}\rfloor.
$$
For any polynomial $F$ of degree at most $D$ with at least one
**nonconstant** coefficient of valuation at most $p-\lceil\sqrt B\rceil$,
and any fixed $A>0$,
$$
 \frac1X \sup_{J\subseteq I,\ \alpha\in\mathbb R}
 \left|\sum_{n\in J}e\left(\alpha n+\frac{F(Y(n))}{Q}\right)\right|
                 \ll_A B^{-A},                               \tag{4}
$$
where $J$ is an interval and $3$-adic values are first reduced modulo
$Q$. On all but $O_{A,H}(XB^{-A})$ intervals $[n,n+N)\subset I$,
the same sum over that interval divided by $N$ is $O(L^{-\eta})$
for some $\eta>0$, simultaneously for all real $\alpha$ and all
nonconstant integer polynomials of degree at most $D$ with
coefficients bounded by $B^H$, for any fixed $H>0$.
In particular the vector of all nonconstant monomials through degree
$D$, each divided by $Q$, becomes equidistributed on the real torus
on typical intervals of this length.

For the actual prefixes take $P_2=0$, $P_z=2P_{z-1}+a_z$ for $z\ge3$,
and $C_z=P_{z-1}$. For the true tails put
$$
 S=\sum_{j\ge1}2^{-j}\varphi(j),\qquad
 T_z=\sum_{j\ge0}2^{-j-1}a_{z+j},\qquad
 P_{z-1}+T_z=2^{z-2}(S-3/4).
$$
If $S$ is rational with odd denominator part $q$, then $C_z=qT_z$
is eventually integral and satisfies (2) with $\nu=v(q)$ and
$\epsilon=-q/3^\nu$. Truncating each $T_z$ to $\lceil2\log_2X\rceil$
terms and rounding after multiplication by $q$ recovers these
observations exactly for large $X$, since the truncation costs
$O_C(1/X)$ before multiplication. Thus (3) and (4) impose necessary
conditions on the joint forward observations under rationality.

## 2. Counting the underlying arguments

At step $n$ the $i$th increment is
$$
 \Delta_i(n)=Y_i(n+1)-2^{r_i}Y_i(n)
   =3^\nu\sum_{u=0}^{r_i-1}
     2^{r_i-1-u}\epsilon_{i,f_i(n)+u}a_{f_i(n)+u}.
$$
For a term $(i,u)$ set
$$
 g=\gcd(r_i,b_i+u),\qquad
 s=r_i/g,\qquad c=(b_i+u)/g,\qquad z=s n+c .
$$
We call $z$ its reduced argument and $(i,u)$ primitive when $g=1$.
Every term has valuation at least $\nu+v(a_z)$, with equality
for a primitive term. This uses the exact divisibility
$\varphi(z)\mid\varphi(gz)$, immediate from the prime powers.

In a window starting at $x$ an occurrence at step $x+a$ has
normalized offset
$$
                  \theta=a+(b_i+u)/r_i=a+c/s .
$$
Equal offsets give identical reduced arguments $s(x+\theta)$,
since $s$ is the denominator of $\theta$ in lowest terms.
Count such occurrences as a single point for isolation purposes.
In particular a primitive term for coordinate $i$ can share its
point only with coordinates whose slopes are multiples of $r_i$.
Within $o(L^{2/3})$ steps there is no other occurrence at that
same point with slope $r_i$, by (1) and $0\le u<r_i$.

Here are the counting facts we will use. For $1\le j\le\sqrt B/2$ put
$$
 \delta=\delta_j=e^{-B/2}(B/3)^j/j!,\qquad
 h=\lceil4 B^{40k}/\delta\rceil .
$$
In the counting statements and isolation argument, valuation of
a point or of a primitive term means $v(a_z)$ at its reduced
argument, before multiplying by $3^\nu$.

1. Except for $O(XB^{-k})$ starts $x\in I$, every coordinate $i$
   has $\gg h\delta$ primitive terms with valuation exactly $j$
   in the steps $[x,x+h)$.
2. Each type $(i,u)$ has valuation $\le j$ at $O(X\delta)$ steps.
   More generally take $l\le2k$ occurrences at fixed step offsets
   of size at most $2h$, with distinct normalized offsets
   $\theta_1,\ldots,\theta_l$. The number of $x\in I$ on which
   they all have valuation $\le j$ is
   $$
    \ll X\delta^l\prod_{a<b} S_0(M(\theta_a-\theta_b)),\qquad
    M=\operatorname{lcm}_i r_i,\qquad
    S_0(d)=\prod_{\substack{\ell\mid d,\ \ell>2k\\\ell\equiv1\bmod3}}
                        (1-2k/\ell)^{-1},                      \tag{5}
   $$
   where $\ell$ runs over primes.
3. Take $1\le R\le1/\delta$ with $hR\delta^2\ge1$ and
   $R=e^{B/2+o(B)}$. Let $Z(x)$ count ordered pairs of occurrences
   with **different** normalized offsets, both valuations $\le j$,
   the first step in $[x,x+h)$ and the second within $R$ steps
   of the first, including the same step. Then
   $$
                      \sum_{x\in I}Z(x)^k\ll X(hR\delta^2)^k. \tag{6}
   $$

For part 1 apply the [short interval lemma (3)](valuation-moments.md#1-counting-bounds-and-the-short-interval-estimate)
at three to integers coprime to $r_i$. Indeed the
[long interval construction](valuation-moments.md#11-a-subset-and-a-long-interval-lower-bound)
there can omit the fixed primes dividing $r_i$ in the small factor.
This changes the good-prime product by a bounded factor and the
weight in the other draws by $O(1)$, harmless for $j\le\sqrt B/2$.
The final prime is large. In the
[Dirichlet polynomial argument](valuation-moments.md#2-dirichlet-polynomial-bounds)
the extracted or inserted primes all exceed $r_i$, so the extra
coprimality condition on the indicator is preserved. Use the distinct
starts $f_i(x)-1$ in finitely many dyadic ranges at scales comparable
to $X$. The short lengths there are $(1+o(1))B^{40k}/\delta$
since $\ln\ln(c'X)=B+O_{c'}(1/L)$ for fixed $c'>0$. The integers
counted lie in $[f_i(x),f_i(x)+r_i h)$, and those coprime to
$r_i$ are precisely the primitive terms.

Part 2 follows from the sieve proof of
[the counting bound (2)](valuation-moments.md#1-counting-bounds-and-the-short-interval-estimate).
Omit the finitely many primes dividing $M$. At every other
sieving prime the roots are $-\theta_a$, with collisions possible
only at divisors of the differences in (5). All reduced arguments
are positive and comparable to $X$.

For part 3 expand the moment and identify equal normalized offsets
among the $2k$ endpoints. Fix the types $(i,u)$ of the endpoints
and this identification pattern. In the resulting graph with
$l$ vertices and $a$ components, every edge has different endpoints,
so $l\ge2a$. In each component choose one first endpoint as root
and choose a spanning tree. Its root step offset has $h$ choices.
Each tree edge has at most $2R+1$ choices of step difference,
which specifies the difference of normalized offsets by adding
a fixed rational depending on the types at the ends of that edge.
Thus all vertex offsets and all endpoint steps are determined, even
when the same vertex occurs at different steps. Inconsistent choices
are ignored.

For each factor of (5) vary one tree difference on the path or
one root for vertices in different components. Its argument varies
in steps of $M$ on an interval of length $\gg R$ at distance $O(X)$
from zero. Its fixed moments, omitting zero, are bounded on average by
[the translated interval bound (12)](valuation-moments.md#5-two-translated-increments),
enlarging to the full interval at constant cost. Hölder over the
factors of (5) bounds the contribution of this pattern by
$$
 \ll Xh^a R^{l-a}\delta^l
   =X(hR\delta^2)^a(R\delta)^{l-2a}\le X(hR\delta^2)^k .
$$
There are boundedly many patterns. This proves (6).

## 3. Separating terms of the same weight

Give $y_i$ weight $r_i$. First suppose $F$ is homogeneous for
these weights, of weight $w$. We prove (3) by induction on total
degree. The unit constant case is immediate. Otherwise put
$$
  z_n=\min_i v(\partial_i F(Y(n))),\qquad
  J=\lfloor\min(t/3,\sqrt B/2)\rfloor .
$$
We may assume $J$ sufficiently large in terms of the fixed
parameters. Take a unit monomial coefficient of $F$ and differentiate
in a variable occurring in that monomial. The resulting polynomial
has a coefficient of valuation at most $\lfloor\log_3 D\rfloor$,
since distinct surviving monomials remain distinct. Dividing by
its common power of three gives a primitive polynomial of lower
degree, homogeneous of weight $w-r_i$. By induction,
$$
              \#\{n\in I:z_n>J/20\}\ll X(J^{-k}+B^{-k/2}).    \tag{7}
$$

Suppose $z_n\le J/20$ and all reduced arguments at the step have
valuation at least an integer $b>J/20$. Each nonzero derivative at the
diagonally scaled input is $2^{w-r_i}$ times its value at $Y(n)$.
The perturbations $\Delta_i$ have valuation at least $b+\nu$.
Hence $z_n$ and the set of minimizing indices are preserved in
that step, also backwards if the bound holds at the output.
The polynomial expansion gives
$$
 F(Y(n+1))-2^w F(Y(n))
   \equiv\sum_i 2^{w-r_i}\partial_iF(Y(n))\Delta_i(n)
                                 \pmod{3^{2(b+\nu)}} .         \tag{8}
$$
Zero derivatives may be omitted. In particular the left side
has valuation at least $b+\nu+z_n$.

Choose a minimizing index $i$ of **largest slope**, breaking ties
by smallest index. Suppose it has a primitive term of valuation
$j>J/20$ at step $n$ and all points with different normalized
offset within $R$ steps have valuation $>j$. Then the valuation in
(8) at that step is exactly $j+\nu+z_n$. Indeed the designated term
is the sole contribution at that valuation. All other occurrences
at its point must have larger slopes and thus higher derivative
valuation. This reasoning also shows that on every other step
within $R$ the left side has valuation **strictly above**
$j+\nu+z_n$. To see this, all terms have reduced valuation at
least $j$, so the minimizing set is unchanged throughout.
Any repetition of the designated point on these steps still
requires a larger slope, by Section 2. All other points have
valuation $>j$. This is why isolation in (6) counts different
normalized offsets only.

To complete the induction, for integers $J/2\le j\le J$ put
$$
 E_j=\{n\in I:z_n\le J/20,\quad v(F(Y(n)))>j+\nu+z_n\},
 \qquad \beta_j=|E_j|/X .
$$
Take $b_0=100k$. Whenever $j-b_0\ge J/2$ and
$\beta=\beta_{j-b_0}\ge B^{-k/2}$ we claim
$$
                    \beta_j\le\beta-c_1\beta^{1+1/k}.         \tag{9}
$$
Use $h,\delta$ at level $j$. From $E_{j-b_0}$ discard the starts
within $2h$ of either boundary, the exceptions to Section 2 part 1,
and those with any reduced valuation $\le j-b_0$ during the next
$h$ steps including the start. By part 2 the loss is
$$
 \ll h+XB^{-k}+Xh\delta_{j-b_0}=o(\beta X),
 \qquad \delta_{j-b_0}/\delta_j\le (3/\sqrt B)^{b_0}.
$$
Throughout each remaining window the states stay in $E_{j-b_0}$
and the chosen minimizing index is unchanged by (8) and the
gradient rule. Count $\gg\beta X h\delta$ occurrences of primitive
terms of this index at level $j$, with multiplicity across windows.

Set $R=\lfloor c_0\beta^{1/k}/\delta\rfloor$ with $c_0$ a sufficiently
small fixed constant. Then $R=e^{B/2+o(B)}$,
$R\delta\le1$ and $hR\delta^2\gg B^{40k-1/2}$. By (6) and
Hölder the occurrences having another point of valuation $\le j$
within $R$ steps cost
$$
                  \ll \beta^{1-1/k} X hR\delta^2
                  \le c_0\beta Xh\delta
$$
up to a constant independent of $c_0$. Dividing by the maximum
multiplicity $h$ leaves $\gg\beta X\delta$ designated hits. They
are mutually separated by more than $R$ steps. Indeed within
that distance another hit would have to be at the same point,
but the minimizing index is unchanged and cannot repeat the point.

At each such hit at least one of the states on the two sides has
$v(F)\le j+\nu+z_n$, by the equality case of (8). Both are in
$E_{j-b_0}$. On the chosen side this valuation persists for
$\lfloor R/2\rfloor$ positions by the strict inequality at the
other steps. The resulting disjoint intervals in
$E_{j-b_0}\setminus E_j$ prove (9). Starting at $\lceil J/2\rceil$
and iterating in steps of $b_0$ gives
$\beta_J\ll J^{-k}+B^{-k/2}$, since the inverse $k$th root
increases by a positive constant at each step above threshold
unless the set becomes empty. Combine with (7) and
$J+\nu+J/20\le t$ to prove (3) in the homogeneous case.

## 4. Mixing different weights

Write $F=\sum_{w=0}^{W}F_w$ by weight, where $W=D\max_i r_i$.
For any exponent $0\le l\le p+\lceil\sqrt B\rceil$, all but
$O(Xe^{-0.3B})$ steps have $\Delta_i\equiv0\bmod 3^l$
simultaneously. Use the [exponential moment estimate (5)](earlier-translates.md#2-integer-trajectories)
on the actual arguments $f_i(n)+u$, each an injective function of
$n$ with size $O_C(X)$. Its proof on this range gives
$O_C(X\exp(2l-(1-e^{-2})B/2+O(\ln B)))$, sufficient here.
Thus on intervals of length $H_0$ in $I$ except for
$O(XH_0 e^{-0.3B})$ starts,
$$
 F(Y(n+a))\equiv\sum_{w=0}^W 2^{wa}F_w(Y(n))\pmod{3^l}
                   \quad(0\le a<H_0).                        \tag{10}
$$

For (3) take $l=\lfloor\min(t,\sqrt B/2)\rfloor$ sufficiently
large and $H_0=\lceil l^{k+1}\rceil$. Some $F_w$ is primitive.
By Section 3 its valuation is at most $l/2$ except at
$O(X(l^{-k}+B^{-k/2}))$ starts. On each remaining interval
satisfying (10), at most $W$ values of $a$ can have
$v(F(Y(n+a)))>t$. Otherwise the Vandermonde matrix on $W+1$
distinct nodes $2^a$ has determinant valuation $O_W(\ln H_0)$
by $v(2^d-1)\le1+\log_3 d$ for positive $d$. Multiplying by
the adjugate forces every $F_w(Y(n))$ divisible by
$3^{l-O_W(\ln H_0)}$, impossible for large $l$. Averaging over
the intervals, at boundary cost $O(H_0/X)$ after normalization,
proves (3).

For (4) discard the constant term and divide the polynomial and
modulus by the greatest common power of three in its coefficients.
Write $p'$ for the new exponent, at least $\sqrt B$. Some
positive-weight part is now primitive. Its valuation at $Y(n)$
is at most $p'/4$ except at $O_A(XB^{-A})$ starts, by (3)
with $k$ sufficiently large. Apply (10) with $l=p'$ and $H_0=N$.
The [rotation bound (6)](earlier-translates.md#3-rotation-at-powers-of-three)
with distinct slopes $1,\ldots,W$ now gives
$$
 O\left(3^{-c p'}+3^{p'}/N\right)
$$
for the normalized sum over each retained interval, uniformly
in the linear twist. Indeed split into blocks of length
$2\cdot3^{p'-1}$ and use the trivial bound on the remainder.
The positive-weight coefficients have unchanged valuations at
each block start. Averaging gives (4) with the additional
boundary cost $O(N/X)$. For the simultaneous local statement
$p'=p-O_H(\ln B)$ and there are only polynomially many choices
in $B$ of the coefficients. Taking a larger $k$ before the
union bound gives the asserted power saving in $L$.

## 5. A nonlinear test on one selected pair

Take $b=\lfloor1.9B\rfloor$ and $s_z=T_{z+1}$. Select **any**
pair $u,u+d\in[2.65X,2.69X]$ satisfying
$$
 d\ge2L,\qquad P_u\equiv P_{u+d}\equiv0\pmod{2^b},
 \qquad |s_{u+d}-s_u|<2^b/B .
 \tag{11}
$$
The [selection argument](earlier-translates.md#1-a-test-with-two-unit-coefficients)
gives disjoint such pairs covering all but $o(X)$ endpoints there.
Search for the first precision $b<m'\le u-\lceil2.4X\rceil$
where $P_{u+d}\ne P_u\bmod 2^{m'}$.

For $2.4X\le z\le2.6X$, compute the integers
$$
 U_z=\operatorname{round}\left(
 \sum_{j=1}^{\lceil 2\log_2 X\rceil}2^{-j}(a_{z+d+j}-a_{z+j})
 \right),
$$
breaking ties downwards. On an arbitrary interval of integers $x$
take any fixed list of distinct positive integer slopes $\rho_i$
and arbitrary intercepts such that $z_i(x)=\rho_i x+c_i$ are in
this range. **If the search fails**, then (3) and (4), with counts
and sums over this interval or any subinterval and normalization
$1/X$, hold for
$$
                         (U_{z_i(x)})_{i=1}^m .
$$
The local statement of Section 1 holds for intervals contained
in this parameter range as well. For example one can test
$U_{z_1(x)}^2-U_{z_2(x)}$ even for $\rho_2=2\rho_1$.

Indeed put $\Delta_z=s_{z+d}-s_z$. Failure gives
$2^{u-\lceil2.4X\rceil}\mid P_{u+d}-P_u$, so the identity for
$P+T$ gives
$$
              \Delta_z\equiv 2^{z-u}\Delta_u \pmod1
             \qquad(\lceil2.4X\rceil\le z\le\lfloor2.6X\rfloor).
$$
The right hand side is exponentially small by (11), and
truncation costs $O(1/X)$. Thus $U_z$ equals the nearest integer
to $\Delta_z$, with
$$
                 U_{z+1}=2U_z+a_{z+1}-a_{z+d+1}
$$
throughout this range. Express $U_z$ as the sum of two trajectories
at indices $z+1$ and $z+d+1$ with respective increments $+a$ and
$-a$ in (2), choosing their initial states to sum to the first
$U_z$. The observation forms $z_i(x)+1,z_i(x)+d+1$ satisfy (1).
Translate the parameter interval to start at $X+1$ and extend
to $I$ if necessary. The forms remain between $X$ and
$(4+\max_i\rho_i)X$, and we can extend both trajectories by
their recurrences. Substitution of these sums into the polynomial
preserves primitivity and the minimum nonconstant coefficient
valuation, since setting the second member of every pair of
variables to zero recovers the original polynomial. It also
preserves the degree bound and increases bounded integer
coefficients by at most a fixed factor. This proves the claim.

As in the [two-position scan](pair-split.md#4-obtaining-the-odd-pairing),
success gives a genuine midpoint at odd pairing. There are
$\gg X/L$ choices of $K\in[X,1.05X]$ with $u-K$ prime $3\bmod4$
and $a_{u+d-K}$ even. At the two legal positions $u-K,u+d-K$,
the signed difference of the length-$K$ binary sums is
$2^{m'-1}\bmod 2^{m'}$ since $m'<K$, with real tail error after
normalization less than $1/(2B)$. If $S$ is rational with odd
denominator part $q$, then $q\Delta_u$ is eventually an integer
divisible by $2^b$, hence zero by (11). The identity for $P+T$
then forces agreement through every tested precision because
$q$ is odd and $q s_{u-m'},q s_{u+d-m'}$ are integral. Thus
a violation of the bounds for these rounded observations at
unbounded scales would imply irrationality.

## 6. Direct implication at the original odd positions

Consider the [five weights](five-weights.md) at an actual strict gap $G=3g$ obtained by [prescribing $3Q_X$](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position), and put $a=\lceil.85 X\rceil$, $b=\lfloor.88 X\rfloor$. Use the same $U_z$ as in Section 5 with $d=G$, now for $3a-1\le z\le3b-5$. If there are no forbidden outputs in this scan then the polynomial conclusions in Section 5 hold throughout this interval, replacing the range there. Thus a violation at this very scale forces an output $3,4,5$ at some tested depth on the two original signed positions. Here the intercept and slope assumptions on $z_i(x)$ are as in Section 5.

First, these particular gaps satisfy $G\ge L^{2/3}$. Indeed in the [prime and almost-prime construction](two-unit-return.md#2-many-prime-and-almost-prime-blocks) each center $N=cp$, $N+1=d_1\ell q$ has $c$ odd, $(c,d_1)=1$, $c,d_1=L^{5+o(1)}$, and the common multiplier totient $F=\varphi(c)=\varphi(d_1)$. Either $\ell=1$ or both primes in $\ell q$ exceed $X^{.09}$. It follows that
$$
              2W(N)/F=(2/c+1/d_1)N+O(X^{.91}).
$$
If two centers with equal $W$ were within $L^{2/3}$, their slopes would differ by $O(X^{-.09})$ and hence be equal since their denominators are $L^{O(1)}$. The fraction $(2d_1+c)/(cd_1)$ is reduced. Its numerator and denominator determine $c,d_1$ because $c$ and $2d_1$ are the two roots with the specified sum and product and only $c$ is odd. The centers would then be congruent modulo $cd_1$, which is too large.

Now $\Delta_z=s_{z+G}-s_z$ satisfies
$$
               \Delta_{3n-1}\equiv 2t_n\bmod1,\qquad
               t_n=8^{n-1}(8^g-1)S
$$
by the prefix identity in Section 1. With no hits, the [three-step bound](five-weights.md#2-the-local-implication) gives $\|\Delta_{3n-1}\|\le28/1024$ for $a\le n\le b-2$. At each of the following two indices the bound is at most $112/1024$ by the recurrence for $\Delta_z$. These triples fill the stated interval. The truncation error $O(1/X)$ does not change the nearest integers. They satisfy the same recurrence since the error in it is integral of modulus at most $3\cdot112/1024<1$. Section 5 now applies with the same substitution of two trajectories for each variable.
