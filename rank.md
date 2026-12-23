# Rank and determinant of the entire modular collision set

Use the [packing test](packing.md) at depth $K$, start
$B=K+3$, and width $h$. Thus $a_n=\varphi(n)/2$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$, and
$$
 W_i=2^K s_{B+i}-s_{B+K+i}.
$$
Let $C_h$ be the rational span of **all** vectors
$y\in\{-1,0,1\}^h$ with $\sum_{i<h}y_iW_i\equiv0\pmod{2^K}$.
Put $r_h=\dim C_h$, $d_h=h-r_h$. Given an integer matrix of
$r_h$ independent rows spanning $C_h$, write $D_h$ for the
largest absolute maximal minor divided by the gcd of all maximal
minors. Take $D_h=1$ if $r_h=0$. The ratios of maximal minors are
independent of the chosen basis, so $D_h$ is an invariant of the
rational subspace. In particular, using independent collision rows,
$$
 1\le D_h\le h^{r_h/2}.
 \tag{1}
$$

**Theorem.** There are absolute constants $c,c'>0$ such that for
large $X$ and every integer
$$
 1\ll s\le c\sqrt{\ln X},
$$
all but $O(X\exp(-c s))$ integers $X\le K<2X$ satisfy the following
alternative **simultaneously** at all widths
$s+1\le h\le K-3\log_2 K$.
$$
 \boxed{\qquad d_h>s/12\quad\text{or}\quad
               \ln D_h\ge c'(\ln X)/s .\qquad}
 \tag{2}
$$
Here and below $s$ is a free sampling parameter. All implicit
constants are absolute.

In particular for
$h=h(X)\to\infty$ with $h\ln h=o(\ln X)$, with probability
tending to one,
$$
 d_h\gg\min\left(h,\frac{\ln X}{h\ln h}\right).
 \tag{3}
$$
For $h=\lfloor(\ln X)^\alpha\rfloor$, $1/2<\alpha<1$, the
rank deficit is at least of order
$(\ln X)^{1-\alpha}/\ln\ln X$. This addresses the full span at
widths beyond the range of the [short-width result](local-injective.md).
At widths comparable with $\log_2 K$, (2) implies that a bounded
rank deficit requires a large determinant, with quantitative
exceptional-set control as $s$ increases. In codimension one,
Section 4 strengthens this to $D_h\ge X^{1-o(1)}$ at almost all
depths. It also determines the typical logarithm of the common
divisor of a growing short block of consecutive totients.

Every binary subset-sum fiber lies in an affine translate of $C_h$
and hence has at most $2^{r_h}$ elements, by projecting onto
$r_h$ independent coordinates. Thus at least $2^{d_h}$ distinct
residues occur. The result falls short of injectivity, which would
require $d_h=h$. Under rationality [the packing argument](packing.md#2-collisions-under-rationality)
bounds the number of distinct residues by $O_S(Kh)$, giving
$d_h\le\log_2 K+O_S(\log h)$. The two bounds are compatible.

## 1. A projection that forces exact local relations

Write $n=B+K=2K+3$, $U(y)=\sum_i2^iy_i$,
$T(y)=\sum_i y_i s_{n+i}$. On the actual collision vectors
$$
 T(y)/2^K\equiv 2^{K+2} S\, U(y)\pmod1.
$$
For any two of them,
$U(y)T(y')-U(y')T(y)\in2^K\mathbb Z$. Since
$|U(y)|<2^h$, $|T(y)|\ll Kh$, this determinant has absolute
value less than $2^K$ throughout the width range for large $K$.
It vanishes. Every nonzero ternary vector has $U(y)\ne0$ by the
highest occupied position, so $T$ is proportional to $U$ on the
whole space $C_h$, including when that space is zero. Therefore
$$
 \sum_{i=1}^s z_i(2e_{i-1}-e_i)\in C_h
 \quad\Longrightarrow\quad
 \sum_{i=1}^s z_i a_{n+i}=0
 \tag{4}
$$
for arbitrary rational $z_i$, where $e_i$ are the coordinate
vectors. This uses $2s_{m-1}-s_m=a_m$ and the fact that the vector
on the left has binary moment zero. In particular $C_h$ is proper
since every $a_{n+i}$ is positive. No assumption on $S$ is needed.

## 2. Many local totients admit no short relation together

Take $a>0$ a sufficiently small absolute constant for
[the one-sided record estimate (3)](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records)
and set
$$
 Y=X^{a/s},\quad Z=Y^{1/16},\quad H=\lfloor Y^{1/(64s)}\rfloor.
$$
Choose $c$ with $c^2\le a/4096$. In particular
$\ln Y\ge4096s$ and $\ln H\ge 60$.
Except at $O(Xe^{-c s})$ depths, reducing $c$ if needed, there is a
set $I\subseteq\{1,\ldots,s\}$ of size at least $s/3$ such that
$$
 \sum_{i\in I} z_i a_{n+i}\ne0
 \quad(0\ne z\in\mathbb Z^I,\ |z_i|\le H).
 \tag{5}
$$

It suffices to count exceptional integers $n$ in $[X,5X)$ since
$K\mapsto 2K+3$ is injective into this interval. Use all $s$ shifts
in the record estimate, with $m=s$. Its assumptions hold since
$\prod_{p\le s}p\le s^s=X^{o(1)}$ and $s\ln Y=a\ln X$.
Let $f_i=\prod_{p\le Y,\ p\mid n+i}(1-1/p)$, and mark $i$ when
some prime $Z<p\le Y^{1/4}$ divides $n+i$. These data depend only
on the recorded residues. Uniformly for $|z_i|\le H$,
$$
 \left|\sum_{i=1}^s z_i f_i-\frac2n\sum_{i=1}^s z_i a_{n+i}\right|
 \ll sH\left(\frac{s}X+\frac{\ln X}Y\right)
 \le Y^{-2/3}
$$
for large $X$, since each number has $O(\ln X)$ prime divisors,
$H\le Y^{1/64}$ and $\ln Y\gg\sqrt{\ln X}$.

Consider the single event that either fewer than $s/3$ shifts are
marked or some such $z$ with a nonzero coefficient at a marked shift
satisfies $|\sum_i z_i f_i|\le Y^{-2/3}$. In the model with
independent uniform prime residues, the probability of the first
alternative is at most
$$
 2^s\exp\left(-\frac{2s}3\sum_{Z<p\le Y^{1/4}}1/p\right)
 =2^s\exp\left(-\frac{2s}3(\ln4+o(1))\right)\ll e^{-c s}.
$$
Indeed a set of at least $2s/3$ unmarked shifts must be avoided at
each prime in this band, which exceeds $2s$. For the second
alternative use [the prime reinsertion estimate (5)](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records).
At fixed $z$ and marked $i$ with $z_i\ne0$, removing a hitting prime
leaves at most one possible reinsertion, since distinct choices have
separation $\gg Y^{-1/2}/\ln(2Y)>2Y^{-2/3}$. The probability cost
is at most $2/Z$ for each vector and index. Thus the total probability
of this alternative is at most
$$
 2s(2H+1)^s/Z\le 2s3^sY^{1/64-1/16}\ll e^{-c s}.
$$
The one-sided comparison adds only $O(e^{-s/(8a)}+X^{-1/3})$
beyond a constant times the model probability. Taking $I$ equal
to the marked shifts proves (5).

## 3. A count in the projected lattice

Take any $h$ in the stated range and abbreviate
$r=r_h$, $d=d_h$, $D=D_h$. The integer matrix of collision rows
has $r$ pivot columns on which the maximal absolute determinant
is attained. Permute these columns to the front and row reduce
over $\mathbb Q$, obtaining $(\mathrm{Id}_r,F)$. By Cramer's rule
all entries of $F$ have magnitude at most one. The row map
$$
 \pi(u,v)=v-u F\qquad
 (u\in\mathbb Q^r,\ v\in\mathbb Q^d)
$$
has kernel $C_h$, and $\pi(\mathbb Z^h)$ is the union of exactly
$D$ cosets of $\mathbb Z^d$.

For this last fact take a basis of $C_h\cap\mathbb Z^h$.
Its matrix has gcd of maximal minors one. Indeed if a prime divided
all these minors a nontrivial linear combination modulo the prime
would give an integral vector divisible by that prime, contradicting
saturation after dividing by it. Thus its first $r$ columns have
determinant of absolute value $D$. The $u\in\mathbb Z^r$ with
$uF\in\mathbb Z^d$ are exactly the projections to the first $r$
coordinates of this saturated lattice. Their index is $D$,
giving the asserted coset count.

Consider the images under $\pi$ of
$\sum_{i\in I} z_i(2e_{i-1}-e_i)$ in the original coordinate order,
with integral $0\le z_i\le H$. They are all distinct by (4)–(5).
Every square minor of $\pi$ has magnitude at most one. Indeed
expanding along the identity rows reduces it to a minor of $F$,
which up to sign is a maximal minor of $(\mathrm{Id}_r,F)$.
The latter is a ratio to the chosen largest minor. Therefore any
determinant of $k$ projected generators
$\pi(2e_{i-1}-e_i)$ and $d-k$ coordinate unit vectors has magnitude
at most $3^k$ by multilinearity and expansion along those units.

In one coset of $\mathbb Z^d$, thicken the images by translates
of the unit cube. Their interiors are disjoint and the union lies
in the sum of the unit cube and the segments
$[0,H\pi(2e_{i-1}-e_i)]$ for $i\in I$. The volume of such a sum
of segments is the sum of the absolute determinants over all
$d$-element choices of generating vectors. This follows by induction
on dimension and number of segments. Adding a nonzero segment
increases volume by its length times the volume of the orthogonal
projection of the old sum onto its perpendicular hyperplane, by
integration along parallel lines. The new determinant terms are
exactly that increase by the lower-dimensional formula, beginning
with ordinary lengths in dimension one. Thus
$$
 (H+1)^{s/3}\le D\sum_{k=0}^d
    \binom sk\binom dk(3H)^k\le D2^{s+d}(3H)^d.
$$
If $d\le s/12$, this gives
$\ln D\ge(s/6)\ln H\gg\ln Y$, proving (2). To get (3), take $s$
to be the integer part of a sufficiently small constant times
$\min(h,\ln X/(h\ln h))$. This choice is within the allowed range,
by splitting at $h=\sqrt{\ln X}$. Then the second alternative
in (2) contradicts (1), as required.

## 4. If the collisions span a hyperplane

There is a stronger obstruction in codimension one. Put
$L=\ln\ln X$ in this section and let $h_0=h_0(X)\to\infty$.
For all but $o(X)$ depths, simultaneously for
$h_0\le h\le K-3\log_2 K$,
$$
 d_h=1\quad\Longrightarrow\quad
 D_h\ge X\exp\big(-(1+o(1))L\ln L\big).
 \tag{6}
$$
By (1) this rules out $d_h=1$ up to
$h=(2-\epsilon)\ln X/\ln\ln X$ for any fixed $0<\epsilon<2$ in
this range.

Indeed let $v$ be the primitive normal to $C_h$. By signed minors
$\|v\|_\infty=D_h$. The moment-zero vectors in (4) now show that
$(a_{n+i})_{1\le i<h}$ is proportional to
$(2v_{i-1}-v_i)_{1\le i<h}$. The latter vector cannot be zero,
since then (4) would force all these positive totients to vanish.
Its sup norm is at least the sup norm of the primitive integer
vector in the direction of $(a_{n+i})$. Since
$a_{n+1}\gg X/\ln X$ by the prime product bound,
$$
 3D_h\gg\frac{X}{\ln X\,\gcd_{1\le i<h}a_{n+i}}.
$$
Here (4) applies to all $h-1$ positions by its proof. Thus (6)
follows from the next bound, with
$m=\min(\lfloor h_0\rfloor-1,\lfloor L\rfloor)$.

**Common divisor estimate.** For any $m\to\infty$ with $m\le L^2$,
for all but $o(X)$ integers $2X\le n\le4X$,
$$
 \ln\gcd_{1\le i\le m}\varphi(n+i)=(1+o(1))L\ln L.
 \tag{7}
$$
The lower bound is [the prime-center block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
in its integer version, allowing the change of scale from $X$ to
$2X$. For the upper bound it suffices to replace $m$ by
$\min(m,\lfloor L\rfloor)$. This also permits sampling $n=2K+3$
as needed above, by discarding $O(1)$ boundary terms and using
injectivity.

### 4.1. Small prime factors of one totient

For $d\ge2$ we use
$$
 \sum_{\substack{\ell\le5X\\\ell\equiv1\bmod d}}
 \frac1\ell\ll\frac{L}{\varphi(d)}
 \tag{8}
$$
with $\ell$ prime. Up to $2d$ this is trivial, and above $2d$
it follows by partial summation of the
[Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem).
For $p\le L$ prime the same argument on $X^{1/4}<\ell\le5X$ gives
$O(1/(p-1))$ at modulus $p$, by integrating $1/(t\ln(t/p))$
there.

For any prime $p$,
$$
 v_p(\varphi(u))=(v_p(u)-1)_+
    +\sum_{\ell\mid u}\sum_{j\ge1}\mathbf1_{\ell\equiv1\bmod p^j},
$$
where $\ell$ runs over primes. Take $u=n+1$. Even when summed over
all $p$ with weights $\ln p$, the first term has bounded mean by
counting multiples of $p^j$, $j\ge2$, and the terms $j\ge2$ in the
double sum have mean $O(L)$ by (8) and
$\sum_p\sum_{j\ge2}(\ln p)/\varphi(p^j)<\infty$.
For $p\le L$ the terms $j=1$, $\ell>X^{1/4}$ cost $O(\ln L)$ in
mean by the preceding tail estimate. Markov's inequality makes
all these costs $o(L\ln L)$ in probability.

It remains to consider
$$
 Z(u)=\sum_{\ell\le X^{1/4},\ \ell\mid u}b_\ell,\qquad
 b_\ell=\sum_{p\le L,\ p\mid\ell-1}\ln p.
$$
Its mean is
$$
 \sum_{\ell\le X^{1/4}}\frac{b_\ell}{\ell}+o(1)
 = (L+O(\ln L))\sum_{p\le L}\frac{\ln p}{p-1}
 \sim L\ln L.
$$
For the reciprocal sum at modulus $p$, use
[the uniform progression estimate (4)](prime-collisions.md#1-a-common-divisor-on-a-short-block)
between $\exp(L^2)$ and $X^{1/4}$, with the same proof by
Siegel–Walfisz for this upper endpoint. Below $\exp(L^2)$ the
argument of (8) costs $O((\ln L)/(p-1))$.
The variance is at most
$$
 \sum_{\ell\le X^{1/4}}\frac{b_\ell^2}{\ell}+o(1)
 \ll L(\ln L)^2 .
$$
Indeed the total rounding error in the first two moments from
counting multiples is $O(X^{-1/2}(\ln X)^2)$, and expansion of
$b_\ell^2$ uses (8) at the moduli $p$ and $pp'$ for distinct
$p,p'\le L$. Chebyshev's inequality proves the required upper
bound for the contribution of primes $p\le L$.

### 4.2. Large common prime factors

For almost every $n$, at least a fixed positive proportion of the
$m$ numbers $n+i$ have all prime factors at most $\sqrt X$. Indeed
apply [Matomäki–Radziwiłł, *Multiplicative functions in short intervals*, Theorem 1](https://arxiv.org/pdf/1501.04585#page=1)
at scale $2X$ to the indicator of $\sqrt X$-smooth integers. This
is a bounded real multiplicative function allowed to vary with $X$.
Its long mean is at least $1-\ln2-o(1)$, by counting multiples of
primes in $(\sqrt X,4X]$ and using the prime reciprocal sum.
The short-interval estimate with a sufficiently small fixed error
applies since $m\to\infty$. Changing the inclusion of an endpoint
costs $O(1/m)$ in the mean.

For two different positions $i,j\le m$ write $u=n+i$, $v=n+j$.
On the event that both are smooth in this sense, put
$$
 R_p(u)=(v_p(u)-1)_+,\qquad
 B_p(u)=\sum_{\substack{\ell\le\sqrt X\\\ell\mid u}}v_p(\ell-1)
$$
and similarly at $v$. We have
$$
 v_p(\gcd(\varphi(u),\varphi(v)))
 \le R_p(u)+R_p(v)+B_p(u)B_p(v).
$$
The expressions on the right are defined for all $u,v$ by the same
formulas. For $p>L$, primes $\ell,\ell'$ contributing to the product
must be distinct since $\ell>p>L\ge |i-j|$. Their simultaneous
divisibility conditions impose one residue modulo
$\ell\ell'\le X$. By (8),
$$
 \mathbb E B_p(u)B_p(v)\ll
 \left(\sum_{k\ge1}\frac{L}{\varphi(p^k)}\right)^2
 \ll L^2/p^2 .
$$
Summing with weights $\ln p$ over $p>L$ costs $O(L)$ by the prime
number theorem, and the $R_p$ terms cost $O(1)$ as before.
Thus the expected sum of the large-prime parts of the log gcds
over all smooth pairs is $O(m^2 L)$. With probability tending to
one this sum is $o(m^2 L\ln L)$ by Markov's inequality and there
are $\gg m^2$ such pairs. The large-prime part common to the whole
block is then $o(L\ln L)$. This proves (7) and completes (6).
