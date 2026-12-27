# A uniform binary word after disclosing the full totient residue

At one input of the [disjoint trial](paired-disjoint.md) we
can disclose $\varphi(z)\bmod 2^n$ and still extract nearly
$2\ln m$ uniform bits of $2^{-n}V(z)$. The same bit budget
can pay for further digits of the totient or of the row.
This holds at every physical start with the original uniform
distribution on all $N$ rows.

The [earlier digit bounds](paired-intact-slot-digits.md)
left a linear gap in the totient disclosure. To close it we
insert a sieve before expanding the prime indicator. Both
variables of the bilinear sum then have a useful sparsity
even on a fixed dyadic class. We also obtain a normal
transition at the end of the range when the cofactor of a
large prime is disclosed.

## 1. The word and the observations

Use the notation of the [slot estimate](paired-intact-slot-rank.md).
In particular
$$
 \begin{gathered}
   m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,
   \quad \Pi=\prod_{p\le P}p,\qquad
   N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\\
   d_0=2h=X^{.1/\ln2+o(1)},\quad z=z_*+d_0r,\quad
   g=(z_*,d_0),\quad H=d_0/g,\quad W=z/g=x+Hr,\quad x=z_*/g .
 \end{gathered}
$$
Take any of the four actual remote inputs at any slot
$.001m\le n\le .04m$. We use $X\le z\le5X$,
$\Pi\mid d_0$, $v_2(d_0)=3$ and that every prime dividing
$d_0$ is at most $2m^3$. Put
$$
 C=g\prod_{p\le P,\ p\mid g}(1-1/p),\qquad
 \chi(g)=\mathbf1_{(g,\Pi)=1}.
$$
The exact identity for the original proper divisors is
$$
    V(z)=\sum_{\substack{d\mid z,\ 1<d<z\\ (z/d,\Pi)=1}}\varphi(d)
         =CW-\varphi(z)-\chi(g).                               \tag{1}
$$
In particular $C$ is integral and $v_2(C)=o(m)$ by
[the small-prime count](paired-intact-slot-rank.md#2-factorization-and-typical-powers-of-two).
There is a possible deterministic correction
$$
    \beta_g=v_2(\varphi(g))-v_2(C)
           =\sum_{p\mid g,\ p>P} v_2(p-1)=O(B).
$$
Indeed the only possible prime here is the extra step
prime $p_*\in[m^3,2m^3]$.

Let $l\ne0$ be an integer and set
$$
               n'=n-v_2(l)\ge .0008m,\qquad l_0=l/2^{v_2(l)} .
$$
Write $[a]_b=a\bmod 2^b$. Let $j,k,w$ be nonnegative integers
satisfying
$$
                   \frac{2B+\beta_g-j-k-w}{\sqrt B}\longrightarrow+\infty .
                                                               \tag{2}
$$
For example one can take $j=\lfloor(2-\epsilon)B\rfloor+\beta_g$,
$k=w=0$ for any fixed $0<\epsilon<2$.

The following information $\mathcal O$ is allowed.

* Give $r$ modulo a prescribed positive odd integer $M_0$. In each
  of a fixed number of families indexed by $\nu$, at every
  odd prime $p\le Y_\nu$ with cutoff $Y_\nu\ge 2$, give the valuations of at most
  $s_\nu$ prescribed integer affine forms of $r$, with
  arbitrary finite caps, taking the valuation of zero to
  be infinite before capping. The forms may vary with the prime.
  This includes tests of individual residue classes.
  For a sufficiently small absolute $c_0>0$ assume
  $$
      \ln M_0+\sum_\nu(s_\nu+B^2)\ln(2Y_\nu)\le c_0 m.        \tag{3}
  $$
* Give the interval of $r$ in a prescribed partition into
  $X^{o(1)}$ intervals. Also give the indicator
  $\mathcal P=\mathbf1_{P^+(W)>X^{.735}/g^3}$, where $P^+$
  is the largest prime factor. On this event one may give
  $u=W/P^+(W)$ and the interval of $P^+(W)$ in any prescribed
  partition into $X^{o(1)}$ intervals for this $u$.

Put
$$
  \mathcal D=(\mathcal O,[r]_k,[\varphi(z)]_{n'+w}),\qquad
  U=\left\lfloor 2^j
      \left\{lV(z)/2^n+\theta(\mathcal D)\right\}\right\rfloor ,
$$
where $\theta$ is any function of the data and braces denote
fractional part.

**Theorem.** Uniformly in the legal trial parameters and
observations above,
$$
  \mathbb E\left\|\mathcal L(U\mid\mathcal D)
                  -\operatorname{Unif}\{0,\ldots,2^j-1\}
           \right\|_{\rm TV}=o(1).                            \tag{4}
$$
Here total variation is the supremum over events. The
estimate is an average over the disclosed values. All
growth and uniformity assertions are along any sequences
satisfying the stated bounds.

There is also a product estimate. Let $K$ be any nonnegative
integer satisfying
$$
                   n'-v_2(C)-j-2K\longrightarrow+\infty ,
$$
for instance $K=\lfloor .0003m\rfloor$. Then for any
$|G(\mathcal O,[r]_K)|\le1$ and any $|F|\le1$,
$$
 \mathbb E\left[G(\mathcal O,[r]_K)
   \left(F(\mathcal D,U)-2^{-j}\sum_{a<2^j}F(\mathcal D,a)\right)
                              \right]=o(1),                    \tag{5}
$$
where the sum begins at zero. Thus a separate multiplier
may use many more bits of the row, with $F$ still allowed
to use the entire indicated totient residue. We do not give
the extra row bits to $F$. Section 8 proves this addition.

For the prime records of the earlier slot result, take
$J=\lfloor c\sqrt m\rfloor$, $s_1=100J$ and $Y_1=2^J$
for sufficiently small $c$. This permits the true omission
at precision $o(2^{-J/4})$ by
[the tail bound](paired-intact-slot-rank.md#7-preserving-the-spectral-estimate).
With the example $K$ the extra multiplier in (5) can
use the full initial low-divisor records there as well.
Section 9 describes a
consequence for the unmodified comparisons and their
single-address deletions.

## 2. The score and the Fourier test

Put
$$
         Z=X^{1/B^5},\qquad
         S=\sum_{m^{10}<p\le Z,\ p\mid W}v_2(p-1).
$$
We have $(S-2B)/\sqrt{6B}\Rightarrow\mathcal N(0,1)$
uniformly. Indeed all these primes are units at the stride
$H$, and the prime-hit record has the independent residue
law up to $o(1)$ in total variation by the truncation
below, or [the activation argument §2](paired-intact-activation.md#2-when-a-totient-term-can-contribute).
Independent Bernoulli hits of means $1/p$ couple to Poisson
counts of the same means with error $O(\sum_{p>m^{10}}1/p^2)$.
By [the weighted prime sums](prime-poisson.md#1-weighted-prime-sums),
the intensities at marks $a=v_2(p-1)$ differ from $B2^{-a}$
by $O(\ln B)$ in total after weighting by $a$. Here
$\ln\ln Z=B-5\ln B+O(1)$, and replacing $1/(p-1)$ by $1/p$
costs $O(1)$ in the weighted sum. Coupling by matching
intensities changes the total mark by $O(\ln B)$ in
expected absolute value. The resulting compound Poisson
sum of independent marks with law $2^{-a}$, $a\ge1$,
has mean $2B$, variance $6B$ and the asserted normal limit.

Choose $R=o(B)$ with $R/\sqrt B\to\infty$ and
$j+k+w\le 2B+\beta_g-R$. Choose $\lambda\to\infty$ with
$\lambda\le\min(\sqrt B,R/4)$ and
$2\lambda+8\le n'-v_2(C)-j-2K$, taking $K=0$ for (4).
Set
$$
           D_*=\beta_g+\lfloor 2B-R/4\rfloor,\qquad
           L=\lceil2^{j+\lambda}\rceil .
$$
Here $L$ denotes a Fourier degree. Discard $S<D_*-\beta_g$
and $v_2(W)>\lambda$, at total probability $o(1)$.
Indeed $W$ is odd if $H$ is even, and otherwise the
second exclusion costs $O(2^{-\lambda}+1/N)$.
Each factorization of the original $W$ below is of the
form $W=u v$ with $(gu,v)=1$ and $v$ supported on primes
above $Z$. Hence the restrictions just imposed are tests
on $u$ alone, and
$$
             v_2(\varphi(gu))\ge v_2(C)+D_* .                 \tag{6}
$$
Indeed $v_2(\varphi(g))=v_2(C)+\beta_g$ and no score
prime divides $g$.

Write $e(t)=\exp(2\pi i t)$ and $T=l_0CW/2^{n'}$.
Because of (1), replacing $lV(z)/2^n$ by $T$ in the
definition of $U$ just changes the allowed rotation.
For any trigonometric polynomial
$$
      f_{\mathcal D}(t)=\sum_{|s|\le L}
                       h_s(\mathcal D)e(st),
                  \qquad \|f_{\mathcal D}\|_\infty\le1,
$$
we will prove
$$
       \mathbb E\sum_{0<|s|\le L} h_s(\mathcal D)e(sT)=o(1).   \tag{7}
$$
The coefficient functions obey $\sum_s|h_s|^2\le1$
pointwise by Parseval. They can be set to zero on any
unused formal records. The whole nonconstant test has
modulus at most two, which applies to all preliminary
exclusions. We prove (7) first without the extra multiplier.

To obtain (4), choose any record-dependent union of the
rotated word intervals. Enlarge each end by
$\delta=2^{-j-\lambda/2}$ and convolve the indicator of the
enlarged union with the Fejér kernel of degree $L$.
The result has values in $[0,1]$, is at least
$1-O(1/(L\delta))$ on the original union, and has integral
at most its original measure plus $2^{j+1}\delta$.
The tail estimate follows by integrating the pointwise
kernel bound $O(1/(L\|t\|^2))$. Thus (7) gives the desired
upper bound, and the complementary union gives the lower
bound. The worst union can be chosen at each record, proving
the expected total variation assertion.

## 3. Odd records and rough integers

Call a positive integer rough if it has no prime factor
through $Z$. Write $\Delta=C_1 B^6/m$ with $C_1$ a sufficiently
large absolute constant. We need three facts on intervals of
integers and include their proofs. Until §6 we keep the
interval labels, the branch and the disclosed cofactor fixed.

**Truncation.** In the odd record replace $r$ by any integer
affine function of an index $i$. One may add the odd
roughness test of one more integer affine form of $i$.
The latter costs $O((1+B^2)\ln(2Z))=o(m)$ in (3).
A test of these data of modulus at most one, with any
additional parameters held fixed, admits a common expansion
into residue indicators of odd moduli at most
$T_*=X^{.00001}$. The sum of the supremum norms of the
coefficients is at most $T_*$. The pointwise error is
bounded by a nonnegative function $E$ independent of the
test and the additional parameters. In the uniform model
modulo a common odd period,
$$
               \|E\|_4\le e^{-\Omega(B^2)}.                   \tag{8}
$$
On an interval of $T_0$ integers the sum of this error is
at most $T_0 e^{-\Omega(B^2)}+O(T_*)$. The same bounds hold
for the relevant moments through order four, increasing the
absolute constant in the length term as necessary.

Here are details allowing several prime cutoffs and arbitrary
caps. At each prime remove, for each form, all deterministic
levels from its constant and slope. Every remaining possible
hit at additional level $a\ge1$ is one class modulo $p^a$.
A form with all levels fixed requires no test. Work in blocks
$2^{v/2}<p\le2^v$ with $v$ decreasing geometrically by a
factor two from the logarithm to base two of the largest
cutoff, rounded upwards, down through $1\le v<2$.
Use
$$
 t_v=\sum_{\nu:\ Y_\nu>2^{v/2}}s_\nu,\qquad
 K_v=\lceil C_2(t_v+B^2)\rceil,
$$
including any extra family, with $C_2$ sufficiently large.
At one prime evaluate with zero additional depth and then
add successive differences in depth. The difference at
depth $a$ has norm at most two and vanishes unless some
form hits at this depth. In a block keep mixed differences
with sum of depths below $K_v$. The error is bounded by
$$
  E_v=\sum_{\sum a_p=K_v} 2^{\#\{p:a_p>0\}}
       \prod_{p:a_p>0}\mathbf1_{\text{some hit at depth }a_p}.
$$
To see this, order the primes and stop at the first prime
where the total reaches or crosses the limit. Telescope
its remaining differences, requiring a hit at the first
excluded depth and costing at most two, leaving later
coordinates exact. Across blocks the error majorant is
$E=\prod_v(1+E_v)-1$ by expanding each truncated operator
about the exact one.

For use also in §8 the model estimate works whenever distinct
prime coordinates are independent and a hit at depth $a$
has probability $O(t_v(a+1)/p^a)$ for the collection of
labels. Put $z_0=6/5$. In the fourth power of $E_v$, four
depths with maximum $a>0$ have $O((a+1)^3)$ possibilities
and require a hit at depth $a$. Therefore
$$
 \mathbb E E_v^4\le z_0^{-4K_v}
   \prod_{p\text{ in block}}
    \left(1+O(t_v)\sum_{a\ge1}(a+1)^4(z_0^4/p)^a\right)
                   \le z_0^{-4K_v}\exp(O(t_v)).
$$
Here $z_0^4<3$ and the reciprocal prime mass of each block
is bounded. Independence across blocks and the triangle
inequality give (8).

The odd modulus $M_0$ can be included exactly throughout
as another argument of the test, whether or not it shares
primes with the blocks. Each term in the retained expansion
or the positive majorant is periodic with modulus at most
$M_0\cdot 2^{\sum_v vK_v}$. The number and total coefficient
cost of the terms after expansion into individual residue
classes, including the fourth power of the majorant, are
bounded by
$$
              \exp\big(O(\ln M_0+\sum_v vK_v)\big).
$$
Indeed in a block each depth vector can be encoded by a
list of at most $K_v$ primes with repetitions, and one may
pay for every class of the resulting modulus. By geometric
summation $\sum_v v K_v\ll\sum_\nu(s_\nu+B^2)\ln(2Y_\nu)$.
Thus (3) with $c_0$ sufficiently small gives the claimed
bounds, including the actual interval estimates by rounding
each residue count. This argument also proves the total
variation approximation used for the score in §2.

**Sieve.** On an interval of at most $O(T_0)$ indices with
$T_0\ge X^{.003}$, along any progression of step $H$ times
a power of two, the number of rough values is
$O(\Delta T_0)$. Indeed the odd roughness probability in
the independent model is at most
$$
       \prod_{3\le p\le Z,\ p\nmid H}(1-1/p)
             \ll \frac{H}{\varphi(H)\ln Z}\ll B^6/m,
$$
by Mertens and the bound $2m^3$ on the prime factors of
$H$. The interval assertion follows by the same truncation
and CRT rounding. If a prime forces a hit the count is zero.

**Fourier coefficient sum.** At fixed additional parameters
expand the truncated $h_s$ in additive characters $e(\beta i)$,
collecting identical fractions modulo one. All denominators
are odd and at most $T_*$. If $c_{s,\beta}$ are the resulting
coefficients, then
$$
            \sum_{s,\beta}|c_{s,\beta}|^2\ll \Delta_1,\qquad
                       \Delta_1=1\ \text{or}\ \Delta.          \tag{9}
$$
Use $\Delta_1=\Delta$ when the tests have been multiplied
by the odd roughness indicator of a form with the step
just considered. This follows from Parseval on a common
odd period, $\sum_s|h_s|^2\le1$ pointwise, the independent
roughness probability and (8). The $O(L)$ errors are
harmless since $L=m^{O(1)}$. The common period itself need
not be small.

## 4. A common estimate for two factors

We describe the estimated sums before constructing the
rectangles. Use
$$
       a=a_0+Hi,\qquad b=b_0+Hh',\qquad
       W=cab,\qquad r=(cab-x)/H,
$$
where the fixed classes satisfy $ca_0b_0\equiv x\bmod H$
and $c$ is a unit modulo $H$. Take intervals of index
lengths at most $O(T_1),O(T_2)$ with $T_1,T_2\ge X^{.044}$.
We allow separated weights of modulus at most one on the
two factors. Both variables are positive. The $b$ variable
is always restricted to be rough. There are two cases.

1. In the original factorization $W=uv$ we set $a=u,b=v,c=1$.
   Assume $(ga,b)=1$ on the rectangle after the separate
   restrictions. Then $\varphi(z)=\varphi(ga)\varphi(b)$.
   Only retain $a$ satisfying (6). Take $\Delta_1=1$.
2. In a convolution used to detect a large prime, $c=u$
   is fixed with (6) and $v_2(u)\le\lambda$. The totient
   in the test is evaluated as $\varphi(gu)(ab-1)$, also
   for composite $ab$. Both $a,b$ are restricted to be
   rough. Take $\Delta_1=\Delta$.

In each case the angle in (7) is $l_0 C c ab/2^{n'}$.
The constants of the interval and cofactor observations
are fixed on the rectangle. Put
$$
          q=2^{n'-v_2(CcH^2)},\qquad q_s=q/2^{v_2(s)}
                        \quad(0<|s|\le L).
$$
We have $X^{.0007}\le q_s\le q\le 2X^{.04}$ for large $X$.
Group the first indices $i$ so that each group determines
the two disclosed dyadic data for each fixed column $h'$.

* In case 1 group by $[\varphi(ga)]_{n'+w}$ and $[i]_k$.
  There are at most $2^{n'+w-v_2(C)-D_*+k}$ groups by (6).
* In case 2 group by $a$ modulo
  $2^{\max(0,n'+w-v_2(\varphi(gu)),\ k+v_2(H))}$.
  This determines $[r]_k$ as well. There are at most
  $2^{n'+w-v_2(C)-D_*}$ groups since the latter exponent
  exceeds $k+v_2(H)$ for large $X$.

Thus for the number $R_0$ of groups
$$
                     R_0/q\ll 2^{k+w-D_*+\sqrt B}.            \tag{10}
$$
There are $O(T_1\Delta_1)$ active rows and $O(T_2\Delta)$
active columns by §3. In case 2 also insert the odd roughness
indicator of $a$ into the record test. The existing row
restriction already implies it. Using it in both places
gives the gain $\Delta_1$ in (9) as well as in the row count.

For each column $h'$ separately apply §3 in the variable
$i$. Its odd test classes are the same for all groups,
since $r$ is a fixed affine form in $i$ at this column.
The error majorant therefore costs only
$O(T_2 L(T_1 e^{-\Omega(B^2)}+T_*))$ over the entire
rectangle, with no factor for the number of groups.

Fix a group $d$ of $M_d$ active indices and a mode $s$.
After removing separate row and column phases the
oscillation is $e(a_s i h'/q_s)$ for a unit $a_s$.
The Fourier expansion in (9) gives frequencies
$$
                       a_s h'/q_s+\beta .
$$
They can coincide only with equal $\beta$ modulo one
and equal $h'$ modulo $q_s$, because $\beta$ has odd
denominator. Each class of $h'$ modulo $q_s$ has at most
$O(\Delta T_2/q_s)$ active columns by the sieve on the
step $Hq_s$. Here $T_2/q_s\ge X^{.004}/2$.
The distinct frequencies have spacing at least
$1/(q_s T_*^2)$ modulo one. Evaluation of their linear
combination on the whole first interval costs at most a
factor $O(T_1+q_s T_*^2\ln(2q_sT_*))=O(T_1)$ in squared
norm. Indeed the off-diagonal entries of the Gram matrix
are geometric sums bounded by reciprocal circular distances.
Ordering by distance gives this bound for the absolute
row sums.

Writing $c_{d,s,h',\beta}$ for the coefficients of (9),
Cauchy on each repeated frequency and then over the
$M_d$ rows bounds the sum at $d,s$ by
$$
  O\left(\sqrt{M_d T_1\Delta T_2/q_s}
             \left(\sum_{h',\beta}
                       |c_{d,s,h',\beta}|^2\right)^{1/2}\right).
$$
The columns here and below are active ones. Apply Cauchy
over $s$ with
$\sum_{0<|s|\le L}1/q_s\ll L\ln(2L)/q$ by valuation
counting. The other squared factor summed over $s$ is
$O(T_2\Delta\Delta_1)$ by (9). Finally
$\sum_d\sqrt{M_d}\ll\sqrt{R_0 T_1\Delta_1}$. By (10) the
entire rectangle contributes
$$
   \ll T_1 T_2\Delta_1\Delta
          \sqrt{2^{k+w-D_*+\sqrt B} L\ln(2L)}
                +T_1T_2 e^{-\Omega(B^2)}.                    \tag{11}
$$
The square root is $2^{-\Omega(R)}$ by the choices in §2.
In particular it beats every fixed power of $B$.

## 5. Rectangles for the original factorization

First suppose $P^+(W)\le X^{.735}/g^3$. We recall the
[separation argument](paired-intact-slot-rank.md#4-separated-factorizations-in-the-remaining-range)
to give the details of the support of case 1.
Fix $0<\eta<.01$ independently of $X$. Discard a square
of any prime above $X^\eta$ in $W$, at cost
$O(X^{-\eta}+\sqrt X/N)$ by summing the single-class
bounds. The part of $W$ supported through $X^\eta$
has expected logarithm at most $(\eta+o(1))\ln X$
by summing $(\ln p)(p^{-a}+O(1/N))$ over powers
$p^a\le5X$ with $p\le X^\eta$ coprime to $H$.
Discard this part exceeding $X^{.1}$ at cost $10\eta+o(1)$.

Color the primes above $X^\eta$ with $K_0$ colors, for
$K_0$ fixed and large. By independent uniform coloring
and expectation, some coloring has repeated colors on
two distinct prime divisors in only $O(\eta^{-2}/K_0)$
of the rows, since each $W$ has $O(1/\eta)$ such factors.
Fix it and discard those rows. Order the remaining large
prime factors of $W$ by putting primes above $X^{.25}$
first, and within each of the two ranges by color.
Take $v$ to be the first primes up to the first product
at least $X^{.25}$ and put $u=W/v$. There are enough by
$W\ge X/g$ and the small-part bound. We obtain
$$
              v\ge X^{.25},\qquad u\gg X^{.265},
                                \qquad (gu,v)=1 .
$$
Indeed if $v$ consists of a single prime above $X^{.25}$
then $u\gg X^{.265}g^2$. Otherwise $v\le X^{.5}$ and
$u\gg X^{.5}/g$. The factor $v$ is rough for large $X$,
and (6) holds because all the score primes are in $u$.

Specify the colors present, their ranges and the last
color taken for $v$. For each such pattern the restrictions
on the two factors separate, apart from their product
interval and congruence. At $v$ require exactly the
specified initial primes with the product before the last
below $X^{.25}$, and at $u$ exactly the remaining large
primes. Simplicity and the upper cutoff are imposed on
both sides. The small-part and score restrictions are
on $u$. These patterns count each retained row just once.
Their number is bounded for fixed $\eta,K_0$.

## 6. Subdivision and summation

Put $\tau=d_0N/X=X^{-.2+.1/\ln2+o(1)}$. In either case
of §4 the product $ab$ has size comparable to $Y'=X/(gc)$
and is in an interval of length at most $O(\tau Y')$,
in the class $x/c\bmod H$. Write
$$
                      R'=\tau Y'/H=N/c .
$$
Let $J_0=X^{o(1)}$ bound the total number of interval
endpoints for each fixed $c$, including all additional
partitions of the prime interval in case 2. Take
$\xi=m^{-10}/(1+J_0)$. Subdivide the first factor into
intervals $[A,(1+\xi\tau)A)$ and put $B'=Y'/A$.
In each one keep the common second-factor interval for
which **all** products stay in a single prescribed
interval, doing this separately for each prescribed interval.
The resulting second intervals are disjoint. Lost products
lie within $O(\xi\tau Y')$ of an endpoint.

Each first-factor class $a_0$ among the units modulo $H$
specifies one second class. The nominal length parameters
are
$$
               T_1=\xi\tau A/H,\qquad T_2=\tau B'/H .
$$
In case 1 these are $\gg\xi X^{.065}$ and $\gg X^{.05}$.
In case 2 below both are at least a constant times
$\xi X^{.045}$, the second even with $\xi$ removed.
One may use the actual second interval lengths divided
by $H$, each enlarged to at least $X^{.044}$.
Their sum is $O(T_2)$ since $J_0=X^{o(1)}$. Thus the sum
of the rectangle length products over all classes and
second intervals at a fixed first interval is
$O(H T_1T_2)=O(\xi\tau R')$. There are $O(m/(\xi\tau))$
first intervals, giving $O(mR')$ in total.

For case 1 the omitted boundaries cost
$O((1+J_0)(\xi+1/N))=o(1)$ in normalized mass, by
uniqueness and the reduced progression of $W$. Summing
(11) over the rectangles and dividing by $N$ gives
$$
              O_{\eta,K_0}\left(m\Delta\,2^{-\Omega(R)}
                              +m e^{-\Omega(B^2)}\right)=o(1)
$$
since $m\Delta=O(B^6)$. This settles the first branch
apart from the preliminary exclusions.

## 7. A very large prime

Now $p=P^+(W)>X^{.735}/g^3>X^{.300}$. Discard $p^2\mid W$
at negligible cost as above. Fix $u=W/p$ with $(u,H)=1$
and apply the score and two-valuation tests to $u$. All
restrictions on the prime are intervals, including
$p>P^+(u)$, and the class $up\equiv x\bmod H$. Here
$c=u$ and
$$
    Y'=X/(gu)\gg X^{.735}/g^3,\quad
    R'=N/u\gg X^{.535}/g^2,\quad U_0=\lfloor X^{.245}/g\rfloor .
$$
The parameter $u$ is held fixed in the coefficient functions
throughout. Sum first with von Mangoldt weight $\Lambda(y)$
at the integer variable $y$ replacing $p$ and insert
the roughness indicator there. It equals one on the
desired primes. Evaluate the totient in the observations
as $\varphi(gu)(y-1)$ even at composite $y$. This gives
the correct test at primes. Prime powers cost
$O(m^2\sqrt{Y'})$ since the nonconstant test is bounded
by two, and $\sqrt{Y'}/R'\ll X^{-.1675}g^{1/2}$.
The estimates below are uniform over further truncations
of the $y$ interval, so partial summation removes the
logarithmic weight at cost $O(1/m)$ times the uniform
bound for weighted sums.

Use Vaughan's identity
$$
   \Lambda=\mu_{\le U_0}*\log-
       \mu_{\le U_0}*\Lambda_{\le U_0}*1
       +\Lambda_{\le U_0}+\mu_{>U_0}*\Lambda_{>U_0}*1 .
$$
It follows from $\mu*1=\mathbf1_{y=1}$ and
$\Lambda*1=\log$. The short term misses the interval.
Roughness of the product is equivalent to roughness of
every factor, so it separates in all convolutions.

### The bilinear term

In the last term write $y=ab$ with $a,b>U_0$, with
weights $\mu(a)$ and $\sum_{d\mid b,d>U_0}\Lambda(d)$,
restricted to rough factors. The second weight is bounded
by $\ln b=O(m)$. Divide by this size before using (11)
in case 2. Since $\tau/H=gN/X$ both pre-subdivision
lengths $\tau A/H,\tau B'/H$ are $\gg X^{.045}$,
as required in §6.

To account for lost boundary products without uniqueness,
take a dyadic range $a\asymp A$ and $b\asymp Y'/A=B'$.
At any endpoint and for each $a$ coprime to $H$, the
possible $b$ are on one progression with step $H$
in an interval of length $O(\xi\tau B')$. The count
over this range is $O(\xi R'+A)\ll(\xi+X^{-.045})R'$.
There are $O(m)$ ranges and $O(1+J_0)$ boundaries.
After removing the log weight and using
$\sum_u R'\ll mN$, the normalized total boundary cost is
$O(m^2(1+J_0)(\xi+X^{-.045}))=o(1)$.

For the retained terms, §6 and (11) with $\Delta_1=\Delta$
now give the normalized cost, including partial summation,
$$
               O\left(m^2\Delta^2 2^{-\Omega(R)}
                         +m^2 e^{-\Omega(B^2)}\right)=o(1).
$$
The two roughness factors in (11) absorb both the geometric
subdivision and the harmonic sum over the cofactors $u$.

### The two initial convolutions

Fix the initial factor $d\le U_0^2$, rough and coprime
to $H$. Its coefficient is bounded by $O(m)$ since
$\sum_{e\mid d}\Lambda(e)=\ln d$ in the unrestricted
second convolution. Write $y=dv$. The variable $v$ lies
on one progression of step $H$ with at most $O(R'/d)$
indices. If $H$ is odd impose the required odd parity of
$v$ by doubling the step. Denote the resulting step
by $H'$. Apply the truncation in §3 to the odd records
and the odd roughness test on $v$, leaving the varying
dyadic data as parameters. In each retained term the
index is restricted to a class of odd modulus $S_0\le T_*$.
Refine separately at each of the interval endpoints.

For each $s\ne0$ in (7) the increment of the exponential
is $sl_0 Cud H'S_0/2^{n'}$, of reduced period
$$
                   Q_s=2^{n'-v_2(s C u H')}.
$$
The surrogate totient residue has period dividing
$2^{\max(0,n'+w-v_2(\varphi(gu) H'))}$ since $d,S_0$
are odd. The row residue has period dividing $2^k$.
Both are strictly smaller powers than $Q_s$ by (6),
$v_2(u)\le\lambda$ and
$$
        v_2(s)+w\le \log_2 L+w\le 2B+\beta_g-3R/4+O(1).
$$
Therefore summation over a full period $Q_s$ vanishes
exactly. Every partial period costs at most $2^{n'}$
times the coefficient bound, also uniformly over any
additional interval truncation. Partial summation removes
the possible weight $\ln v$ at cost $O(m)$.

Summing all errors, the length term in §3 is bounded by
$m^{O(1)}R' e^{-\Omega(B^2)}$ for each $u$, since
$\sum_{d\le U_0^2}1/d\ll m$ and the intervals partition
the range. Rounding and partial periods cost at most
$$
      m^{O(1)}(1+J_0) T_* U_0^2 2^{n'}
                      \ll R' X^{-.0049},
$$
using $U_0^2/R'\ll X^{-.045}$ and $T_*=X^{.00001}$.
These costs are negligible also after summing over $u$.

This finishes (7) in both branches. The limsup of the
remaining normalized errors is $O(\eta+\eta^{-2}/K_0)$
from §5. First take $K_0\to\infty$ and then $\eta\downarrow0$.
The approximation in §2 proves (4).

## 8. A separate multiplier with more row digits

We prove (7) with the additional multiplier $G$ of (5).
The point is that $G$ has no totient argument. Write
$D=2^K$. In the initial convolutions of §7
the extra dyadic parameter has period dividing $D<Q_s$.
The same proof works for the combined multiplier. We check
the rectangle estimate (11) in detail.

Use the notation of §4 and fix a pair of classes $a_0,b_0$.
There are two separate odd expansions.

* In the coefficient $h_s$ insert the odd roughness test
  of $a$ in case 2 as before. For each fixed column $h'$
  and row group $d$ use the truncation in $i$ of §3, with
  all deterministic levels removed for that column. Write
  $H_{s,d,h'}(\rho)$ for the truncated function of the odd
  residue $\rho$ of $i$. On a common odd period, (9) and
  the uniform fourth moment of the error give
  $$
      \mathbb E_\rho\sum_s|H_{s,d,h'}(\rho)|^2\ll\Delta_1,
       \qquad
      \mathbb E_\rho\left(\sum_s|H_{s,d,h'}(\rho)|^2\right)^2
              \ll1 .                                         \tag{12}
  $$
  Indeed the true squared sum is at most one and the
  vector error in Euclidean norm is at most
  $O(\sqrt L)$ times the common error majorant.
* In $G$ insert the odd roughness test of $b$, already
  enforced on the columns. Truncate the odd records with
  two independent uniform odd coordinates $\rho,\nu$
  corresponding to $i,h'$. The dyadic parameter depends
  only on $i,h'\bmod D$. Denote the resulting kernel by
  $K_{i\bmod D,h'\bmod D}(\rho,\nu)$. Its absolute value
  for every pair of dyadic coordinates is bounded by
  $$
             P(\rho,\nu)=\mathbf1_{b\ {\rm odd\text{-}prime\ rough}}
                                      +E'(\rho,\nu),
  $$
  where the indicator means that $b_0+H\nu$ avoids the odd
  primes through $Z$. The positive error majorant $E'$
  satisfies (8) on this two-coordinate model.

To justify the last expansion, first write the affine
labels of $r$ as affine forms of
$$
    t=(ab-a_0 b_0)/H=b_0 i+a_0 h'+H i h',
          \qquad r=(ca_0 b_0-x)/H+ct.
$$
Remove all deterministic levels for these forms in $t$,
including the levels forced by $c$. For $p\mid H$, $t$
is uniform modulo $p^a$ for each fixed $h'$, since $b_0$
is a unit. For $p\nmid H$, one prescribes a product of
two uniform residues. Its probability of any given value
modulo $p^a$ is at most $(a+1)/p^a$, by sorting the first
factor by valuation. The extra test of $b$ uses at most
one more class per prime. These are the hit bounds used
in §3. A term of the truncation or its error majorant is
periodic in both indices modulo the same odd modulus at
most $T_*$. Splitting into pairs of residues still gives
total complexity $\le T_*$ by taking $c_0$ sufficiently
small in (3). The period estimates also apply to the
fourth moment of the majorant. Thus the moment bounds
transfer to the actual rectangle with an additive cost
$O(T_*(1+T_1+T_2))$ by rounding the two interval counts.
The product substitution costs at most $E+E'+EE'$
per frequency for the two majorants $E,E'$. The first has the required moment bounds for
each fixed column and the second on the rectangle, so
Cauchy gives a total $O(T_1T_2 e^{-\Omega(B^2)})$.
As before the first majorant is common to every group.

Fix $s\ne0$, $d$, and $\rho$. For each column form the
operator into the normalized dyadic coordinate $i\bmod q_s$
with entries
$$
       e(a_s i h'/q_s) K_{i\bmod D,h'\bmod D}(\rho,h').
$$
Here the second argument $h'$ of the odd record is reduced
modulo the common odd period. The squared operator norm
from ordinary counting on the column interval to normalized
dyadic measure is at most
$$
               O(T_2/q_s)\,\mathbb E_\nu P(\rho,\nu)^2.      \tag{13}
$$
Indeed on both dyadic groups modulo $q_s$ with probability
measure, keeping the odd arguments fixed, the operator
norm is at most $P(\rho,\nu)/\sqrt{q_s}$.
To see this, split the input by its classes modulo $D$.
At fixed $i\bmod D$ the contribution from one input class
is the ordinary normalized Fourier transform of that piece,
multiplied by the corresponding $K$ entry. Translating
$i$ by $q_s/D$ preserves $i\bmod D$ since $D^2\mid q_s$,
and multiplies the different contributions by distinct
characters. Hence they are orthogonal and Parseval proves
the norm bound. For the divisibility, $v_2(c)\le\lambda$,
$v_2(H)\le3$ and $v_2(s)\le j+\lambda+1$, so
$$
           \log_2 q_s\ge n'-v_2(C)-j-2\lambda-7>2K.
$$

Apply this estimate to the adjoint and average the squared
norm over $\nu$. Evaluating the second coordinate on the
actual interval of $h'$ costs $O(T_2)$ in squared norm,
by the same character spacing as in §4. In detail the
dyadic frequencies have denominator dividing $q_s$ and
the odd denominators are at most $T_*$. Coprimality
identifies distinct product characters with distinct
frequencies on the interval. This proves (13).

Now take column weights bounded by
$|H_{s,d,h'}(\rho)|$ on the allowed columns. These include
any separate column phases or weights. Apply (13),
average over $\rho$, and evaluate on the actual first
interval. This last step costs $O(T_1)$ in squared norm
since the product has odd denominators at most $T_*^2$
and $q_sT_*^4\ln(2q_sT_*)=o(T_1)$. We have obtained,
before summing against the first weights, a squared norm
at most
$$
  O(T_1 T_2/q_s)
     \sum_{h'\ {\rm active}}
       \mathbb E_\rho\left[
          |H_{s,d,h'}(\rho)|^2\mathbb E_\nu P(\rho,\nu)^2\right].
                                                               \tag{14}
$$
The sum of the expectations over $s$ for any one active
column is $O(\Delta_1\Delta)$. Indeed the inner average
of $P^2$ is at most $O(\Delta)+2\mathbb E_\nu(E')^2$.
Use (12) for the first term, then Cauchy, (12) and (8)
for the second term. With $O(T_2\Delta)$ active columns,
the sum in (14) over all modes apart from the prefactor
is therefore $O(T_2\Delta^2\Delta_1)$. Summation against
the row weights in group $d$ costs $\sqrt{M_d}$ in norm.
Cauchy over $s$ with $\sum_s1/q_s\ll L\ln(2L)/q$ and
then the group summation of §4 recover (11).

Finally convolve the bounded step function
$F(\mathcal D,\lfloor2^j\{t+\theta(\mathcal D)\}\rfloor)$
with the Fejér kernel from §2. Its integral is the desired
uniform average and the pointwise error is $o(1)$ outside
distance $\delta$ of the word boundaries. These exceptional
strips have total probability $o(1)$ by the unweighted
version of (7), using the same enlarged-set majorant as
in §2. Multiplication by $G$ costs at most one throughout.
This proves (5).

## 9. A test on the remaining entries of the list

Return to the [actual comparisons](paired-intact-point.md)
at either reference $i$. In this section $L$ again denotes
the length of the finite remote lists. Put
$$
  A=D_L^t(2r)-D_m^t(i),\qquad Y=D_\infty^t(2r)-D_\infty^t(i),
        \qquad V_n=\sigma 2^{-n}V(z)
$$
with the original sign $\sigma$ at the chosen address.
Take the data of §1 at $l=1$ with
$k+w\le 2B+\beta_g-\omega(\sqrt B)$ and
$n-v_2(C)-2K\to\infty$. Include in $\mathcal O$
the incoming labels at $L+1,\ldots,L+2J$ in the four
remote columns through $2^J$, with $J$ as in §1. This
makes the true omission $A-Y$ known up to $o(1)$ uniformly,
since the prime 2 has fixed divisibility at each label
and the reference correction is constant across the rows.

For a turn $Z_0$ let
$$
 M(Z_0)=\sup_{|f|=|g_0|=1}
   \left|\mathbb E\left[e(Z_0) f(\mathcal D)
                          g_0(\mathcal O,[r]_K)\right]\right|.
$$
In particular this dominates the mean conditional modulus
given $\mathcal D$, by taking $g_0=1$ and choosing the phase
of $f$ separately at each value of the data. If **either**
$|\mathbb E e(A)|$ or $|\mathbb E e(Y)|$ is at least $.832$,
then for all sufficiently large scales
$$
                 \max\{M(A-V_n),M(Y-V_n)\}<.4193.              \tag{15}
$$
Thus the [earlier deletion test](paired-intact-slot-digits.md#6-a-test-on-the-rest-of-the-actual-list)
allows the full totient residue and the additional separate
multiplier.

Indeed take $j\to\infty$ slowly enough for (2) and the
condition on $K$ in (5). For every fixed nonzero integer
$a$, (5) implies $M(aV_n)=o(1)$.
Use $F(\mathcal D,U)=f(\mathcal D)e(a\sigma U/2^j)$
with zero rotation. The approximation costs $O_a(2^{-j})$
and the uniform word average vanishes for large $j$.
Now $M(A)=M(Y)+o(1)$ by the omission estimate, and
likewise after deletion. Choose separate optimizing
rotations for $A$ and $A-V_n$, aligning their expectations.
The quotient of the two rotations has the same product
form, as does every integer power of the quotient.
The triangle inequality and uniform trigonometric
approximation therefore give, for $s=1.31$,
$$
          s M(A)+M(A-V_n)\le \int_0^1|s+e(x)|\,dx+o(1).
$$
Subtracting $.832s$ from the integral gives less than
$.41922$ by [the numerical bound](paired-intact-shell.md#3-a-common-budget-including-the-uncut-trial).
This proves (15). If $Y$ is integral on every row, both
quantities in (15) are even $o(1)$ by $M(-V_n)=o(1)$.
The single-input argument leaves the intact modulus open.
In (1) the affine slope driving the oscillation can cancel
between columns of the paired comparison.

## 10. The transition when the large-prime cofactor is known

There is a sharp threshold in $j+w$ for the experiment
with the cofactor disclosure on a positive fraction of
rows at every start. Reveal the event
$$
               E=\{X^{.75}\le P^+(W)\le X^{.79}\}
$$
and on it the cofactor $u=W/P^+(W)$, as permitted by §1.
Keep the remaining observations and any allowed rotation.
Instead of (2), for fixed real $y$ suppose
$$
       j+w=2B+\beta_g+y\sqrt{6B}+o(\sqrt B),\qquad 0\le k\le .0007m .
$$
Then with $\Phi$ the standard normal distribution function,
$$
  \mathbb E\left[
   \left\|\mathcal L(U\mid\mathcal D)
                 -\operatorname{Unif}\{0,\ldots,2^j-1\}
   \right\|_{\rm TV}\ \middle|\ E\right]
                =(1-2^{-j})\Phi(y)+o(1).                     \tag{16}
$$
The assertion concerns precisely this disclosure of $u$.
It permits a loss even for a single leading bit when enough
additional totient digits are given.

The prime $p$ in the defining interval is unique on $E$,
and $\Pr(E)=\ln(.79/.75)+o(1)$ by Mertens with a rounding
error $O(X^{.79}/N)$. Given any one such prime dividing $W$,
the rows form a progression of length $\gg X^{.01}$
with stride a unit at every prime of the score $S$ in §2.
The CRT approximation of §3 hence gives the same normal
limit uniformly on these progressions. On $E$ all score
primes hitting $W$ occur in $u$, which is at most $5X^{.25}$.
Define
$$
  D_u=v_2(\varphi(gu))-v_2(Cu)
       =\beta_g+\sum_{\ell\mid u,\ \ell\nmid g}v_2(\ell-1)
$$
where the sum is over primes. The identity uses that $u$
is odd whenever $g$ is odd, since then $H$ is even. If
$2\mid g$ the power of two from $u$ contributes exactly
$v_2(u)$ extra to $v_2(\varphi(gu))$. Every prime in the
sum exceeds $P$, because $\Pi\mid gH$ and $(W,H)=1$.
Consequently $D_u-\beta_g-S$ is nonnegative and has
conditional expectation $O(\ln B)$. Bound the remaining
contributions by summing over all rows the hits of primes in
$(P,m^{10}]$ and $(Z,5X^{.25}]$ with weights $v_2(p-1)$.
The weighted sums of §2 give the claimed estimate, with
rounding cost $O(mX^{.25}/N)$, and $E$ has positive
limiting mass. Thus on $E$
$$
          (D_u-\beta_g-2B)/\sqrt{6B}\ \Longrightarrow\ \mathcal N(0,1).
$$

On $D_u\le j+w-B^{1/4}$ the record gives $p$ modulo
$2^{n'+w-v_2(\varphi(gu))}$ by dividing the residue of
$\varphi(gu)(p-1)$ by its known factor. Here
$v_2(Cu)=o(m)$ after discarding $v_2(u)>\sqrt B$ at conditional
cost $o(1)$ by the same estimate as in §2. Thus $Cup$
modulo $2^{n'}$, and hence the angle in §1, has at most
$\max(1,2^{D_u-w})$ possible values
modulo one, even after the rotation. The distance from
uniform for its word lies between
$1-2^{-j}-2^{-B^{1/4}}$ and $1-2^{-j}$ by the support bound.
This case is measurable from the data.

On $D_u\ge j+w+B^{1/4}$ use only the very large prime
argument of §§4, 6 and 7, with $D_u$ itself in place of
the score bound, again with $v_2(u)\le\sqrt B$.
No exclusions of small scores or prime squares in $u$
are needed.
Take Fourier degree $\lceil2^{j+B^{1/4}/4}\rceil$ and
enlargement $2^{-j-B^{1/4}/8}$ in §2. The number of
row groups in case 2 is at most
$$
        2^{\max(0,n'+w-v_2(\varphi(gu)),k+v_2(H))}
                              \le 2^{n'-v_2(Cu)-j-B^{1/4}}
$$
for large scales, since $n'\ge .0008m$ and $j=O(B)$.
As $q=2^{n'-v_2(Cu)-2v_2(H)}$, use this count directly in (10).
The square root in (11) then saves $2^{-\Omega(B^{1/4})}$,
sufficient against all remaining powers of $B$. The two
dyadic periods in the initial convolutions are still
strictly smaller than $Q_s$. The same approximation by
enlarged intervals gives an $o(1)$ contribution to the
expected conditional distance on this case.

The strip between the two cases has conditional probability
$o(1)$ by continuity of the normal limit, and the first
case has conditional probability $\Phi(y)+o(1)$. This
proves (16).
