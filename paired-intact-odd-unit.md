# Every digit of the odd part of a totient

At a prescribed input of the [original pairing](paired-disjoint.md)
we can give the exact power of two dividing the totient. The
remaining odd integer is asymptotically uniform on the odd
residues at every sublinear binary depth, conditionally on the
row observations below. In particular the bit of weight two
in this odd integer is fair even given all the higher bits in
the word.

The proof uses four freely summed prime divisors. In each of
two pairs we vary the two valuations of $p-1$ while fixing
their sum. The different valuations put the multiplicative
Fourier transforms on disjoint sets of characters. This is
useful even at conductor four, where a restriction to
$p\equiv3\bmod4$ alone could leave the character of $(p-1)/2$
completely determined by a character of $p$. In fact for
$p\equiv3\bmod4$ the nonprincipal character modulo four
at $(p-1)/2$ equals $1$ on $p\equiv3\bmod8$ and $-1$
on $p\equiv7\bmod8$. These agree with the values of
the character $(-2/p)$.

The main estimate is [the sum over types](#summing-the-types-simultaneously-on-primes).
For a nonprincipal character of conductor $C$ on the tested
units, each of the four prime sums gains $C^{-1/2}$. Each
pair also gains $1/K$ from the $K$ possible allocations of
its valuations, apart from logarithms. The largest cost
elsewhere is $\sqrt C$ from a very large prime divisor.
The resulting $C^{-3/2}$ is summable over the characters,
and increasing $K$ handles the bounded conductors too.

## 1. Statement

Use the [single input](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list)
$z=z_*+d_0 r$ with $X\le z\le5X$, $N\le r<2N$,
$N=\lfloor X^{.8}\rfloor$, $m=\lfloor\log_2 X\rfloor+1$.
Here $d_0=X^{.1/\ln 2+o(1)}$, its odd part is squarefree
supported on primes through $2m^3$, and $v_2(d_0)=3$.
Put $g=(z_*,d_0)$ and $W=z/g$. We allow every physical
start, gap, step and choice of the remote address.

Optionally first restrict the rows to one prescribed class
modulo an odd squarefree $D\le X^{.04}$ with $(D,d_0)=1$,
$P^+(D)=X^{o(1)}$, on which $(z,D)=1$. The default is $D=1$.
Here $P^+(a)$ denotes the largest prime factor, with
$P^+(1)=1$. All probabilities use the uniform distribution
on the resulting rows.

Fix a finite set of primes $\mathcal Q$ containing 2. For
$q\in\mathcal Q$ and a positive integer $a$ write
$$
      F_q(a)=v_q(\varphi(a)),\qquad
      U_q(a)=\varphi(a)/q^{F_q(a)},\qquad
      U(a)=(U_q(a))_{q\in\mathcal Q}.
$$
Use positive depths $n_q=o(m)$ and the product of unit groups
$$
             \mathcal G=\prod_{q\in\mathcal Q}
                              (\mathbb Z/q^{n_q})^\times .
$$
The observations $\mathcal D$ can include all the following.

* Give the exact $F_q(z)$ for all $q\in\mathcal Q$, the flag
  $P^+(W)>X^{.735}/g^3$, and the full factor of $W$ supported
  through any prescribed $Z_0=X^{o(1)}$.
* Give $r$ modulo any integer $R_0=X^{o(1)}$ and its interval
  in any partition into $X^{o(1)}$ intervals.
* In family $\nu$, at each prime through $Y_\nu\ge2$, give
  the valuations of at most $a_\nu$ prescribed integer affine
  forms of $r$. The forms may vary with the prime. Exact
  valuations or arbitrary caps are allowed, with value
  $+\infty$ at zero before capping. Assume
  $$
                 \sum_\nu(1+a_\nu)\ln(2Y_\nu)=o(m).
  $$
  For example one may give the record of
  [the early input](paired-intact-early.md) for any
  $J=o(\sqrt m)$ and also $O(\ln m)$ labels through
  $X^{1/(\ln m)^5}$.

**Theorem.** Uniformly along sequences satisfying these
hypotheses,
$$
 \boxed{\displaystyle
 \mathbb E_{\mathcal D}
       \left\|\mathcal L((U_q(z)\bmod q^{n_q})_{q\in\mathcal Q}\mid\mathcal D)
                        -\operatorname{Unif}(\mathcal G)\right\|_{\rm TV}
                  =o(1).}                                      \tag{1}
$$
Thus we may supply all the odd-prime coordinates, or any
function of them, while testing the binary word. In particular
we may give an ordinary congruence of $\varphi(z)$ at any fixed
odd modulus by including its prime factors and enough digits.
The error is averaged over the observations. Conditioning
further on any event determined by the observations with
probability bounded below preserves an $o(1)$ bound. There
is no relative estimate here for individual events of
vanishing probability.

For $\mathcal Q=\{2\}$ this is the joint uniform law of
bits $1,\ldots,n_2-1$, counting the least bit as bit zero.
Any subset selected using $\mathcal D$ can be revealed first.
The others remain uniform in mean conditional total variation,
by applying the triangle inequality to the joint law and its
marginal. Section 9 gives the odd grids at the original
denominator and the effect of the smooth cutoff.

### Scales for the proof

We can work on one interval of the partition, discarding
intervals with fewer than $N/(mD\mathcal N)$ rows, where
$\mathcal N$ is the number of intervals. This costs $O(1/m)$.
Renumber the retained progression by consecutive integers,
again denoted by $r$, and let $N'$ be its length. The
observations on the old row become affine tests and residue
information on the new one. Write
$$
 \begin{gathered}
 W=x+Hr,\qquad H=d_0D/g,\qquad (x,H)=1,\qquad
 H_1=H\big/\prod_{q\in\mathcal Q}q^{v_q(H)},\\
 N'=X^{.8+o(1)}/D,\quad
 \tau=HN'g/X=X^{-.055730\ldots+o(1)},\qquad
 H/\tau\le X^{.24+o(1)}/g .
 \end{gathered}                                                \tag{2}
$$
Here $g\le X^{.145}$, $H/H_1=O_{\mathcal Q}(1)$, and $H_1$
is squarefree with $P^+(H_1)=X^{o(1)}$. In particular
$\tau A/H_1\gg X^{.005-o(1)}$ when $A\gg X^{.245}/g$.
We use $e(u)=\exp(2\pi i u)$, and normalized Fourier
coefficients on finite groups. Constants may depend on
$\mathcal Q$.

## 2. A sieve bound with a positive error

For $Y>1$ let $\mathcal R_Y(j)$ indicate that $j$ has no
prime divisor $p\le Y$ outside $\mathcal Q$. For a sufficiently
large parameter $a$, including fixed values, we use
$$
  0\le V_Y(j)-\mathcal R_Y(j)\le E_Y(j),\qquad E_Y(j)\ge0.      \tag{3}
$$
Both $V_Y,E_Y$ are sums of divisibility indicators
$\mathbf1_{l\mid j}$ with signed coefficients on squarefree
$l$ prime to $\mathcal Q$. The level and sum of absolute
coefficients are $\le Y^{O(a^2)}$ for $Y\ge2$. If $Y<2$
take $V_Y=1,E_Y=0$. The coefficients of $V_Y$ have absolute
value at most one.

In the independent model of divisibilities, any subset of the
sieve primes may be forbidden to hit, with probability $1/p$
of a hit at each remaining prime. Write $V$ for the product
of $1-1/p$ over those remaining primes. Then
$$
             \mathbb E V_Y\ll V,\qquad
             \mathbb E E_Y\ll e^{-c a^2} V                   \tag{4}
$$
for an absolute $c>0$. To prove this, group primes in
$Y^{2^{-i-1}}<p\le Y^{2^{-i}}$, $i\ge0$. In block $i$ use
the even Bonferroni upper sum through order
$r_i=2\lceil(a+i)^2\rceil$ on the number of hits. It is
nonnegative and differs from the no-hit indicator by at most
the binomial coefficient of order $r_i$. Use the product of
the upper sums for $V_Y$. For $E_Y$ sum this product over
the choices of one block whose upper sum is replaced by its
binomial coefficient. Each block has bounded reciprocal prime
mass by Mertens, so its no-hit probability is bounded below
and the binomial has mean at most $O(1)^{r_i}/r_i!$.
Independence gives (4). The bound for the level follows
from $\sum_i2^{-i}r_i\ll a^2$. Each divisor occurs at most
once per product, giving the coefficient bounds too.

On a unit progression of step $d$ with nominal count $T$
(interval length divided by $d$), the count passing the sieve is
$$
          \ll T\,\frac{d}{\varphi(d)\ln Y}+O(Y^{O(a^2)}).      \tag{5}
$$
Indeed expand $V_Y$ and round each count. The main term
uses (4) forbidding primes dividing $d$, followed by Mertens.
When $Y<2$ the same bound holds by counting directly. We use
$\ll1/\ln Y$ as an upper bound on density also when it exceeds
one. The analogous count for $E_Y$ has the extra factor
$e^{-c a^2}$ on the main term.

## 3. Fourier expansion of the observations

Put $Y_{\max}=\max(2,\max_\nu Y_\nu)$. Choose $w\to\infty$
so slowly that
$$
 Z=X^{1/w}\ge\max(Z_0,R_0,Y_{\max},2m^3),\qquad
                         \sqrt w\ln Y_{\max}=o(m).
$$
Enlarge the smooth observation to the full $Z$-smooth part
$s$ of $W$ and write $W=s y$. Then $y$ has no prime factor
through $Z$, $(gs,y)=1$, and $(s,H)=1$. We may restrict to
$s\le X^{1/\sqrt w}$ with $o(1)$ loss since
$\mathbb E\ln s\ll\ln Z$ by the progression counts for prime
powers. Indeed the sum over $p\le Z$, $p^j\le5X$ uses
$\ln p\,(p^{-j}+1/N')$ at primes coprime to $H$. We will use
the Euler product bounds
$$
 \sum_{\substack{s\ Z\text{-smooth}\\(s,H)=1}}\frac1s
       \ll \ln Z\frac{\varphi(H_1)}{H_1},\qquad
 \sum_{\substack{u\le5X\\\mathcal R_Y(u)=1}}\frac1u
       \ll \frac{m}{\ln Y}\qquad(1<Y\le5X).                  \tag{6}
$$
For the first, primes dividing $H_1$ above $Z$ have reciprocal
sum $o(1)$. In the second the fixed primes of $\mathcal Q$
cost a bounded factor.

Take a test of modulus at most one depending on the
observations and an external tuple $\mathbf t\in\mathcal G$,
centered by subtracting its mean in $\mathbf t$. We may take
the supremum over all such tests. We describe an approximation
before any summation over Fourier frequencies.

At primes of $\mathcal Q$ give enough digits of $r$ to recover
the local part of $r\bmod R_0$ and at least
$\lceil10\log_q m\rceil$ digits at each such $q$. This recovers
the local valuations of all prescribed forms with probability
$1-o(1)$. Remove the forced power first. A remaining nonconstant
test capable of a further hit has unit slope and the probability
of needing more digits is $O(m^{-10}+1/N')$ per label.
There are $o(m)$ labels per prime. Let $L_q=o(m)$ be the row
precision so chosen. On the local units the indicator
of $s y\equiv x\bmod q^{v_q(H)}$ and, when it holds, the
specified row digits are functions of $y\bmod q^{L_q+v_q(H)}$.
Set the test to zero on incompatibility. Denote the product
of these local unit groups by $\mathcal T$.

At the remaining primes use the coset
$$
                     y\equiv x/s\bmod H_1
$$
inside the units at the common lcm of the moduli in the
record, including the factors of $H_1$ needed for the affine
substitution $r=(s y-x)/H$. Any finite caps can be used here.
For exact valuations, take caps beyond the maximum finite
valuation on the physical interval, with a further sentinel
value for zero. Include the part $R_1$ of $R_0$ outside
$\mathcal Q$ in the baseline, meaning that $r\bmod R_1$ is
specified first. We use the uniform measure on this coset of
units, called the unit model. Baseline classes that are
inconsistent in this model can be omitted.

### Truncation and transfer

Apply the [prime-block difference expansion](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes)
to the free digits of $y$ after specifying the baseline. At a
prime $p$ remove fixed levels of each label first. Any hit at
additional depth $k$ is one residue of the free digits modulo
$p^k$. In the unit model it has probability at most
$2p^{-k}$, since an otherwise free variable may be conditioned
to be a unit. In the block
$Y_{\max}^{2^{-i-1}}<p\le Y_{\max}^{2^{-i}}$ put
$$
     A_i=\sum_{\nu:\,Y_\nu>Y_{\max}^{2^{-i-1}}} a_\nu,
   \qquad T_i=\lceil C(A_i+\sqrt w+i+1)\rceil .
$$
Keep mixed differences of total additional depth less than
$T_i$. As in the cited expansion the absolute block error
on a test of norm one is bounded by the sum over total
depth exactly $T_i$ of
$$
             \prod_{p:\,k_p>0}
               2\,\mathbf1_{\text{some label hits at depth }k_p}.
$$
Indeed telescope the first coordinate reaching the depth
budget from its first excluded level onward, leaving later
coordinates exact. The square of this bound has expectation
at most $(3/2)^{-2T_i}\exp(O(A_i))$. In the two depth vectors
at one prime with maximum $k>0$ it costs $O(A_i/p^k)$ for
a hit and there are $2k+1$ choices. The resulting generating
series converges since $p\ge3>(3/2)^2$. By independence over
blocks the product of one plus these error bounds, less one,
has $L^2$ norm $o(1)$ for large absolute $C$. This majorant
is common to the external tuple, local row digits and the
totient valuations. The repeated difference operations are
linear and preserve centering. We extend the original test
to any incompatible formal observations by zero before
centering, so that these operations are always defined.

Every retained term or majorant term on the coset uses a
modulus $H_1 d$, where $d=X^{o(1)}$ is supported through
$Z$ outside $\mathcal Q$. Indeed the extra digits for the
baseline cost at most $R_1$, and
$$
        \ln R_1+\sum_i T_i\,2^{-i}\ln Y_{\max}
                  \ll \ln R_1+(1+\sqrt w)\ln Y_{\max}
                          +\sum_\nu a_\nu\ln(2Y_\nu)=o(m).
$$
The same bound on the logarithmic scale covers the number
and sizes of all terms, including a residue expansion on
each term's own modulus. One can encode depths by lists of
primes with repetitions. A positive majorant term is a
nonnegative combination of residue indicators.

To charge the majorant on physical rows, retain the roughness
of $y$. For this $s$ the number of physical representatives
of a unit class on the coset modulo $H_1 d$ is
$$
 \ll \frac{N'}{s d\ln Z}\frac{H_1 d}{\varphi(H_1 d)}
                                       +X^{o(1)}
$$
by (5). Use a fixed parameter after $s\mid W$ and ignore the
restrictions at $\mathcal Q$. Nonunit classes at observed
primes are empty. The main bound equals a constant times
$$
       \frac{N'}{s\ln Z}\frac{H_1}{\varphi(H_1)}
                         \frac{\varphi(H_1)}{\varphi(H_1 d)} .
$$
The final ratio is the unit model probability of this class.
Sum the positive coefficients, then sum over $s$ by (6).
All rounding errors together are $X^{o(1)}$, proving a common
$o(1)$ error in mean. This prevents a factor $\ln Z$ from
multiplying the truncation error.

### The coefficient bounds

For fixed $s$, branch and valuation tuple $\mathbf f$, expand
the truncated test on the three finite groups. With constant
coset phases absorbed, it has the form
$$
       \sum_{\psi\ne1,\ \theta,\ \xi}
           c_{\mathbf f,\psi,\theta,\xi}\,
                    \psi(\mathbf t)\theta(y)\xi(y).            \tag{7}
$$
Here $\psi$ is a character on $\mathcal G$, $\theta$ on
$\mathcal T$, and the $\xi$ are distinct on the subgroup of
the remaining units reducing to one modulo $H_1$. Choose
each $\xi$ primitive of conductor $X^{o(1)}$ outside
$\mathcal Q$, with the trivial representative for the
trivial restriction. In fact each restriction comes from a
character modulo some $H_1 d$. Multiply by a character modulo
$H_1$ to remove all factors at primes outside $d$, changing
only a constant on the coset. The remaining conductor divides
$d^2$ since $H_1$ is squarefree. There are only $X^{o(1)}$
possible representatives even though the common lcm may be
much larger. Use one list for all choices of parameters,
padding by zeros.

Uniformly in $\mathbf f,\psi$ we have
$$
 \sum_{\theta,\xi}|c_{\mathbf f,\psi,\theta,\xi}|^2\ll1,
 \qquad
 \sum_\xi\left|\sum_\theta c_{\mathbf f,\psi,\theta,\xi}
                               \theta(\eta)\right|^2\ll1
                            \quad(\eta\in\mathcal T).           \tag{8}
$$
These follow from the unit model second moment and Parseval,
in the second bound fixing the local coordinate before taking
the other transforms. In prime identities below extend each
primitive representative by zero at nonunits of its own
conductor. Formula (7) as an identity is needed only on the
original units.

## 4. A bound on a long factor

Use a smooth weight on the physical interval of $W$,
supported inside and equal to one except on boundary strips
of relative width $\le\zeta\tau$, with fixed $0<\zeta<.1$.
This costs $O(\zeta+1/N')$ on the original bounded test.
For a product $W$ insert
$$
                   1=\frac{X}{gW}\cdot\frac{gW}{X}.
$$
Put the second factor in the smooth weight, leaving reciprocal
weights on the integer factors. The modified weight has an
expansion $\int w(\lambda)W^{i\lambda}\,d\lambda$ where
$$
           |w(\lambda)|\ll_{\zeta,j}\tau(1+\tau|\lambda|)^{-j}
$$
for any fixed $j$. By (2) the tail beyond $X^{.06}$ is
negligible to any fixed power.

Let $\chi$ run over characters modulo $H_1$. Suppose the sieve
in (3) at $Y$ has level and coefficient sum $\le X^{.001}$.
For $u\gg X^{.245}/g$ through $5X$, prime to $H_1$ and all
$q\in\mathcal Q$, with $\mathcal R_Y(u)=1$, we have
$$
 \frac1{\varphi(H_1)}\sum_{\chi,\xi,\theta}
   \int |w(\lambda)|
    \left|\sum_u a_u \chi(u)\xi(u)\theta(u)u^{i\lambda-1}\right|^2
       d\lambda
           \ll_\zeta \frac{\tau m}{\varphi(H_1)(\ln Y)^2}
                    \qquad (|a_u|\le1).                      \tag{9}
$$
We also have (9) for coefficients $a_{u,\xi,\theta}$ with
$\sum_{\xi,\theta}|a_{u,\xi,\theta}|^2\le1$ at every $u$.
Arbitrary one-variable support restrictions are allowed.

To prove the first version, the characters $\chi\xi\theta$
have distinct primitive representatives by restriction to the
subgroup in §3. Their values agree with the representatives
on the support, including zeros, since any prime removed by
inducing down divides $H_1$ or belongs to $\mathcal Q$.
The additive Fourier coefficient vector of a primitive
character $\gamma$ of conductor $f_\gamma$ has squared norm
$\varphi(f_\gamma)/f_\gamma$, with frequencies of exact
denominator $f_\gamma$. Indeed the coefficients at lower
denominators vanish by multiplying by a unit fixing that
additive character. Distinct primitive characters have
orthogonal vectors by orthogonality on a common period.
Distinct frequencies here have spacing at least
$1/(H_1 X^{o(1)})$ since the lcm of two conductors divides
$H_1$ times a subpower.

On an interval of length $T\asymp\tau A$ about size $A$
consider the dual upper sum
$$
                \sum_u V_Y(u)
                   \left|\sum_\gamma b_\gamma\gamma(u)\right|^2.
$$
For each divisibility $l\mid u$ put $u=l v$. The coefficient
of $\gamma$ becomes $b_\gamma\gamma(l)$. On the additive
frequency vectors the Gram matrix on $v$ is $(T/l)I$ up to
operator norm $H_1 X^{o(1)}$ by geometric sums and the
harmonic row sum, including rounding. The total error after
the expansion is $\ll H_1 X^{.001+o(1)}\sum|b_\gamma|^2$.
The signed diagonal coefficient of $T|b_\gamma|^2$ is
$$
            \frac{\varphi(f_\gamma)}{f_\gamma}
              \sum_{(l,f_\gamma)=1}\frac{(V_Y)_l}{l}
                  \ll \frac{1}{\ln Y}.
$$
This uses (4) with the primes dividing $f_\gamma$ forbidden.
The prefactor cancels the loss from the missing primes. Since $T/H_1\gg X^{.005-o(1)}$, the squared
evaluation norm on the allowed inputs is $\ll T/\ln Y$
by duality. The same bound holds with only the $\chi$ sum.

For the integral in (9) majorize $|w(\lambda)|$ up to a
constant by
$$
       \tau^{-1}\mathbb E_{\tau\le d\le2\tau}
            \left|\int_0^d e^{i\lambda v}\,dv\right|^2
                    \asymp \frac{\tau}{1+\tau^2\lambda^2},
$$
averaging over real $d$. Plancherel gives squared interval
sums on $x<\ln u\le x+d$ integrated over $x$. At each
center their input vector has squared norm
$\ll\tau/(e^x\ln Y)$ by (5) with step one and the reciprocal
weights. The local squared evaluation norm is
$\ll\tau e^x/\ln Y$. Multiply, integrate over a set of
$x$-length $O(m)$, and divide by $\tau\varphi(H_1)$ to get
(9). For the second version use the local bound on $\chi$
alone for each $\xi,\theta$, then sum the input energies
using the pointwise square-sum hypothesis. This version will
let the valuation of the entire totient vary with $u$.

## 5. Fourier bounds for marked primes

Fix a nonprincipal $\psi=\prod_q\psi_q$ of (7) and write
$$
  Q=\prod_{q\in\mathcal Q}q,\qquad
  C=\prod_{q\in\mathcal Q}q^{b_q}=\operatorname{cond}\psi,
  \qquad a=\ln C+\ln K ,
$$
where $K$ is a sufficiently large fixed positive integer.
Use $b_q=0$ for a principal component. We will let $K$
increase after passing to the limit in $X$. In particular
$C=X^{o(1)}$, including when the tested depths grow.

### Disjoint conductors

Call an integer $t$ of type $k$, for $1\le k\le K$, if
$v_q(t-1)=k$ for every $q\in\mathcal Q$. For arbitrary
$|z_k|\le1$ put
$$
 D_\psi(t)=\sum_{k=1}^K z_k Q^k\mathbf1_{t\ {\rm of\ type}\ k}
                     \prod_{q\in\mathcal Q}\psi_q((t-1)/q^k).
$$
Take zero outside the indicated types. This is a function
on local units modulo $\prod_q q^{b_q+K+1}$, extended by
zero on nonunits. Its mean absolute value on units is at
most $K$. At each $q$ the condition has probability $q^{-k}$
among units, hence type $k$ has probability $Q^{-k}$.
Every normalized multiplicative Fourier coefficient is
$$
                         O_{\mathcal Q}(C^{-1/2}).             \tag{10}
$$
The same bound holds on a larger local group by averaging
on fibers.

To see this, at one prime $q$ with $b=b_q>0$ the $k$th
local weight
$$
           q^k\mathbf1_{v_q(t-1)=k}\psi_q((t-1)/q^k)
$$
has Fourier support only at conductor $q^{b+k}$. It factors
through this modulus and averages to zero over every fiber
onto the previous level. For $b\ge2$ the last digit of the
unit argument of $\psi_q$ runs over all its lifts, and for
$b=1$ use the sum of a nonprincipal character modulo $q$
with the zero digit given value zero. Thus different $k$
have disjoint Fourier supports already at one nonprincipal
component.

For $b\ge3$ we can thus work modulo $q^{b+k}$. The local
coefficients are $O_q(q^{-b/2})$
uniformly in $k$. Put $j=k+\lceil b/2\rceil$. Average the
multiplication $t\mapsto t(1+q^j v)$ over $v$ modulo
$q^{b+k-j}$. On the support let $u=(t-1)/q^k$. The ratio
of the two character values is
$$
   \psi_q(1+q^{j-k}v t/u)
              = e\left(\frac{A v t/u}{q^{b+k-j}}\right)
$$
for a unit $A$, by primitivity and $2(j-k)\ge b$. A twisting
character of $t$ contributes a linear phase with fixed
numerator times $v$. A nonzero mean therefore requires
$q^k+1/u$ to be one prescribed residue modulo
$q^{\lfloor b/2\rfloor}$. Conditional on the support this has
probability $O_q(q^{-\lfloor b/2\rfloor})$. The normalization
$q^k$ cancels the support probability. Use the bound one at
the smaller conductors and at principal components. Taking
products gives (10) since only one $k$ can contribute at any
frequency.

### An integer estimate

We use a consequence of
[the early short sum](paired-intact-early.md#2-a-short-sum-for-a-marked-factor).
For a fixed $\nu>0$, $X^\nu\le V\le5X$, take a character
$\chi'$ modulo $H_1$ times a primitive character of conductor
$X^{o(1)}$ outside $\mathcal Q$. Let $B$ be a bounded
mean-zero function of period $X^{o(1)}$ with all prime
factors of the period in $\mathcal Q$. Then on every
subinterval $I$ of $[V,2V]$,
$$
   \left|\sum_{v\in I}\chi'(v)B(v)v^{i\lambda}\right|
       \ll_\nu \|B\|_\infty V X^{-c_\nu}
                 \qquad (|\lambda|\le X^{.06}).               \tag{11}
$$
The mean here is on all integers. We detail the changes to
the cited argument. For primitive conductor of $\chi'$ at
most $X^{\nu/10}$, impose extra unit restrictions by
inclusion-exclusion. On multiples of each resulting divisor
the local factor retains mean zero since the divisor is
prime to its period. At $\lambda=0$ completion by coprime
periods now gives a power saving with $X^{o(1)}$ divisors.
For larger conductor the part at primes dividing the extra
primitive modulus has size $X^{o(1)}$ since $H_1$ is
squarefree. Thus one can isolate a squarefree factor of the
primitive conductor between $X^{\nu/100}$ and $X^{\nu/50}$.
The other prime powers are individually $X^{o(1)}$. Split
them into blocks as in the cited proof, adding the period of
$B$ as one block. The same differencing, comparison of
shifts and Weil bound there give a power saving for
$\lambda=0$. Partial summation covers $|\lambda|\le X^\eta$
for some $\eta>0$. For larger frequencies use all blocks,
padded to $\lceil 1000/\nu\rceil$ with periods one. The
shift ranges and first derivative argument there apply since
$H_1\le X^{.185+o(1)}$. This proves (11). No primality of the
summation variable is used in this step.

### Summing the types simultaneously on primes

Let $P$ be a dyadic scale between two fixed positive powers
of $X$ below $X^{.01}$. The exponents may depend on $K$.
Use a smooth weight $V_1$ on $[1/2,4]$ with uniformly bounded
derivatives, and put $\omega=\chi\xi\theta$ with the
characters of (9). Uniformly for $|\lambda|\le X^{.06}$,
$$
 \sum_{k=1}^K \left| Q^k
       \sum_{\substack{p\ {\rm prime}\\p\ {\rm of\ type}\ k}}
            V_1(p/P)\,\omega(p)\,p^{i\lambda}
                    \prod_q\psi_q((p-1)/q^k)\right|
              \ll \frac{P}{\ln P}\frac{a^8}{\sqrt C}.          \tag{12}
$$
The implied constant is independent of $K$ and the band
exponents. The threshold in $X$ may depend on them.
The proof uses (10) for arbitrary phases $z_k$ realizing
the sum of absolute values.

Use [Vaughan's identity](paired-intact-slot-rank.md#3-a-single-very-large-prime)
with $U=\lfloor P^{.1}\rfloor$,
$$
 \Lambda=\mu_{\le U}*\log-\mu_{\le U}*\Lambda_{\le U}*1
             +\Lambda_{\le U}+\mu_{>U}*\Lambda_{>U}*1 .
$$
Use the integer weight $D_\psi(t)\omega(t)t^{i\lambda}$
with the smooth cutoff, dividing by $\ln t$ on the support.
Insert $\mathcal R_Y(t)$ for $Y=P^{1/a^4}$, which is one
on the required primes and separates on products. The
sieve of (3) at parameter $a$ has level and coefficient
cost $\le P^{.01}$ for sufficiently large $K$. Prime
powers cost $O_K(\sqrt P\ln^2 P)$, negligible since
$C=X^{o(1)}$. The short term misses the support.

In Type I fix the first product $d\le U^2$ prime to $Q$
and passing the sieve. The two terms have at most one log
factor, by $\sum_{j\mid d}\Lambda(j)=\ln d$. The division
by $\ln t$ absorbs this with bounded variation in the free
variable $v$ after separating the real twist. In the local
weight $\theta(dv)D_\psi(dv)$ subtract its scalar mean
including the zeros at nonunits. Its mean has size
$O(C^{-1/2})$ by (10), and the mean part costs
$O(P/(d\sqrt C\ln Y))$ by (5) on the free variable.

For the centered part replace $\mathcal R_Y(v)$ by $V_Y(v)$
of (3). Its absolute error at this $d$ is
$$
       \ll (K+1)e^{-c a^2}\frac{P}{d\ln Y}
                              + O_K(P^{.01}X^{o(1)}).
$$
Indeed average the absolute centered weight, of mean at most
$K+1$, on the local residues independently of each sieve
divisibility. Its period is $X^{o(1)}$, giving the displayed
rounding bound. Here $(K+1)e^{-c a^2}\ll C^{-1/2}$
for sufficiently large $K$. On each retained $l\mid v$
the centered factor has mean zero after writing $v=l j$.
Use (11) since $P/(dl)\gg P^{.79}$, with partial summation
for the smooth factors. Its saving may be small depending
on the lower band exponent. Summing it costs only
$\sum_l |(V_Y)_l|/l\ll1+\ln P$ by squarefreeness and Mertens,
so a power saving remains. Finally the rough harmonic sum
over $d$ is $O(a^4)$ by the Euler product up to $5P$.
These estimates give (12) in Type I.

In Type II the two factors have sizes $A,B\gg P^{.1}$
on a dyadic pair with $AB\asymp P$. Their coefficients
after log cancellation are bounded since the second is a
divisor sum of $\Lambda$ restricted to divisors above $U$.
The smooth product weight, including $\ln P/\ln t$, separates
with bounded total norm by Fourier inversion in $\ln(t/P)$,
using two bounded derivatives. The twist $\omega(t)t^{i\lambda}$
itself separates. Let $M=\prod_q q^{b_q+K+1}$. By (5)
on a unit residue modulo $M$, the number of rough integers
on a side of size $A$ in that residue is $O(A/(M\ln Y))$.
The rounding term is negligible since $M=X^{o(1)}$. Group
the factors on the units modulo $M$. The vectors have
counting norms $O(A/(\sqrt M\ln Y))$ and
$O(B/(\sqrt M\ln Y))$. The product matrix $D_\psi(i j)$
has counting norm $O(M/\sqrt C)$ by multiplicative Fourier
inversion and (10). There are $O(\ln P)$ dyadic pairs.
This gives $O(P\ln P/(\sqrt C\ln^2 Y))$, proving (12)
also in Type II.

## 6. Four free prime divisors

Choose $0<\epsilon<.002$ sufficiently small that the upper
sieve in (3) with a fixed absolute parameter at $X^\epsilon$
has level and coefficient cost $\le X^{.001}$. The following
preparations use the original bounded test before (7). Fix a large
valuation cutoff $J_0$, a large color count $K_0$ and a small
smoothing tolerance $0<\rho<.01$. All these choices are made
independently of $K$ in §5.

### Two factorizations

Write $T_*=X^{.735}/g^3$, so $X^{.300}<T_*\le X^{.735}$
eventually. First exclude squares at primes above $Z$, at
cost $O(1/Z+\sqrt X/N')$ by direct counting. On the branch
$P^+(W)\le T_*$ form a factor $v$ by taking primes above
$X^\epsilon$ up to the first crossing $v\ge X^{.25}$.
As in [the early crossing argument](paired-intact-early.md#4-two-medium-primes-and-a-separated-factorization)
put those above $X^{.25}$ first, and order inside the two
categories by color. Color only primes above $X^\epsilon$.
Some coloring with $K_0$ colors costs
$O(\epsilon^{-2}/K_0)$ in rows with repeated colors by
independent coloring. Failure to cross costs $O(\epsilon)+o(1)$
since the part supported through $X^\epsilon$ would exceed
$X^{.1}$. Use its log mean as in §3, without imposing a size
bound on this part in the summation. Thus either $v$ is one
prime $\le T_*$ or $v\le X^{.5}$. There are boundedly many
patterns at fixed $\epsilon,K_0$. Specify the colors present,
their categories, and the last color of the crossing. The
test of crossing and of failure after removal of the last
prime is on $v$ alone.

On the other branch select a prime $p_0>T_*$ and average
over **all** such choices with reciprocal multiplicity. Use
a smooth factor on $\ln p_0/\ln X$ rising from zero at the
threshold to one by $T_*X^\rho$. This changes bounded tests
by $O(\rho)+o(1)$ since the sum of the reciprocal primes
in that edge is $O(\rho)+o(1)$ and
$T_*X^\rho/N'=o(1)$. The reciprocal multiplicity still
counts all the choices at the sharp threshold.

We may demand $F_q(v)\le J_0$ on the first branch, and
$v_q(p_0-1)\le J_0$ for all the possible giant primes on
the second branch, at cost $o_{J_0\to\infty}(1)+o(1)$ for
fixed $\epsilon$. For $X^\epsilon<p\le X^{.3}$ the sum
of $v_q(p-1)/p$ is $O_q(1+\ln(1/\epsilon))$. Indeed on
$A<p\le2A$ sum Brun–Titchmarsh for $1\bmod q^j$ through
$q^j\le\sqrt A$ and the integer count thereafter to get
$O_q(1/\ln A)$ on that dyad. Rounding on the row progression
costs $O(mX^{.3}/N')$. Above $X^{.3}$ there are at most four
prime divisors. Put $j=\lfloor J_0/10\rfloor$ and write
$W=c p$ with $c\le5X^{.7}$, $(c,H)=1$. Requiring
$p\equiv1\bmod q^j$ imposes one class modulo $[H,q^j]$
when compatible. Its nominal length is
$\asymp_q N'/(cq^j)\gg X^{.05}$ since $v_q(H)\le3$.
Using (5) through a sufficiently small fixed power of $X$
gives the upper count
$$
                  \ll_q \frac{H}{\varphi(H)}\frac{N'}{c q^j m}.
$$
The sum of $1/c$ on the allowed cofactors is
$O(m\varphi(H)/H)$ by the Euler product. This proves the
claim by Markov on the first range and the geometric tail
on the second.

### Paired valuations

Let $K$ be large, fixed while $X$ tends to infinity. Set
$\ell=Q^{3K}$. Choose four disjoint bands
$\mathcal B_i=(X^{\alpha_i},X^{\beta_i}]$ with
$0<\alpha_i<\beta_i<\epsilon$ and
$\ln(\beta_i/\alpha_i)=\ell$. The exponents are fixed in the
scale limit and may be very small. All these primes exceed
$Z$ and are units at $H$ eventually. Write $S_{i,k}$ for
the number of distinct prime divisors of $W$ in band $i$
of type $k$. Put $\lambda_k=\ell Q^{-k}$ and
$$
 \mathcal A(W)=
  \prod_{(i,j)\in\{(1,2),(3,4)\}}
      \left(\frac1K\sum_{k=1}^K
             \frac{S_{i,k}S_{j,K+1-k}}{\lambda_k\lambda_{K+1-k}}
      \right).
$$
Then
$$
                       \mathbb E|\mathcal A(W)-1|
                                   \ll Q^{-K}+o(1).            \tag{13}
$$
For each type the reciprocal prime mass is $\lambda_k+o(1)$
by prime summation in fixed classes. The first two moments
of each product of four normalized counts, one from each
band, agree with the independent divisibility model to
$o(1)$ by CRT with rounding $O_K(X^{8\epsilon}/N')$.
In the model the four counts are independent, with variances
at most their means. Since $\min_k\lambda_k\ge Q^{2K}$,
the normalized product has mean $1+o(1)$ and second moment
at most $1+O(Q^{-2K})+o(1)$. Average the resulting absolute
error over the two indices to obtain (13).

Insert $\mathcal A$ on the bounded test, once for all
characters. This supplies four free primes $p_i\in\mathcal B_i$
with types $k,K+1-k,k',K+1-k'$. In particular their **total**
contribution to every $F_q$ is $2(K+1)$, independent of the
two indices. The weight for each selection is
$Q^{2(K+1)}/(K^2\ell^4)$. Smooth each band inside its endpoints
over fixed size ratios. A prime in the affected edge dyads
has probability $o(1)$ by the prime count and rounding.
Multiplicity is bounded at fixed $K,\epsilon$, since the
lower exponents are fixed. This also justifies charging the
record approximation of §3 on these weighted rows.

Put $P_*=\prod_i p_i$. The two factorizations now have the form
$$
        W=s u v P_*,\qquad\text{or}\qquad W=s u P_* p_0.       \tag{14}
$$
The variable $u$ is rough through $Z$. On the first branch
$v$ has only primes above $X^\epsilon$, and
$$
       v\ge X^{.25},\qquad
       u\gg\min(X^{.265-4\epsilon}g^2,X^{.5-4\epsilon}/g)/s
                                      \gg X^{.245}/g .
$$
Require the assigned simple colored primes and categories
on $u,v$ separately, with no additional factors on $v$.
On both branches require $u$ to have no squared prime
factor above $Z$. On the second branch the reciprocal
multiplicity is
$1/(1+\omega_{>T_*}(u))$, counting distinct giant divisors
on $u$ in addition to $p_0$. All tests on other giant prime
divisors are on $u$.

To separate the marks, allow a selected prime to divide $u$,
and on the giant branch likewise allow $p_0\mid u$. Extend
the valuation sums and unit products by the same formal
factor expressions. The additional rows have a square above
$Z$, with bounded multiplicity at fixed band exponents,
so their total cost is $o(1)$ on the bounded test. Make this
extension before truncating the record. The positive
approximation error of §3 is independent of the formal
valuation and unit arguments. We may therefore use (7) on
these sums. At fixed $s$, pattern and fixed tuple of valuations
of the totient of $v$ or of $p_0$, the data $\mathbf f$ in
(7) depend only on $u$ via the identity
$$
      f_q(u)=F_q(gs)+F_q(u)+2(K+1)
                +\begin{cases}F_q(v)&\text{on the first branch},\\
                               F_q(p_0)&\text{on the second}.
                  \end{cases}
$$
The analogous product formula is
$U(z)=U(gs)U(u)U(v)\prod_i U(p_i)$ in $\mathcal G$,
using $p_0$ in place of $v$ on the second branch.
The number of possibilities for the last valuation tuple is
bounded in terms of $J_0,\mathcal Q$. We use no cutoff or
summation over the possible $F_q(u)$.

### The four-prime saving

For each $\psi\ne1$ and all allowed common twists $\omega$
and $|\lambda|\le X^{.06}$, sum the marks with their
reciprocal weights $p_i^{-1}$, the factors
$\omega(p_i)p_i^{i\lambda}\psi(U(p_i))$ and the indicated
type pairing and normalization. The absolute value is
$$
                          \ll \frac{a^{32}}{K^2 C^2}.          \tag{15}
$$
Indeed split each band by a smooth dyadic partition of
unity. Apply (12) including the smooth factor $P/p$ on a
dyad and then divide by $P$. The type sums use the weights
$Q^k$ already present in (12). The sum of $1/\ln P$ over
dyads in each band is $O(\ell+1)$ with absolute constant.
Thus for each band the sum over types of the absolute
weighted sums is $O(\ell a^8/\sqrt C)$. Bound each paired
sum of products by the product of those two bounds. The
remaining normalization is $1/(K^2\ell^4)$, proving (15).
For later use, summing the same reciprocal prime weights
absolutely with the actual type constraints and normalization
costs at most $1+o(1)$, directly by the four fixed-class
prime sums.

## 7. The branch without a giant

Fix $s$, a pattern and a valuation tuple on $v$. Impose
$y=u v P_*\equiv x/s\bmod H_1$ by $\chi\bmod H_1$ with
normalization $1/\varphi(H_1)$. Apply the log inversion
of §4. At fixed $\psi$ take out (15) pointwise in
$\chi,\xi,\theta,\lambda$. All weights there are common
to the different valuation indices. For the remaining
sum apply Cauchy on these characters and $\lambda$ with
weight $|w(\lambda)|$, keeping $\psi$ fixed. The first
factor uses (9) on $u$ at $Y=Z$ with coefficients including
$c_{\mathbf f(u),\psi,\theta,\xi}$. These satisfy the second
version of (9) by (8). The second factor uses (9) on $v$
at $Y=X^\epsilon$ with coefficients independent of the
characters in that bound. The tail $|\lambda|>X^{.06}$
is negligible by rapid decay and trivial bounds.

After summing over $s$ the bound is
$$
 \ll \frac{X}{g}\frac{a^{32}}{K^2 C^2}
        \frac{\tau m}{\varphi(H_1)\ln Z\cdot\epsilon\ln X}
                        \sum_s\frac1s
     \ll_\epsilon N'\,\frac{a^{32}}{K^2 C^2}                 \tag{16}
$$
by (2) and (6). Here and below the fixed pattern, valuation
and smoothing costs are permitted in the constants, with
no dependence on $K$ in the main estimates. In particular
the very small lower exponents of the four bands have not
introduced a growing factor.

## 8. The giant prime

Fix the tuple $j_q=F_q(p_0)\le J_0$, and $s,u$. The
coefficient in (7) is now fixed for each character triple.
At the giant prime the local factor is
$$
   \mathcal K(t)=\prod_{q\in\mathcal Q}
       \mathbf1_{v_q(t-1)=j_q}\psi_q((t-1)/q^{j_q})
$$
on units, zero elsewhere. It factors through
$\prod_q q^{b_q+j_q+1}\ll_{J_0} C$ and has modulus at
most one. Its normalized Fourier coefficients have absolute
sum $O_{J_0}(\sqrt C)$ by Parseval, also after lifting to
a larger local group.

At fixed marks let
$$
          Y_*=\frac{X}{g s u P_*},\qquad
          R_*=\frac{\tau Y_*}{H_1},\qquad
          U_0=\lfloor X^{.245}/g\rfloor .
$$
On the support $p_0\in[Y_*,5Y_*]$ and $Y_*\gg T_*$. Hence
$$
 R_*\gg X^{.495-o(1)}/g^2,\qquad
 U_0^2/R_*\ll X^{-.005+o(1)},\qquad
 \sqrt{Y_*}/R_*\ll X^{-.1275+o(1)}g^{1/2}.                 \tag{17}
$$
For each $\psi$ use Vaughan with parameter $U_0$, dividing
by the logarithm and inserting $\mathcal R_{Y_g}$ on the
integer argument, where
$$
                      Y_g=X^{1/a^4},\qquad a=\ln C+\ln K.
$$
At parameter $a$ both sieve level and coefficient cost are
$\le X^{.0005}$ for sufficiently large $K$. This choice
may depend on $\psi$ since the inserted sieve is identically
one at the required primes. In the extension to composites
evaluate the primitive characters in (7) with their own
zeros. The short term misses the support. Prime powers
cost $X^{o(1)}\sqrt{Y_*}$ at fixed $s,u,P_*$ even summing
all the character counts. These errors are negligible by
(17), since the sum of $R_*$ over $s,u$ and the weighted
mark choices is $O(m N')$ by (6) and the last bound of §6.

### Type II

Here $t=\alpha\beta$ with both factors above $U_0$ and
passing the sieve. We may restrict each factor to units at
$Q H_1$. The extra factor $\mathcal K(\alpha\beta)$ separates
at cost $O_{J_0}(\sqrt C)$ by its character expansion. After
paying for the log coefficient of Vaughan the remaining
real weight on $t$ is a smooth function of $\ln t/\ln X$
with bounded derivatives depending on $\rho$. Indeed the
giant cutoff is zero up to $T_*$, the reciprocal log
contributes $\ln X/\ln t$, and we may use a smooth upper
cutoff equal to one through $5X$ and zero above $X^2$.
Fourier inversion in this scaled log separates it at bounded
cost. These extra twists are only on $\alpha,\beta$.

Apply (15) and then (9) on both factors at $Y_g$, using
$|c_{\mathbf f(u),\psi,\theta,\xi}|\ll1$ and summing
trivially over $u$. As in (16) this costs
$$
 \ll \frac Xg \frac{a^{32}\sqrt C}{K^2 C^2}
             \frac{\tau m}{\varphi(H_1)(\ln Y_g)^2}
                  \sum_s\frac1s\sum_{u\le5X,\ \mathcal R_Z(u)=1}\frac1u
           \ll N'\frac{a^{40}}{K^2 C^{3/2}} .                 \tag{18}
$$
Both factors may be bounded by $5X$ separately. The physical
cutoff in the product handles their joint interval.

### Type I and the record error

Keep the physical weight directly at first. Fix the initial
product $\alpha\le U_0^2$, a unit at $QH_1$ passing the
sieve. The free variable $\beta$ lies in the odd progression
$$
                  uP_*\alpha\beta\equiv x/s\bmod H_1           \tag{19}
$$
on an interval of nominal length $O(R_*/\alpha)$. Here
$R_*/\alpha\gg X^{.005-o(1)}$. Work only on units at $Q$.
The log coefficients of the first two convolutions after
division by $\ln(\alpha\beta)$ are bounded in absolute value
and variation. As in §5 the bound at the initial product
uses $\sum_{d\mid\alpha}\Lambda(d)=\ln\alpha$.

Replace $\mathcal R_{Y_g}(\beta)$ by $V_{Y_g}(\beta)$.
It is important to control the discrepancy without paying
for the number of characters of the record. At fixed $\psi$
write $\eta$ for the image of $uP_*\alpha\beta$ in $\mathcal T$ and
$$
       F(\beta)=\sum_\xi c_\xi(\eta)\xi(uP_*\alpha\beta),
       \qquad c_\xi(\eta)=\sum_\theta
             c_{\mathbf f(u),\psi,\theta,\xi}\theta(\eta).
$$
We have $\sum_\xi|c_\xi(\eta)|^2\ll1$ at every $\eta$ by
(8). On (19) with the stated restrictions,
$$
 \sum_\beta E_{Y_g}(\beta)(1+|F(\beta)|^2)
    \ll \frac{R_*}{\alpha}\,e^{-c a^2}
             \frac{H_1}{\varphi(H_1)\ln Y_g}
                         + X^{.001+o(1)} .                    \tag{20}
$$

To verify this, prescribe the local residue first. Expand
$E_{Y_g}$ into divisibilities $l\mid\beta$ prime to $Q$,
discarding those sharing a prime with $H_1$. Compute complete
means on the progression index. The total remainder is
$X^{.001+o(1)}$, since the period for each term divides $l$
times the two primitive conductors and the local modulus,
and the sieve coefficients cost at most $X^{.0005}$.
All local classes and character pairs together number
$X^{o(1)}$. Every cross term for $\xi\ne\xi'$ has mean zero.
Indeed after division by $l$, multiplication by a unit
congruent to one modulo $H_1$ permutes the allowed residues
and can multiply the cross term by a nontrivial phase.
Such a unit exists by distinctness on the subgroup in §3
and may be chosen to preserve the local class at $Q$ by CRT.
Zeros of the characters are preserved as well.

For the diagonal with conductor $d$, the main term is zero
if $(l,d)>1$ and otherwise carries the factor
$$
                \frac1l\prod_{p\mid d,\ p\nmid H_1}(1-1/p)
$$
relative to the fixed progression and local residue.
The fixed multiplier $|\xi(uP_*\alpha)|^2$ is at most one.
Sum with the signed coefficients of $E_{Y_g}$ and use (4)
forbidding the primes of $H_1 d$. The displayed product
cancels the missing factors outside $H_1$. This gives the
density in (20). Sum with the coefficient bound at each
local residue and average over those residues. The term
with $1$ alone uses the trivial character. This proves (20).

Since $2|F|\le1+|F|^2$, (20) suffices for the replacement.
Sum the marks absolutely by §6, use
$\sum_\alpha1/\alpha\ll a^4$ on the rough initial products
and apply (6) to $s,u$. We obtain
$$
                   \ll N' a^8 e^{-c a^2}+N'X^{-.003}.        \tag{21}
$$
The rounding terms here use $U_0^2/R_*\ll X^{-.005+o(1)}$
and the stated sum of $R_*$. The same margin absorbs
the periodic remainders in the main term below.

### Type I main integral

Expand $V_{Y_g}$, replace the periodic weight in (19) by
its mean, and integrate the real weight. The errors at
each $\alpha$ are $X^{.001+o(1)}$ by the period bound used
in (20) and bounded variation. The mean outside $Q$ vanishes
unless $\xi$ is the trivial representative, by the same
permutation argument with one character. In that case the
sieve supplies a relative density
$O(H_1/(\varphi(H_1)\ln Y_g))$ by (4) with the primes of
$H_1$ forbidden. This density is independent of the chosen
marks since (19) is a unit class. The local mean changes
variable from $\beta$ to $t=\alpha\beta$, leaving
$\theta(uP_*)$ outside. The means of
$\theta(t)\mathcal K(t)$ have absolute sum
$O_{J_0}(\sqrt C)$ over $\theta$ as above. These means
also account for restricting to units at $Q$.

In the integral take $V=s u P_*\alpha\beta$, so that the
Jacobian and progression density give
$1/(H_1 s u P_*\alpha)$. At fixed $V,s,u,\alpha$ the
remaining real dependence on $P_*$ is through the giant
cutoff at $V/(s u P_*)$, its reciprocal logarithm, and
possibly the log of $V/(s u P_*\alpha)$. After log
cancellation this is a smooth function of $\ln P_*/\ln X$
with bounded derivatives on $[0,1]$. Use the same formula
with a smooth cutoff on a fixed enlargement of this interval,
setting the expression zero below the giant threshold.
Fourier inversion gives a common twist $p^{i\lambda}$ on
all marks at bounded total cost and with negligible tail
above $X^{.06}$. In particular no restriction on an individual
mark depends on the other marks.

Use (15) with the reciprocal factors from the Jacobian.
The support in $V$ has length $O(\tau X/g)$. The remaining
harmonic sums and density cost the same as in (21) without
the exponential gain. The result, including the local mean
cost, is
$$
                     \ll N'\frac{a^{40}}{K^2 C^{3/2}} .       \tag{22}
$$

## 9. Summation and consequences

For each conductor $C$ supported on $\mathcal Q$ there are
at most $C$ possible $\psi$. Since $a=\ln C+\ln K$,
$$
 \sum_C \frac{a^{40}}{\sqrt C}\ll_{\mathcal Q}(\ln K)^{40},
 \qquad
 \sum_C C a^8 e^{-c a^2}\ll_{\mathcal Q}e^{-c'(\ln K)^2}.
$$
The first follows by geometric summation over the prime
exponents, and for the second one may even sum over all
positive integers. The power errors absorb the entire
$X^{o(1)}$ character count. Thus (16), (18), (21) and (22)
give a normalized cost bounded by
$$
           O\left(\frac{(\ln K)^{40}}{K^2}
                         +e^{-c'(\ln K)^2}\right)+o(1).
$$
The implied constants may depend on $\epsilon,K_0,J_0,\rho$
and the physical tolerance $\zeta$, but are independent
of $K$. The insertion (13) adds $O(Q^{-K})+o(1)$.

First take the scale limit at fixed parameters, then send
$K\to\infty$. At fixed $\epsilon$ let the color and valuation
cutoffs tend to infinity, and let the two smoothing tolerances
and $\epsilon$ tend to zero. All the exclusions in §6 and
the original approximation errors now have vanishing cost.
The test may choose the maximizing subset of $\mathcal G$
separately at every observation. This proves (1).

### The surviving digits at the actual denominator

Let $n-v_2(\varphi(g))=o(m)$ and $d=n-F_2(z)$. On $d\ge1$
the conditional law of $\{\varphi(z)/2^n\}$ is within
$o(1)$ in mean total variation of the uniform law on
$$
                  \{(2j+1)/2^d:0\le j<2^{d-1}\}.
$$
Use the unnormalized error over this event, by applying
(1) at the maximum necessary depth and reducing according
to the observation $F_2(z)$. On $d\le0$ the phase is
identically zero. In particular the conditional mean of
$e(\varphi(z)/2^n)$ equals $1$ on $d\le0$, equals $-1$
on $d=1$, and has mean absolute value $o(1)$ over $d\ge2$
with original normalization. The last assertion holds for
every odd harmonic, even chosen from the observations.
The same grids up to a known rotation and reflection hold
for $V(z)/2^n$ on supplying the row modulo $2^n$ by
[the divisor identity](paired-intact-slot-rank.md#2-factorization-and-typical-powers-of-two).
Indeed $v_2(\varphi(g))=o(m)$ by the small-prime bound there,
including at most one extra step prime, so this row modulus
is allowed.

For either reference in the [original comparison](paired-intact-early.md#8-the-true-omission-and-the-rest-of-the-nonlinear-sum),
put $P_z=-\sigma2^{-n}\varphi(z)$ with the actual input sign.
If the complete turn $Y$ is integral on all rows, $Y-P_z$
has the stated grid law up to sign. Give also the first
$2J$ omitted labels on each remote column through $2^J$
with $J\to\infty$, $J=o(\sqrt m)$. For the proof enlarge
this record using $J'=\max(J,\lceil(\ln m)^2\rceil)$
in place of $J$. The cost $O((J')^2)$ is still $o(m)$.
By [the omission estimate](paired-intact-slot-rank.md#7-preserving-the-spectral-estimate)
the true omission $A-Y$ is then known to $o(1)$ in turns
from the enlarged record. A bound on the mean conditional
modulus descends to the original record by conditional Jensen.
Consequently on $d\ge2$ the conditional first harmonic
of the actual $A-P_z$ also has mean absolute value $o(1)$
with original normalization. This leaves open cancellation
between the chosen input and the rest of the intact sum.

### Why the smooth cutoff is subpower

One cannot uniformly increase $Z_0$ to $X^\gamma$ for a
fixed $\gamma>0$. Take $D=1$ and average over consecutive
physical starts in a fixed interval of length $\asymp X$,
holding the row fixed. There are $\gg_\gamma X$ integers
$z$ in the resulting interval supported on primes through
$X^\gamma$. To see this take $0<\beta<\min(.5,\gamma)$
and an integer $j>1/\gamma$. Use products of $j$ distinct
primes from
$(X^{(1-\beta)/j},X^{(1-\beta/2)/j}]$. The reciprocal
products have sum bounded below by Mertens. Each such
product is at most $X^{1-\beta/2}$, so counting its
multiples in the interval has negligible relative rounding
error. The remaining factor is at most $5X^\beta$ and
multiplicity is bounded in terms of $j,\beta$. This proves
the count.

Thus some starts have positive row mass with $W$ entirely
supported through $X^\gamma$. Its disclosed smooth part
$s_0$ then equals $W$. The event $s_0\ge X/g$ is recognizable
and forces $s_0=W$, since $W/s_0\le5$ and has no prime
factor through $X^\gamma$. On that event the disclosure
determines the totient, preventing (1) even modulo four.
