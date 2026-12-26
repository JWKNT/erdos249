# Covering as soon as the expected count diverges

We remove the fixed logarithmic power from the
[covering theorem](paired-mobius-cover.md). For the application to
angle changes this gives uniformity even when the parameter is only
an arbitrarily slowly growing factor past the transition.

## 1. Statement

Let $L=\ln X$, $Y_a=\sqrt X e^{-a/2}$, and suppose
$$
   1\le u\le R=o(L),\quad r=R-u,\quad
   \alpha=uR/L^2,\qquad \rho=R\alpha\longrightarrow\infty .
$$
There is an absolute $c>0$ such that, apart from $O(X\rho^{-c})$
integers $t$ in $[X,3X]$, there exist
$$
  1\le h\le R/4,\quad t+h=DPQ,\quad
  Y_R<P\le Y_r,\quad P<Q,\quad P,Q\text{ prime},\quad
                   \ln D>R/2 .                                  \tag{1}
$$
The multiplier $D$ can be restricted to have a prime in each of
the auxiliary bands of Section 2.

The proof uses the same long and short frequency ranges as the
previous theorem. We allow a growing number of intermediate prime
bands between the scale of $\rho$ and the final large-value bound.
We average the shifted sieve over the shift *before* estimating the
weighted cofactor sums. This controls the loss at the smallest
auxiliary scale independently of $L$.

## 2. Prime bands

Use exactly the primes $P,Q$ of
[the two-prime proof](paired-mobius-cover.md#2-factorization-and-mean-squares).
Their reciprocal masses have product $\asymp\alpha$. In particular
$P$ ranges over a band of logarithmic width $u/16$ and $Q$ ranges
over complete dyadic intervals of total logarithmic width $\asymp R$.
Put
$$
  a_1=(\ln\rho)/1000,\qquad b_j=e^{2j^2+1}a_j,\qquad
  a_{j+1}=100(j+1)^4 b_j .
$$
Stop at the first $J$ with $a_J\ge 200\ln L$.
In particular $b_1<.021\ln\rho$ and
$$
  J=O((\ln\ln L)^{1/3}),\qquad
  \sum_{j\le J} b_j\le(\ln L)^{1+o(1)} .
$$
Indeed $\ln(a_J/a_1)\asymp J^3$ for $J\ge2$, and
$a_{J-1}<200\ln L$ bounds $b_J$ by $\ln L\exp(O(J^2))$.
Use the primes $\mathcal P_j$ in complete dyadic intervals
$(Z,2Z]\subset(e^{a_j},e^{b_j}]$ with $Z$ a power of two. Then
$$
  \lambda_j=\sum_{p\in\mathcal P_j}1/p=2j^2+1+O(1/a_j)
$$
by Mertens' theorem. In particular $\prod_j(1+1/\lambda_j)\ll1$.

Write $\omega_j(D)$ for the number of distinct prime factors from
$\mathcal P_j$ and put $f(D)=\prod_{j\le J}\omega_j(D)/\lambda_j$.
Let $\psi$ be smooth with values in $[0,1]$, supported in
$(1/2,6)$ and equal to one on $[1,4]$. Use the polynomial
$$
 S(t)=\sum_{P,Q,D\ge1} f(D)\psi(DPQ/X)(DPQ)^{-1-it}.              \tag{2}
$$
Thus the multiplier $D$ can equivalently be written as
$d\prod_{j\le J}p_j$ with $p_j\in\mathcal P_j$ and $d$ unrestricted,
giving each representation weight $\prod_j\lambda_j^{-1}$.
In the support $D\ge\exp(11R/16-O(1))$, hence $d>e^{R/2}$
since $R\ge L^{2/3}$. The upper bound $d\le D\le e^{2R}$ holds too.

## 3. A weighted mean value estimate

For each $i$ remove the factor $\omega_i/\lambda_i$ from $f$,
writing $f_i$ for the remaining product. For $i\ge2$ and one
dyadic interval $(Y,2Y]$ in $\mathcal P_{i-1}$ let
$$
 g(D)= f_i(D)(1+\omega_Y(D))^k ,
$$
where $\omega_Y$ counts the distinct prime factors in that interval.
We allow $k=0$ for any $i$, needing no $Y$ then, and otherwise
$1\le k\le \exp(10i^2)$. We will use
$$
 \sum_{D\le e^{2R}}\frac{g(D)^2}{D}
        \left(\frac D{\varphi(D)}\right)^8
                 \ll R\exp(O(k\ln(2+k))).                       \tag{3}
$$
Here and below constants in these exponents are absolute.

To see this, expand the Euler product on primes through $e^{2R}$
with local weights $p^{-v}(p/(p-1))^{8\mathbf1_{v>0}}$ on
exponents $v\ge0$. Its total mass is $O(R)$, and under normalization
the prime indicators are independent with probabilities
$1/p+O(1/p^2)$. Consequently the second moment of
$\omega_j/\lambda_j$ is at most
$1+O(1/\lambda_j)$, with bounded product over the bands.
In the band containing $Y$ use instead Cauchy–Schwarz.
The fourth moment of $\omega_{i-1}/\lambda_{i-1}$ is bounded
by expanding in factorial moments. Also $\mathbb E\exp(\omega_Y)\ll1$
since the expected count is bounded, so the $4k$-th moment of
$1+\omega_Y$ is $\exp(O(k\ln(2+k)))$. Dropping the upper bound
on products of primes in the expansion proves (3).

Let $M=X\exp(o(R))$ and consider any polynomial
$H(t)=\sum_{n\asymp M}c_n n^{-1-it}$ on one dyadic interval,
supported on $n=DPQ$ with $|c_n|\le g(D)$.
We have $D\le e^{2R}$ and the representation is unique.
Then
$$
 \int_{-T}^T |H(t)|^2dt
     \ll \exp(O(k\ln(2+k)))\big(\alpha^2+T\alpha/M\big)
                              \qquad(T\ge1).                    \tag{4}
$$
For the diagonal, at fixed $D$ each $P$ allows $O(M/(DPL))$
choices of $Q$. Thus
$$
       \sum_n|c_n|^2\ll \frac{Mu}{L^2}
                       \sum_{D\le e^{2R}}\frac{g(D)^2}D
         \ll M\alpha\exp(O(k\ln(2+k))).
$$

Here is the required averaged shift bound. Write $w(d)=d/\varphi(d)$.
At each shift $h\ge1$ use the
[modular hyperbola sieve](paired-mobius-law.md#2-two-inputs-at-any-fixed-separation)
with the [band restrictions](paired-mobius-comparison.md#3-two-translated-inputs).
For fixed $D,D'$ with $l=(D,D')$ one needs $l\mid h$. The bound
for the number of pairs is a main term at most
$$
        \ll \frac{Mu^2}{L^4}\frac{l}{DD'}
              w(D)^3w(D')^3w(h/l)
$$
plus errors totaling $O(M^{.79+o(1)})$ at the shift.
Indeed each of the two smaller primes is restricted to the
$O(u)$ dyadic boxes of its band. All box and modulus exponents
and the discarded common-prime estimate hold as in the cited proof,
since $M=X^{1+o(1)}$, $D,D'\le e^{2R}$ and both primes have size
$M^{1/2+o(1)}$. The errors remain $O(M^{.79+o(1)})$ after weighting,
since $g(D)\le(1+O(L))^{J+k}=M^{o(1)}$.

For $1\le V\le 2M$ we have
$\sum_{h\le V,\ l\mid h}l w(h/l)\ll V$ by expanding
$w(n)=\sum_{d\mid n}\mu(d)^2/\varphi(d)$.
Thus
$$
 \sum_{h\le V}\sum_n |c_nc_{n+h}|
 \ll \frac{VMu^2}{L^4}
             \left(\sum_{D\le e^{2R}}\frac{g(D)w(D)^3}{D}\right)^2
        + VM^{.79+o(1)}
 \ll VM\alpha^2\exp(O(k\ln(2+k)))
$$
by (3) and Cauchy–Schwarz. The diagonal and this estimate with
$V=M/T$ when $T\le M$ prove (4) by
[the improved mean value theorem, Lemma 4](https://arxiv.org/pdf/1510.06005#page=8).

## 4. Splitting at any band

Use $T_0=\exp(3L^{1/3})$. We prove
$$
 \int_{T_0\le |t|\le T}|S(t)|^2\,dt
   \ll \rho^{-c}\alpha^2(1+TR/X),\qquad
                    T_0\le T\le X^{1.01}.                        \tag{5}
$$
Here $c$ denotes a sufficiently small positive absolute constant,
allowed to decrease.

For a dyadic interval $(Z,2Z]$ in band $i$ and integer $v$ put
$$
 U_{Z,v}(t)=\sum_{Z<p\le2Z}p^{-1-it}
                  \exp(2\pi i v\ln(p/Z)/4).
$$
For every $i$ we have an exact expansion
$$
 S(t)=\lambda_i^{-1}
             \sum_Z\sum_{v\in\mathbb Z} U_{Z,v}(t)\,H_{Z,v}(t).
                                                                    \tag{6}
$$
In fact extract one prime in $\mathcal P_i$, leaving $n=DPQ$ with
weight $f_i(D)$. For $x=\ln(p/Z)$ expand
$\psi(e^x Zn/X)$ times a fixed smooth cutoff supported in $(-1,2)$
and equal to one on $[0,\ln 2]$ into a Fourier series of period four.
Thus $H_{Z,v}$ is supported on $n\asymp X/Z$ and its coefficients
before $n^{-1-it}$ are bounded by $C(1+|v|)^{-5} f_i(D)$.
All derivatives through order five used here are uniformly bounded.

Set $\gamma_i=(1-1/(i+1))/1000$. Say band $i$ is small at $t$ if
$$
             |U_{Z,v}(t)|\le Z^{-\gamma_i}(1+|v|)^2
$$
for every $Z,v$ there. On the set where band one is small take
the $L^2$ norm in (6), using (4) on $H_{Z,v}$ with $k=0$.
Since $Z\le\rho^{.021}$, the factor $1+TZ/(\alpha X)$
is bounded by $1+TR/X$. Summing $(1+|v|)^{-3}$ and the dyadic
powers $Z^{-\gamma_1}$ costs $O(\exp(-\gamma_1 a_1))$.
This proves (5) on that set.

Now let band $i\ge2$ be small but band $i-1$ fail at $(Y,w)$.
Use (6) at $i$. For each $Z$ put $k=\lceil\ln Z/\ln Y\rceil$.
On this set the absolute value of a summand before normalization
is at most
$$
 Z^{-\gamma_i}(1+|v|)^2 Y^{k\gamma_{i-1}}(1+|w|)^{-2k}
                   |U_{Y,w}^k H_{Z,v}|.
$$
The product at right has support between constant multiples of
$XY^k/Z$ and $2^k XY^k/Z$. The lower scale is at least $X$
up to a constant, and every dyadic piece is at $X\exp(o(R))$.
The coefficients before $n^{-1-it}$ are bounded by
$C(1+|v|)^{-5}g(D)$ from Section 3. Indeed the $k$ ordered primes
can be selected, including repetitions, in at most $\omega_Y(D)^k$
ways, and $f_i$ can only decrease on passing to a divisor.
Also $k\le1+b_i/a_{i-1}\le\exp(10i^2)$.
Consequently (4) and the triangle inequality over $O(1+k)$
dyadic pieces bound the $L^2$ norm of this summand by
$$
 \ll \alpha\sqrt{1+TR/X}\,(1+|v|)^{-3}(1+|w|)^{-2}
           Z^{-\gamma_i}Y^{k\gamma_{i-1}}\exp(O(k\ln(2+k))).     \tag{7}
$$

The last three factors are at most $Z^{-c/i^2}$.
In fact $\gamma_i-\gamma_{i-1}=1/(1000i(i+1))$ and
$k\ln Y\le\ln Z+b_{i-1}$, where $b_{i-1}\le(\ln Z)/(100i^4)$.
Also $k\ln(2+k)\ll i^2(\ln Z)/a_{i-1}=o((\ln Z)/i^2)$
uniformly, by $a_1\to\infty$ and the growth of $a_i$.
For each $i$ sum (7) over $v,w$ and over the $O(b_{i-1})$
choices of $Y$. The sum over $Z$ is
$O(i^2\exp(-c a_i/i^2))$ by geometric decay. Thus summing also
in $i$ costs $O(\rho^{-c'})$ times $\alpha\sqrt{1+TR/X}$ for
some $c'>0$. For example $a_i/i^2$ grows at least geometrically
and $i^2 b_{i-1}\le a_i/i^2$. This proves (5) whenever there
is a small band, by using the first such band.

If there is none, the last band fails. As in the
[large-value estimate](paired-mobius-cover.md#3-high-frequencies),
for fixed $Z,v$ in that band take the
$k=\lfloor L/\ln Z\rfloor$ power. We have $\ln Z\ge200\ln L$ and
$\ln Z\le(\ln L)^{1+o(1)}$. Hence $k!\le X^{1/200}$ and
$Z^k=X^{1-o(1)}$. The ordinary mean value theorem bounds the
measure of failure for that $Z,v$ by
$$
       \ll X^{.01+1/200+.002+o(1)}(1+|v|)^{-4k}.
$$
Summing over $Z,v$ gives measure at most $X^{.02}$.
On that set apply the sparse-set argument from the same section
directly to (2). The sum on $D\le e^{2R}$ costs
$\sum f(D)/D\ll R$ by extracting the distinct auxiliary primes.
The remaining steps use just the factor on $P$ in (6) of that
proof and the pointwise bound for the complete dyadic intervals
of $Q$. Thus the squared integral here is $O_C(L^{-C})$ for
every fixed $C$. This completes (5).

## 5. Passage to intervals

For $|t|\le T_0$ compare (2) with the Fourier transform
using $\exp(-itx)$ of
$$
                         g_0(x)=\psi(e^x/X)\sum_{P,Q}\frac1{PQ}.
$$
The difference is $O(e^{-R/3})$. In each representation with the
auxiliary primes specified, the sum on $d$ has scale
$X/(PQ\prod p_j)\ge e^{R/2}$. Replacing it by its integral thus
costs $O((1+|t|)e^{-R/2})$ times the reciprocal weights. The sums of
the normalized auxiliary weights are one. Substitution of
$x=\ln(dPQ\prod p_j)$ gives the displayed density.
Now $g_0(x)\asymp\alpha$ throughout $X\le e^x\le4X$ and
$\widehat g_0$ has uniform rapid decay. Apply
[the convolution argument](paired-mobius-cover.md#4-local-counts)
with the same $w=R/(100X)$. By (5) the mean square error in the
smoothed density is $O(\rho^{-c}\alpha^2)$, so the disjoint
intervals $[\ln t,\ln(t+1))$ without a hit give (1).

More generally, let $1\le H\le R/4$ and $H\alpha\to\infty$.
The exceptional count for a hit by $h\le H$ is $O(X(H\alpha)^{-c})$.
Use $H\alpha$ in the choice of $a_1$ and replace $R$ by $H$ only
in the time factor $1+TR/X$ of (5) and in the convolution width.
Then $Z\le(H\alpha)^{.021}$ in the first band and the same proof applies.

## 6. Consequences on the original odd pair

Take the parameters and cutoffs of
[the jump law](paired-mobius-jump.md#1-results), including its initial
range on $r,R$. Whenever
$$
                 \rho\to\infty,\qquad \rho R=o(L)
$$
the angular difference $B_r-B_R$ is equidistributed, uniformly
for unions of up to $\exp(R^{1/4})$ intervals and even for the
adaptive observations in that law with $B/(\rho R)\to\infty$.
Indeed (1) gives $1-p_0\ll \rho^{-c}$, so the restriction to
$\mathcal A_0$ costs $o(1)$. The covering uses the lower side
alone, and the angular law includes both original signs.

In particular for $r=0$ this settles the uniform side of the
transition throughout
$$
                         L^{2/3}=o(R),\quad R=o(L^{3/4}).
$$
For $R=o(L^{2/3})$ in the initial range, the error instead
converges to zero in probability. At $R\asymp L^{2/3}$ the exact
uniform weight is still unknown.

For the corrected sums themselves put $W=L^2/A^2$,
$A\ge(\ln m)^3$, $2A\le L\ln\ln m/(10\ln m)$.
For every $\delta>0$ and any common prediction $\xi(t)$, the number
of integer $a$ in an interval of length $H$ inside $[A,2A]$
such that $B_a(t)-\xi(t)$ has circle discrepancy greater than
$\delta$ is
$$
                   O_\delta\big(W+HA/L\big).                     \tag{8}
$$
This also bounds outer measure for real parameters. In particular
for $H\asymp A$ and $A/L^{2/3}\to\infty$ it is $o(H)$.

To see this, split into $O_\delta(1+HA^3/L^3)$ blocks of length
at most $c_\delta L^3/A^3$ for sufficiently small $c_\delta$ with $8c_\delta\le c_0$ of the jump law.
For two parameters $r<R$ in a block separated by $u\ge C_\delta W$,
we have $\rho\ge C_\delta$ and $\rho R/L\le8c_\delta$.
The covering proof gives $1-p_0\ll \rho^{-c}$ also for all
sufficiently large **constant** lower bounds on $\rho$. Indeed
all uses of $a_1\to\infty$ above need only a sufficiently small
absolute upper bound on $1/a_1$.
By [the adaptive bound (24)](paired-mobius-jump.md#8-conditional-uniformity-with-one-hidden-cofactor)
with $B=L$ and fixed intervals, the discrepancy of $B_r-B_R$ is
$$
               O(C_\delta^{-c}+c_\delta)+o(1).
$$
Thus all the pairwise inner products at the finitely many harmonics
in the [proof of (7)](paired-mobius-cover.md#5-paired-angles)
can be made smaller than half the squared correlation threshold there.
The same argument bounds a separated set of exceptional parameters
in each block by $O_\delta(1)$ and proves (8). Taking $\xi=0$ shows
uniformity for most corrected sums well beyond the range of a single
prescribed jump. Rationality is still compatible with this conclusion.
