# Early totient bits with a linear twist and the row residue

At one prescribed input of the [original odd pairing](paired-disjoint.md),
the nonlinear term is a totient on a long progression. We prove
conditional uniformity of its high bits even given the row modulo the
entire dyadic denominator. The same argument permits small-prime
data and an arbitrary linear twist of the row. In particular the
conditional law applies to the whole proper-divisor sum there,
since its other terms in the divisor identity are then known.

## 1. Statement

Use the [early input notation](paired-intact-early.md) at any fixed
physical start. Write $m=\lfloor\log_2 X\rfloor+1$, $N=\lfloor
X^{.8}\rfloor$, $N\le r<2N$, and
$$
 z=z_*+d_0 r=gW\in[X,5X],\quad
 g=(z_*,d_0),\quad H=d_0/g,\quad x=z_*/g,\quad W=x+Hr,\quad
 \tau=d_0N/X.
$$
Thus $(x,H)=1$, $v_2(H)\le3$, $d_0=X^{.1/\ln2+o(1)}$, and
the odd part $H_o$ of $H$ is squarefree with primes at most
$2m^3$. In particular $\tau=X^{-.055730\ldots+o(1)}$ and
$\tau/H=gN/X$. Put
$$
 s_g=v_2(\varphi(g)),\quad d=n-s_g,\quad Q=2^d,\quad
 c_g=\varphi(g)/2^{s_g},\quad F(u)=\varphi(gu)/\varphi(g).
$$
Assume $n=o(m)$ and $d/\ln m\to\infty$. Take any
$J\to\infty$, $J=o(\sqrt m)$. The record $\mathcal R$ gives

* the row $r$ modulo any prescribed positive integer $M=X^{o(1)}$,
* the valuations at all primes $p\le 2^J$ of up to $100J$
  prescribed integer affine forms in $r$, capped at
  $1+\lfloor J/\log_2 p\rfloor$.

In particular $M$ may include $2^n$. Write
$e(y)=\exp(2\pi i y)$. Let $D(z)$ be either $\varphi(z)$ or
$$
 V(z)=gF_P(g)W-\chi(g)-\varphi(z)
$$
as in [the slot argument §1](paired-intact-slot-rank.md).
Take any odd integer $l_0$, any record-dependent turn $\omega$
and the word
$$
              Z=\left\lfloor 2^k
                \{l_0D(z)/2^n+\omega(\mathcal R)\}\right\rfloor .
$$

**Theorem.** For some absolute constant $C$ and all
$0\le k\le d-C\ln m$,
$$
 \boxed{\displaystyle
   \sup_{\theta\in\mathbb R,\ |f|\le1}
   \left|\mathbb E_r e(\theta r)
    \left(f(\mathcal R,Z)-2^{-k}
      \sum_{j=0}^{2^k-1}f(\mathcal R,j)\right)\right|=o(1).
 }                                                            \tag{1}
$$
The convergence holds uniformly in the start, the prescribed
data, $l_0$ and $\omega$ in the indicated ranges. At $\theta=0$
this gives vanishing mean conditional total variation to the
uniform word law. In particular
$$
 \sup_{\theta\in\mathbb R,\ |G|\le1}
   \left|\mathbb E_r G(\mathcal R)
           e(\theta r+l_0 D(z)/2^n)\right|=o(1).               \tag{2}
$$
Indeed take $\omega=0$, $k\to\infty$ and use $e(j/2^k)$
at bin $j$. The same statements hold on any interval of
$X^{.8+o(1)}$ consecutive rows with $X\le z\le5X$,
normalizing by its own length. For a row interval indicator
under the original normalization use this result on intervals
of positive limiting relative length and the trivial bound
on shorter ones, passing to subsequences.

The prime record may have $J^2$ much larger than $d$. For instance, given the original
record one can add the low-divisor and incoming labels of
[the slot argument §7](paired-intact-slot-rank.md)
by taking a larger $J=o(\sqrt m)$, with $J/\ln m\to\infty$.
Thus (2) still holds on multiplying by fixed harmonics
of the true omission and of the low proper-divisor list through
$2^J$ with the indicated labels. The number of labels remains
within the allowance after a further constant-factor increase
of the record parameter. The theorem concerns a single
full input. The other full inputs may still compensate its
phase in the original comparison.

### Proof outline

We use the [early input argument](paired-intact-early.md)
for the separated factorizations and the collision count on one
side of a product. On the other side two marked primes supply
uniform high bits while their product is held fixed dyadically.
Replacing the primes by integers is justified by Cauchy before
opening the square. Only pairs with matching totient residues can
then contribute substantially. On these pairs we use the squared
norm of the whole vector of record coefficients, retaining the
small-prime data without a loss exponential in $J^2$.

When there is one very large prime the same method works in the
bilinear term of Vaughan's identity after placing the cofactor
and one convolution variable together. In the other terms a
change of variable moves a marked prime onto a complete period.
The resulting frequencies have small multiplicities even with
the linear twist.

## 2. Fourier coefficients of the word and the record

Write $N$ also for the length in the interval version, so the
displayed exponents for $\tau$ and $H$ are unchanged. Enlarge
the record to include $r\bmod 2^B$ with $B=o(m)$ at least
$n,J+1,v_2(M)$. This discloses the affine part of $V(z)$ modulo
$2^n$. It therefore suffices to treat the pure totient, with
either odd multiplier. We first take the rotation zero and
restore it at the end.

Put $K=2^k$. At each record take the normalized Fourier
coefficients $\widehat f_{\mathcal R}(a)$ of the given test
on the $K$ bins. For the centered test in (1), viewed on the
full cyclic group of size $Q$, the nonzero modes are of the form
$l=a+Kj$, $1\le a<K$, $0\le j<Q/K$, with coefficients
$$
       \widehat f_{\mathcal R}(a)D_l,\qquad
       D_l=\frac KQ\sum_{0\le i<Q/K}e(-li/Q).
$$
All other coefficients vanish. Put $Q_l=Q/(l,Q)$,
$g_l=|D_l|^{1/2}\widehat f_{\mathcal R}(a)$,
$h_l=D_l/|D_l|^{1/2}$ on these modes.
Since $Q_l=Q_a$ and $\sum_j |D_{a+Kj}|\ll 1+\ln Q$
by the geometric sum, Parseval and grouping $a$ by valuation give
$$
    \sup_{\mathcal R}\sum_l |g_l|^2\ll m,\qquad
    \sum_l |h_l|^2/Q_l\ll m(1+k)K/Q.                           \tag{3}
$$

Before expanding into modes, apply the
[odd record truncation](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes)
to the bounded centered test on the original rows, keeping
the word, dyadic data and odd part of $r\bmod M$ as formal
parameters. Its common positive error majorant has mean $o(1)$,
paid just once. By linearity the truncated coefficients are
$h_l G_l(r)$ with $G_l$ the same truncation applied to $g_l$.
For each fixed dyadic parameter $w=r\bmod 2^B$ the function
$G_l(r,w)$ has a Fourier expansion in $r$ with odd denominators
and total coefficient norm bounded by
$$
                T=\exp(O(J^2))M=X^{o(1)},
$$
including expansion of the additional odd row residue. Write
$G_l(r)$ for evaluation at the actual $w$.

For the common positive majorant $\mathcal E$ we have
$$
 \sum_l |G_l(r)|^2\ll m(1+\mathcal E(r))^2,\qquad
             \sum_{r\in I}(1+\mathcal E(r))^4\ll N            \tag{4}
$$
on any interval $I$ of $O(N)$ integers. Indeed the mixed
differences in the truncation act on the Euclidean vector
in (3) with the same pointwise majorant. For the fourth
moment repeat the block estimate in the cited proof with four
depths per prime. At maximum depth $j>0$ there are
$O((j+1)^3)$ choices and the chance of a hit at that depth
is $O(J/p^j)$. Weighting depths by $1<z_0<3^{1/4}$ bounds
the fourth moment of a block error by
$z_0^{-4R}\exp(O(J))$ at truncation level $R$. Take $R$
a sufficiently large constant times $J$. Independence across
blocks and the triangle inequality give bounded fourth moment
in the independent model. The positive expansion of
$(1+\mathcal E)^4$ has $X^{o(1)}$ counting norm on residue
indicators, so rounding gives (4). The same counting bound
holds for $(1+\mathcal E)^2$.

Let $\mathcal I$ denote the retained part of the physical
interval after the exclusions below. All exclusions on the
original sample apply to the bounded test before truncation.
Put
$$
 S_l=\sum_{r\in\mathcal I} G_l(r)
                 e(\theta r + l l_0 c_g F(W)/Q).
$$
We will show
$$
                        \sum_l Q_l |S_l|^2\ll m^{O(1)}N^2.    \tag{5}
$$
All powers of $m$ in the proof are absolute. Implied constants
and fixed power savings in $X$ may depend on the desired error
tolerance. An error bounded by $N X^{-\kappa}$ at each mode
for any fixed $\kappa>0$ is harmless even after $X^{o(1)}$
further losses since $Q=X^{o(1)}$. The same is true of a
polynomial number of subdivisions for (5) by the triangle
inequality in the weighted Euclidean norm.

We record an elementary bound used with (4). Write $\tau_0$
for the divisor function. For every fixed integer $j\ge1$,
on $O(N)$ consecutive rows with $1\le W\le 10X$,
$$
                       \sum_r \tau_0(W)^j\ll_j N m^{O_j(1)}.  \tag{6}
$$
If some prime exceeds $\sqrt W$, remove it at cost two in the
divisor count. Otherwise group the prime factors greedily into
products of size at most $\sqrt W$. Four groups would force
two disjoint consecutive pairs each of product above $\sqrt W$.
Hence $\tau_0(W)^j\le 2^j\sum_{a\mid W,\,a\le\sqrt W}
\tau_0(a)^{3j}$. Every possible $a$ is coprime to $H$ and
costs $O(N/a+1)=O(N/a)$ rows. The reciprocal sum is bounded
by a power of $m$ by the Euler product.

## 3. Marked factors and the column count

First strengthen [the valuation cutoff](paired-intact-early.md#3-uniform-valuation-control)
to $v_2(F(W))\le L=C_0\ln m$ off an $o(1)$ proportion,
with $C_0$ absolute. Indeed for $j=1,2$,
$$
          \sum_{2<p\le X^{.3}} v_2(p-1)^j/p\ll\ln m.
$$
On $Y\le p<2Y$ the count in $1\bmod 2^a$ for $2^a\le\sqrt Y$
is $O(Y/(2^a\ln(2Y)))$ by the
[elementary progression sieve](paired-intact-gram.md)
with level $Y^{.01}$. For larger $2^a\le2Y$ use
$O(Y/2^a+1)$. Sum with weights $O(a^{j-1}/Y)$ and then
over the dyads. The weighted hits $p\mid W$ for $p\nmid gH$
through $X^{.3}$ now have mean and variance $O(\ln m)$ by
CRT, including $O(m^2 X^{.6}/N)$ rounding. Use Chebyshev.
The prime 2 costs at most $v_2(W)$, exceeding $\ln m$ with
probability $o(1)$. For the at most four larger primes the
count in the cited proof at $2^{\lfloor4\log_2 m\rfloor}$
gives total contribution $O(\ln m)$ off $o(N)$ rows.
In a split $W=uv$, $(gu,v)=1$, we impose only the separated
bounds $v_2(F(u)),v_2(\varphi(v))\le L$, or just the first
in the giant prime case.

Fix $0<\eta<.003$, $\epsilon=\eta^2$. Call primes in
$(X^\epsilon,X^\eta]$ medium. Exclude repetitions of any
prime above $X^\epsilon$. Require at least two medium primes
$3\bmod8$ and one $7\bmod8$ in $W$. This costs
$O(1/\ln(1/\eta))+o(1)$ in proportion by the two moments
in [the early factorization](paired-intact-early.md#4-two-medium-primes-and-a-separated-factorization).
Each odd class modulo eight has reciprocal prime sum through
$Y$ of $\tfrac14\ln\ln Y+O(1)$ by the argument in
[the slot proof §2](paired-intact-slot-rank.md).
The nonprincipal real characters modulo eight have positive
series values at one by grouping into length-eight blocks.
For the sign pattern $+--+$ on odd residues use strict
convexity of $1/x$.

Reserve the branch $W=up$ with $p=P^+(W)>X^{.735}/g^3$
for §§6–7. Here $P^+$ denotes the largest prime factor.
All required medium primes lie in $u$. Mark one in each
of the two classes there, using any fixed rule on $u$.
On the remaining
rows use the color split of the early factorization with
$K_0$ colors. Give $v$ the first medium prime $3\bmod8$
by color, and mark the next one and the first $7\bmod8$
in $u$. Adjoin primes above $X^\eta$ to $v$ up to the
first crossing of $X^{.25}$ as there. This is a bounded
number of separated patterns on $u,v$ with
$$
 (gu,v)=1,\qquad u\gg X^{.265-\eta},\qquad v\ge X^{.25},
                 \qquad F(W)=F(u)\varphi(v).
$$
The added color categories specify the two classes modulo
eight. Use the geometric grid of ratio $1+\xi\tau$ on $u$
and the common interior interval on $v$, $0<\xi<.1$ fixed.
In dyadic ranges $u\asymp A$, $v\asymp A_2=X/(gA)$
the respective class lengths have upper parameters
$$
                U_0=\tau A/H,\qquad V_0=\tau A_2/H .
$$
Call one grid interval and one compatible pair of classes
modulo $H$ a cell. The lengths are $O(U_0),O(V_0)$, and
there are $O_\xi(H/\tau)$ cells, with
$\sum_{\rm cells}U_0V_0\ll_\xi N$.
Subdivide by $f_0=v_2(F(u))$ and the dyadic ranges of the
two marked primes of $u$, at polynomial cost in $m$.

We also thin the columns. For each $0\le j\le d$ remove
every $v$ with more than
$$
                          m^{C_1} V_0/2^j                      \tag{7}
$$
partners $v'$ in its cell satisfying
$\varphi(v)=\varphi(v')\bmod 2^j$, including itself.
The sum of these pair counts over cells before deletion
is at most $m^{O(1)}\tau A_2^2/(H2^j)$ by
[the early collision estimate §5](paired-intact-early.md#5-counting-equal-residues-on-both-sides).
Indeed the column still has its marked prime $3\bmod4$ and
valuation cutoff $L$. For $j\le L+1$ spacing alone suffices.
For larger $j$ the cited proof uses only $2^j=X^{o(1)}$
and the short character estimate at each nontrivial modulus,
so applies with $L$ as cutoff. Thus at most
$m^{O(1)-C_1}A_2$ columns are removed counting with
multiplicity over cells. Each costs $O(U_0)$ physical pairs
and $A_2 U_0=N$. Take $C_1$ sufficiently large to lose
$o(N)$ even over all levels and subdivisions.

Up to this point the total excluded proportion is at most
$$
 O(\eta+1/\ln(1/\eta)+\epsilon^{-2}/K_0+\xi)+o(1).             \tag{8}
$$
All these choices are independent of the Fourier mode.

## 4. Equidistribution in a positive enlargement

This section supplies a bound for use after Cauchy.
The row variable will be $Y=u$ in the preceding split and
$Y=uc$ with $c$ odd in one term of Vaughan's identity.
Write $u=ap_1p_2$ with the marked primes in dyads
$[P_i,2P_i)$ and respective classes $3,7\bmod8$.
If $f_0=v_2(F(u))$, then
$$
    cF(u)=2^{f_0}\frac{cF(a)}{2^{f_0-2}}
                              \frac{p_1-1}2\frac{p_2-1}2 .
$$
Enlarge $p_i$ to integers $t_i$ in these dyads and classes.
Keep the two features
$$
             Y=ac t_1t_2,\qquad
             S=\frac{c F(a)}{2^{f_0-2}}\frac{t_1-1}2
                                              \frac{t_2-1}2 .
$$
The pairs $a,c$ may range over any fixed subset with $c$ odd,
$(ac,H_o)=1$, $v_2(F(a))=f_0-2$, and
$$
         ac\asymp A'=A/(P_1P_2),\qquad A\gg X^{.245}/g .
$$
Take $c=1$ for the application in §3. In either case
$A'\gg X^{.245-2\eta}/g\gg H X^{.07}$.
Restrictions here are fixed for a dyadic range, independently
of the narrow grid index and class. They may always be
enlarged to all the indicated pairs for an upper bound on a
nonnegative sum.

Let $y_i$ be the log centers of the grid in the range $Y\asymp A$.
Take a smooth nonnegative bump $w$ supported on $[-4,4]$
and at least one on $[-2,2]$. Write
$z_i=(\ln Y-y_i)/\tau$, $\mathcal U=\tau A/H$.
In particular the weight $w(z_i)$ covers the whole grid
interval. For sufficiently small fixed $\rho>0$ depending on
$\eta$, there is a $\kappa>0$ such that outside at most
$(H/\tau)X^{-\kappa}$ pairs of centers $y_i$ and unit classes
$h\bmod H_o$ we have
$$
 \boxed{\displaystyle
 \left|\sum_{a,c,t_1,t_2:\ Y\equiv h\ (H_o)}
    w(z_i)e(\gamma z_i)\,
    e\left(\beta\frac{Y-h}{H_o}\right)
    D(Y)\,e(\lambda_0 S)\right|
                   \le \mathcal U X^{-\kappa}.}               \tag{9}
$$

The parameters allowed simultaneously are

* $|\gamma|\le X^{2\rho}$,
* $\beta$ rational of odd denominator at most $X^{2\rho}$,
* $D$ any function of modulus at most one of $Y$ modulo
  a power of two at most $X^{2\rho}$,
* $\lambda_0$ rational of reduced denominator dividing
  $2^{d-f_0}$ and exceeding eight.

The estimate is on the enlarged sum over integers. We will
use it only after a nonnegative upper bound has allowed this
replacement of the primes.

### The dyadic variables

Use a common dyadic modulus $2^s$ for $t_1,t_2$ with
$s\ge d+2$, covering the dyadic periods above and
$2^s\le X^{2\rho}$ for large $X$. With $t_i$ independently
uniform in the two classes modulo eight on this modulus,
put $b_i=(t_i-1)/2$. The law of
$$
         (t_1t_2\bmod 2^s,\ b_1b_2\bmod 2^{s-1})
$$
is invariant under adding eight to just the second coordinate.
Indeed given $P=t_1t_2\bmod2^s$, $b_2$ remains uniform in
$3\bmod4$ and $b_1=((P-1)/2-b_2)/(1+2b_2)$ is in
$1\bmod4$. For another choice $b'_2$,
$$
 b'_1b'_2-b_1b_2
           =(b'_2-b_2)(b_1-b'_2)/(1+2b'_2)\pmod {2^{s-1}}.
$$
The second factor in the numerator has valuation exactly one.
Consequently the product is uniform on a class modulo eight,
as seen by letting $b_2$ run modulo $2^{s-2}$ first.
Since $cF(a)/2^{f_0-2}$ is odd, this proves vanishing
dyadic mean for the product of $D(Y)$ and $e(\lambda_0 S)$,
including the two class indicators on $t_i$.

### Integer sums with extra periods

Write the denominator of $\beta$ as $D_1D_2$ with $D_1$
supported on primes dividing $H_o$ and $(D_2,H_o)=1$.
We use [the short-sum proof §2](paired-intact-early.md#2-a-short-sum-for-a-marked-factor)
with a character modulo $H_o D_1$, a prescribed class modulo
$D_2$, and any bounded dyadic weight of mean zero in place of
the original dyadic factor. It gives
$$
 \sum_{P'\le t<2P',\ t\equiv a'\ (D_2)}
              \chi(t)b(t)t^{i\lambda}\ll_\epsilon P' X^{-\nu}
                                                               \tag{10}
$$
for $P'=P_1,P_2$, $|\lambda|\le X^{.06}$ and some
$\nu=\nu(\epsilon)>0$, with $|b|\le1$ and both its dyadic
period and $D_1D_2$ at most $X^{\epsilon/1000}$.

To verify this extension write $H_oD_1=L'H_1$ with $L'$
supported on $D_1$. Then $L'\le D_1^2$ and $H_1$ is
squarefree and coprime to $L'D_2$. Include the extra
odd weights as a single periodic block of period $L'D_2$.
For zero real frequency and conductor through
$X^{\epsilon/10}$ on $H_1$, remove the remaining unit
conditions there by inclusion and exclusion. On multiples
of each resulting odd divisor the dyadic weight still has
mean zero, independently of the odd components. The incomplete
period costs at most $X^{\epsilon/10+4\epsilon/1000}$ per
divisor and there are $X^{o(1)}$ divisors. For larger conductor
use the nonprincipal subproduct $R$ of that proof, coprime to
$L'D_2$. Both the extra block and the dyadic one have periods
below $X^{\epsilon/50}$, so the shift ranges, domination by
uniform shifts modulo $R$ and complete character bound are
unchanged. The same blocks fit in the padded differencing
argument for large real frequencies. This proves (10).

The corresponding double sum in $t_1,t_2$ with a joint
dyadic weight of mean zero is $O(P_1P_2 X^{-\nu})$.
Subtract its mean in the first dyadic variable at each fixed
second one and use (10) in $t_1$. The remaining weight is
independent of $t_1$ and centered in $t_2$. Apply (10) there.
In both estimates the other sum is bounded trivially.

### Averaging over intervals and classes

Lift $h$ to classes $h'\bmod H_oD_1$ and fix $ac,t_1,t_2$
separately modulo $D_2$. The character at $\beta$ is constant
in each piece. Also fix $ac\bmod 2^s$ and
$cF(a)/2^{f_0-2}\bmod 2^d$, so the dyadic weight just
treated is common to all cofactor pairs in a piece.

Replace the center $y_i$ by a real variable $y$ and let
$S_{h'}(y)$ denote the resulting sum for one piece.
Character orthogonality on $H_oD_1$ and Plancherel in $y$
give
$$
 \sum_{h'}\int_{\mathbb R}|S_{h'}(y)|^2\,dy
                    \ll \frac{\tau^2 A^2}H X^{-2\nu+o(1)}.   \tag{11}
$$
Indeed the Fourier transform of the bump contributes $\tau$
times a bounded rapidly decreasing function of
$\tau\lambda-2\pi\gamma$ up to sign. The tail outside
$|\lambda|\le X^{.06}$ is negligible to every power for
$\rho<.001$. The transformed product separates into the
two-variable sum just bounded and the cofactor sum
$C_\chi(\lambda)=\sum_{a,c}\chi(ac)(ac)^{i\lambda}$ on its
specified subset. For the latter
$$
 \sum_{\chi\bmod H_oD_1}\int_{|\lambda|\le X^{.06}}
                     |C_\chi(\lambda)|^2\,d\lambda
 \ll X^{o(1)}\left(H_oD_1 X^{.06} A'+(A')^2\ln X\right)
 \ll (A')^2 X^{o(1)} .
$$
Each cofactor product has multiplicity $X^{o(1)}$. Orthogonality
restricts pairs to equality modulo $H_o D_1$, and off the
diagonal the integral is bounded by a constant times $A'$
divided by their absolute difference. Use $A'\gg H X^{.07}$.
Finally $1/\varphi(H_oD_1)\ll H^{-1}X^{o(1)}$, proving (11).
The bound for $\tau S_{h'}'$ costs a further factor
$O((1+|\gamma|)^2)$ in the squared estimate.

Use whole grid intervals grouped by the dyadic range of
their left endpoints. Their log centers have separation
$\gg_\xi\tau$. Thus
$$
     \sum_i |S_{h'}(y_i)|^2\ll_\xi
          \tau^{-1}\int(|S_{h'}|^2+|\tau S_{h'}'|^2)
$$
by the fundamental theorem of calculus and Cauchy on
disjoint intervals about the centers. The sum of squares
in (9) at fixed parameters, for indicator functions $D$,
is consequently at most
$$
             (H/\tau)\mathcal U^2 X^{-2\nu+O(\rho)+o(1)}.
$$
Here and below the exponent constant in $O(\rho)$ is absolute.
Lifting the classes and the residue subdivisions above
each cost a fixed power of $D_1D_2\,2^s$ at most.
It suffices to test $\gamma$ on a mesh of step $X^{-2\rho}$,
the possible rational $\beta,\lambda_0$ and the individual
dyadic residues for $D$. Their number, and the cost to
reassemble $D$, are $X^{O(\rho)+o(1)}$. Choose $\rho$
sufficiently small after $\nu$ has been fixed.
Chebyshev gives the desired bound outside the claimed
number of pairs on the mesh, with a fixed power saving.
For the mesh error there are at most $\mathcal U X^{o(1)}$
terms by counting $Y$ in the class and using the divisor
bound. Thus decreasing $\kappa$ proves (9) uniformly.
We can and do take $\rho<\epsilon/3000$.

## 5. A common bilinear estimate

The two applications use a row variable $Y=uc\asymp A$
and a column $v\asymp A_2$ with $AA_2\asymp X/g$.
On the split in §3, $c=1$ and the column value is
$P(v)=\varphi(v)$. In the application in §6 the value is
$P(v)=v$. In both cases use cells as in §3 with lengths
bounded by constants times $U_0=\tau A/H$ and $V_0=\tau A_2/H$,
both $\gg X^{.045+o(1)}$. On each cell we need
$$
 S_{l,i}=\sum_{(u,c),v} a_{l,u,c}\,b_{l,v}
     G_l((Yv-x)/H)\,
       e\left(\theta\frac{Yv-x}{H}
                +l l_0 c_g F(u)cP(v)/Q\right),               \tag{12}
$$
where the displayed weights are separated and bounded by one.
They may depend on the cell $i$. The restrictions on the
variables in the cell are separated and the matched classes
give $Yv=x\bmod H$. Write $M_i$ for its number of row pairs.
We will have
$$
       M_i\le U_0 X^{o(1)},\qquad
       \sum_i M_i V_0\ll m^{O(1)}N,\qquad
       \sum_i U_0V_0\ll_\xi N                                 \tag{13}
$$
at each fixed subdivision. The partner bound (7) holds
with $P(v)$ in the congruence for both applications.
For $P(v)=v$ use spacing, $v_2(H)\le3$ and $Q=X^{o(1)}$.

### The linear twist

Use progression coordinates $Y=Y_0+Hi'$, $v=v_0+Hj$.
The cross term of the twist is $e(\alpha i'j)$ with
$\alpha=H\theta$, all other factors being separated.
Take a Dirichlet approximation $p/q$ in lowest terms with
$$
 q\le U_0V_0X^{-\rho},\qquad
 |\alpha-p/q|\le \min(1/q^2,2X^\rho/(qU_0V_0)).
$$
When $q>X^\rho$, separate every other factor at cost $X^{o(1)}$.
Indeed split the coefficient of $P(v)$ modulo $Q$, split the
progression indices modulo $2^B$, and use the odd Fourier
expansion of $G_l$ with an extra row-index class modulo each
denominator to separate its exponential. Combining equal
$Y$ values costs at most the divisor bound. The bilinear sum
with the remaining cross term and bounded separated weights,
divided by $U_0V_0$, has square bounded by
$$
       O\left(V_0^{-1}+
        (V_0^{-1}+q^{-1})(1+q\ln(2q)/U_0)\right).
$$
Use Cauchy in $i'$ and group the $j$ differences in blocks
of length $\lfloor q/2\rfloor$. In each block the corresponding
frequencies have separation at least $1/(2q)$ and the
geometric-sum bound gives this estimate. Thus these cells
save a fixed power, sufficient by (13).

Now $q\le X^\rho$. Discard the cells exceptional in (9),
at cost $O(N X^{-\kappa+o(1)})$ since each odd class lifts to
at most eight classes modulo $H$ and (12) costs at most
$U_0V_0 X^{o(1)}$. Use Cauchy in $(u,c)$ on a remaining cell,
paying $M_i$ outside the sum of squares. Enlarge that
nonnegative sum using the weighted pairs and integers
of §4 with $f_0=v_2(F(u))$. Thus $Y=ac t_1t_2$ and
$F(u)c$ is replaced by $2^{f_0}S$. The true rows all occur
with weight at least one, since the marked primes are simple
and coprime to $g$. Take all cofactor pairs of the indicated
size with $v_2(F(a))=f_0-2$ and the required unit conditions.
Retain the exact row class modulo $H$.

Open the square at columns $v,v'$ with indices $j,j'$.
Only a constant unit factor is needed to center the cross
term from $\alpha-p/q$ at the real grid center $Y_*$.
The two twist factors depending on $Y$ are then
$$
        e\big(p i'(j-j')/q\big),\qquad
        e\big((\alpha-p/q)(Y-Y_*)(j-j')/H\big).
$$
The first is an odd-denominator character of $(Y-h)/H_o$
times a function of $Y\bmod 2^{3+v_2(q)}$, for the prescribed
odd class $h$. Include the 2-part of the row class in this
dyadic function. The second is
$$
     e\big(\gamma(e^{\tau z_i}-1)/\tau\big)
       =e(\gamma z_i)+O(X^\rho\tau),\qquad
     \gamma=(\alpha-p/q)Y_*\tau(j-j')/H=O(X^\rho)
$$
on the support of the bump. This error saves a fixed power.

### Matching columns

When
$$
                     Q_l\nmid 2^{f_0+3}(P(v)-P(v')),          \tag{14}
$$
the character in $S$ in the opened square has reduced
denominator exceeding eight and dividing $2^{d-f_0}$.
Expand the two $G_l$ factors using their odd characters
for each dyadic row input. For each pair of odd frequencies
the added dependence on $Y$ is a character of $(Y-h)/H_o$
of odd denominator at most $T^2$, up to a constant.
Indeed $hv=hv'=x\bmod H_o$ and division by $H/H_o$
uses its inverse at odd moduli. The two dyadic inputs
depend only on $Y\bmod 2^{B+3}$. On combining with the
rational twist just considered, the odd denominator is
$\le q T^2$ and the dyadic period at most $8q2^B$, both
$\le X^{2\rho}$. All expansions here cost $X^{o(1)}$ in
coefficient norm. Hence (9) bounds each such row sum by
$U_0 X^{-\kappa+o(1)}$, decreasing $\kappa$ for the bump
approximation if necessary.

When (14) fails, each $v$ has at most
$m^{O(1)}V_0/Q_l$ partners by (7) and $f_0\le L$.
In this case leave the two multipliers unexpanded, remove
the phases in absolute value and bound the product by half
the sum of the squared moduli. Thus
$$
 \begin{aligned}
   Q_l |S_{l,i}|^2
    &\ll m^{O(1)} M_i V_0
       \sum_{a,c,t_1,t_2,v}
           w(z_i)\left|G_l((Yv-x)/H)\right|^2\\
    &\quad + M_i V_0\, U_0V_0 X^{-\kappa+o(1)} .             \tag{15}
 \end{aligned}
$$
The sum on the right uses the enlarged rows and the actual
columns of the cell.

Sum over $l$ and use Cauchy over cells with weights $M_iV_0$.
In the energy on the right every $W'=ac t_1t_2v$ lies in
$W'\equiv x\bmod H$ within $O(\tau X/g)=O(HN)$ of the original
physical interval. This follows from the support of the bump
and the column intervals, which have length $O(\tau A_2)$
and contain or are contained in the ranges allowed by the
product condition. Each $W'$ occurs at most
$O_\xi(\tau_0(W')^4)$ times by counting ordered factorizations
and using the bounded overlap of the bumps. Thus (4), (6)
and Cauchy bound the total energy by $Nm^{O(1)}$.
Together with (13) this proves
$$
                    \sum_l Q_l|\sum_i S_{l,i}|^2
                                    \ll m^{O(1)}N^2,          \tag{16}
$$
which proves (5) for the split of §3.

## 6. The giant prime and the bilinear convolution

Use [the giant branch of the early argument](paired-intact-early.md#6-the-giant-branch).
Here $W=up$ with $p$ prime, $p>\max(P^+(u),X^{.735}/g^3)$.
At fixed $u$ the prime range lies in $[Y_u,5Y_u]$ with
$Y_u=X/(gu)$, of width $O(\tau Y_u)$, in a class modulo $H$.
Set
$$
      R_u=N/u\gg X^{.535+o(1)}/g^2,\qquad
                   U=\lfloor X^{.245}/g\rfloor .
$$
Apply Vaughan's identity at $U$ as in
[the slot proof §3](paired-intact-slot-rank.md#3-a-single-very-large-prime),
writing the running variable as $cv$ and restricting to odd
integers throughout. This makes both factors odd. In the
exponential use $F(u)(cv-1)$ in place of $F(W)$ and take
the row $(ucv-x)/H$. On primes the formula is exact. Prime powers
cost $O(m^2\sqrt{Y_u})$ per cofactor before subpower factors,
negligible since $\sqrt{Y_u}/R_u\ll X^{-.1675+o(1)}g^{1/2}$
and $\sum_u R_u\ll mN$. The short supported term vanishes.

All bounds for (5) below hold with arbitrary further prime
subintervals depending on $u$. To check the removal of the
log weight without exchanging separate maxima at each frequency,
before Vaughan's identity use
$$
 \frac1{\ln p}
     =\frac1{\ln(6X)}+\int_{X^{.29}}^{6X}
              \mathbf1_{p\le t}\frac{dt}{t(\ln t)^2}.
$$
Every giant prime exceeds $X^{.300}$ for large scales.
The triangle inequality for the vector norm in (5) now
suffices under this integral.

For the bilinear convolution $c,v>U$ the coefficients on
each side are bounded by $O(m)$ and separated. Form the
rows $(u,c)$ with $Y=uc$ and the columns $v$. The intercept
in $F(u)(cv-1)$ is a pure row factor. Take dyads $Y\asymp A$,
$v\asymp A_2$ with $AA_2\asymp X/g$, subdividing also by
$f_0=v_2(F(u))$ and the dyads of the marked primes in $u$.
Both $A,A_2\gg X^{.245}/g$, so $U_0,V_0\gg X^{.045+o(1)}$.

Partition $Y$ on the same geometric grid as in §3.
Use a common **containing** column interval of length
$O(\tau A_2)$ per grid interval, covering the ranges from
the physical product window. For each $(u,c)$ the exact
allowed $v$ form an interval subject to the matched class
and oddness. The interval includes the cutoffs on $cv$ at
fixed $u$. Expand its indicator by Fourier inversion on
a circle of size $\lceil10X\rceil$. At signed frequency
$j$ the coefficient is $O(1/(1+|j|))$ uniformly over the
endpoints, so the separation costs $O(m)$ in coefficient
norm. Oddness is a separate condition. This gives (12)
with $P(v)=v$ after dividing out the logarithmic bounds.

The row multiplicity at each $Y$ is at most $\tau_0(Y)$.
Thus $M_i\le U_0 X^{o(1)}$, and
$\sum_i M_i V_0\ll m A V_0\ll mN$ since
$\sum_{Y\asymp A}\tau_0(Y)\ll m A$ and each product belongs
to just one grid interval and class. This verifies (13).
Apply (16) and the triangle inequality, using the summed
coefficient norm for the moving endpoints. This proves (5)
for the bilinear convolution including the linear twist.

## 7. The short convolutions and a complete period

In either remaining convolution $c\le U^2$ with coefficient
bounded by $O(m)$, allowing also a logarithmic weight in $v$.
The length in progression indices of the $v$ interval is
$O(N/(uc))$ with $N/(uc)\gg X^{.045+o(1)}$. Mark just
one of the two medium primes $t$ of $u$ and write $u=at$,
so $F(u)=F(a)(t-1)$ and $v_2(F(a))\le L$. All prime factors
of $H$ and of the individual record periods are below $t$.

The odd $v$ satisfying $ucv=x\bmod H$ lie on a progression
of step $H'=[H,2]$. Write $v=v_1+H'i$ and put
$\Theta=\theta ac H'/H$. On its index $i$ the linear twist
has frequency $t\Theta$. At fixed $a,c,t,l$ the remaining
summand, apart from logarithms and interval restrictions,
is periodic in $i$. Indeed expand $G_l$ by the dyadic
classes and its odd characters. All frequencies including
the totient phase have denominators at most
$T'=2^B QT=X^{o(1)}$ and total coefficient norm $X^{o(1)}$.
Choose a single common period divisible by $Q$ using only
primes below $X^\epsilon$. Its size need not be bounded
by $T'$.

At most one frequency $\lambda_t$ of denominator at most
$T'$ in this common group satisfies
$$
                         \|t\Theta+\lambda_t\|<X^{-.01}.
$$
Geometric sums and partial summation of all other terms cost
$X^{.01+o(1)}$ per $u,c$ including all modes, saving a fixed
power since $U^2/R_u\ll X^{-.045+o(1)}$. When a frequency survives,
the remaining sum is its complete Fourier coefficient times
a scalar of modulus at most $m^{O(1)}N/(uc)$.

For fixed $a,c$ every surviving $\lambda_t$ has the form
$t\lambda$ in the common cyclic frequency group for **one**
$\lambda$. Indeed
$\|t'\lambda_t-t\lambda_{t'}\|\ll X^{\eta-.01}$ whereas
a nonzero such distance is at least $(T')^{-2}$. Every $t$
is a unit modulo the common period. Thus one surviving
frequency determines $\lambda$, independently of the mode $l$.

In the complete coefficient change variables to $v'=tv$,
writing $v'=v_0+H'j$ for a fixed odd $v_0$ satisfying
$acv_0=x\bmod H$. The change $i\mapsto j$ is an invertible
affine map on the common period with slope $t$. The row
$(acv'-x)/H$ is now independent of $t$. Up to a constant
unit factor the complete coefficient is
$$
 \mathbb E_j G_l((acv'-x)/H)e((\beta_{l,a,c,t}-\lambda)j),
 \qquad
 \beta_{l,a,c,t}=
     l l_0 c_g F(a)c H'(1-t^{-1})/Q\pmod1 ,                  \tag{17}
$$
where $t^{-1}$ is taken modulo $Q$. This formula uses only
the extension of the original exponential to $cv$ and the
change of variable on a complete period.

Each frequency $\beta$ in (17) has harmonic mass
$$
                    \sum_{t:\ \beta_{l,a,c,t}=\beta}1/t
                                   \ll m^{O(1)}/Q_l .         \tag{18}
$$
Indeed it fixes $t$ modulo at least $Q_l/2^{L+3}$ since
$c$ is odd. Count integers in each medium dyad, all much
longer than $Q$. Parseval on the common period of $j$
therefore bounds the sum of squared coefficients (17)
weighted by $1/t$ by
$$
            \frac{m^{O(1)}}{Q_l}\,
                  \mathbb E_j |G_l((acv'-x)/H)|^2 .
$$

Apply Cauchy to the main terms at fixed $l$ with weights
$N/(act)$ of total $m^{O(1)} N$. By (18), summing over $l$
with weight $Q_l$ gives an upper bound
$$
             m^{O(1)}N \sum_{a,c} \frac N{ac}
                   \mathbb E_j\sum_l |G_l((acv'-x)/H)|^2
$$
for the left side of (5) on this convolution. Here $a,c$
range over pairs occurring with some allowed $t$, so
$N/(ac)\gg X^{.045+o(1)}$. Use (4) inside the mean.
The complete mean of $(1+\mathcal E)^2$ along this progression
differs by at most $X^{o(1)}ac/N$ from its mean over the
consecutive $j$ putting $acv'$ in the full physical interval
of $W$. Indeed the number of such indices is
$HN/(H'ac)+O(1)\asymp N/(ac)$ and each residue indicator
in the positive expansion costs at most one rounding unit.
The common period may be enlarged to include that expansion.
The errors summed with weights $N/(ac)$ are negligible
by the power lower bound on those weights.
Each $W=acv'$ occurs at most $\tau_0(W)^2$ times, so (4),
(6) and Cauchy bound the remaining weighted sum over $a,c$
by $N m^{O(1)}$. This proves (5).

## 8. Finishing the word estimate

For the unrotated pure totient use (3), (5) and Cauchy.
The normalized truncated sum is
$$
       \frac1N\left|\sum_l h_l S_l\right|
         \le \frac1N
          \left(\sum_l |h_l|^2/Q_l\right)^{1/2}
          \left(\sum_l Q_l |S_l|^2\right)^{1/2}
         \ll m^{O(1)}\sqrt{K/Q}.
$$
Choose an absolute $C$ large enough for this to be $o(1)$.
All exponent losses above are from fixed divisor moments,
the absolute valuation cutoff, the polynomial thinning in
(7) and polynomially many subdivisions. The constants tied
to $\eta,\xi,K_0$ are fixed before taking the scale limit.
Restore the single record error and the exclusions in (8).
First let $K_0\to\infty$ and then $\eta,\xi\downarrow0$.
This proves (1) before rotation.

Use the unrotated estimate with $k+\lceil\ln m\rceil$ bits,
increasing $C$ by two. For each record only a proportion
$O(2^{-\lceil\ln m\rceil})$ of the finer bins can meet a
rotated coarse boundary. Their actual mass is $o(1)$ by
the result with $\theta=0$. The rotated test on all other
bins is constant, and the same boundary cost applies to
its uniform mean. This gives (1) for the rotated word and
therefore also for $V(z)$.

One may in addition give the residues of $F(u)$ and
$\varphi(v)$ modulo $2^b$ in the designated factorization
($v=p$ on the giant branch), for $b=o(d-k)$. At each fixed
choice of factorization parameters, the bound with these
extra data is up to the error in (8), allowing arbitrary
values of the tags on the discarded rows. For an $o(1)$
bound use a diagonal choice of parameters with the error
tolerance tending to zero sufficiently slowly. This works
because the estimates are uniform at each fixed tolerance.
Keep the tags as formal
parameters in the original truncation, then split on them.
In (12) they impose separate restrictions, in §6 by also
fixing $c,v\bmod2^b$ to test $cv-1$. In §7 fix
$t\bmod2^b$ before (17) so the condition on $cv-1$ becomes
a common condition on $ct^{-1}v'-1\bmod2^b$ independent
of the remaining choice of $t$. This just inserts an
indicator into the vector tested by Parseval. All extra
costs are $2^{O(b)}$, absorbed by the final bound.
