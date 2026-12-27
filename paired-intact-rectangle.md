# Restoring prescribed addresses on the rectangle of starts and rows

Average over the original rows and a fixed positive fraction of the
scan of physical starts. We can restore **every upper divisor** at
several prescribed inputs of a low-divisor list. Three such inputs
give a first harmonic of modulus below $.347$. With two prescribed
inputs on one arm we get a bound below $.807$ even when the other
arm is left intact. The estimates hold for almost every common
shift of the prescribed slot numbers in a short range.

The arithmetic gain comes from varying both the start and the row.
A short integer vector preserves prescribed divisibilities in both
arms as long as the product of the moduli is a fixed power below
$X^{1.8}$. This leaves a long progression on which to apply
[the affine estimate](paired-intact-affine.md).

## 1. The readings and bounds

Use any legal gap $G$ and step $h=3H=2p_*\Pi$ of
[the disjoint trial](paired-disjoint.md#1-the-statistic).
Write $d_0=2h$, $N=\lfloor X^{.8}\rfloor$, $m=\lfloor\log_2 X\rfloor+1$,
$P=m/10$, $\Pi=\prod_{p\le P}p$ over primes and $e(x)=\exp(2\pi i x)$.
Take independent uniform integers $N\le r<2N$ and $t\in I$,
where $I$ is any interval of $\asymp X$ consecutive physical
starts in the scan. Keep the original cutoffs $L,m$ and either
reference $i=0,1$. In turns put
$$
 \begin{aligned}
 V(y)&=\sum_{\substack{a\mid y,\ 1<a<y\\(y/a,\Pi)=1}}\varphi(a),\\
 D_k(s)&=\sum_{u,v=0}^1(-1)^{u+v}
               \sum_{n=1}^k2^{-n}V(s+uh+vG+n),\\
 A&=D_L(t+d_0r)-D_m(t+ih),\\
 A^\infty&=D_\infty(t+d_0r)-D_\infty(t+ih),\qquad
 U=A-A^\infty .
 \end{aligned}
$$
These are the [actual, complete and omitted angles](paired-intact-point.md).
Call the first list the remote arm and the subtracted list the
local arm. An address specifies an arm, the column $(u,v)$ and
the slot $n$. Subscripts $\le D$ and $>D$ restrict only the proper
divisor $a$.

Put
$$
            J=\lfloor c\sqrt m\rfloor,\qquad D=2^J,\qquad
            K=\lfloor\kappa J\rfloor
$$
for sufficiently small fixed $c>0$ and then sufficiently small
fixed $\kappa>0$. Prescribe distinct addresses with
$\alpha m\le n\le\beta m$ for fixed $0<\alpha<\beta<1$.
For each $0\le j<K$ start with $A_{\le D}$. In the prescribed
columns restore the whole contribution above $D$ at the shifted
slots $n-j$, using the original signs and weights at those slots.
Write the resulting turn as
$$
                 Z_j(t,r)=R_j(t+d_0r)-Q_j(t),
$$
where $Q_j$ includes the reference shift $ih$. Each list still
uses all its original low terms. The shifted slots lie inside
both cutoffs for large $X$.

**Theorem.** For any prescribed tuple, all but $o(K)$ shifts
$j$ satisfy the following bounds, uniformly as the tuple, gap,
step and reference vary with the scale. The exceptional shifts
may depend on the tuple.

* For $l$ prescribed addresses anywhere in the two arms,
  $$
    \left|\mathbb E_{t,r}e(Z_j)\right|<
              \begin{cases}
                .000001 & l=2,\\
                .347    & l=3,\\
                .806    & l=4,\\
                .807    & l=5 .
              \end{cases}                                    \tag{1}
  $$
* With at most two prescribed remote addresses,
  $$
                    \mathbb E_t\left|\mathbb E_r
                                 e(R_j(t+d_0r))\right|<.807 . \tag{2}
  $$
  Thus the local arm may be replaced by any function of $t$,
  in particular the intact reference. With at most two prescribed
  local addresses the reversed bound is
  $$
             \mathbb E_w\left|\mathbb E[e(Q_j(t))\mid w]\right|
                          <.807,\qquad w=t+d_0r .              \tag{3}
  $$
  Here $w$ has the distribution induced by the original rectangle.
  Thus the remote arm may be any function of $w$. In both cases
  we can use any complex multiplier of modulus at most one on
  the unrestricted arm.

The following options are simultaneous for any fixed finite list
of choices.

* On either arm also restore all four columns at the initial
  slots $n\le(2-\xi)\ln m$ for fixed $0<\xi<1$, and at the
  terminal slots $m-J\le n$ through the arm's cutoff. The two
  ends can be chosen separately.
* Continue either list past its cutoff with all original terms.
  One can also multiply by $e(U)$ or its conjugate. More generally
  add fixed integer multiples of the omitted turns of either arm.
  In (2) and (3) include only the terms of the arm being tested.

Section 5 gives consequences for comparison with the true
omissions and for the complementary high list. The bounds leave
open the unshifted choice $j=0$ and the intact first harmonic.

## 2. A short vector preserving several divisibilities

We use two arms of inputs of the form
$$
              t+b,\qquad t+dr+b',\qquad d=\pm d_0.             \tag{4}
$$
Each arm consists of four columns as above with a common fixed
translation, and may have either overall sign. Besides the
original comparison we will take a difference of two copies of
one arm, with the first row $r_0$ held fixed. Its first
translation then includes $dr_0$. All inputs used through slot
$m+20J$ are in $[X,4X]$, also for the reversed direction since
$Nh=o(X)$. Denote the signed low reading on the two arms by $B$.

Choose a bounded number $l\le4$ of the middle inputs $z_i$ at
their original slot numbers in (4). The subscript $i$ in the
proof below indexes these inputs. On an event $\mathcal E$ suppose
we can write
$$
 \begin{gathered}
 z_i=H_iq_i\ell_i,\qquad H_i=\prod_{p\mid d_0}p^{v_p(z_i)},
 \qquad (q_i,d_0)=1,\\
 \ell_i>D\ \text{prime},\qquad \ell_i\nmid H_iq_i,\qquad
                      \prod_i q_i\le X^{1.8-\eta}.
 \end{gathered}                                               \tag{5}
$$
Any fixed $0<\eta<.01$ works here with $c,\kappa$ sufficiently
small in terms of $\eta$. We use $\eta=.0005$ in the theorem.
The $q_i$ need not be prime. Choose
one representation on the event if there are several. We will
bound the concentration of
$$
                  Z=B+\sum_i\lambda_i V_{>D}(z_i)             \tag{6}
$$
for arbitrary real coefficients $\lambda_i$, including the
actual signed dyadic weights. They may be chosen separately
for each tuple of $q_i,H_i$. The empty tuple is allowed.

Use a record $\mathcal R$ with valuations in all columns

* through $D^{.95}$ at slots $1\le n\le20J$ and at the $z_i$,
* through $D$ at $1\le n\le2K$,
* through $D^4$ at $m-J\le n\le m+20J$.

Use caps $1+\lfloor\log_p D^4\rfloor$ at prime $p$, and
include the cell containing $t$ on a grid of width $X2^{-5J}$.
Choose $\kappa<.01$. We claim that after removing a set
$\mathcal B$ of probability $o(1)$,
$$
   \sum_R\max_{0\le b<2^K}
       \Pr\{\mathcal E\setminus\mathcal B,\ \mathcal R=R,\
                       \lfloor2^K\{Z\}\rfloor=b\}
                          \le 2^{-K+o(K)} .                   \tag{7}
$$
The $q_i,H_i$ may even be included in the record on $\mathcal E$.
The event may use the full arithmetic of the inputs.

### Exclusions made once on the rectangle

Set $\delta=\eta/5$. Discard strips of relative width
$X^{-\delta/3}$ along the four boundaries. Discard also the
following events, before summing over factor choices.

1. Some $H_i>\exp((\ln m)^2)$. At fixed row each input runs
   over consecutive integers. Counting prime powers gives
   $\mathbb E\ln H_i=O(\ln m)$ since the primes in $d_0$ are
   at most $P$ apart from $p_*$. This costs $o(1)$ by Markov.
2. Either arm fails the test $E$ of
   [the progression estimate, §2](paired-intact-affine.md#2-a-fourier-estimate-on-progressions)
   in its first column. The test requires at least $.05J$
   slots in $[.25J,.4J]$ whose full part supported on primes
   through $P$ is at most $D^{.01}$. At each slot the expected
   log of this part is $O(\ln m)$ as above. Thus the expected
   fraction failing the size test is $O(\ln m/J)=o(1)$,
   so Markov gives $\Pr(E^c)=o(1)$ on each arm.
   The two tests are determined by the record.
3. Some pair of recorded or selected inputs on opposite arms
   has gcd above $X^{\delta/2}$. At each fixed row their
   difference is independent of $t$ and has size $O(X)$.
   Unless zero it has $X^{o(1)}$ divisors. Each divisor above
   the threshold divides the first input with probability
   $O(X^{-\delta/2}+X^{-1})$. The difference can vanish
   for at most one row per pair. Summing over $O(J^2)$ pairs
   still costs $o(1)$, uniformly also in a fixed row $r_0$
   used for the first arm.

These exclusions form $\mathcal B$.

### Progressions through the retained points

Fix a tuple of $q_i$ obeying (5). For integer pairs
$$
                0\le a\le X^{1-\delta},\qquad
                0\le b\le X^{.8-\delta}
$$
record $a\bmod q_i$ for first-arm inputs and
$a+db\bmod q_i$ for second-arm inputs. Since $2\delta<\eta$,
there are more pairs than possible residue vectors. Subtraction
gives a nonzero vector $(a,b)$ within the same absolute bounds
preserving all congruences $q_i\mid z_i$. The two input slopes
along it are
$$
                 v_1=a,\qquad v_2=a+db .
$$
At least one is nonzero and both are $O(X^{1-\delta})$ by
$|d|X^{.8}=o(X)$.

Partition the points of the rectangle satisfying just these
congruences by cosets of $\mathbb Z(a,b)$. Each intersection
is an interval of consecutive integer parameters. Any coset
meeting the retained sample has length $\gg X^{\delta/2}$
inside the original rectangle, since the boundary strips allow
$\gg X^{2\delta/3}$ steps from such a point.

On any such line, two varying inputs on opposite arms have
distinct roots as affine functions of its parameter. Otherwise
their ratio at a retained point is $v_1/v_2$. Its reduced
denominator is $\gg X^{1-\delta/2}$ by the gcd test, too
large for the slope bound. Varying inputs on the same arm
have distinct roots after merging repeated labels. Indeed
$h>3m$ and across the gap equality would imply
$p_*\mid G+e$ with $|e|\le3m$, contrary to legality.
A zero slope leaves that arm fixed.

### Counting hits in one bin per record

Fix also the $H_i$ and put $b_i=H_iq_i$. At a point satisfying
(5) the exact identity
$$
 V_{>D}(b_i\ell_i)=
    \sum_{\substack{a\mid b_i,\ a>D\\(b_i/a,\Pi)=1}}\varphi(a)
     +(\ell_i-1)
       \sum_{\substack{a\mid b_i,\ a<b_i\\(b_i/a,\Pi)=1}}\varphi(a)
                                                               \tag{8}
$$
follows by separating divisors containing $\ell_i$. The first
sum allows $a=b_i$, and $\ell_i>D$ makes the cutoff automatic
in the second. Thus replacing $\ell_i$ by $z_i/b_i$ on the
right gives one affine function on the whole progression.
Use this extension in (6). For an upper bound on a bin hit
we can now drop the factorization constraints and other
selection rules on this line, keeping the two arm tests $E$.

Choose one bin per record and let $\theta$ be its center.
Majorize its indicator at the extended turn $Z$ by
$$
      \frac{\pi^2}4\left|T^{-1}\sum_{a=0}^{T-1}
                        e(a(Z-\theta))\right|^2,\qquad T=2^{K-4}.
$$
This follows by the sine bound. The constant coefficient is
$O(2^{-K})$ and the absolute coefficient sum is $O(1)$.
For each nonzero frequency $k$ use
[(4) of the affine estimate](paired-intact-affine.md#2-a-fourier-estimate-on-progressions)
on the whole line. Here are the details verifying its hypotheses.

* Parameterize from the first point on the line. All coefficients
  are $X^{O(1)}$ and there are $O(J)$ labels. Choose either
  moving arm to supply the testing slots. Each of their forms
  has a distinct root from all other varying forms. Its low
  coefficients are $\pm k2^{-n}$ with $1\le|k|\le2^{.01J}$.
  The other arm can be constant or have either sign.
* Both arm tests are retained. The records through $D$ or $D^4$
  are away from the testing slots, since $2K<.25J$ and
  $m-J>20J$. They are permitted by
  [the enlarged-record argument, §8](paired-intact-affine.md#8-simultaneous-restorations-at-the-ends).
  The record at each selected middle slot uses only primes
  through $D^{.95}$. No estimate for the frequency of good
  slots on an individual line is needed.
* On the progression the added phase from (8) is affine.
  For fixed valuation records the bin center may also depend
  on the coarse cell of $t$, giving $O(2^{5J})=X^{o(1)}$
  interval pieces. This is an allowed piecewise linear twist.

Writing $M$ for the progression length, the normalized nonzero
frequency bound is
$$
         \exp(-\Omega(J))+O(2^{5J}X^{\delta/4}/M)=O(2^{-K}).
$$
Use the affine estimate with exponent $\delta/4$, choosing
$c$ small enough for it and then $\kappa$ small enough for
the exponential rate. The bound is uniform over the bin
choices, and the positive majorant gives $O(2^{-K})$ times
the **whole line's** mass.

For fixed $(q_i)_i$ the lines are disjoint. Summing the masses
of the sets defined by the congruences $q_i\mid z_i$ over all
allowed tuples therefore costs at most
$$
            \mathbb E_{t,r}\prod_i\tau(z_i)=m^{O(1)}
$$
where $\tau$ counts divisors. Indeed Hölder reduces this
to fixed moments at a single input, and at fixed row
$$
   X^{-1}\sum_{z\le4X}\tau(z)^l
       \le4\sum_{z\le4X}\tau(z)^l/z
       \le4\prod_{p\le4X}(1+2^l/p+O_l(p^{-2}))=m^{O_l(1)} .
$$
There are at most $\exp(O((\ln m)^2))=2^{o(K)}$ retained
tuples of $H_i$. This proves (7), charging the excluded
points just once on the original sample.

## 3. From fine bins to ordinary shifts

For any $|g_j(\mathcal R)|\le1$, (7) gives
$$
   \frac1K\sum_{0\le j<K}\left|\mathbb E_{t,r}
          \mathbf1_{\mathcal E} g_j(\mathcal R)e(2^jZ)\right|
                                                        =o(1). \tag{9}
$$
Remove $\mathcal B$ at cost $o(1)$. On subsequences where
the remaining event has mass tending to zero the estimate
is immediate. Otherwise pass to a subsequence where its mass
is bounded below and take the conditional law on that event.
By (7) the expected largest conditional bin probability given
the record is at most $2^{-K+o(K)}$. The conditional entropy
in bits is therefore at least $K-o(K)$ by Jensen's inequality.

To see the implication for (9), rotate each $g_j$ by a constant
unit to make its mean in (9) real nonnegative on the retained
event. Given the record, replace $\{Z\}$ by a uniform point
in its bin. The sum of the $K$ real parts changes by $O(1)$
by geometric summation. The resulting conditional density
relative to Haar measure has expected relative entropy
$o(K)$ in natural units, by the bin entropy bound. For each
fixed record and $s>0$,
$$
   \int_0^1\exp\left(s\sum_{j<K}
             \Re(g_j e(2^j x))\right)\,dx\le(\cosh s)^K .
$$
Average successively over the two preimages for doubling.
The earliest term has opposite values on them while every
later term agrees. Jensen applied to the exponential divided
by the conditional density bounds the normalized sum of the
means by $(\ln\cosh s+o(1))/s$. Let $s$ decrease to zero.
This proves (9) including the original event.

### Moving the slots and restoring the ends

Choose in (6) the actual coefficients at the selected addresses.
At start $t+j$, slot $n-j$ in the same column has exactly
the original input $z_i$ and its weight is multiplied by $2^j$.
In one column with base $s$ and cutoff $k=L$ or $m$,
$$
   \sum_{n=1}^k 2^{-n}V_{\le D}(s+j+n)
      =2^j\sum_{n=j+1}^{k+j}2^{-n}V_{\le D}(s+n).
$$
The dropped terms $1\le n\le j$ are integral after multiplication
by $2^j$. The newly entering low terms cost $O(2^K D^2 2^{-L})$
since their total available weight per input is at most $D^2$.
For the original comparison without the optional changes this gives
$$
              e(Z_j(t+j,r))=e(2^j Z(t,r))+O(2^K D^2 2^{-L}).
$$
Thus (9) applies to the shifted lists at $t+j$, with the event
in (5) still tested on the original physical inputs.

All the optional changes in §1 are record multipliers to
error $o(1)$ in mean, uniformly for $0\le j<K$.

* A terminal or omitted input at shifted slot $n$ uses
  recorded slot $n+j$ through $m+20J$. Here $m-J\le L$
  eventually. Use the [exact formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
  $V(y)=y(F_P(y)-\varphi(y)/y)-\mathbf1_{(y,\Pi)=1}$,
  with $F_P(y)=\prod_{p\le P,\ p\mid y}(1-1/p)$.
  Replace the prefactor $y$ by using the left endpoint
  of the start cell and dropping the row displacement
  $dr$. Retain the column shifts, and replace $\varphi(y)/y$
  by the prime product through $D^4$. The weighted error
  over these slots and the remaining infinite tail is
  $$
     O\left(2^J(2^{-5J}+Nh/X+mD^{-4})+2^{-20J+K}\right)=o(1).
  $$
  Indeed $X2^{-m}\le1$, each recorded input has $O(m)$ prime
  factors, and the omitted slots after $m+20J-j$ cost
  $O(2^{-20J+K})$ by $V(y)\le y$. The terminal low terms
  are known exactly.
* For initial restorations $n+j\le2K$ eventually, so the
  low terms being replaced are again recorded. With probability
  $1-o(1)$ for each $j$, all the relevant inputs satisfy
  $2^n\mid\varphi(y)$ by the
  [fourth moment estimate, §8](paired-intact-affine.md#8-simultaneous-restorations-at-the-ends).
  Here at fixed row $t$ varies by unit steps over $\asymp X$
  integers. The error is $O_\xi((\ln m)^{-2})$ per address
  and we sum over $O(\ln m)$ addresses for that $j$.
  At a fixed depth on an arm, write $x$ for its first input.
  Modulo one the full signed contribution before the overall
  arm sign is then
  $$
                     2^{-n}h(F_P(x+G)-F_P(x)).
  $$
  In fact $\Pi\mid h$, so the two indicator differences
  vanish and the terms with prefactor $x$ or $x+G$ cancel.
  The displayed term is recorded. This argument uses the
  restoration of all four columns together.

Only a mean error per shift is needed in (9). Replacing
the shifted averaging interval $I+j$ by $I$ costs $O(K/X)$
for unrestricted averages. For averages with an event, keep
the event on the original inputs until its complement has
been charged.

## 4. Marginal estimates for the available factorizations

At one prescribed input $z$ put
$$
           M_z=\log_X P^+(z),\qquad W_z=(1-M_z)_+ ,
$$
where $P^+$ is the largest prime factor. We prove, uniformly
at each fixed row,
$$
 \begin{aligned}
 \mathbb E W_z&\le .37990+o(1),\\
 \mathbb E(W_z-a)_+&\le .37990+(1-a)\ln(1-a)+o(1)
                                      &&(0\le a<1/2),\\
 \Pr\{W_z\ge .899\}&\le .000000335+o(1).
 \end{aligned}                                                \tag{10}
$$
Only the one-input distribution over $\asymp X$ consecutive
integers in $[X,4X]$ is used.

Take $b=.27$. The largest log weight is at least the sum of
$\log_X p$ over distinct dividing primes $p>X^b$, minus the
sum of the smaller weight over unordered pairs of such primes.
Indeed pairing the largest with the others already subtracts
their full weight. The mean of the first sum is $1-b+o(1)$
by prime summation, with rounding cost $O(\pi(4X)/X)=o(1)$.
For pairs $p<q$ only $pq\le4X$ is possible. There are
$O(X/\ln X)$ such pairs by summing $O(X/(p\ln X))$ over
$X^b<p\le2\sqrt X$, so the rounding cost is again $o(1)$.
The pair mean is
$$
 \sum_{X^b<p\le2\sqrt X}\frac{\log_X p}{p}
        \sum_{p<q\le4X/p}\frac1q+o(1)
 =\int_b^{1/2}\ln((1-u)/u)\,du+o(1)
$$
by partial summation over primes. The integral is
$\ln2+(1-b)\ln(1-b)+b\ln b$. Adding $b$ gives
$.3798883404\ldots$, proving the first bound since
$(M_z-1)_+\le\log_X4$. For each fixed $0<u<1/2$ at most
one prime above $X^{1-u}$ can divide $z$ eventually, whence
$\Pr(W_z\le u)=-\ln(1-u)+o(1)$ by reciprocal prime summation.
Integrating this identity on $[0,a]$ gives the second bound.

For the last bound, on the indicated event all primes are at
most $X^{.101}$. Outside a set of probability $o(1)$ the sum
of the distinct log weights of all dividing primes is at least
$1-o(1)$. Indeed the expected weight from powers beyond the
first is at most
$$
      \sum_{p^v\le4X,\ v\ge2}
             \log_X p\,(p^{-v}+O(1/X))=o(1).
$$
Thus on the remaining part of the event the sum of products
of log weights over ordered tuples of nine distinct dividing
primes is at least
$\prod_{j=0}^8(1-.101j)-o(1)$, by choosing each successive
prime from the unused weight. Without the event, retaining only
primes through $X^{.101}$, the expectation of this sum is at most
$$
   \left(\sum_{p\le X^{.101}}\frac{\log_X p}{p}\right)^9
                    +O(X^{9\cdot .101-1})=.101^9+o(1)
$$
by counting multiples. The quotient of $.101^9$ by the
displayed product is $.000000334488\ldots$, proving (10).

### Applying the bounds on the rectangle

At any fixed number of inputs we can use $\ell_i=P^+(z_i)>D$
with exponent one outside a set of probability $o(1)$. Indeed
the expected logarithm of the part supported on primes through
$D$ is $O(\ln D)=o(\ln X)$ by prime-power counting, and the
probability of a squared prime above $D$ is
$O(1/D+X^{-1/2})$. Such $\ell_i$ are coprime to $d_0$.
Factoring out $H_i$ as in (5) gives
$\log_X q_i\le W_{z_i}+O(1/m)$.

For $l=2,3,4$ take the event that these conditions hold and
$\sum_i W_{z_i}<1.799$. This suffices for (5). For two
addresses its complement has probability at most
$.000000670+o(1)$ by (10) and the union bound. For three
or four use, for $H>la$,
$$
   \Pr\left\{\sum_i W_{z_i}\ge H\right\}
          \le\frac{\sum_i\mathbb E(W_{z_i}-a)_+}{H-la}.        \tag{11}
$$
At $H=1.799$ take $a=.44,.17$ respectively. The resulting
upper bounds from (10) are $.345731+o(1)$ and $.805171+o(1)$.
By (9) the event contributes $o(1)$ for all but $o(K)$ shifts,
including the options of §3. Charging the complement at its
probability and translating the interval proves the first
three bounds in (1).

## 5. Conditioning on the other arm

For the remote arm alone let $\mathcal E_1(t,r)$ require the
simple largest primes above $D$ at the prescribed inputs and
$\sum_i W_{z_i}<.899$. For two inputs the complement costs
at most $.805891+o(1)$ by (10)–(11) with $a=.17$. For one
use the last line of (10), and for no inputs take the whole
sample.

Consider the restricted row average
$$
     H_j(t)=\mathbb E_r\mathbf1_{\mathcal E_1(t,r)}
                           e(R_j(t+j+d_0r)).
$$
Using an independent row $r_0$, put
$\mathcal E=\mathcal E_1(t,r_0)\cap\mathcal E_1(t,r)$. Then
$$
 \mathbb E_t|H_j(t)|^2
   =\mathbb E_{r_0}\mathbb E_{t,r}\mathbf1_{\mathcal E}
      e\big(R_j(t+j+d_0r)-R_j(t+j+d_0r_0)\big).
$$
For each fixed $r_0$ the inner mean compares two copies as
in (4). On $\mathcal E$ the combined
cofactor product is at most $X^{1.798+o(1)}$, sufficient for
(5). There are at most four prescribed inputs in this comparison.
Equation (9) with the temporal replacements of §3 applies
uniformly in $r_0$. Take the absolute bound before averaging
over $r_0$. Since the squared moduli are nonnegative, this gives
$$
                    \frac1K\sum_{j<K}\mathbb E_t|H_j(t)|^2=o(1).
$$
Consequently for all but $o(K)$ shifts the mean square is
$o(1)$. Cauchy, the cost of the excluded rows on average and
the interval translation give
$\mathbb E_t|\mathbb E_r e(R_j(t+d_0r))|\le .805891+o(1)$,
which proves (2).

For the local arm first take $w$ uniform on $I$ and every
row, replacing $t+d_0r$ by $w-d_0r$ and the remote list by
$Q_j(w-d_0r)$. The argument just given uses $d=-d_0$ in
(4) and gives the same estimate. For the actual induced law
in (3) the left side equals
$$
      \frac1{|I|N}\sum_w
            \left|\sum_{r:\ w-d_0r\in I}e(Q_j(w-d_0r))\right|,
$$
where $r$ always runs over the original row range. Replacing
$w-d_0r\in I$ by $w\in I$ costs $O(Nh/X)=o(1)$ by counting
the symmetric difference for each row. This proves (3).
For any five prescribed addresses one arm has at most two.
Apply (2) or (3) on that arm and use the entire other arm
as a multiplier. This proves the last line of (1).

### Consequences for the original comparisons

With at most two remote restorations, (2) implies by Markov
that a fraction at least $1-.807/.832>.03$ of the starts
have remote modulus below $.832$. At each such start **both** finite
cosine means are below $.832$, including when the original
references are intact. Continuing with all original terms
past the cutoffs gives the true omission $U$ for these
modified lists, with mean $\rho+o(1)$ uniformly for both
references by [the omission estimate](paired-poisson.md),
where $\rho=\exp(-1/(8\ln2))=.83498887\ldots$.

Under rationality of the original series, $A^\infty$ is
integral at all sufficiently large scales by the
[exact cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus $e(A-Z_j)=e(U-Z_j)$, and the same estimates hold for
the complementary high list by the omission option. This
also gives the conditional modulus bounds, since a factor
on the arm being conditioned on is a constant of modulus one
within each conditional mean.

Unconditionally, for three prescribed addresses, at least
one of the intact or complementary rectangle means has
modulus below $.821$ for all but $o(K)$ shifts. Indeed the
two unit functions $e(A)$ and $e(A-Z_j)$ have inner product
of modulus below $.347$ by (1). Their squared projections
onto the constants sum to at most $1+.347<2(.821)^2$ by the
two-vector Gram bound. The same calculation permits either
continuation by the omission option. This alternative allows
the complementary mean alone to be small.
