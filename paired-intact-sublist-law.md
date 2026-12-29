# Every proper sublist at one middle input

Choose any sublist of the proper divisors at a central slot
using their size order and specified arithmetic data. The
first harmonic of their weighted totients compares to the
indicator that **every selected divisor lies below the
dyadic denominator**. The error vanishes on average even
against those data and the genuine omitted units.

Sections 7–9 give a joint law for signed combinations and
binary words. At the same physical input, the whole proper
sum, the totient, and a growing number of individual proper
terms have jointly uniform words of any prescribed sublinear
length. Sections 10–11 turn this into tests of the original
intact gains. The remaining obstruction is dependence between
different physical inputs.

## 1. Precise form and implication for the original gains

Use [Many Cofactors §1](paired-intact-many-cofactors.md) with
the original legal parameters, $m=1+\lfloor\log_2 X\rfloor$,
$B=\ln m$, $P=m/10$, $\Pi=\prod_{p\le P}p$, $H=2h$ and all
$N$ ordinary rows. Write $e(x)=\exp(2\pi\mathrm i x)$,
$$
 \begin{aligned}
     V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),\\
     D_k(x)&=\sum_{s=1}^k2^{-s}\Delta_h\Delta_G V(x+s),\qquad
                \Delta_d f(x)=f(x+d)-f(x),\\
     A_i&=D_L(t+Hr)-D_m(t+ih),\\
     Y_i&=D_\infty(t+Hr)-D_\infty(t+ih),\qquad
     U_i=A_i-Y_i,\qquad i=0,1.
 \end{aligned}
$$
Write $g_i(t)=\Re\mathbb E_r(e(U_i)-e(A_i))$,
$H_i(t)=\mathbb E_r\|Y_i\|$ and use the weight of
[Two Edges](paired-intact-two-edges.md), so
$[g_i]_\omega\ge2.525\bar H_i-o(1)$ for the central taper.
Fix $i$, any row $r$ and one input
$n=t+\eta+j$ in its comparison $A_i$, with original sign
$\varepsilon$. Thus $\eta$ is a column shift. Require
$\delta m\le j\le(1-\delta)m$ for fixed $0<\delta<.1$.
Average over uniform $t\in I_0=[2.57X,2.62X]\cap\mathbb Z$,
writing $\mathbb E_t$ for this mean.

The following record $\mathcal R$ may be used.

* Give the entire part of $n$ supported on primes through
  a prescribed $X^{o(1)}$ threshold at least $P$. Give the
  exponents of its prime factors in increasing prime order.
  Give the complete size order of its divisors identified
  by exponent vectors, including comparisons to any
  $X^{o(1)}$ prescribed thresholds, among them $2^j$.
* Give $t$ modulo a prescribed $X^{o(1)}$ integer and
  which individual primes through $m^A$ divide each of
  $o(m/B)$ prescribed arguments $t+\eta'$ with fixed $A$.

Here prescribed choices can depend on the row and parameters
but are made before $t$. The prime exponents refer to $n$,
including its larger primes whose values need not be given.
The record determines which divisors occur in $V(n)$.

Let $M=\sum_d b_d\varphi(d)$ on this proper list with
**nonnegative** integer weights $b_d\le X^{o(1)}$ chosen
arbitrarily from $\mathcal R$. Put
$$
                         E=\{\exists d\ge2^j:\ b_d>0\}.
$$
For each fixed integer $k\ne0$ we have
$$
 \boxed{\displaystyle
    \sup_{|F|\le1}\left|\mathbb E_t F
       \big(e(k2^{-j}M)-\mathbf1_{E^c}\big)\right|=o(1).}       \tag{1}
$$
Here $F$ can be any function of the record, optionally
multiplied by $e(l_0 U_0+l_1 U_1)$ for any fixed integers
$l_0,l_1$. The estimate is uniform in all choices within
the stipulated bounds.

In particular at each row choose a sublist with weights
zero or one. For a sufficiently small absolute $c_*>0$ common
to the inequalities below,
$$
   [g_i]_\omega\ge c_*
       \mathbb E_r\sup_{|F|\le1}
       \left|\mathbb E_t\mathbf1_E F(\mathcal R)
                    e(A_i-\varepsilon 2^{-j}M)\right|-o(1),   \tag{2}
$$
Indeed replacing $A_i$ by $U_i$ costs at most
$2\pi\mathbb E_{r,t}\|Y_i\|$.
Apply (1), then Two Edges since $I_0$ is inside the
central plateau. A positive lower bound on the correlation
in (2) along unbounded scales would suffice. No such
lower bound has been proved.

## 2. The arithmetic record as residue classes

We will expand the second part of the record at fixed row.
The first part will be handled by factorization below.
The factors $e(l_0 U_0+l_1 U_1)$ may be replaced uniformly
to $o(1)$ by functions of additional low-prime data and
intervals of $t$. Indeed retain $\lceil10B\rceil$ omitted
slots at every column using
$$
 V(z)=z\prod_{p\mid z,\ p\le P}(1-1/p)
               -\mathbf1_{(z,\Pi)=1}-z\prod_{p\mid z}(1-1/p)
$$
from [Disjoint (2)](paired-disjoint.md). Retain primes
through $m^6$ and freeze linear multipliers on intervals
of length $X/m^6$. As $X2^{-L}=m^{1+o(1)}$ and each
argument in the retained lists has $O(m)$ prime factors,
the error is
$O_{l_0,l_1}(X2^{-L}(m^{-5}+2^{-10B}))=o(1)$.
Enlarge $A$ to cover these additional tests.

Let $J=o(m/B)$ be the resulting number of arguments. Merge coincident
classes at each prime. For a hit record $T$ (at most one
class per prime) and any bounded function $f$ on such records,
$|f|\le1$, use
$$
          \sum_{\substack{S\subseteq T\\|S|\le h}}
              \sum_{D\subseteq S}(-1)^{|S|-|D|} f(D).          \tag{3}
$$
Extend the function arbitrarily within the same bound on
unrealized records. For $|T|\le h$ this is exact. Otherwise
its error is at most $2\cdot3^h\binom{|T|}h$ by extending
subsets to $h$ elements. The independent mean number of
hit primes is bounded by
$$
              \lambda=\sum_{p\le m^A}\min(1,J/p)=o(m/B).
$$
Indeed this is $O_A(J)$ for $J\ge\sqrt m$ by Mertens and
$O_A(\sqrt m\ln B)$ otherwise. Choose
$h=\lceil100\lambda+B^2\rceil$. Then every intersection
modulus through $h$ primes is $X^{o(1)}$ and CRT gives
$\mathbb E_t\binom{|T|}h\le2\lambda^h/h!$. Thus the mean
of the pointwise error bound is $o(1)$. It is independent
of any auxiliary data entering $f$, so can be used even
if the function of the hit record changes with those data.

There are $X^{o(1)}$ terms in (3), even enumerating
the separate residue of $t$ and freezing intervals.
For each term, the dependence on the actual hit events
is a single class of $t$ of modulus $X^{o(1)}$.
The coefficients and selected mask may now use the first
part of the record with fixed low-hit data supplied.
We apply (3) to the entire bounded integrand, including
the unit of the selected mask. The low hit labels are
fixed independently of all auxiliary disclosures below.

## 3. Signed combinations of divisor groups

Fix an integer $D$ large enough in terms of $\delta$ and
write $Z=X^{1/D}$. Work for now where
$$
    n=w p_1\cdots p_d,\qquad Z<p_1<\cdots<p_d\ \text{prime},
    \qquad w\le X^{\delta/3}
$$
with $w$ the full part supported on primes through $Z$.
Thus no prime above $Z$ repeats and $d\le2D$. Give $w,d$
as well. For $S\subseteq\{1,\ldots,d\}$ put
$$
           P_S=\prod_{\nu\in S}p_\nu,\qquad
           C_S=\sum_{v\mid w} b_{vP_S}\varphi(v).
$$
Take zero weights at missing terms. Allow **signed** weights
with $|b_e|\le X^{o(1)}$, still depending only on the enlarged
record. Then
$$
                       M=\sum_S C_S\prod_{\nu\in S}(p_\nu-1).
$$
For each fixed $\sigma>0$, on the event
$$
           \exists S:\ C_S\ne0,\quad P_S\ge2^j X^\sigma        \tag{4}
$$
the harmonic of $M$ vanishes to $o(1)$ against every allowed
weight. That is, the analogue of (1) with just the unit
inside parentheses holds when we insert the indicator of
(4) and the factorization restrictions above. We include
the threshold $2^j X^\sigma$ in the record for this claim.
Any further threshold comparisons of the allowed quantity
are harmless.

To prove this, use (3). At fixed $w,d$ all prime exponents
are known. For each pair $S,S'$ the divisor comparisons
involve the ratio $P_S/P_{S'}$ against at most $\tau(w)^2$
small-divisor ratios. The prescribed thresholds involve
each $P_S$ against at most $X^{o(1)}\tau(w)$ values.
Sort the comparison points, keeping equality cases. Only
$X^{o(1)}$ resulting records can occur by the divisor
bound and the bound on $d$. On each record the remaining
size constraints on any **one** prime when the others
are fixed are intervals, as are the restrictions on the
product from the range of $t$.

Choose a maximal $S$ under inclusion as in (4).
All strict supersets have zero coefficient. After fixing
the other prime variables the polynomial in the selected
ones has leading product coefficient $C_S$. Partition
the prime ranges into dyadic intervals of lengths $H_\nu$.
For $H_*=\prod_{\nu\in S}H_\nu$ and $\alpha=k2^{-j}C_S$
we have on contributing boxes
$$
         H_\nu\gg X^{1/D},\qquad
         |\alpha|\le X^{-2\delta/3+o(1)},\qquad
         |\alpha|H_*\gg_{D}X^\sigma.                            \tag{5}
$$
Indeed $1\le |C_S|\le X^{o(1)}w$ by the sum of totients.
A class condition on $t$ of modulus $R=X^{o(1)}$ can
be imposed by prescribing all prime residues separately
at cost $X^{o(1)}$ since $d$ is bounded.

## 4. Cancellation in a prime box

Number the selected variables $1,\ldots,s$. If $s=1$,
we have a linear phase on a prime interval.
Expand the residue modulo $R$ into additive characters.
The translated frequency $\alpha+h/R$ has reduced
denominator $Q$ between $2^j/(R|kC_S|)$ and $R2^j$.
Indeed $2^j$ divides $Q R k C_S$. Hence
$$
                       X^{\delta/2}\le Q\le H_1 X^{-\sigma/2}.
$$
For logarithmically weighted primes through any point
of size $\asymp H_1$, [Vaughan's bound as in Bootstrap](bootstrap.md)
gives
$$
                O((H_1/\sqrt Q+H_1^{4/5}+\sqrt{H_1 Q})
                                            (\ln H_1)^4).
$$
Subtraction and partial summation give a power saving
on every subinterval.

Suppose $s\ge2$. Put primality and single residue conditions
in individual weights of modulus at most one and average
over the full integer intervals in the box. Square by
Cauchy on the complement of variable one, expanding its
two copies. Repeat on the complement of variable two
through variable $s-1$. This bounds the $2^{s-1}$ power
of the normalized sum by
$$
      \ll_D\mathbb E_{x_\nu,x_\nu'\ (\nu<s)}
            \min\left(1,
              \frac1{H_s\|\alpha\prod_{\nu<s}(x_\nu-x_\nu')\|}
                                          \right).             \tag{6}
$$
Here the $x_\nu,x_\nu'$ are independent uniform integers
in their dyadic intervals, and a zero denominator gives
one in the minimum. At each step earlier individual
weights can be dropped by modulus outside the next inner
sum. The resulting phase is linear in the last variable
with the displayed slope. At all corners the constraints
on this variable intersect in an interval, so we use
the geometric sum there, with no primality weight left.
Lower degree terms make no contribution to the slope.

Write $H'=H_*/H_s$. Zero differences cost
$O_D(X^{-1/D})$. Every nonzero difference product $v$
has probability at most $X^{o(1)}/H'$ by the divisor
bound with a fixed number of factors. Thus the remaining
bound in (6) is at most
$$\begin{aligned}
     &\ll_D\frac{X^{o(1)}}{H'}\sum_{1\le |v|\ll_D H'}
                    \min(1,(H_s\|\alpha v\|)^{-1})\\
     &\ll_D X^{o(1)}
           \left(|\alpha|+\frac1{H'}+\frac1{H_s}
                                   +\frac1{|\alpha|H_*}\right).
 \end{aligned}$$
For the second inequality group positive $v$ by the
unit interval containing $|\alpha|v$. Each group has
spacing $|\alpha|$ and costs
$O(1+\ln X/(H_s|\alpha|))$. The negative $v$ cost the same.
This gives a power saving by (5).

Thus for each $s\ge1$ we can sum trivially in the other
variables, saving a fixed power of $X$ over the volume
of the whole box. That volume is $O_D(X/w)$ since
$n\asymp X$. Summing over $w$ costs at most a logarithm.
All other enumeration costs, including the low record
and size comparisons, are $X^{o(1)}$. This proves the
assertion at (4).

## 5. Avoiding the dyadic threshold

We need
$$
   \lim_{\sigma\downarrow0}\limsup_{X\to\infty}
     \ \sup_{\delta m\le j\le(1-\delta)m}
       \frac1X\#\{n\le4X:\exists d\mid n,\
                    2^j X^{-\sigma}\le d\le2^j X^\sigma\}=0.    \tag{7}
$$
For an elementary proof take uniform $n\le4X$. Fix small
$\eta>0$, put $y=X^\eta$, $L_0=\ln(1/\eta)$,
$K=\lceil1.1L_0\rceil$ and $\tau=\eta^{.9}$.
Write $\omega_y(n)$ for the number of distinct prime
factors above $y$. Except on probability tending to
zero as $\eta\downarrow0$ after the scale limit, we have
$$
          \omega_y(n)\le K,\quad
          \prod_{p\le y}p^{v_p(n)}\le X^\tau,\quad
                           p^2\nmid n\quad(p>y).              \tag{8}
$$
For the first, primes above $\sqrt X$ cost a bounded
number. Those between $y$ and $\sqrt X$ have mean
$L_0+O(1)$ and variance $O(L_0+1)$ by Mertens and
counting divisibilities in pairs. Apply Chebyshev.
For the second, sum log prime factors through $y$ with
multiplicity for a mean $O(\eta\ln X)$ and use Markov.
The last assertion follows by summing reciprocal squares.

Let $0<\sigma\le\tau\ll\delta$. A divisor in the interval
of (7) then has its product of primes above $y$ in
$[2^j X^{-2\tau},2^j X^\tau]$. This product has at most
$K$ primes, so can be written $pD'$ with $p\ge X^{\delta/(2K)}$
prime and $D'$ squarefree supported on primes above $y$.
Writing $n=pD' r$, all these factors above $y$ are simple,
hence
$$
   \mathbf1_{\omega_y(n)\le K}
        \le 2^K 2^{-\omega_y(n)}
        = 2^{K-1}2^{-\omega_y(D')}2^{-\omega_y(r)} .
$$
After inserting the last majorant keep $D'$ squarefree,
but drop the additional conditions on $r$ and the coprimality
between $p,D',r$.

For $X^{\delta/2}\le V\le4X$ we have uniformly
$$
                 \sum_{r\le V}2^{-\omega_y(r)}
                        \ll_\delta V(\eta K)^{1/2}.             \tag{9}
$$
Indeed use only primes $y<p\le X^{\delta/(1000K)}$ in
the product $\prod_{p\mid r}(1-\tfrac12)$ over primes
above $y$. By weighted Bonferroni through even degree
$40K$ the average is at most
$$
   \prod_p(1-1/(2p))+
   O\left(\frac{(L_0+O(1))^{40K}}{(40K)!}
                +X^{.04\delta}/V\right)
$$
over this band. Weighted Bonferroni follows also by
independently selecting half of the forbidden primes
in expectation. The product is $O_\delta(\sqrt{\eta K})$
by Mertens. The factorial and rounding errors are smaller.
This proves (9) at sufficiently small fixed $\eta$ and
large $X$.

Here $V=4X/(pD')\ge X^{\delta/2}$. At fixed $D'$ the
prime $p$ is restricted to a multiplicative interval of
ratio $X^{3\tau}$ and lower endpoint at least
$X^{\delta/(2K)}$. Its reciprocal mass is
$O_\delta(K\tau)+o(1)$ by Mertens. Also
$$
            \sum_{D'\le4X}\frac{2^{-\omega_y(D')}}{D'}
                 \le\prod_{y<p\le4X}(1+1/(2p))
                                  \ll \eta^{-1/2}.
$$
Summing the majorant using (9) gives an upper bound on
the nonexceptional probability of
$$
          O_\delta(2^K K^{3/2}\tau)+o(1)=o_{\eta\to0}(1)+o(1),
$$
since $1.1\ln2<.9$. This proves (7).

## 6. Completing the comparison for arbitrary masks

Fix $0<\sigma<\delta/3$ and use §3 with $D$ sufficiently
large. Except on probability
$O(1/(D\sigma))+o(1)$ we have $w\le X^{\sigma/2}$
and no prime above $Z$ repeated. Indeed the log mean
of $w$ is $O((\ln X)/D)$ by counting prime powers
dividing the input, which ranges over a translated
interval of length $\asymp X$. Squares above $Z$
cost $o(1)$ directly. Also discard the inputs with
a divisor in (7).

On the remaining inputs, every selected divisor
$e\ge2^j$ satisfies $e>2^jX^\sigma$, so its prime
product $P_S=e/v$ is at least $2^jX^{\sigma/2}$.
By positivity $C_S\ne0$. Thus the part of (1) on $E$
is controlled by (4) with $\sigma/2$ in place of
$\sigma$. The exceptional restrictions are themselves
allowed threshold and factorization tests, or can be
added back at their probability cost. On $E^c$ the
whole turn $2^{-j}M$ has size $X^{-\sigma+o(1)}$
by the divisor and coefficient bounds. First let
$X\to\infty$, then $D\to\infty$ for fixed $\sigma$,
and finally $\sigma\downarrow0$, using (7). This
proves (1).

## 7. The complete signed rule at one address

The next results apply for any sufficiently
slowly growing integer $D\to\infty$, depending only on
the bounds in §1. In the notation of §3 give $w,d$
and the set of **high groups**
$$
                \mathcal H=\{S:P_S\ge2^j\}.
$$
Ignore the $o(1)$ probability that a prime above $Z$
repeats. Let $a$ be the full $P$-smooth part of $n$.
All groups now have integer coefficients
$$
                        L_S=C_S/\varphi(a),
$$
since every admissible $vP_S$ has $a\mid v$ and
$(a,v/a)=1$.

For signed coefficients in §3, (1) holds with
$\mathbf1_{E^c}$ replaced by
$$
                 \mathbf1_{\forall S\in\mathcal H,\ L_S=0}.
$$
Indeed in §6 it suffices that (4) hold, whether or not
by positivity. Outside the same exceptions every
$P_S\ge2^j$ is larger than $2^jX^\sigma$, as it is
itself a divisor. When all its high coefficients vanish,
the low terms have total turn $O_D(X^{-\sigma/2+o(1)})$.
This proves the assertion by the same limits and a
sufficiently slow diagonal in $D$. The fixed omitted
powers can be included simultaneously by diagonalizing
over those integers. In particular every fixed joint
harmonic of several sublists agrees to $o(1)$ with
the model assigning independent uniform circle variables
$\Theta_S$ to the high groups conditional on the record,
and using $\sum_{S\in\mathcal H}L_S\Theta_S$
for each sublist, reusing the same variables.

With probability $1-o(1)$ one has $w>a$.
Indeed for fixed large $D$ the count of prime divisors
in $(P,Z]$ has mean tending to infinity and variance
at most that mean plus $o(1)$ by counting pairs.
Consequently all
$$
                     \theta_S=2^{-j}\varphi(aP_S),
                              \qquad S\in\mathcal H,
$$
are literal summands of the weighted proper list with
the column sign suppressed.

Finally $|\mathcal H|\to\infty$ in probability.
The number of prime divisors in $(Z,X^{\delta/4}]$
has mean $\ln D+O_\delta(1)$ and variance bounded by
the mean plus $o(1)$ by counting pairs. With probability
tending to one we also have $w\le X^{\delta/3}$.
Remove any one such prime from $n/w$ and the result
still exceeds $2^j$, giving distinct high groups.

## 8. Prescribed binary blocks of sublinear length

Fix any prescribed integer $K=X^{o(1)}$, for example
$K=2^{b_m}$ with $b_m=o(m)$. The next result holds
jointly at any fixed number of
depths $j_1,\ldots,j_u$ in $[\delta m,(1-\delta)m]$
separated by at least $\delta m$. Use the **same** physical
input $n$ throughout, at shifts of the start corresponding
to these depths, and add the threshold $2^{j_l}$ to the
record for each one. Take $D\to\infty$ sufficiently slowly
depending also on $K$ and $u$. The symbol vector is now
$$
       \left(\left\lfloor K\{2^{-j_l}\varphi(aP_S)\}\right\rfloor
                        :1\le l\le u,\ P_S\ge 2^{j_l}\right).    \tag{10}
$$
For binary $K$ this reads the bits with indices
$j_l-b_m,\ldots,j_l-1$, numbered from zero at the least
significant digit. In total variation jointly with the
discrete record, the law of (10) is within $o(1)$ of
the law with the same record and independent uniform
symbols. The discrete record excludes exact omitted units.
Even after multiplication by fixed powers of the true
omitted units at these starts,
every bounded comparison of record and symbols has the
same mean to $o(1)$ after this replacement, retaining
the actual omitted units. As elsewhere, shifts of the
central start by $O(m)$ fit in the scan.

Fix $D$ first and restrict to $w>a$, $w\le X^{\delta/3}$,
no repeated prime above $Z$, and
$P_S>2^{j_l}X^{1/D}$ whenever $P_S\ge2^{j_l}$.
Include these extra thresholds in the record. The probability
of exclusion tends to zero after $D\to\infty$ by §§6–7.
Hold fixed $d$ and the high sets, so the number of coordinates $v$
in (10) is bounded. We may take $v>0$.

### Uniform power savings after class expansion

In a nonconstant joint Fourier term of frequencies
$|k_{S,l}|\le X^{o(1)}$, choose a maximal $S$ with
some nonzero $k_{S,l}$. The top coefficient after fixing
the other prime variables is
$$
                   \alpha=\varphi(a)\sum_l k_{S,l}2^{-j_l}.
$$
The smallest depth with nonzero coefficient dominates the
other terms by the separation. Calling it $j_-$ and
the largest such depth $j_+$, we have
$$
       2^{-j_-}/2\le|\alpha|\le X^{-2\delta/3+o(1)},\qquad
       P_S\ge 2^{j_+}X^{1/D}.
$$
Thus (5) and (6) still give a power saving when $|S|\ge2$.
For $|S|=1$ the translated frequency $\alpha+h/R$ has
denominator at most $R2^{j_+}$ and at least
$1/(R|\alpha|)$ since $R Q\alpha$ is a nonzero integer
for its denominator $Q$. Hence the same Vaughan estimate
applies. These bounds are uniform over the indicated
frequencies, with a power saving for each term **after**
the hit expansion of §2.

### Smoothing before revealing the hits

Take any test of modulus at most one of the discrete record
and the symbols. For each supplied record view the test
as a step function $G$ on the $v$-dimensional torus,
constant on the $K$-mesh cells. Its integral is its
independent-symbol expectation. Convolve with the product
of the order-$M$ Fejér kernels, where
$$
            R_0=mK,\qquad M=\lceil R_0^3\rceil .
$$
The convolution stays bounded by one. Outside distance
$1/(mK)$ of all cell boundaries in every coordinate,
the approximation error is $o(1)$ uniformly since the normalized
one-dimensional kernel has tail $O(1/(M x))$ beyond
distance $x$ by the geometric sum formula.

The exceptional boundary strips have probability $o(1)$
under the real primitive angles as well. Indeed this event
at fixed high sets requires no low-hit data. Majorize each
strip by twice the convolution of the twice-enlarged strip
with the same kernel. Its constant coefficient is $O(1/m)$,
and its $O(M)=X^{o(1)}$ remaining coefficients are bounded.
Apply the preceding power estimate directly with no hit
expansion needed.

Now subtract the integral from the smoothed test and
multiply by any allowed omitted units, first replacing
the latter as in §2. The result stays bounded by two
and has zero constant Fourier coefficient as a function
of the angle variables for every supplied record.
Apply (3) to this **single** bounded function, incurring
only the one mean error bound of §2. Only afterwards
expand the finite Fourier sums. Each has at most
$(2M+1)^v=X^{o(1)}$ terms, all nonconstant with bounded
coefficients. For each hit expansion term and fixed
divisor order record the power estimate now applies,
with total cost still $X^{o(1)}$ times a power saving.
This gives the asserted uniform comparison at fixed
$D$ on this event. Reinsert its complement once
and take the slow diagonal as in §7. Smoothing before
the hit expansion is essential here since its aggregate
error bound alone need not permit a sum over $K^v$
separate cells.

## 9. The whole proper input and the totient simultaneously

One can append to (10), at **every** indicated depth, both
the symbol of $2^{-j_l}V(n)$ and that of
$2^{-j_l}\varphi(n)$ in the same quantization. The enlarged
vector still has the conditionally independent uniform law
of §8 to $o(1)$ in total variation, even retaining every
primitive coordinate, including the largest group.
This also allows the same fixed omitted harmonics.
The argument uses arithmetic of the part $w$ already
given in the record.

Write $w=a u_0$, so that every prime of $u_0$ exceeds $P$.
At fixed large $D$ require at least two distinct primes of
$u_0$ in
$$
                         (X^{1/D^2},X^{1/D}],
$$
both occurring simply. The exceptional probability tends
to zero as $D\to\infty$ after $X\to\infty$, by counting
pairs since the expected count is $\ln D+O(1)$ and the
variance is at most its mean plus $o(1)$.
We can also require that for every nonzero integer triple
with $|b_i|\le M=(mK)^3$,
$$
       b_0+b_1\varphi(u_0)+b_2(u_0-\varphi(u_0))\ne0.           \tag{11}
$$
Indeed choose one of these two primes $p$ and write
$u_0=pv$. For fixed $n/p$, the integer $v$ is determined
independently of $p$ since $p$ is in that band and simple.
A violation is a linear equation in $p$ with constant term
$b_0-(b_1-b_2)\varphi(v)$ and slope
$(b_1-b_2)\varphi(v)+b_2v$. They cannot both vanish since
$\varphi(v)>M$ for large $X$ by the second prime in the band.
Thus at most one $p$ works. Counting $n/p\le4X^{1-1/D^2}$
and $X^{o(1)}$ triples gives $o(X)$ exceptions. All these
restrictions are known from $w$.

Now the full group $S=\{1,\ldots,d\}$ is high at every
designated depth, since $P_S=n/w\gg X^{1-\delta/3}$.
The coefficients of its top product in
$\varphi(aP_S),\varphi(n),V(n)$ are respectively
$$
       \varphi(a),\qquad \varphi(a)\varphi(u_0),\qquad
                  \varphi(a)(u_0-\varphi(u_0)).
$$
This follows directly from the divisor identity in §2.
In any joint Fourier term from the smoothing argument,
if the three frequencies at the full group are not all
zero at some depth, then (11) gives a nonzero integer
coefficient at that depth before dyadic normalization.
Its magnitude is at most $O(M w)\le X^{\delta/3+o(1)}$.
Thus the earliest depth with a nonzero such coefficient
dominates all later ones, and the top coefficient satisfies
the same bounds as in §8. If the three frequencies vanish
at every depth, use §8 unchanged. This proves the enlarged
comparison, applying its strip estimate also to the new
coordinates and taking the same slow diagonal.

In particular even the quantized **whole** input and
the genuine omitted units obey the joint tests here.
The remaining issue for (2) is the interaction with the
other physical inputs of the unmodified arithmetic.

## 10. An intact entropy test with the other words disclosed

Choose one central depth and any prescribed
$b=b_m\to\infty$ with $b=o(m/B)$. Set $K=2^b$ in §§8–9.
Keep the same physical input through the consecutive
starts $t+s$, $0\le s<b$, where it occurs at depth
$j-s$. Define the remaining actual terms after deleting
the entire input by
$$
       R_s=A_i(t+s,r)-\varepsilon 2^{s-j}V(n).
$$
For this test supply the row, the discrete record of §9,
the $K$-symbol of $\varphi(n)$ at depth $j$ and the
$K$-symbols of **every high primitive term** at that
depth, but withhold the $K$-symbol of $V(n)$. Call this
disclosure $\mathcal D$. Include in the record the data
of §2 giving approximations $\widetilde U_s$ to the true
$U_i(t+s,r)$ at uniform error $o(1)$ simultaneously.
This requires just $O(b+B)$ label offsets since the shifted
lists overlap. The size intervals used for freezing are
given by $O(m^6)$ threshold comparisons of $n$ itself.

Form the bit word from the remaining arithmetic
$$
         C_s=\lfloor 2\{-\varepsilon(R_s-\widetilde U_s)\}\rfloor,
                        \qquad 0\le s<b .
$$
For every fixed $0<\xi\le1$, entropy in bits over
$t\in I_0$ and the full uniform row law, we obtain
$$
 \boxed{\displaystyle
   \mathsf H(C\mid\mathcal D)\le(1-\xi)b
      \quad\Longrightarrow\quad
      [g_i]_\omega\ge c_* (h_2^{-1}(\xi))^2-o(1),}                 \tag{12}
$$
where $h_2^{-1}$ uses the increasing branch of the binary
entropy. Thus a fixed proportional entropy loss along
unbounded scales suffices. Equivalently small intact gain
forces a nearly full new bit per start from the remaining
arithmetic, even with the other symbol words disclosed.

Indeed define $B_s=\lfloor2\{2^{s-j}V(n)\}\rfloor$.
The word $B_*=(B_s)_{s<b}$ is exactly the withheld symbol.
By §9 it is within $o(1)$ total variation of a uniform
$b$-bit word independent of the actual disclosure.
To see this use the joint comparison there also for the
disclosure marginal, at most doubling the error.
Hence $\mathsf H(B_*\mid\mathcal D)=b-o(b)$ by conditional
coupling. If $\Delta=b^{-1}\sum_s\Pr(B_s\ne C_s)$, the
entropy of the bitwise difference is at most $b h_2(\Delta)$
by subadditivity and concavity. Under the hypothesis in
(12) this forces $\Delta\ge h_2^{-1}(\xi)-o(1)$.

Write $d_s$ for the circular distance of $2^{s-j}V(n)$
from $\{0,1/2\}$. For $0\le x\le1/4$ the average over
$s$ of $\Pr(d_s\le x)$ is at most $4x+o(1)$ uniformly.
Indeed the uniform $b$-bit comparison gives that bound
with additional error $O(2^{s-b})$ before averaging.
When the bits disagree,
$\|Y_i(t+s,r)\|\ge d_s-o(1)$ by the definition of $R_s$.
Integrating the lower bound $(\Delta-4x-o(1))_+$ for
the average probability of disagreement with $d_s>x$
gives
$$
     \frac1b\sum_{s<b}\mathbb E_{t,r}\|Y_i(t+s,r)\|
                       \ge \Delta^2/8-o(1).
$$
All these shifted starts remain inside the central plateau.
Apply Two Edges as in (2) to prove (12). We have not
established a deficit in this conditional entropy.

### More starts with a shorter list of tested primes

One may take $b=o(m/\sqrt B)$ in (12) by using the
following data for the additional omission approximations.
Retain only the first $\lceil4\sqrt B\rceil$ remote omitted
slots and test primes only through $Z_0=X2^{-L}e^{2\sqrt B}$.
Keep the same coarse size intervals and suppress the
reference tail, uniformly $O(1/B)$ by Disjoint (5).
The additional report now tests $O(b+\sqrt B)$ distinct
arguments at the primes through $Z_0$. Nevertheless its
independent mean number of hit primes is at most
$$
          \pi(P)+O((b+\sqrt B)/\sqrt B)
$$
by Mertens above $P$. To obtain a little-oh bound also
below $P$, use there the sharper estimate
$$
    \sum_{p\le P}\min(1,C(b+\sqrt B)/p)
                                      =o(m/B).
$$
Indeed for any fixed $0<\eta<1$ primes below $\eta m$
cost $O(\eta m/B)$ and the remaining primes cost
$O_\eta((b+\sqrt B)/B)$ by Mertens. Thus the entire
mean remains $o(m/B)$ and §2 still applies, giving the
same symbol comparison jointly with these additional
data.

Now $\mathbb E_{t,r}\|U_i(t+s,r)-\widetilde U_s\|=o(1)$
uniformly for $s<b$. For a remote label, the divisibility
probability over $t$ at each prime $p$ is at most
$1/p+O(1/X)$. By Disjoint (4) the mean error from
the truncations, cutting first at $3m$ as in that proof,
is bounded by a constant times
$$
         X2^{-L}\left(\frac1{Z_0}
             +\frac{2^{-4\sqrt B}}P+\frac B X\right)
                       +O(X^{-1})=o(1).
$$
This averaged error is enough in the disagreement
inequality, subtracting its mean after integrating.
Thus (12) holds with this larger range.

## 11. A two-reference test without omission data

Using only full reference lists one can take **any**
$b\to\infty$ with $b=o(m)$ in the entropy test. In this
version all measured words depend on a single ordinary
start $t$ and there is no row disclosure or approximation
of the true omissions.

Fix $1\le q\le N/2$ and write
$$
                     Z(t)=D_m(t+qH)-D_m(t).
$$
For either original reference $i$, compare
$A_i(t-ih,r)$ with $A_i(t-ih+qH,r-q)$
for $N+q\le r<2N$. Their remote lists coincide exactly,
so the difference is $Z(t)$. The true omissions likewise
differ only by reference tails, uniformly $O(1/B)$ by
Disjoint (5). Thus
$$
       \|Z(t)\|\le
             2H_i(t-ih)+2H_i(t-ih+qH)+O(1/B),                \tag{13}
$$
where $H_i(x)=\mathbb E_r\|Y_i(x,r)\|$ on the full rows.
Indeed average the pointwise triangle inequality on the
common range, of mass at least $1/2$ for both endpoints.
All needed shifts by $qH+O(m)$ or $-ih+O(m)$ stay on
the central plateau for $t\in I_0$.

Now choose one input $n$ in $Z(t)$ at a central depth
$j$ with its sign $\varepsilon$. The proofs of §§1–9
apply since the input still
ranges on a translated interval in $[X,4X]$. For example
for any mask as in (1),
$$
       [g_i]_\omega\ge c_*
            \sup_{|F|\le1}\left|\mathbb E_t\mathbf1_E
                  F(\mathcal R)e(Z(t)-\varepsilon2^{-j}M)
                             \right|-o(1),\qquad i=0,1.       \tag{14}
$$
Indeed replace $Z(t)$ by zero using (13) and Two Edges,
then apply (1). The same statistic works at both original
references.

In particular let $\mathcal D'$ give the discrete record
and the same other symbols as in §10, with all $K=2^b$
symbols at depth $j$. There is no extra record for omissions.
Write
$$
        R'_s=Z(t+s)-\varepsilon 2^{s-j}V(n),\qquad
        C'_s=\lfloor 2\{-\varepsilon R'_s\}\rfloor,
                     \qquad 0\le s<b .
$$
All of these bits use just the other actual inputs of
the two reference lists. By the same proof as (12),
$$
 \boxed{\displaystyle
    \mathsf H(C'\mid\mathcal D')\le(1-\xi)b
       \quad\Longrightarrow\quad
          [g_i]_\omega\ge c_*(h_2^{-1}(\xi))^2-o(1),\qquad i=0,1.} \tag{15}
$$
The sole change is that a bit disagreement now gives
$\|Z(t+s)\|\ge d_s$ exactly, and (13) controls this
average at either reference. The bounds are uniform
in the fixed choice of $q$, which may vary with the
scale. What remains is to find the indicated deficit
or a nonzero correlation with the other actual inputs.
