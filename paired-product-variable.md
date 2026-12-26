# Larger prime products from varying the auxiliary step

The [full-length discrepancy](paired-product-full.md) uses products
of size $X^\sigma$ up to a factor $X^{o(1)}$, with $\sigma$ below
$(1-.1/\ln2)/2$. Enlarging the interval for the auxiliary prime
permits any fixed $\sigma<.8$. The main change is to
take Fourier coefficients in the starting point. The auxiliary prime
then enters the frequency through a modular inverse. For almost all
auxiliary primes this separates all the selected frequencies and
controls the other terms of the divisor expansion.

## 1. Result

Keep the original strict odd pair, [controlled gap](paired-gap-primes.md)
and [disjoint lists](paired-disjoint.md#1-the-statistic). Write
$$
 b=\ln2,\qquad B=\ln m,\qquad R=m/\sqrt B,\qquad
 Q=\exp(CR),\qquad C\ge1\text{ fixed}.
$$
The change is to take $p_*$ prime in $[Q,2Q]$, still avoiding the
divisors of $G+j$ for $|j|\le3m$. The prime number theorem leaves
$(1+o(1))Q/\ln Q$ choices since the product of these nonzero integers
has logarithm $O(m^2)$. We still have
$$
 h_0=3H=2\Pi p_*,\quad \Pi=\prod_{p\le P}p,\quad P=m/10,\qquad
 N=\lfloor X^{.8}\rfloor,\quad Nh_0=X^{.8+.1/b+o(1)}=o(X).
$$
Thus the disjointness and scan conditions are preserved. Let $I$ be
the usual consecutive interval of $t=3n-3+j$. As in the
[product construction](paired-product-discrepancy.md#1-statements), put
$$
 Y=X2^{-L},\qquad U_t(r)=e(D_L(2r)-D_\infty(2r)),\qquad
 S_U(t)=\sum_{r=N}^{2N-1}(-1)^r U_t(r),\qquad e(x)=\exp(2\pi i x).
$$

**Theorem.** For any fixed $0<\sigma<.8$, for all but a proportion
$o(1)$ of the indicated auxiliary primes, unconditionally
$$
 \left(\frac1{|I|}\sum_{t\in I}|S_U(t)|^2\right)^{1/2}
        \ge \exp\left(\left(\frac{\sigma b}8-o(1)\right)R\right).
                                                               \tag{1}
$$
The same lower bound holds for $|S_U(t)|$ at $X^{1-o(1)}$ starts,
allowing a change in the $o(1)$. Thus every fixed constant below
$b/10$ works in the exponent. Replacing $D_\infty$ by $D_{L+3m}$
costs $O(NY2^{-3m})=o(1)$ in the sums. Under rationality, the same
conclusions hold for the actual length-$L$ phases $e(D_L(2r))$, by
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation).

We use the pointwise bound
$$
             |S_U(t)|\le\exp((b/5+o(1))R).                      \tag{2}
$$
Indeed [the smooth-class upper estimate](paired-product-upper.md)
works unchanged. The primes dividing $6H$ are fixed on the progression
in $r$, every remaining prime exceeds $P$, and the linear factors
and their total variations have the same bounds because $NH=o(X)$.
The estimate also applies in the interior of the scan translated by
$O(NH)$.

## 2. Frequencies in the starting point

Take $k=\lfloor\sigma b m/B\rfloor$ and form the pool of all primes in
$[Y/40,(1+\eta)Y/40]$, with the small fixed $\eta$ of the
[local factor construction](paired-product-discrepancy.md#4-simultaneously-large-local-factors).
For now use all products $d$ of $k$ distinct pool primes, before
excluding any coincidences of slots. Allow every positive odd
$a\le\exp(.05k)$ coprime to $d$. We have
$$
  d=X^{\sigma+o(1)},\qquad
  \#\{(d,a)\}\le\exp((c_D+o(1))R),\qquad c_D=\sigma b/4.
$$
Indeed $\ln(Y/m)=\sqrt B/4+O(1)$ and the pool has size
$\asymp Y/B$, so the logarithm of the binomial count is
$k\sqrt B/4+O(k)$. Put
$$
      \alpha=\frac{d+a}{2d},\qquad
      \gamma=\frac{a\,\overline{8p_*}}d\pmod1,
      \qquad 4p_*\gamma\equiv\alpha\pmod1,                      \tag{3}
$$
where the inverse is taken modulo $d$. The presence of $4p_*$
comes from $2h_0=4\Pi p_*$.

For almost all $p_*$ these $\gamma$ are mutually separated on the
circle by at least $1/(40Q)$. In fact for two distinct pairs let
$D'=d_1d_2$. If the difference of the two frequencies has a
representative $s/D'$ of absolute value less than $1/(40Q)$, then
$$
     8p_*s=\operatorname{center}_{D'}(a_1d_2-a_2d_1).
$$
Here $\operatorname{center}$ uses the representative nearest zero.
The congruence is immediate and $|8p_*s|<.4D'$. The right side is
nonzero by distinctness of the reduced fractions in $(0,1)$, and
has log size $O(m)$. The proportion of primes dividing any such
fixed integer is at most $\exp((-C+o(1))R)$. The union bound applies
since $2c_D<C$.

Fix $t_0\in\{0,\ldots,\Pi-1\}$ and write $t=t_0+\Pi w$. Then
$$
       U_t(r)=U(w+4p_*r),\qquad U(y)=U_{t_0+\Pi y}(0).
$$
Partition $J=[2.573,2.577]$ into intervals of lengths between
$m^{-4}/2$ and $m^{-4}$, using half-open intervals except for the
last endpoint. For each interval let $W$ denote the number of
consecutive integers $w$ for which $(t_0+\Pi w)/X$ lies there,
and $\mathcal W$ the corresponding set of integers. Write
$\mathcal W'$ for the real interval $[\min\mathcal W,\min\mathcal W+W)$.
Thus $W\asymp X/(\Pi m^4)=X^{1-.1/b+o(1)}$.

## 3. Twisted averaging on an interval of starts

Use slots $s=(u,v,h)$ with $u,v\in\{0,1\}$, $1\le h\le3m$, and
$$
 A_s(y)=t_0+\Pi y+u h_0+vG+L+h,\qquad
 c_s(y)=(-1)^{u+v}2^{-L-h} A_s(y) F_P(A_s(0)),
 \quad F_P(a)=\prod_{p\le P,\ p\mid a}(1-1/p).
$$
For every prime $P<p\le4X$, including $p_*$, let $y_p\bmod p$
be independent uniform residues and set $I_{p,s}(y_p)=\mathbf1_{p\mid A_s(y_p)}$.
The model at real $y$ is
$$
  \mathcal U(y)=e\left(-\sum_s c_s(y)
                      \left(1-\prod_{P<p\le4X}(1-I_{p,s}(y_p)/p)\right)\right).
$$
At integer $y$ with $y_p=y\bmod p$, this equals $U(y)$ up to
$O(Y2^{-3m})$ throughout our intervals. This uses the
[sieve identity](paired-disjoint.md#2-disjointness-and-exact-cancellation),
with the unit terms canceling between $u=0,1$.
All arguments lie between $X$ and $4X$ for $y$ in $\mathcal W'$
or its translates by at most $8p_*N+4p_*$.

Let $y_d\bmod d$ be the residue given by the Chinese remainder
theorem from the $y_p$ with $p\mid d$. Define
$$
             M_{d,a}(y)=d\,\mathbb E\big[\mathcal U(y)e(-\gamma y_d)\big].
$$
There is a fixed $c>0$ such that for all but a proportion $o(1)$ of
auxiliary primes, simultaneously for all the above $d,a,t_0,\mathcal W$
and all integer translates $0\le l\le8p_*N+4p_*$,
$$
  \frac dW\sum_{y\in\mathcal W+l} U(y)e(-\gamma y)
       =\frac1W\int_{\mathcal W'+l} M_{d,a}(y)\,dy+O(e^{-cR}).
                                                                  \tag{4}
$$

Here is the proof with the dependence of the errors on $p_*$ made
explicit. Apply the [stopped expansion](paired-smooth-means.md#3-a-finite-expansion-with-a-stopping-rule)
in the variable $y$, stopping at the first squarefree product
$D>W_*=2X/(\Pi m^4)$. Each selected prime $p$ specifies a residue
of $y$ modulo $p$. A completed term thus lies on a single class
modulo $D$. A stopped term occurs at most once and its model mass
times $W$ is at most $W/D<1$. The twist has modulus one.

There are nonnegative bounds $b_D$, independent of $p_*,t_0$ and
the interval, for the sum at each $D$ of the suprema and total
variations of the completed coefficients, or of the absolute
bounds of the stopped terms. They satisfy
$$
               \sum_D b_D\le\exp((c_W+o(1))R),
                   \qquad c_W=(b-.1)/4.                          \tag{5}
$$
Indeed the prime set is always $P<p\le4X$. Each derivative
assignment in the [coefficient estimate](paired-smooth-means.md#4-the-total-cost-of-the-expansion)
specifies a slot at each selected prime, hence at most one residue
per prime since $p\nmid\Pi$. Counting all assignments, even when
several slots give the same residue, bounds the whole sum with
coefficients independent of the actual residues. Use the same
slot majorants $8\pi Y2^{-h}$, which bound the coefficients in
radians and their variations over these intervals. In the
[optimized expansion](paired-product-upper.md#2-the-optimized-exponent)
take $M=W_*$ and $\epsilon=1/(4\sqrt B)+2\ln B/B$.
Even $\sum_{p>P}(-\ln(1-1/p))p^{-\epsilon}\ll P^{-\epsilon}/\epsilon$
gives $O(e^{-\sqrt B/4}B^{-3/2})$. The logarithm of the cost is
therefore at most $\epsilon\ln W_*+O(m/B^{3/2}+B)$, giving (5).

When $d\mid D$, the character is constant on the specified class,
so the actual sum differs from the model integral by at most a
constant times the coefficient bound by partial summation.
When $d\nmid D$, the model term vanishes by a nontrivial character
at a missing prime of $d$. The actual sum costs at most the
coefficient bound times
$$
                   O\left(\min(1+W/D,\|\gamma D\|^{-1})\right)
$$
by the geometric sum on the class. Here $\|\cdot\|$ is distance
to an integer. The ordinary case $\|\gamma D\|\ge1/(40Q)$,
all $d\mid D$ terms and all stopped terms together cost, after
normalization, $O((dQ/W)\sum b_D)$, saving a power of $X$ since
$\sigma<.8<1-.1/b$.

In the remaining case $d\nmid D$ and $\|\gamma D\|<1/(40Q)$,
let $s/d$ be the centered representative of $\gamma D$.
Then
$$
                       8p_*s=\operatorname{center}_d(aD)\ne0.
$$
In particular $aD\ge d/2$, since otherwise the right side would
be odd. The bound $1+W/D$ now costs $O(a)$ after normalization
by $d/W$. For each fixed $D,d,a$, the proportion of auxiliary
primes dividing the nonzero integer on the right is at most
$\exp((-C+o(1))R)$. Consequently the expected total normalized
cost of these exceptional terms, summed even over all $d,a$,
is at most
$$
                 \exp((c_W+c_D-C+o(1))R).
$$
We used $a\le\exp(.05k)=\exp(o(R))$ and (5). Since $c_W+c_D<C$,
Markov's inequality proves (4) for some $c>0$, including the
negligible truncation error. There is no union cost for the starts
or translates because the majorants and divisibility exceptions
are independent of both.

## 4. Many large model coefficients

Fix $p_*$ satisfying the separation and averaging conclusions.
Remove from the pool every prime dividing a difference of two
distinct shifts $u h_0+vG+h$ with $1\le h\le H_1$, where $H_1$ is
the fixed cutoff in the [product proof](paired-product-discrepancy.md#2-a-fourier-coefficient-close-to-the-alternating-frequency).
As there, the differences are nonzero and their product has log size
$O_{H_1}(m)$, so the remaining pool still has size $\asymp Y/B$.
Keep the products $d$ from this pool for which
$$
                \|aN/(2d)\|>\exp(-.2k)
                   \quad\text{for every allowed }a.              \tag{6}
$$
The [bad-completion count](paired-product-full.md#2-counting-usable-products)
discards a proportion $o(1)$ here too. Its proof uses $d=o(N)$,
$k\asymp m/B$ and the same pool size. In particular if $j=\lfloor .02k/B\rfloor$
primes are left to complete a partial product $d_0$, each completion
factor $u$ has size at most $\exp(.03k)$. A failure of (6) would put
$N/(2d_0)$ within $\exp(-.17k)$ of a rational with denominator at most
$\exp(.05k)$ and reduced numerator divisible by $u$. At most one such
rational exists, and its positive numerator of log size $O(m)$ has
only $O(m/B)$ distinct pool factors. This gives the same vanishing
fraction of bad completions. Denote the retained products by $\mathcal D$,
so $\ln|\mathcal D|=k\sqrt B/4+O(k)$.

For each $d\in\mathcal D$, on a fraction $\exp(-o(k))$ or more of
the pairs consisting of a class $t_0$ and a piece $\mathcal W$,
there is an allowed $a$ and a complex number $L_{d,a}$ with
$$
 |L_{d,a}|\ge \exp(.3k-o(k)),\qquad
 M_{d,a}(y)=L_{d,a}(1+o(1))                                   \tag{7}
$$
uniformly on $\mathcal W'$ and all its translates in (4).
The choice of $L_{d,a}$ is local to the class and piece.

To verify this, first freeze $c_s(y)$ at
$$
 c_s^*=(-1)^{u+v}Y2^{-h}(x_*+vG/X)F_P(A_s(0))
$$
with $x_*$ a real point in the piece in $J$. For $p\mid d$, change
the model residue $y_p$ to $4p_*r_p$. The divisibility tests are now
exactly those for the $r$ variable of the product construction at
start $t_0$, and (3) gives the same selected character $e(-\alpha r_d)$.
Thus the [local factor estimates](paired-product-discrepancy.md#4-simultaneously-large-local-factors)
apply with $F_P$ in place of the product over primes dividing $2h_0$.
Indeed the [small-prime prescriptions](paired-product-discrepancy.md#3-choice-of-the-small-prime-factors)
only require the factors through $P$. They give at least a fraction
$\exp(-O(B^{C_0}))=\exp(-o(k))$ of classes $t_0\bmod\Pi$ for a fixed
$C_0$. For each such class the translated roots of the selected
divisibility tests, after subtracting the first root, depend only
on the shift differences. The two distinguished roots in $r_p$
are separated by $-\overline 2$ as before. Hence the same proof gives
a fixed positive proportion of $x_*\in J$ for which some $a$ satisfies
$$
       \prod_{p\mid d}|S_p|\ge\exp(.3k),\qquad
       \min_{p\mid d}|S_p|\gg1/B
$$
for the frozen local factors. At least a fixed positive fraction
of the pieces contain such a point.

Write $\mathcal T$ for the [selected-prime sum](paired-product-discrepancy.md#5-interactions-among-the-selected-primes)
at these frozen coefficients. That argument gives
$|\mathcal T(\mathbf1)|\ge\exp(.3k-o(k))$ since $k B^2/Y=o(1)$.
The [averaging estimate](paired-product-discrepancy.md#6-averaging-over-all-other-primes)
uses only independence over unused primes, one residue per prime
and slot, and $kB=O(m)$. It therefore also works with $p_*$
among the unused primes. Explicitly put
$$
   \tau_s=\prod_{P<p\le4X,\ p\nmid d}(1-I_{p,s}(y_p)/p),
   \qquad \mathcal U_0=e\left(-\sum_s c_s^*(1-\tau_s)\right).
$$
Across the extended piece $c_s(y)/c_s^*=1+O(m^{-4})$ uniformly,
since $NH/X$ saves a power of $X$.
As in the [linear-factor argument](paired-product-discrepancy.md#8-larger-products-with-the-linear-factors-retained),
replacing $\tau_s$ in $\mathcal T$ by $\tau_s c_s(y)/c_s^*$ gives
a ratio to $\mathcal T(\mathbf1)$ differing from one in mean absolute
value by at most $\exp(O(kB m^{-4})+O(1/B))-1=o(1)$. The leading
unit factor changes from $\mathcal U_0$ by $O(Ym^{-4})=o(1)$.
This proves
$$
           M_{d,a}(y)=\mathcal T(\mathbf1)
                                  (\mathbb E\mathcal U_0+o(1)).
$$

For completeness, the real part of $\mathbb E\mathcal U_0$ exceeds
$.6$ eventually. The union bound for any hit with
$P<p\le Y2^{-h}$ at one of the four slots at depth $h$ costs at most
$$
       4\sum_{h\ge1}\sum_{P<p\le Y2^{-h}}\frac1p
                                 \le \frac1{8b}+o(1)
$$
by [the reciprocal prime estimate](paired-disjoint.md#3-why-the-other-lists-can-be-shorter).
The remaining primes contribute $O(1/\sqrt B)$ in mean absolute
phase by summing $O(Y2^{-h}/(z_h\ln z_h))$ over $h$, with
$z_h=\max(P,Y2^{-h})$. This uses $1-\prod(1-a_i)\le\sum a_i$,
$0\le a_i\le1$. Thus the real part is at least $1-1/(4b)-o(1)$.
Taking $L_{d,a}=\mathcal T(\mathbf1)\mathbb E\mathcal U_0$
proves (7).

## 5. The two ends of the alternating sum

Write $S(w)=S_U(t_0+\Pi w)$ and $q=4p_*$. Cancellation of common
terms gives the exact identity
$$
       S(w)+S(w+q)=(-1)^N\big(U(w+qN)-(-1)^N U(w+2qN)\big).
$$
For a function $F$ on the integers let
$\widehat F(\gamma)=W^{-1}\sum_{w\in\mathcal W}F(w)e(-\gamma w)$.
After averaging the identity against the character, the left side is
$$
       (1+e(\alpha))\widehat S(\gamma)
                                +O(q\exp(O(R))/W)
$$
by (2) and (3). For a pair satisfying (7) put
$M_*=W^{-1}\int_{\mathcal W'}M_{d,a}(y)\,dy$. Its modulus is
$\ge\exp(.3k-o(k))$. Translating this integral by $qN$ or $2qN$
changes the normalized value by $O((qN/W)|L_{d,a}|)$, by bounding
only the two ends using (7). Here $qN/W=X^{.8-1+.1/b+o(1)}$
saves a fixed power. In particular this comparison is much finer
than taking two separate $o(1)$ relative errors in (7).

Consequently (4) gives the right side after averaging as
$$
 \frac{(-1)^N e(\alpha N)}d
     \left[(1-e(aN/(2d)))M_*+
              O\left(\frac{qN}W|L_{d,a}|+e^{-cR}\right)\right].
$$
By (6) the main term in brackets has modulus at least
$\exp(.1k-o(k))$. Also $dq\exp(O(R))/W$ tends to zero by a power
of $X$. Since $|1+e(\alpha)|\le\pi a/d$ and $a\le\exp(.05k)$,
we conclude that
$$
                 |\widehat S(\gamma)|\ge\exp(.05k-o(k)).          \tag{8}
$$

## 6. Summing over the products

For each class and piece choose one frequency as in (8) for every
product satisfying (7) there. The exponentials at these frequencies,
with the uniform probability measure on $\mathcal W$, have a Gram
matrix with diagonal one and off-diagonal entries $O(Q/W)$, by the
separation in Section 2 and the geometric sum bound. The absolute
row sums are at most $1+o(1)$ since $|\mathcal D|Q/W=o(1)$.
Thus
$$
      \sum_\gamma |\widehat S(\gamma)|^2
                       \le(1+o(1))\frac1W\sum_{w\in\mathcal W}|S(w)|^2.
$$
For instance apply Cauchy–Schwarz to the linear combination with
coefficients $\widehat S(\gamma)$ and use the row sum bound on its
squared norm. Multiply by $W$ and sum over all classes and pieces.
For each $d$ the successful pairs in (7) contain in total at least
$X\exp(-o(k))$ starts, since the pieces have comparable sizes.
All starts used lie in $I$. By (8),
$$
         \frac1{|I|}\sum_{t\in I}|S_U(t)|^2
                           \ge\exp(k\sqrt B/4-O(k)).
$$
This proves (1). Discarding terms below half the mean square and
using (2) proves the lower bound at $X^{1-o(1)}$ starts.

## 7. The actual first harmonic or many low readings

For the same parameters as (1), define the observable
$S_A(t)=\sum_{r=N}^{2N-1}(-1)^r e(D_L(2r))$. Then either
$$
             |S_A(t)|\ge\exp((\sigma b/8-o(1))R)
$$
at $X^{1-o(1)}$ starts in $I$, or for each reference $i$ separately
there are at least $X^{1-\sigma-o(1)}$ starts in $I$ with $C_i\le.8$.

To see this, put $T=\lceil m\max_{d\in\mathcal D}d\rceil=X^{\sigma+o(1)}=o(N)$
and for $1\le l\le T$ use
$$
   B_l(t)=S_U(t)-(-1)^l S_U(t+2h_0 l).
$$
The Fourier coefficient of $B_l(t_0+\Pi w)$ on $\mathcal W$ equals
$$
           (1-e(la/(2d)))\widehat S(\gamma)
                       +O(qT\exp(O(R))/W)
$$
by shifting $w$ by $ql$ and using (2) and (3). The error saves
a power of $X$. The average of $|1-e(la/(2d))|^2$ over $l$ is
$2+o(1)$ uniformly by the geometric sum bound and $T\ge md$.
Consequently the mean square of this Fourier coefficient over $l$
is at least $\exp(.1k-o(k))$ whenever (8) applies.

Averaging the Gram matrix inequality of Section 6 over $l$ and
summing over classes and pieces gives a single $l\le T$ with
$$
        \sum_{t\in XJ\cap\mathbb Z}|B_l(t)|^2
                            \ge X\exp(k\sqrt B/4-O(k)).
$$
By (2) there are $X^{1-o(1)}$ such starts with
$|B_l(t)|\ge\exp(k\sqrt B/8-O(k))$.
The [comparison at the two ends](paired-product-full.md#6-transfer-by-comparing-the-two-ends)
now applies directly. Indeed cancellation leaves only the first $l$
indices at $N$ and $2N$, with opposite signs. Add the 65 grid indices
$N+\lfloor jN/64\rfloor$, $0\le j\le64$. For any fixed reference
$i$, if $C_i(t+(2r-i)h_0+s)>.8$ at these indices and both ends for
$0\le s<m$, then the full-series phases at the two ends agree to
$O(2^{-m})$ by the successive doubling comparison along the grid.
Its proof only uses the uniform length-$m$ truncation, the overlap
of remote averages for nearby indices and the consecutive offsets.
All translates lie in $I$ because $NH=o(X)$.
Hence
$$
             |S_A(t)|+|S_A(t+2h_0l)|\ge |B_l(t)|-O(l2^{-m}).
$$
If either reference passes all tests at half or more of the selected
starts, this gives the first alternative by translation. Otherwise
each reference has a failure on at least half of them. Each of the
$m(2l+65)\le X^{\sigma+o(1)}$ translations is injective, giving the
second alternative. The argument allows the behavior predicted by
rationality in Section 1.
