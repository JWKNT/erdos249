# Smooth alternating sums on arbitrarily short power scales

The [uniform smooth estimate](paired-uniform-smooth.md) works on
progressions of length $X^\theta$ with $\theta>2\rho$, where
$\rho=.1/\ln 2$ is the exponent of the step. Here we remove that lower
restriction on $\theta$. The key is that the factors of the step can
be grouped into small coprime pieces. Differencing on a separate
multiple of each piece removes the inverse phases from Poisson
summation while keeping the reciprocal phase large enough to cancel.

## 1. Statement

Use exactly the [disjoint progression](paired-disjoint.md) and its
strict odd pair, changing only the number of remote pairs to
$$
 N=\lfloor X^\theta\rfloor,\qquad 0<\theta<1-\rho,\qquad
 h=6H=X^{\rho+o(1)} .
$$
All parameters in this note other than $\theta$ and the weight may
vary with $X$. For $i=0,1$ put
$$
 \begin{aligned}
 E_r&=(D_m(2r)-D_\infty(2r))-(D_m(i)-D_\infty(i)),\\
 R_r&=\operatorname{center}_{2^m}\big(2^m(D_m(2r)-D_m(i))\big),\\
 A_W(Y)&=\sum_{N\le r<2N}(-1)^r W(r/N)Y_r
 \end{aligned}
$$
with $W$ a fixed $C^2$ function compactly supported in $(1,2)$.
The centered interval is $[-2^{m-1},2^{m-1})$.

**Theorem.** At every allowed start,
$$
              |A_W(E)|\le X^{-\sigma+o(1)}                         \tag{1}
$$
for some $\sigma=\sigma(\theta)>0$. For example choose any fixed
integer $K>2(1-\theta)/\theta$ and take
$$
 \gamma=\frac{\theta}{2}-\frac{1-\theta}{K},\qquad
 \delta=\frac16\min(\gamma,1-\rho-\theta),\qquad
 \sigma=\delta/2^{K+1}.
$$
These exponents prioritize short lengths. For longer progressions
[the second derivative bound](paired-uniform-smooth.md#5-shorter-progressions-and-a-larger-exponent)
can be stronger. The estimate concerns the full sum without dividing
by $N$. Rationality gives $R_r/2^m=E_r$ eventually, and avoidance of
the five forbidden-output tests at every involved start through
$m+2$ further times gives $R_r/2^m=E_r+O(8^{-m})$ by the
[local implication](paired-smooth-alternating.md#1-bounds).
Thus (1) transfers to $A_W(R/2^m)$ under either hypothesis.
We have no contradictory lower bound for those normalized labels.

## 2. Removing periodic factors by differencing

Every prime power in the factorization of $2h$ is $X^{o(1)}$ by
the choice of $H$. Split $2h$ into $K$ pairwise coprime factors
$q_1,\ldots,q_K$, allowing ones, with
$$
                    q_j\le X^{\rho/K+o(1)}.
$$
Indeed successively give each full prime power to a factor of smallest
current size. Just before the last addition to any one factor its
size is at most the final geometric mean.

Consider an interval $J\subset[U,2U]$, functions $c_j$ bounded by
one and periodic modulo $q_j$, and a real $B\ne0$. Suppose
$$
 U\gg X^{(\theta-\delta)/2},\qquad
 X^{3\delta}\le Z=|B|/U\le X^{1-\rho-\theta+2\delta}.
$$
Write $e(x)=\exp(2\pi i x)$. We claim
$$
 \left|\sum_{u\in J}e(B/u)\prod_{j=1}^K c_j(u)\right|
                        \ll U X^{-\delta/2^K}.                    \tag{2}
$$

Use the same relative shift scale at each step,
$$
 \lambda=(X^{3\delta}/Z)^{1/K}\le1,\qquad
 M_j=\lfloor\lambda U/q_j\rfloor,\qquad
 \eta_j=2^j\delta/2^K .
$$
These shift counts are large enough since
$$
 \lambda U/q_j\ge
 X^{(\theta-\delta)/2-(1-\rho-\theta)/K-\rho/K+o(1)}
        =X^{\gamma-\delta/2+o(1)}\ge X^{5\delta}
$$
for large $X$. Also $\sum_j\eta_j<2\delta$.

At step $j$, write the current sum as $\sum_u C_j(u)F(u)$.
Here $C_j$ is the current factor of period $q_j$ and $F$ contains
the interval restriction, the phase and all later periodic factors.
Extend $F$ by zero. Averaging its translates by $q_j s$,
$1\le s\le M_j$, leaves the sum unchanged by periodicity.
Cauchy–Schwarz removes $C_j$, since the translates are supported
in an interval of length $O(U)$. Expanding the square gives
$$
 \left|\sum_u C_j(u)F(u)\right|^2
 \ll \frac{U^2}{M_j}
  +\frac{U}{M_j}\sum_{s=1}^{M_j-1}
       \left|\sum_u F(u+q_js)\overline{F(u)}\right| .              \tag{3}
$$
This drops the factor even when its modulus is less than one.
Each later periodic factor becomes a product of a translate and a
complex conjugate, retaining its period and bound. The interval
becomes the intersection with its translate.

Use the trivial bound for $q_js<\lambda U X^{-\eta_j}$. Including
the diagonal their cost in (3) is $O(U^2X^{-\eta_j})$. For the other
shifts $d_j=q_js$ the phase is differenced with
$$
              \lambda U X^{-\eta_j}\le d_j\le\lambda U .
$$
At the end there are no periodic factors left. With
$\Delta_d f(u)=f(u+d)-f(u)$ the final phase is
$g(u)=\Delta_{d_K}\cdots\Delta_{d_1}(B/u)$ on a common interval.
If this interval is nonempty, all points between $u$ and
$u+\sum_j d_j$ used in forming the differences lie in $[U,2U]$.
Integrating the derivative of order $K+1$ over the box of side
lengths $d_j$ gives
$$
 |g'(u)|\asymp_K \frac ZU\prod_{j=1}^K\frac{d_j}{U},
 \qquad \frac{X^\delta}U\ll_K |g'(u)|
                            \ll_K \frac{X^{3\delta}}U .
$$
The derivative is monotone and has fixed sign, by the same integral
for the next derivative. Since $\theta\ge12\delta$, the upper bound
is less than $1/2$ for large $X$. The
[first derivative estimate](paired-uniform-smooth.md#3-a-bound-with-arbitrary-periodic-coefficients)
gives $O_K(U X^{-\delta})$ for the final sum. Iterating (3)
backwards proves (2). At each step the common upper bound for the
remaining correlations is multiplied by $U$ before the square root,
and the small-shift loss has exponent $\eta_j=\delta/2^{K-j}$,
which suffices.

## 3. The Möbius sum after Poisson summation

We recall the reduction to show precisely which periodic factors
are present. For each of the slots in the
[earlier proof](paired-uniform-smooth.md#2-reduction-to-a-reciprocal-phase)
the argument is $a+hr$ with $2X<a<4X$. The factors at primes dividing
$h$ are constant in $r$. After removing affine terms and applying
Poisson summation we must bound
$$
 \sum_{d\le 4X}\frac{\mu(d)N}{d^2}
    \sum_{k\ {\rm odd}}
      \widehat w\left(\frac{kN}{2d}\right)b_k(d)
         e\left(-\frac{ka}{2hd}\right),\qquad
 b_k(d)=\mathbf1_{(d,2h)=1}e\left(\frac{ka\bar d}{2h}\right),      \tag{4}
$$
where $\bar d$ denotes the inverse modulo $2h$ when it exists.
The functions $w$ have uniformly bounded $C^2$ norm and support
in $(1,2)$. The reference and affine terms cost $O_W(1/N)$,
the geometric tail $O(N2^{-3m})$, and the slot coefficients have
bounded total absolute sum. These reductions require only $NH=o(X)$.

By the Chinese remainder theorem $b_k(d)$ is a product of functions
of $d$ modulo the $q_j$. For a factor $q_j>1$ the corresponding
function vanishes on nonunits and equals
$$
       e\left(\frac{ka\,\overline{(2h/q_j)}\,\bar d}{q_j}\right)
$$
on units, with both inverses taken modulo $q_j$. For $q_j=1$ use
the constant one. Consequently $b_k(su)$ and
$b_k(uv)\overline{b_k(uv')}$ as functions of $u$ satisfy the
periodic factor requirement of (2) for arbitrary fixed integers
$s,v,v'$.

Take dyadic blocks $D\le d<2D$ and bands $L\le |k|N/D<2L$.
As in the [frequency calculation](paired-uniform-smooth.md#4-summing-the-frequencies),
there are $O(LD/N)$ frequencies per band. The absolute bound per
block and band is $O(\min(L,1/L))$. Thus $L$ outside
$[X^{-\delta},X^\delta]$ costs $O(X^{-\delta}\ln X)$ in total.
On the remaining nonempty bands
$$
 D\gg X^{\theta-\delta},\qquad
 A=-ka/(2h),\qquad
 T=|A|/D\asymp LX/(hN).
$$
For each subinterval $I\subset[D,2D]$ we show
$$
         \left|\sum_{d\in I}\mu(d)b_k(d)e(A/d)\right|
                       \le D X^{-\delta/2^{K+1}+o(1)} .          \tag{5}
$$

Use the [convolution decomposition](paired-uniform-smooth.md#3-a-bound-with-arbitrary-periodic-coefficients)
with cutoff $z=D^{1/4}$. Writing $\mu_0,\mu_1$ for the restrictions
to $d\le z$ and $d>z$ gives
$\mu=2\mu_0-\mu_0*\mu_0*\mathbf1+\mu_1*(\mu_1*\mathbf1)$, where
$\mathbf1$ is constant one. The first term is absent. In the second
term fix the two small variables with product $s\le\sqrt D$.
For the free variable take $U=D/s$, $B=A/s$ in (2), giving $Z=T$.
Summing the resulting bounds costs $O(D(\ln X)^2 X^{-\delta/2^K})$.

In the last term take dyadic blocks $u\asymp U,v\asymp V$ with
$UV\asymp D$ and both variables above $z$, interchanging so
$U\gg\sqrt D$ and $V\gg D^{1/4}$. Both coefficients are bounded
by $X^{o(1)}$ by the divisor bound. After Cauchy–Schwarz in $u$
the squared block sum is at most
$$
 U X^{o(1)}\sum_{v,v'}\left|
   \sum_{u\in J(v,v')} b_k(uv)\overline{b_k(uv')}
            e\left(\frac{A(1/v-1/v')}{u}\right)\right|
$$
with the common interval imposing $uv,uv'\in I$. The pairs with
$|v-v'|\le VX^{-\delta}$ cost at most
$D^2 X^{o(1)}(X^{-\delta}+1/V)$, which suffices since
$V\gg X^{(\theta-\delta)/4}$. Otherwise take
$B=A(1/v-1/v')$ in (2), so $TX^{-\delta}\ll Z\ll T$.
In both uses of (2) the size hypotheses hold. Indeed $U\gg\sqrt D$,
and
$$
    X^{1-\rho-\theta-2\delta+o(1)}\ll Z
                     \ll X^{1-\rho-\theta+\delta+o(1)}
$$
with $1-\rho-\theta\ge6\delta$. Applying (2), taking square roots
and summing the blocks proves (5).

Finally, the supremum plus total variation of
$N d^{-2}\widehat w(kN/(2d))$ on the block is
$O((N/D^2)\min(1,1/L))$ by two integrations by parts for
$\widehat w$ and $\widehat w'$. Partial summation in (5) and the
count of $k$ give $X^{-\sigma+o(1)}\min(L,1)$ per band and block.
There are $O((\ln X)^2)$ of these, proving (1).

## 4. A subpower length

Write $B_0=\ln\ln X$. Fix $c>2\ln2$ and put
$$
       L_0=\exp(c\ln X/B_0),\qquad N_0=\lfloor X^{.8}\rfloor .
$$
For every $0<\epsilon<1-2(\ln2)/c$ there is a uniform bound
$$
 \left|\sum_{u\in\mathbb Z}(-1)^u W(u/Y) E_{a_0\pm u}\right|
                          \ll \exp(-(\ln X)^\epsilon)               \tag{6}
$$
for real $L_0\le Y\le 3N_0$ and integer $0\le a_0\le3N_0$.
Here $W$ can be any fixed compactly supported $C^2$ function on
$\mathbb R$. Use the same formulas for the lists at all translated
indices. The total translation is $O_W(N_0H)=o(X)$, so the arguments
remain in range. In particular the estimate applies to the original
lists on any such weighted subinterval of the remote pairs.

We give the uniformity details for growing $K$. Set
$$
 \theta=\frac{\ln Y}{\ln X},\quad
 \rho_X=\frac{\ln(2h)}{\ln X},\quad
 \frac2c<\kappa<\frac{1-\epsilon}{\ln 2},\quad
 K=\lceil\kappa B_0\rceil,\quad
 \delta=\frac{c/2-1/\kappa}{12B_0}.
$$
Then $\theta/2-(1-\theta)/K\ge6\delta$ and
$1-\rho_X-\theta\ge6\delta$ for large $X$. Use $Y$ in place of $N$
and $\rho_X$ in place of $\rho$ throughout. Translating the indices
replaces the slot origin $a$ by $a+ha_0$, still between $2X$ and $4X$.
For the minus sign one may change $u$ to $-u$ and reflect $W$.
Poisson summation and the bounds on the two Fourier transforms
are uniform. In (4) the new $w(y)$ uses the translated origin and
the factor $hY$ in its linear term. The comparison
$T\asymp LX/(hY)$ now involves the exact exponent of $2h$.
Thus the size margins in the two applications of (2) absorb all
fixed constants.

The largest full prime power dividing $2h$ is at most $2m^3$
for large $X$, by the definition of $p_*$. The same greedy grouping
gives $q_j\le 2m^3(2h)^{1/K}$. The loss $2m^3$ in the shift count
is smaller than $X^{\delta/2}$ by a factor tending to infinity,
so $\lambda U/q_j\ge X^{5\delta}$ still holds for large $X$.
The final derivative in Section 2 satisfies
$$
 \frac{(K+1)!}{2^{K+2}}\frac{X^\delta}U
        \le |g'(u)|\le (K+1)!\frac{X^{3\delta}}U .
$$
This follows directly from the box integral. The lower factorial
factor is bounded away from zero. The upper factorial is
$\exp(O(B_0\ln B_0))=o(X^\delta)$, and $U\gg X^{(\theta-\delta)/2}$
with $\theta\ge12\delta$. Thus the first derivative estimate still
gives $O(U X^{-\delta})$ with an absolute constant. The constants in
(3) and the small-shift count are also absolute. At the backwards
iteration a correlation bound with constant $C$ gives one with
constant at most $C_1\sqrt{1+C}$ for an absolute $C_1$. Starting
from the final derivative bound this keeps the constants bounded
independently of $K$.

To avoid the pointwise divisor loss in (5), use
$$
     \sum_{v\asymp V}\tau(v)^2\ll V(\ln X)^3.
$$
Indeed $\tau(v)^2\le d_4(v)$ prime power by prime power, where $d_4$
counts ordered quadruples of positive factors. Summing over three
factors first gives the bound. In the bilinear square the cost from
$\alpha_u$ in Cauchy–Schwarz is at most $O(U(\ln X)^3)$.
For the coefficients $\beta_v$ of the other variable, each fixed
difference $v-v'$ costs $O(V(\ln X)^3)$ in
$\sum|\beta_v\beta_{v'}|$ by Cauchy–Schwarz. Therefore the pairs
with $|v-v'|\le VX^{-\delta}$ have total coefficient cost
$O((1+VX^{-\delta})V(\ln X)^3)$, and all pairs together cost
$O(V^2(\ln X)^3)$. These estimates apply in either order of the
variables. Thus all $X^{o(1)}$ losses in (5) and the subsequent
summations can be replaced by fixed powers of $\ln X$. In total
the bound is
$$
          (\ln X)^{O(1)} X^{-\delta/2^{K+1}} .
$$
Since $\delta\ln X/2^{K+1}\gg
(\ln X)^{1-\kappa\ln2}/B_0$, this proves (6).

## 5. A uniform bound with sharp endpoints

For every integer interval $[a,b)$ contained in $[0,3N_0]$ one has
$$
       \left|\sum_{a\le r<b}(-1)^r E_r\right|
                          \ll \frac{m}{(\ln m)^2}.                 \tag{7}
$$
This saves a factor of $\ln m$ over the earlier uniform bound
for intervals of length comparable to $N_0$. As before, (6) and
(7) apply to $R/2^m$ under rationality, or with the corresponding
local avoidance hypotheses.

Fix any $c>2\ln2$ in Section 4. The
[unsmoothed estimate](paired-alternating.md#2-linear-expansion)
gives a bound $O(1+\ln(2+M)/\ln m)$ on every such interval of
length $M\le 2L_0$. For large $X$ this is within the range
$M\le 2N_0$ of that estimate. For even $M$ the reference cancels and we take step
one there. For odd $M$ remove a single term, of size $O(1/\ln m)$
by uniform truncation. Consequently all intervals with $M\le 2L_0$
already satisfy (7), since $B_0=\ln m+O(1)$. The same bound holds
on them with any monotone weight in $[0,1]$ by partial summation.

For $M=b-a>2L_0$ choose a smooth nonincreasing function $\chi$
equal to one on $(-\infty,1/3]$ and zero on $[2/3,\infty)$, with
$\chi(x)+\chi(1-x)=1$. Such a function is obtained by integrating
a nonnegative smooth bump of integral one supported in $(1/3,2/3)$
and symmetric about $1/2$, from $x$ to infinity. Split the unit
weight using $\chi((r-a)/M)$ and $\chi((b-r)/M)$. On either side
use $x=r-a$ or $x=b-r$ and telescope
$$
      \chi(x/M)=\sum_{j=0}^{J-1} W(x/Y_j)+\chi(x/Y_J),\qquad
      W(y)=\chi(y)-\chi(2y),\qquad Y_j=2^{-j}M ,
$$
choosing $J$ with $L_0\le Y_J<2L_0$. The smooth function $W$ is
supported in $[1/6,2/3]$. Each of its sums fits strictly between
the endpoints and satisfies (6), with at most a constant sign from
the translation or reflection. Their combined cost is $o(1)$
since $J=O(\ln X)$. The last cutoff on each side is monotone
and supported within the interval at distance at most $2Y_J/3$
from its endpoint. The short interval bound applies, keeping
$r=a$ and excluding $r=b$ as prescribed. This proves (7).
