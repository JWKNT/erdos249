# Prime contributions to the alternating sum

The [alternating estimate](paired-alternating.md#1-statement) bounds a sum of omitted tails. Here we determine its mean square and distribution for almost all auxiliary primes and lengths. A prime just above the sieve cutoff contributes primarily through frequencies nearest $1/2$ in the progression index. Averaging the auxiliary prime removes most correlations between slots. The remaining correlations satisfy an explicit congruence involving the original gap.

## 1. Statement

Keep the original strict pair and the notation $A_M(t), E_M(t)$ of [equation (1)](paired-alternating.md#1-statement), using the consecutive interval $I$ for $t=3n-3+j$. Write $\langle\cdot\rangle$ for the average over $I$. Put $B=\ln m$, $s=\sqrt{mB}$, $R=m B^4$, $F_P(a)=\prod_{p\le P,\ p\mid a}(1-1/p)$ and
$$
 c_{\delta h}(t)=(-1)^\delta 2^{-h}\frac{t+\delta G}{2^m}
                         F_P(t+m+h+\delta G),\qquad
      \delta\in\{0,1\},\quad 1\le h\le m.
$$
Use the local variance
$$
 v(t)=s^2\sum_{P<p\le R}\frac1{p^2}
       \sum_{a\bmod p}\left(
            \sum_{h+\delta G\equiv a\bmod p}c_{\delta h}(t)
                      \right)^2.                                      \tag{1}
$$
The outer sum is over primes. For each allowed gap, apart from a proportion $o(1)$ of pairs consisting of an allowed $p_*$ and an even integer $N\le M\le 2N$, we have
$$
 \left\langle f(s E_M(t))\right\rangle
       =\left\langle\mathbb E_Z f(\sqrt{v(t)}Z)\right\rangle+o(1)        \tag{2}
$$
for every fixed continuous real $f$ of at most quadratic growth, with $Z$ a standard normal variable. The exceptional proportion and errors are uniform in the choice of gap. In particular
$$
             s^2\left\langle E_M^2\right\rangle=\langle v\rangle+o(1),
             \qquad \langle v\rangle\asymp1.                            \tag{3}
$$
The variance $v(t)$ is uniformly bounded and bounded away from zero in probability. Thus for any $\epsilon_m\to0$ the fraction with $s|E_M(t)|\le\epsilon_m$ tends to zero.

These assertions for the omitted tails $E_M$ are unconditional. Rationality would give the same laws for the actual centered labels $A_M$, since [then $A_M=E_M$ exactly](paired-alternating.md#1-statement). The full distributional statement for $A_M$ without that hypothesis is open.

## 2. Reduction to sums over primes

By [the truncation estimate](paired-alternating.md#1-statement), keeping rough Möbius divisors through $R$ costs $O(B^{-2}/s)$ in root mean square. Since $P^2>R$, the remaining divisors above one are primes $P<p\le R$. With $U=\Pi p_*$ and $F_U$ denoting the product over primes dividing $U$, the truncated expression is
$$
 -2^{-m}\sum_{h=1}^m2^{-h}
       \sum_{r=N}^{N+M-1}(-1)^r\Delta_G\Delta_{3H}
        \left[aF_U(a)\sum_{P<p\le R}\frac{\mathbf1_{p\mid a}}p\right]
                                  _{a=t+m+h+6Hr}.                      \tag{4}
$$
The factor $F_U$ is fixed under translations by $3H$ and $6H$. Occurrences of any $p$ in (4) are one progression in $r$ of odd step $p$. Their alternating sum is bounded by one on every subinterval. By partial summation replacing the prefactor $a$ on side $\delta$ by $t+\delta G$ costs
$O(2^{-m}(m+NH)\sum_{P<p\le R}1/p)$ uniformly. Replacing $F_U$ by $F_P$ then costs $O(p_*^{-1}\sum_{P<p\le R}1/p)$. Both are $o(B^{-2}/s)$.

Write $e_p(z)=\exp(2\pi i z/p)$, with bars denoting inverses modulo $p$, and put
$$
 \begin{aligned}
 S_{pb}&=\sum_{r=N}^{N+M-1}(-1)^r e_p(br),\qquad
 J_{pb}=e_p(b\overline2)-1,\\
 T_{pb}(t)&=\sum_{\delta,h} c_{\delta h}(t)
                   e_p\big(b\overline{6H}(h+\delta G)\big),\\
 W_p(t)&=\frac1{p^2}\sum_{b=1}^{p-1} J_{pb}S_{pb}
        e_p\big(b\overline{6H}(t+m)\big)T_{pb}(t).
 \end{aligned}
$$
Expanding the divisibility indicators gives
$$
           \left\|E_M-\sum_{P<p\le R}W_p\right\|_2\ll B^{-2}/s.        \tag{5}
$$
The factor $J_{pb}$ comes from $\Delta_{3H}$, since $3H/(6H)\equiv\overline2$. Each $W_p$ is real with $|W_p|\ll1/p$ by the same signed counting bound, even with the coefficients $c_{\delta h}$ frozen at any one $t$. With those coefficients fixed and the argument $t$ in the outside character uniform modulo $p$, it has mean zero and variance
$$
           V_p(t)=\frac1{p^4}\sum_{b=1}^{p-1}|J_{pb}S_{pb}|^2
                                                   |T_{pb}(t)|^2.      \tag{6}
$$

## 3. Averaging the length and auxiliary prime

We show that for the indicated typical choices,
$$
         \sup_{t\in I}\left|s^2\sum_{P<p\le R}V_p(t)-v(t)\right|\le m^{-1/4}.   \tag{7}
$$
For the calculation replace $p_*$ by an integer $u$ uniform in $[m^3,2m^3]$, and take $M/2$ independently uniform among its possible integers. Set the local expression to zero whenever $p\mid u$. The dependence of (6) on these variables is periodic modulo $p$ in each. Indeed $H/u$ is fixed and coprime to $p$, and
$$
             |S_{pb}|^2=\frac{\sin^2(\pi bM/p)}{\cos^2(\pi b/p)}.
$$
The complete mean over $M/2\bmod p$ is $1/(2\cos^2(\pi b/p))$. Furthermore
$$
   \sum_{b=1}^{p-1}\frac{|J_{pb}|^2}{2\cos^2(\pi b/p)}
               =p^2+O(p\ln p).                                      \tag{8}
$$
In fact $|J_{pb}|^2=2-2(-1)^b\cos(\pi b/p)$, the sum of the absolute secants is $O(p\ln p)$, and the sum of the squared secants including $b=0$ is $p^2$. The last identity follows by differentiating the logarithmic derivative of the sine product for $\sin(px)$ at $x=\pi/2$.

For each $b$ the mean of $|T_{pb}|^2$ over $u\bmod p$, with the zero convention, is
$$
   \sum_{a\bmod p}\left(\sum_{h+\delta G\equiv a\bmod p} c_{\delta h}\right)^2
                       -\frac1p\left(\sum_{\delta,h}c_{\delta h}\right)^2 .
$$
Indeed $b\overline{6H}$ runs once through the nonzero classes. By (8) and $\sum|c_{\delta h}|\ll1$, the complete means in (6), summed over $p$ and multiplied by $s^2$, give (1) to $O(s^2\sum_{p>P}(\ln p)/p^3)=o(m^{-1/4})$.

For concentration, expand (6) in the products $c_{\delta h}c_{\eta k}$. Each coefficient is $O(1/p^2)$ by the bound for $|S_{pb}|^2$ and the secant identity. Subtract its complete mean. For any one such coefficient the mean square of its sum over $p$ on the two integer intervals is
$$
 \ll \sum_{p>P}\frac1{p^4}
       +\left(m^{-3}+N^{-1}\right)\left(\sum_{P<p\le R}\frac1p\right)^2
 \ll (1+\ln\ln m)^2/m^3 .
$$
For distinct primes $p,q$ the complete cross term vanishes by the Chinese remainder theorem. The total variation error for the two residues modulo $pq$ is $O(pq/m^3+pq/N)$, which gives the displayed bound. Restricting $u$ to the allowed primes costs $O(\ln m)$ in this mean square by [their supply](paired-disjoint.md#2-disjointness-and-exact-cancellation). Even after multiplication by $s^4$ the result is $o(m^{-1/2})$. The triangle inequality in mean square, with $\sup_t|c_{\delta h}c_{\eta k}|\ll 2^{-h-k}$, now gives (7) outside a proportion tending to zero.

## 4. Passing to the distribution

Partition $I$ into intervals of lengths comparable with $X/m^3$ and then into classes modulo $\Pi$. On each piece freeze $c_{\delta h}$ at one point. Their sum of absolute differences from those frozen values is $O(m^{-3})$ since the factors $F_P$ are fixed. Thus the change in $s\sum W_p$ is uniformly $o(1)$ by signed counting, and in (1) it is also $o(1)$ by $s^2\sum_{p>P}p^{-2}\ll1$.

For the frozen sum every fixed moment on this piece differs by $o(1)$ from the moment with independent uniform residues modulo the primes $P<p\le R$. Indeed each product of $k$ terms uses a modulus at most $R^k$, coprime to $\Pi$. The number of points in the piece is $\gg X/(m^3\Pi)=X^{1-.1/\ln2+o(1)}$. The total counting error is bounded by
$$
        O_k\left(\frac{m^3\Pi R^k}X
                     \left(Cs\sum_{P<p\le R}1/p\right)^k\right)=o(1).
$$
In the independent model each scaled term has size $O(s/P)=o(1)$ and the sum of variances is bounded. Its moments agree up to $o(1)$ with those of a centered normal of the same total variance. In the expansion terms with a singleton vanish, and every multiplicity above two gains a factor $O(s/P)$ after bounding two powers by the second moment. The products of pairs give the normal moments, since repeated prime indices across pairs cost $O((s/P)^2)$.

By (7) these variances equal $v(t)+o(1)$ on the piece. The normal law is determined by its moments. Applying the moment argument on any subsequence where the frozen variances converge gives convergence against bounded continuous tests uniformly over pieces, including the case of variance tending to zero. The fourth moments of the frozen sums are uniformly bounded, so the same holds for continuous tests of at most quadratic growth. Finally (5) gives a scaled error tending to zero in mean square. The squares remain uniformly integrable by this approximation, which proves (2).

## 5. Size of the variance and a constant for controlled gaps

The upper bound in (1) follows from $\sum|c_{\delta h}|\ll1$ and the prime number theorem. For a uniform lower bound let $K=\lceil 10\log_2 B\rceil$. Among primes in $[100Km,200Km]$ discard those dividing any $G+e$ with $|e|\le K$. Each of those integers is nonzero with logarithm of its absolute value at most $m$. The prime number theorem leaves $\gg Km/B$ primes. All are at most $R$ for large $m$.
For each such prime the class of $h=1$, $\delta=0$ receives no other contribution through slot $K$. The later slots cost $O(B^{-10})$, whereas $c_{0,1}\gg F_P(t+m+1)\gg 1/B$ by Mertens' theorem. Thus
$$
                 v(t)\gg F_P(t+m+1)^2/K\gg B^{-3}
$$
uniformly. For the stronger bound in probability fix $0<\epsilon<1$. The fraction of $t$ with $F_P(t+m+1)<\epsilon$ is $O(\epsilon)$ since the mean reciprocal over a period is
$\prod_{p\le P}(1+1/(p(p-1)))\ll1$ and $|I|\gg\Pi$. On the other points repeat the same prime selection with a sufficiently large fixed $K=K(\epsilon)$, so the later slots cost at most half the lower bound for $c_{0,1}$. Thus $v(t)\gg_\epsilon 1$ off the stated exception. This proves (3). The small interval conclusion follows by majorizing its indicator with a continuous function supported near zero and then shrinking that support in (2).

For the [gaps with controlled prime factors](paired-gap-primes.md), uniformly in $t$ we have
$$
           v(t)=10\sum_{\delta,h}c_{\delta h}(t)^2+o(1).
$$
For fixed slots all cross terms in (1) vanish for large primes on the same side. Across sides the $O(\ln m)$ exceptional primes dividing each $G+h-k$ have total scaled weight $O(s^2\ln m/P^2)=o(1)$. The geometric weights allow truncation at arbitrarily large fixed slot counts. Finally $s^2\sum_{P<p\le R}p^{-2}\to10$ by partial summation. Averaging $F_P^2$ by complete periods and partial summation for the quadratic prefactors gives
$$
 \langle v\rangle=
   \left(\frac{10}3\prod_p(1-2/p^2+1/p^3)\right)
    \left\langle\frac{t^2+(t+G)^2}{2^{2m}}\right\rangle+o(1).
$$
Here the factor $1/3$ is $\sum_{h\ge1}4^{-h}$. This determines the mean square of the actual alternating sum under rationality. A larger fluctuation of the centered integer labels at unbounded scales remains to be proved.
