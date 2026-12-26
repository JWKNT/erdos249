# The absolute tail threshold with its leading constant

Use the notation of [disjoint interpolation](paired-block-threshold.md), taking $\theta=1$ and a fixed bound on the number of blocks. In particular
$$
 B=\ln m,\quad D_* = \frac{X^2B}{m^2\ln B},\qquad
 U_M(t)=\sum_{j\ge1}2^{-j}P_{M+j}(t).
$$
Call a support $T\subseteq I$ admissible if all eight input intervals per start through offset $2m$ are disjoint throughout the support. Put
$$
   C_* = \frac5{64}\int_{2.556}^{2.634} u\,du
          =0.01581328125,\qquad \log_2 C_*=-5.9827194\ldots .
$$

For every sufficiently large $X$ we can choose an original strict pair, with both unit signs and odd pairing, satisfying the short gap condition of [the inverse estimate](paired-block-interpolation.md#1-statements). For either $i$ and any prescribed partition $0=b_0<\cdots<b_s=M$ with $m\le M<2m$, there are allowed $p_*,r$ such that the following hold.

1. Uniformly on admissible supports,
$$
 \sum_{t\in T}\sum_{j\ge1}2^{-j}|P_{M+j}(t)|
                       \le (C_*+o(1))D_* .                       \tag{1}
$$
Even with the absolute value outside the inner sum, the maximum over admissible supports equals $(C_*+o(1))D_*$.
2. For any fixed $\epsilon>0$ and odd integer $q$ with
$$
                     |q|2^M\le(C_*-\epsilon)D_* ,               \tag{2}
$$
there are ternary $y_t$ on an admissible support satisfying
$$
  \sum_t y_t W(t)=(1,0,\ldots,0),\qquad
  \sum_t y_t U_M(t)=q2^M+O(m^2X^{3/2}).                         \tag{3}
$$
Here the $W_j$ are the exact weighted integer blocks of the linked result.

Thus the length threshold for the absolute bound is
$$
  2\log_2 X -2\log_2 m +\log_2 B-\log_2\ln B
                   -5.9827194\ldots+o(1).
$$
The use of $\log_2 X$ here retains the bit-length rounding. At any fixed positive distance below this threshold the lattice argument attains (3) for $q=1$. At any fixed positive distance above it, (1) would exclude even one admissible representation of $(1,0,\ldots,0)$ under rationality. The proof does not cross that threshold.

## 1. Choices of gap and translations

We give details of a prime exclusion on the short gaps. Take the [short strict pairs](paired-block-interpolation.md#6-short-strict-gaps-from-the-repeated-gap-construction) with $G\ge m^{1.08}$ and $G=o(X)$. We may impose
$$
 \#\{p:m/20<p\le m^2/4,\ p\mid G+e\}\ll B^{10}
                                  \qquad (|e|\le3m).           \tag{4}
$$
Here and in this proof $p$ denotes a prime. This is a version of [the slope deletion](paired-gap-primes.md#2-removing-large-sets-of-slope-divisors) for the shorter construction.

To check (4), use the local letters of [the shortened line count](chen-interval.md#4-the-shortened-collision-count) and [the length and determinant estimates](chen-short.md#3-the-length-and-determinant-estimates), naming their common divisor $G_0$ to distinguish it from our gap $G=n-v$. Put $L=\ln X$ temporarily. The proof with the second slot count in [the repeated-gap construction](chen-repeated.md#3-supply-and-collisions) uses an interval of length $H=X^{1-o(1)}$, $\ln G_0=O(B\ln B)$ and $\mathfrak P\ge\exp(-O(B\ln B))$. The surviving supply before matching has size $\gg H\mathfrak P/L^2$. We discard endpoints of only $o(H\mathfrak P/L^2)$ further off-diagonal matches. As in that construction omit the exceptional lines with identical fixed tuples, equal variable primes, or parameter intervals shorter than $X^{\delta/2}$, which already cost a fixed power saving. We use the unconditioned lines, with $k=0$ in the line count.

In the local notation $u=d Z_*$, $b=D\prod_{a\le j}(z_a-1)$, $H_*=(2Cu+cb)t-cb$, $g=(H_*,H_*')$. The gap has integral slope
$$
    S/g,\qquad S=cutH_*'-c'u't'H_* .
$$
Prime symbols on parameters denote the second tuple. The total number of parameter points per line, even ignoring the primality tests along it, is bounded by
$$
      \ll \frac{H G_0}{cd c'd' Z_* Z_*'}\frac{g}{tt'} .          \tag{5}
$$
For fixed tuples the integer $g$ has two-part four and divides the nonzero determinant $D_0$ with $|D_0|\le T_{\min}^{1/10}$, where both variable primes $t,t'$ exceed $T_{\min}$, a fixed positive power of $X$. As in [the line summation](chen-short.md#3-the-length-and-determinant-estimates), majorize $g$ by the sum of $4a$ over odd $a\mid D_0$ dividing both steps. Such $a$ prescribe one class for each prime $t,t'$ when compatible, giving reciprocal weight $O(1/\varphi(a)^2)$ by Brun–Titchmarsh. The unrestricted sum of $a/\varphi(a)^2$ here is $B^{O(1)}$.

Set $J_0=\lceil B^9\rceil$, and consider primes in $(m/20,m^2/4]$. The lower endpoint exceeds $\exp(B^{1/3})$ and the upper endpoint is below $L^2$ for large scales. Terms $a$ with at least $J_0$ such factors have total weight $\ll B^{O(1)} C_0^{J_0}/J_0!$ for an absolute $C_0$. Indeed the local Euler weights for divisibility are $O(1/p)$ and the reciprocal sum in the band is bounded. For all other $a$, suppose $S$ has at least $3J_0$ such factors. As a linear polynomial of $t$ its constant term is $c'u't'cb$. At most $O(B^7)$ band primes divide this constant by [the slot and auxiliary exclusions](chen-short.md#2-large-primes-in-the-chen-multipliers). Consequently some product $f$ of $J_0$ different band primes coprime to $a$ prescribes one class of $t$ modulo $f$ for fixed $t'$. Here $af\le T_{\min}^{1/5}$. Brun–Titchmarsh costs an additional factor $O(1/\varphi(f))$ in the reciprocal weight. Summing over $f$ gives $O(C_0^{J_0}/J_0!)$ again after enlarging $C_0$. This bounds the total contribution from lines with many slope factors, since the majorant sums over all admissible $a$.

For other lines, $3J_0$ or more band primes of $G+e$ beyond the slope factors imply a product of $J_0$ such primes coprime to the slope. Each product imposes one class on the line parameter. The progression length exceeds $X^{\delta/2}$ and the products are $X^{o(1)}$, so the same factorial saving holds by direct counting. Sum (5) over the fixed choices using $\sum 1/(cd)=\mathfrak P$ and the bounded reciprocal sums over the $z_a$. Even after the $O(m)$ offsets, the cost is
$$
 \ll m H G_0 \mathfrak P^2 B^{O(1)} C_0^{J_0}/J_0!
                   =o(H\mathfrak P/L^2).
$$
We may therefore impose (4) before the matching with the prescribed gap divisor, without changing its supply or odd pairing.

Return to the block notation. From here on the band primes are those in $(m/10,m^2/4]$, a subset of the range in (4). Put
$$
 \mathcal A=ih+\{0,h\}+\{0,G\}+\{0,R\},\quad
 \mathcal J=\{0,1,b_1+1,\ldots,b_s+1\},\quad
 H_1=\lceil 5\log_2 m\rceil .
$$
We can choose the auxiliary prime $p_*$ and progression index $r$ so that only $O_s(B^{13})$ band primes divide a nonzero difference of two offsets in
$$
                   \mathcal A+\mathcal J+[0,H_1].               \tag{6}
$$
Also, for all nonzero integer triples $u$ of sup norm at most $B$,
$$
                 |u_1 h+u_2 G+u_3 R|\ge m^{1.07}.              \tag{7}
$$
Indeed $h=h_0p_*$ with $h_0=12\prod_{5\le p\le m/10}p$, and $R=(2r-i)h$. The original forbidden divisors of $G+e$, $|e|\le3m$, remove $O(m^2)$ possible $p_*$ from $[m^3,2m^3]$. For differences with no $R$ and a nonzero $h$ coefficient, averaging over the remaining primes costs $O(B/p)$ per band prime by counting integers in one class. With a nonzero $R$ coefficient, average instead over $r\in[N,2N)$ at cost $O(1/p)$, since here the coefficient is $\pm1$. There are $O_s(B)$ different differences. For the rest use (4) or the bound of $O(1)$ prime factors in the band for nonzero integers of size at most $3m$. Markov's inequality permits (6). For (7) each triple with $u_3\ne0$ excludes at most one $r$, and each with $u_3=0,u_1\ne0$ excludes at most one $p_*$. The pure $G$ requirement holds directly. Differences between distinct members of $\mathcal A$ exceed $3m$ in absolute value by the original $p_*$ exclusion and size inequalities.

## 2. Uniform upper bound

Write
$$
 \omega(t)=\frac{tB}{m\ln B},\qquad k_0=\frac B{2\ln B},\qquad P=m/10.
$$
All arguments in the first $H_1$ tail slots equal $t+o(X)$. The terms after these slots cost $O(X2^{-H_1})$ per start by geometric summation. At an argument $x$ use $0\le V(x)\le x\sum_{p>P,p\mid x}1/p$. Primes above $m^2/4$ contribute $O(1/B)$ to the sum of $P/p$ at one argument, by counting prime factors.

Call the exceptional band primes in (6) bad. For the others define
$$
 Z(t)=\sum_{a\in\mathcal A}\sum_{j=1}^{H_1}
       \sum_{\substack{P<p\le m^2/4\\p\ \mathrm{good}}}
   2^{1-j}\frac Pp\,\mathbf1_{p\mid t+a+M+j}.
$$
At each prime the events are mutually exclusive. Regarded as a sum over primes, $Z$ has summands in $[0,1]$ with total independent-residue mean $\mu\ll P\sum_{p>P}p^{-2}\ll1/B$. For $l=O(k_0)$, the $l$th elementary symmetric polynomial $e_l$ in these summands has actual mean over $I$ at most $2\mu^l/l!$. Indeed each product of $l$ primes is $X^{o(1)}$, so every prescribed residue tuple has frequency at most twice the independent one.

Fix $0<\delta<1/100$ and $l=\lfloor(1+\delta)k_0\rfloor$. On $Z\ge l$ we have $e_l\ge1$, by extending ordered tuples one variable at a time with remaining weight at least $Z-j$ after $j$ choices. Also $Z e_l\le l e_l+(l+1)e_{l+1}$. Thus
$$
          \sum_{t\in I: Z(t)\ge l} Z(t)
           \ll X(l+\mu)\mu^l/l!= X m^{-1-\delta+o(1)} .
$$
For bad primes count just the number hitting at least one of the $8H_1$ arguments. Its corresponding mean is $O_s(B^{14}/m)$, so the same argument at $l=\lfloor\delta k_0\rfloor$ gives $o(X/m)$ total above this threshold. A bad prime contributes at most $16$ to the weighted sum. Hence on every admissible support, since $|P_b|\le\tfrac12\sum_a V(t+a+b)$,
$$
  \sum_{t\in T}\sum_{j\ge1}2^{-j}|P_{M+j}(t)|
        \le (5/4+O(\delta)+o(1))\sum_{t\in T}\omega(t)+o(D_*).
                                                                  \tag{8}
$$
The coefficient comes from $t k_0/(4P)=5\omega(t)/4$. By disjointness and $\max\mathcal A=o(X)$ we have
$$
       8(2m+1)\sum_{t\in T}t\le\int_{2.556X}^{2.634X}x\,dx+o(X^2),
$$
using the sum of the integers in the translated intervals. This proves (1) by letting $\delta$ decrease.

## 3. Near-extremal slots in almost every short interval

Fix $0<\delta<1/100$, and a small $\eta>0$ to be chosen separately. For $a\in\mathcal J$ call $t$ good for $a$ if at the distinguished argument $x=t+ih+a$ we have
$$
 V(x)\ge (5-\delta)\omega(t),\qquad
 \sum_{a'\in\mathcal J}\sum_{j=0}^{H_1}2^{-j}
   \sum_{\substack{b\in\mathcal A\\t+b+a'+j\ne x}}
                    V(t+b+a'+j)\le\eta\omega(t).              \tag{9}
$$
Almost every interval of $\lfloor\delta m\rfloor$ consecutive integers in $I$ contains a good point for each $a$ separately. Here and below the proportion of exceptions can be made arbitrarily small, which suffices for all fixed margins.

For the proof choose a small fixed $\xi>0$ in terms of $\delta$ and take all good band primes in $(P,(1+\xi)P]$. Their number is $\asymp_\xi m/B$ and their reciprocal sum is $O(1/B)$. Require exactly $k=\lfloor(1-\xi)k_0\rfloor$ hits at $x$ from this pool. Also fix $x\equiv1\bmod D$, where $D$ is the product of all primes through a sufficiently large constant $w$. For
$$
             \Lambda=\sum_{|U|=k}\frac1{\prod_{p\in U}p}
                         =m^{-1+\xi+o(1)}
$$
over the pool, the exponent follows by bounding all primes by the two endpoints and using $\ln k!=k\ln k+O(k)$. The density of these requirements is $(1+o(1))\Lambda/D$. Count first the possible $U$ by CRT and exclude additional hits at relative cost $O(1/B)$. All moduli, including two simultaneous products, are $X^{o(1)}$.

For two different positions in the same short interval the marked sets of primes must be disjoint, since the interval length is less than $P$. The joint density is therefore at most $(1+o(1))\Lambda^2/D$ when the separation is divisible by $D$, and zero otherwise. Averaging over the left endpoint, the count in the interval has mean $\sim\lfloor\delta m\rfloor\Lambda/D\to\infty$. Summing the joint bound over ordered pairs of positions gives second moment at most $(1+o(1))$ times the square of this mean, so almost all intervals have at least half the mean.

On any one of the progressions prescribing $U$ and $x\equiv1\bmod D$, the mean of $-\ln F_P(x)$ is $O(\sum_{p>w}p^{-2})+o(1)$ by counting multiples. Thus $F_P(x)\ge1-\xi$ except for an arbitrarily small fraction by taking $w$ large enough. Since
$$
 V(x)\ge xF_P(x)\big(1-(1-1/((1+\xi)P))^k\big)-1,
$$
this gives the first inequality in (9) for sufficiently small $\xi$. At every other argument of (9) the marked primes cannot occur by (6). The mean of $V$ there is $O(X/(mB)+X^{o(1)})$ by counting each other prime above $P$ in the progression and using the reciprocal sum. The total weights are bounded in terms of $s$, so the second requirement loses $o(1)$ of the progression by Markov's inequality. Summing over $U$ and applying Markov again to the number of losses in a short interval proves the claim. More precisely (9) is independent of $w$, so increasing the fixed $w$ after taking the limsup shows that the proportion of intervals missing (9) tends to zero.

## 4. Packing and the high-energy sample

Use $J$, $\mathcal F$, $H_0=m^{12}$ and $K(f)$ from [Sections 3–4 of the threshold proof](paired-block-threshold.md#3-removing-exceptional-starts-for-all-small-energy-frequencies). In particular $I\setminus J$ has at most $X^{4/30+o(1)}$ points. Include the real row $U_M$ in $\mathcal F$ as in Section 7 there. Every $f\in\mathcal F$ satisfies
$$
  2f(t)-f(t+1)=\sum_{a\in\mathcal J}K_a(f)P_a(t)               \tag{10}
$$
on adjacent pairs in $J$. The vector $K(f)$ is unique there, by the coordinate pools in the threshold proof. Adjoining $U_M$ is legitimate because $2U_M(t)-U_M(t+1)=P_{M+1}(t)$.

Fix a small $\delta>0$. Place boxes of $\lfloor\delta m\rfloor$ consecutive integers inside $I$ with left endpoints spaced by $2m+\lfloor\delta m\rfloor+1$. Averaging over the initial shift, we can discard boxes missing a good point for any coordinate at a loss $o(X/m)$ by Section 3. Also discard boxes meeting $I\setminus J$ at the same cost. In particular the remaining boxes are contained in $J$.

For some $0\le\alpha_0\le m^{-1.03}$, the residues $\alpha_0(h,G,R)$ are within $\delta/100$ of $(1/8,2/8,4/8)$ coordinatewise modulo one. Indeed for $\alpha_0$ uniform in this interval, every fixed nonzero integral Fourier mode tends to zero by (7) and direct integration, so the three residues become equidistributed. Keep boxes whose left endpoints $v$ satisfy
$$
                   \{\alpha_0 v+\beta\}<1/8-\delta .
$$
For an appropriate $\beta$ this keeps at least the fraction $1/8-\delta$ of the sum of left endpoints, by averaging. Taking any one point from each kept box gives an admissible support. For equal translates this follows by spacing. For distinct translates the eight added residues are, up to common rotation, within $3\delta/100$ of the eight multiples of $1/8$. The additional changes within the boxes and through offset $2m$ are $o(1)$ on this circle. Consequently the translated intervals cannot intersect. The sum of $\omega(t)$ for the selected points is at least
$$
 (1-O(\delta)-o(1))\frac{D_*}{16}\int_{2.556}^{2.634}u\,du .   \tag{11}
$$

Allocate a fraction $\delta$ of these boxes, rounded down, to each $a\ne M+1$ in $\mathcal J$, taking $\delta$ small in terms of $s$. Allocate all remaining boxes to $M+1$. Choose one good start for the assigned coordinate in each box. Each auxiliary coordinate then gets total weight $\gg\delta D_*$, and the main coordinate gets the lower bound (11) with $O_s(\delta)$ in place of $O(\delta)$.

In addition take an independent set $T_0$ by the isolated-mark construction of [Section 4 of the threshold proof](paired-block-threshold.md#4-a-disjoint-sample-for-both-large-and-small-energies), now with marking probability $m^{-3}$. Its size can be taken at most $X/m^{5/2}$ by Markov's inequality. On the same mesh, every frequency of energy $>H_0$ on $J$ has energy $\gg m^9$ on $T_0$. Indeed the exponent in the union bound there is $\gg m^{-3}H_0/m^2\gg m^7$. Delete any chosen box point conflicting with or belonging to $T_0$, at a cost of $O(m|T_0|)=o(X/m)$ points. Call the remaining box points $T_1$ and take $T=T_0\cup T_1$. All the stated box weight bounds persist up to $o(D_*)$.

## 5. Unrolling the real rows

Write $K=K(f)$ and put
$$
                F_a=\sum_{a'\in\mathcal J,\ a'\le a}2^{a'-a}K_{a'} .
$$
This triangular change has $\max |F_a|\ge\|K\|_\infty/2$ by subtracting the appropriately scaled previous coordinate. For each box point $t\in T_1$ except the last in each consecutive component of $J$, let $t'$ be the next box point of $T_1$ in that component and $l=t'-t>2m$. The missing last points cost $o(D_*)$ in weight since the number of components is at most $1+|I\setminus J|$. Iterating (10) gives exactly
$$
       f(t)=\sum_{a'\in\mathcal J}K_{a'}
                    \sum_{j=0}^{l-1}2^{-j-1}P_{a'+j}(t)
                       +2^{-l}f(t').                          \tag{12}
$$
For a point assigned to $a$, the term $V(t+ih+a)$ from the base translate in the double sum has coefficient $-F_a/4$. Indeed its further occurrences from earlier $a'$ are at $j=a-a'$, all smaller than $l$. For the part $j\le H_1$, no other translate can give that argument. The contribution of all $j>H_1$ to the double sum is $O_s(2^{-H_1}X\|K\|_\infty)$ by geometric summation. This bound also suffices to restore any omitted summands of $F_a$ from those indices. Hence by (9),
$$
 |f(t)|+2^{-l}|f(t')|
  \ge (5/4-\delta/4)\omega(t)|F_a|
         -(\eta+o(1))\omega(t)\|K\|_\infty.                   \tag{13}
$$
This argument uses no separate bound on the size of $f$ between sampled points. Each $t'$ is used at most once, with coefficient below $2^{-2m}$.

Summing (13) yields, for any prescribed small $\epsilon>0$, by choosing $\delta$ small enough and then $\eta$ sufficiently small,
$$
 \sum_{t\in T}|f(t)|\ge
     (C_*-\epsilon/4)D_*|F_{M+1}|+c_\epsilon D_*\|K\|_\infty,
                        \qquad f\in\mathcal F                 \tag{14}
$$
with $c_\epsilon>0$. Indeed first reserve a fixed small fraction of the main weight comparable to $\delta$, so that every coordinate, including the main one, contributes $\gg_s\delta D_*|F_a|$ in the reserved terms. These absorb the $\eta$ loss and give the last term by triangularity. Taking $f=U_M$, with $K$ the last unit vector, proves the lower bound matching (1).

## 6. Rounding the interpolation

Take the integral lift from [Section 7 of the threshold proof](paired-block-threshold.md#7-choosing-the-actual-tail-near-an-odd-integer),
$$
              z'=((1+q)/2,q,2^{b_1}q,\ldots,2^M q).
$$
Its image under the endpoint matrix is $(1,0,\ldots,0)$. In the coordinates of (14) there is the exact identity
$$
                      K\cdot z'=q2^M F_{M+1}+K_0/2.
$$
Thus (2) and (14) give $|K\cdot z'|\le (1-c'_{\epsilon})\sum_T|f(t)|$ for a fixed $0<c'_\epsilon<1$. By extending the functional in the $\ell^1$ norm there are real $|\mu_t|\le1-c'_\epsilon$ with $\sum_T\mu_t f(t)=K(f)\cdot z'$ for every $f\in\mathcal F$. This includes the integer rows, the low-energy centered rows and the real row $U_M$.

Use independent coefficients with
$$
  \Pr(y_t=0)=c'_\epsilon/2,\qquad
  \Pr(y_t=\pm1)=(1-c'_\epsilon/2\pm\mu_t)/2.
$$
All atoms have probabilities bounded below by a fixed positive constant. [The Fourier inversion in Section 5](paired-block-threshold.md#5-exact-targets-at-the-larger-scale) applies unchanged with these probabilities. The centered phase identity there uses only the integrality of $z'$ and the displayed linear functional. The energy bound on $T_0$ suffices above $m^6$, and the small-argument Taylor error is $O(m^6X^{-1/30})$ on the remaining region. Thus the desired integer equalities have probability at least $\exp(-O_s(m))$. The last row has mean $q2^M$ and $|U_M(t)|\ll X$. Hoeffding's inequality makes the probability of error greater than $m^2X^{3/2}$ at most $2\exp(-\Omega(m^4))$. This proves (3).

The gain in the threshold comes from keeping almost all available packing weight and using the actual geometric propagation of a selected coordinate in (12). The integral lifting obstruction remains. Replacing $q$ by zero leaves a half-integral first entry of $z'$, so the centered-phase identity in the last step is no longer justified.
