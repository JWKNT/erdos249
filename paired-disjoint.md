# A bias test on disjoint proper-divisor lists

The [two-step test](paired-mod-three.md) compares overlapping lists. There is a different test on **disjoint** lists. On a suitable arithmetic progression the part of each sum coming from small primes is affine in the progression index. Taking differences removes it. This permits a complete sieve through $m/10$ while keeping every divisor multiplicity nonnegative inside a list.

The test uses the original two positions, with the same signs and odd pairing. Within the sums the only totients needed are at **nontrivial proper divisors below $40X/m$**. No correction by the divisor one is needed. The longest list has exactly $m$ slots, where $m$ is the bit length of $X$. Most lists are shorter.

## 1. The statistic

Use integer scales $X$, $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $b=\ln2$. Take any [strict pair](paired-one.md#1-the-test) with $G=3g$, $Q_X\mid g$, $4\mid g$, $g\le .025X$, $G\ge m^{1.08}$. No restriction on prime factors of shifts of $G$ is needed here. Use
$$
 P=m/10,\qquad \Pi=\prod_{p\le P}p,\qquad
 V(a)=\sum_{\substack{d\mid a,\ 1<d<a\\(a/d,\Pi)=1}}\varphi(d).
$$
As usual the product is over primes. The complementary divisor is larger than $P$ whenever the summand occurs. In particular it is odd. One can evaluate $\varphi(d)$ by extracting the power of two and evaluating at the odd part, which is a proper divisor of the odd part of $a$. A pure power of two uses its explicit totient.

Choose a prime $p_*\in[m^3,2m^3]$ not dividing any $G+e$ with $|e|\le3m$. Set
$$
 H=4p_*\prod_{5\le p\le P}p,\qquad
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
$$
Take $4\mid n$ in $[.852X,.878X]$ and $0\le j\le11$. For $x_\ell=n+\ell H$, write $a_\ell=3x_\ell-3+j$ and
$$
 Z_k(\ell)=\sum_{h=1}^k2^{-h}
       \big(V(a_\ell+G+h)-V(a_\ell+h)\big),\qquad
 D_k(\ell)=Z_k(\ell+1)-Z_k(\ell).
$$
For each $i=0,1$ compute
$$
 C_i(n,j)=\frac1N\sum_{r=N}^{2N-1}
     \cos\big(2\pi(D_L(2r)-D_m(i))\big).                        \tag{1}
$$
Thus the two references use the three starts with indices $0,1,2$. The $N$ other comparisons use distinct pairs of starts, with no references among them. All $2(2N+3)$ input intervals, two at each distinct start, are mutually disjoint for fixed $n,j$.

**Theorem.** Uniformly for all sufficiently large scales the following hold.

* If the five readings avoid $3,4,5$ at the nine times $x_\ell,\ldots,x_\ell+8$ for each start in (1), then $C_i(n,j)>.63$.
* If $C_i(n,j)<.60$, either one of its two reference starts has a forbidden reading within eight steps, or more than $.015N$ of its other pairs do. In the latter case these give distinct hitting times.
* If $S=\sum_{a\ge1}2^{-a}\varphi(a)$ is irrational, at unbounded integer scales **every** allowed pair and choice of $p_*$ has some $n,j$ with
$$
                     \min(C_0(n,j),C_1(n,j))\le 1/2+o(1).
$$

Consequently, one bias below $.60$ at each of unbounded scales would prove irrationality. Only the [five-weight reading](five-weights.md#1-test-on-the-same-two-positions) used to confirm the conclusion involves the full totients and the Möbius function. The trial at $x_\ell$ has the usual depth $K+3x_\ell+2-j_0$ for the smaller center $j_0$ and original depth $K$. The offset $j$ labels an arithmetic test, not a new physical position.

## 2. Disjointness and exact cancellation

The prime $p_*$ exists for large $m$. The product of the $6m+1$ nonzero integers $G+e$ has logarithm $O(m^2)$, whereas the prime number theorem gives logarithmic mass $\sim m^3$ in the proposed prime interval. Also $H=X^{.1/b+o(1)}$, so $NH=o(X)$. All the times fit in the original scan. Intervals on the same side of the gap are separated by at least $3H$ between their starting points. Across sides an overlap would imply $p_*\mid G+e$ with $|e|\le m$. This proves disjointness.

Put $F_P(a)=\prod_{p\le P,\ p\mid a}(1-1/p)$ and $\chi(a)=\mathbf1_{(a,\Pi)=1}$. Multiplicativity gives
$$
               V(a)=aF_P(a)-\chi(a)-\varphi(a)\qquad(a>1).      \tag{2}
$$
Indeed if $a=dr$ with $d$ the full part supported on primes through $P$, the sum including both possible endpoints is $\varphi(d)\sum_{f\mid r}\varphi(f)=\varphi(d)r$. Removing $a$ and, when present, one proves the formula.

Since $\Pi\mid3H$, both $F_P$ and $\chi$ are unchanged on translating the argument by $3H$. Thus for fixed $n,j$ there exist reals $\alpha,\beta$ such that
$$
 Z_\infty(\ell)\equiv\alpha+\beta\ell-2^j t_{x_\ell}\pmod1,
 \qquad t_x=2^{3x-3}(2^G-1)S .                                \tag{3}
$$
In fact the first two terms in (2) give an affine function of $\ell$ at each slot, and the infinite weighted sums converge. The last term gives the displayed phase after dropping integer prefixes. In particular the first difference of the affine part is **the same at every pair** and cancels in (1).

We use two different truncations. The elementary inequality
$$
             0\le V(a)\le a\sum_{\substack{p\mid a\\p>P}}1/p    \tag{4}
$$
follows by comparing $F_P$ with the full product. Up to $4X$ at most $\ln(4X)/\ln P$ primes above $P$ can divide an argument. Hence $V(a)\ll X/B$ there. The first $m$ terms omitted from $Z_m$ have arguments in this range, and all later terms are bounded geometrically using $V(a)\le a$. Thus
$$
               |Z_m(\ell)-Z_\infty(\ell)|=O(1/B)                \tag{5}
$$
uniformly, since $2^m>X$.

## 3. Why the other lists can be shorter

Fix either $\ell=2r$ or $\ell=2r+1$ and take $r$ uniformly from $N,\ldots,2N-1$. We show that for a fraction at least $1-1/(16b)-o(1)$,
$$
                       |Z_L(\ell)-Z_\infty(\ell)|=o(1).         \tag{6}
$$
The exceptional fraction is uniform in the progression and in $j$. No independence across slots is used.

Write $Y=X2^{-L}$, so $\ln(Y/P)=\sqrt B/4+O(1)$. For $1\le h\le 3m$ consider either argument $a=a_\ell+L+h$ or $a_\ell+G+L+h$. These arguments are below $4X$. At a prime $p>P$ other than $p_*$ the probability of divisibility is at most $1/p+1/N$ by the step $6H$. The contribution of $p_*$ to the whole error bound in (4) after weighting is $O(Y/p_*)=o(1)$.

First exclude every occurrence of $P<p\le Y2^{-h}$ in either argument. Summing the $1/N$ rounding terms costs $O(Y/N)=o(1)$. The total of the $1/p$ terms is at most
$$
 \begin{aligned}
  2\sum_{h\ge1}\ \sum_{P<p\le Y2^{-h}}\frac1p
   &\le \frac2b\sum_{P<p\le Y}\frac{\ln(Y/p)}p\\
   &\le (1+o(1))\frac{(\ln(Y/P))^2}{b\ln P}
      =\frac1{16b}+o(1).
 \end{aligned}                                                   \tag{7}
$$
For the second inequality integrate the reciprocal prime sum from $P$ to $v$ against $dv/v$. Partial summation of the prime number theorem gives that sum at most $(1+o(1))\ln(v/P)/\ln P+O(1/\ln P)$ uniformly for $P\le v\le Y$. The integrated additive error is $o(1)$.

For the remaining primes put $z_h=\max(P,Y2^{-h})$. The expected reciprocal sum at a slot above $z_h$, excluding $p_*$, is
$$
                  \ll 1/(z_h\ln z_h)+ B/N
$$
by the prime counting upper bound and Mertens' bound through $4X$. By (4) the expected contribution to the absolute error, before any exclusions, from these remaining primes is
$$
 \ll \sum_{h\le3m}Y2^{-h}
                 \left(\frac1{z_h\ln z_h}+\frac B N\right)
       \ll \frac{1+\ln(Y/P)}{\ln P}+\frac{YB}{N}=o(1).
$$
There are $O(1+\ln(Y/P))$ terms before the maximum switches to $P$ and a geometric tail afterwards. Terms with $h>3m$ cost $o(1)$ directly. Markov's inequality, for instance at tolerance $B^{-1/5}$, and (7) give (6). For the two starts of a remote pair the exceptional fraction is at most $1/(8b)+o(1)$.

## 4. What avoidance requires

If $x,\ldots,x+8$ avoid forbidden readings then the [three-time bound](five-weights.md#2-the-local-implication) holds for $x$ through $x+6$. Since $4\mid x,g$ the [half-integer exclusion](paired-one.md#2-why-the-affine-terms-disappear) gives
$$
                \|t_x\|\le(14/1024)8^{-6}.
$$
Here $\|\cdot\|$ denotes distance to an integer. On the good remote pairs of Section 3, if their two starts and the two reference starts all avoid, equations (3), (5), (6) give
$$
       \|D_L(2r)-D_m(i)\|\le 4\cdot 2^{11}(14/1024)8^{-6}+o(1).
$$
Use $\cos(2\pi z)\ge1-2\pi\|z\|$ on these pairs and $-1$ as a lower bound on all exceptions. If the references avoid and a fraction $f$ of remote pairs have some hit, this proves
$$
 C_i(n,j)\ge 1-\frac{1}{4b}
        -2\pi\cdot4\cdot2^{11}(14/1024)8^{-6}-2f-o(1)
            >.63-2f .
$$
This proves the first two assertions. The nine-time intervals are disjoint between different starts by the size of $H$.

## 5. Why the test is also necessary for irrationality

Write $Q=(2^G-1)(2^{3H}-1)^2$. At unbounded integer scales, if $S$ is irrational, every allowed choice has some $n,j$ with
$$
                  \|2^{3n-3+j}QS\|\ge 1/3.                     \tag{8}
$$
Otherwise at every sufficiently large integer scale choose a failing pair and step. The exponents $3n-3+j$ cover an interval $[u,v]$ of consecutive integers of length $.078X+O(1)$. When all norms are strictly below $1/3$, the nearest integers double exactly. Thus there is an integer $p$ with
$$
                   \left|S-\frac p{2^u Q}\right|
                              \le\frac1{3\cdot2^v Q}.
$$
At the next integer scale use primes on the symbols. Clearing $2^{\max(u,u')}QQ'$ from the difference of the approximants gives an integer of absolute value at most
$$
             (2^{\max(u,u')-v}Q'+2^{\max(u,u')-v'}Q)/3=o(1).
$$
Indeed $|u-u'|=O(1)$ and $\log_2 Q\le G+6H\le .075X+o(X)$. The rational approximants eventually agree and tend to $S$, a contradiction.

At (8), (3) and (5) show that $\|D_m(1)-D_m(0)\|\ge1/3-o(1)$. Both statistics in (1) compare to **exactly the same** remote phases. For any real $y$ the average of the two cosines with arguments $2\pi(y-D_m(i))$ is at most $|\cos(\pi(D_m(1)-D_m(0)))|\le1/2+o(1)$. Average this inequality over the remote pairs to conclude. No distribution estimate on the actual remote phases is needed for this direction.

The outstanding task is an upper bound below $.60$ for one of the actual averages (1) along unbounded scales. Disjointness of the integer lists alone gives no independence of their divisor sums.

## 6. A finite comparison on 518 disjoint intervals

Run `python3 -B experiments/paired_disjoint.py` for the [exact check](experiments/paired_disjoint.py). It uses the finite strict pair at $m=23$, $X=2^{22}$, $G=3684$, $K=4194314$, with $n=3573548$, $j=0$. For this example set $P=7$, $H=140$, $N=128$. These are finite choices. Here $\Pi=210$ divides $3H$ and the 518 interval starts are at least 96 apart. The sieve identity and disjointness are checked directly. We use explicit finite errors in place of the asymptotic estimates of Sections 2 and 3.

At $L=22$ the two bounds on (1) are incompatible with avoidance.

| Reference $i$ | Certified upper bound on observed $C_i$ | Certified lower bound if all tested times avoid |
|---:|---:|---:|
| 0 | .361 | .924 |
| 1 | .317 | .921 |

To reproduce the certificates put $y_r=D_L(2r)-D_m(i)$ and $z_r=D_{48}(2r)-D_{48}(i)$. All extra slots through 48 still use disjoint intervals. By (3), avoidance implies
$$
           \|z_r\|\le E=4\big((14/1024)8^{-6}+3X2^{-48}\big),
$$
using $j=0$, $0\le V(t)\le t$, and the geometric bound for the tail beyond 48. Thus $\|y_r\|\le\min(1/2,\|y_r-z_r\|+E)$ under avoidance. Apply
$$
        1-20\|y\|^2\le\cos(2\pi y)\le1-8\|y\|^2
$$
to get the two columns by integer arithmetic on dyadics. The lower bound uses $\pi^2<10$ and the upper bound uses concavity of sine on $[0,\pi/2]$.

The verifier also tests $L=16$ and $23$. At 16 the same lower estimate is negative, so this finite averaging argument loses its separation there. The direct inequality $\|z_r\|\le E$ fails for all 128 pairs for both references. Independent full readings give a hit at each reference start and at least one in each remote pair. These examples do not establish (8) for the actual series at unbounded scales.
