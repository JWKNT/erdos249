# Even–odd discrepancies on the full progression

The [product construction](paired-product-discrepancy.md) gives many
distinct frequencies close to the alternating frequency. Most products
avoid a zero of the length-$N$ geometric sum, even allowing the small
numerator in the construction to be chosen afterwards. We can therefore
combine the frequencies in mean square at the **original fixed length**
on every sufficiently large scale.

## 1. Result for the omitted phases

Keep the strict odd pair, controlled gap, arbitrary admissible auxiliary
prime, $I,t,h_0=3H,Y=X2^{-L},B=\ln m,N=\lfloor X^{.8}\rfloor$ and
$U_t(r)=e(D_L(2r)-D_\infty(2r))$ of
[the product test](paired-product-discrepancy.md#1-statements),
where $e(x)=\exp(2\pi i x)$. Put
$$
                 S_U(t)=\sum_{r=N}^{2N-1}(-1)^r U_t(r).
$$
For every fixed $0<\sigma<(1-.1/\ln2)/2$ we have unconditionally
$$
 \left(\frac1{|I|}\sum_{t\in I}|S_U(t)|^2\right)^{1/2}
       \ge \exp\left(\left(\frac{\sigma\ln2}{8}-o(1)\right)
                               \frac m{\sqrt B}\right).            \tag{1}
$$
At $X^{1-o(1)}$ distinct starts the same lower bound holds for
$|S_U(t)|$, allowing a change in the $o(1)$. In particular every fixed
constant below $(\ln2-.1)/16$ works in the exponent for both conclusions.
The same assertions hold with $D_{L+3m}$ replacing $D_\infty$, since
the total change is $O(NY2^{-3m})=o(1)$ by $V(a)\le a$.

## 2. Counting usable products

Fix $\max(.8,2\sigma)<\zeta<1-.1/\ln2$ and set
$$
 k=\left\lfloor\frac{\sigma(\ln2)m}B\right\rfloor,\qquad
 Z=\lfloor X^\zeta\rfloor .
$$
Use the pool of primes from [Section 2 of the product construction](paired-product-discrepancy.md#2-a-fourier-coefficient-close-to-the-alternating-frequency),
in $[Y/40,(1+\eta)Y/40]$ after the specified exclusions. Its size
$J$ is $\asymp Y/B$. Let $\mathcal D$ be the set of products of $k$
distinct members. Each product is odd and has size $X^{\sigma+o(1)}$.
Since $\ln(Y/m)=\sqrt B/4+O(1)$,
$$
         \ln|\mathcal D|=\ln\binom Jk
                =k\ln(J/k)+O(k)=k\sqrt B/4+O(k).                \tag{2}
$$

Call $d$ bad if **some** positive odd $a\le\exp(.05k)$ with $(a,d)=1$
satisfies
$$
                    \|aN/(2d)\|\le\exp(-.2k),                    \tag{3}
$$
where the norm is distance to the nearest integer. We prove that
only $o(|\mathcal D|)$ products are bad.

Choose $k-j$ primes first, with $j=\lfloor .02k/B\rfloor$, and let
$d_0$ be their product. Complete this to $d=d_0u$ using $j$ other
primes. Each completion has $u\le\exp(.03k)$ for large scales. If
(3) holds, an integer $n$ gives
$$
             \left|\frac{N}{2d_0}-\frac{un}{a}\right|
                       \le u\exp(-.2k)\le\exp(-.17k).
$$
All the fractions $un/a$ coming from bad completions coincide, since
distinct reduced fractions with denominators at most $\exp(.05k)$
are separated by at least $\exp(-.1k)$. Their common reduced numerator
is positive, since $d_0\le X^{\sigma+o(1)}=o(N)$, and is at most
$O(N\exp(.05k))$. Every such $u$ divides it because $(a,u)=1$.
It has at most $O(m/B)$ distinct prime factors in the pool. Thus the
fraction of bad completions is at most
$$
             \binom{\lfloor C m/B\rfloor}{j}
                   \bigg/\binom{J-k+j}{j}=o(1)
$$
for a suitable constant $C$, by $m/(BJ)\to0$ and $j\to\infty$.
Averaging the uniform bound over the initial choices proves the claim,
since each product has the same number of representations.

## 3. Many frequencies at the same start

We use the length-$Z$ version of the Fourier coefficient bound in
[Section 8 of the product construction](paired-product-discrepancy.md#8-larger-products-with-the-linear-factors-retained).
For each $d\in\mathcal D$, on at least $X\exp(-o(k))$ starts
$t\in[2.57X,2.62X]$ there is an odd $1\le a\le\exp(.05k)$ coprime
to $d$ such that, with $\alpha=1/2+a/(2d)$,
$$
  \left|\frac1Z\sum_{z=0}^{Z-1}U_t(N+z)e(-\alpha z)\right|
                                \ge \exp(-O(k))/d .               \tag{4}
$$
Only the indicated weaker size is needed. The loss $\exp(o(k))$ in
the number of starts follows directly from the construction. The
prescriptions on the small primes in
[its Section 3](paired-product-discrepancy.md#3-choice-of-the-small-prime-factors)
cost $\exp(O(B^{C_0}))$ for a fixed $C_0$, followed by a fixed positive
proportion of the remaining residue classes. In each such class
[Section 4](paired-product-discrepancy.md#4-simultaneously-large-local-factors)
gives a fixed positive measure of real parameters and then a fixed
positive fraction of the grid points. These estimates are uniform
in the selected product.

Discard the bad products before counting pairs $(t,d)$ satisfying (4).
There are at least $X|\mathcal D|\exp(-o(k))$ such pairs. Since the
number of possible starts is $O(X)$, at least $X\exp(-o(k))$ starts
each have at least $|\mathcal D|\exp(-o(k))$ products satisfying (4).
Indeed discard starts with fewer than half the average number of such
products and use the trivial upper bound $|\mathcal D|$ at each
remaining start.

## 4. Sliding a full sum

Fix a start $t$ retained in Section 3. Write $f(v)=U_t(N+v)$ and
$t_z=t+2h_0 z$. For $0\le z<Z$, all these $t_z$ belong to $I$,
since $H Z=X^{\zeta+.1/\ln2+o(1)}=o(X)$. The translation advances
the progression index by $2z$ while keeping the offset $j$ of the
disjoint test fixed. Thus
$$
              S_U(t_z)=(-1)^N\sum_{r=0}^{N-1}(-1)^r f(z+r).
$$
On every subinterval of either $[0,N)$ or $[Z,Z+N)$ we have
$$
                     \left|\sum_v(-1)^v f(v)\right|\le X^{o(1)}.  \tag{5}
$$
Apply the [smooth-class estimate](paired-smooth-means.md#1-bounds)
at modulus two, with the start changed to $t+2h_0Z$ for the second
interval. Singletons satisfy the bound directly.

For every frequency selected in (4),
$$
 \begin{aligned}
 \frac1Z\sum_{z=0}^{Z-1} S_U(t_z)e(-\alpha z)
   &=(-1)^N
        \left(\sum_{r=0}^{N-1}(-1)^r e(\alpha r)\right)
        \left(\frac1Z\sum_{v=0}^{Z-1} f(v)e(-\alpha v)\right)\\
   &\hspace{12mm}+O(N X^{o(1)}/Z).                              \tag{6}
 \end{aligned}
$$
Indeed, after changing $v=z+r$, replace the range $[r,Z+r)$ by
$[0,Z)$. Sum the end errors first over $r$ for each end index $v$.
At the lower end $0\le v<N-1$, $r$ runs from $v+1$ to $N-1$.
At the upper end $Z\le v<Z+N-1$, $r$ runs from $v-Z+1$ to $N-1$.
The geometric sums over $r$ give two terms, each divided by
$1-e(\alpha-1/2)$.
Write $\beta=\alpha-1/2=a/(2d)$. Multiplication by $e(-\alpha v)$
leaves, up to unit factors independent of $v$, the weights $(-1)^v$
and $(-1)^v e(-\beta v)$ in these two terms. By (5) and partial
summation their sums against $f(v)$ at each end are bounded by
$O((1+N\beta)X^{o(1)})$. Since $0<\beta=o(1)$ and $N\beta\gg N/d\to\infty$,
division by $|1-e(\beta)|\gg\beta$ costs at most $O(NX^{o(1)})$
in total before normalizing by $Z$. This proves (6).

As $d$ was not bad, the modulus of the first sum on the right of (6) is
$$
           \frac{|1-e(N\beta)|}{|1-e(\beta)|}
                       \gg d\exp(-.25k).
$$
By (4) the main term in (6) therefore has modulus at least
$\exp(-O(k))$. The error is $X^{.8-\zeta+o(1)}$, negligible since
$k=o(m)$. We obtain
$$
            \left|\frac1Z\sum_{z=0}^{Z-1} S_U(t_z)e(-\alpha z)\right|
                                    \ge\exp(-O(k)).                \tag{7}
$$

## 5. Combining the frequencies

Use one selected frequency per retained product at this $t$.
Since $a$ and $d$ are odd and coprime, the fraction
$\alpha=((d+a)/2)/d$ is reduced. Thus the frequencies from distinct
products are distinct and separated modulo one by at least
$X^{-2\sigma-o(1)}$. The [additive large sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
in its direct form therefore gives
$$
 \sum_{\alpha}
 \left|\frac1Z\sum_{z=0}^{Z-1} S_U(t_z)e(-\alpha z)\right|^2
              \ll \frac1Z\sum_{z=0}^{Z-1}|S_U(t_z)|^2 ,
$$
because $X^{2\sigma+o(1)}=o(Z)$. Equations (2) and (7) give the lower
bound $\exp(k\sqrt B/4-O(k))$ for the left hand side.

Finally sum over the $X\exp(-o(k))$ or more retained starts $t$.
Each $t_z$ occurs at most $Z$ times in the double sum since $t$ is
determined by $t_z$ and $z$. We conclude that
$$
       \frac1{|I|}\sum_{s\in I}|S_U(s)|^2
                  \ge \exp(k\sqrt B/4-O(k)).
$$
This proves (1). The [smooth-class upper bound](paired-smooth-means.md#1-bounds)
gives $|S_U(s)|\le X^{o(1)}$ uniformly. Discarding terms below half
the mean square leaves at least $X^{1-o(1)}$ starts and proves the
second claim.

## 6. Transfer by comparing the two ends

Write $S_A(t)=\sum_{r=N}^{2N-1}(-1)^r A_t(r)$ for the same sum
of the actual phases $A_t(r)=e(D_L(2r))$. For every fixed
$0<\sigma<(1-.1/\ln2)/2$, unconditionally, at every large scale either

* at $X^{1-o(1)}$ starts in $I$,
  $|S_A(t)|\ge\exp((\sigma\ln2/8-o(1))m/\sqrt B)$, or
* for each reference $i$ separately, at least $X^{1-\sigma-o(1)}$
  starts in $I$ satisfy $C_i\le .8$.

Under rationality the first assertion holds and the second is
impossible by the [omitted-prime estimate](paired-poisson.md).
To keep the exponent $1-\sigma$ in the second assertion we compare
only two short pieces at the ends of each sum.

Put $T=\lceil m\max_{d\in\mathcal D}d\rceil=X^{\sigma+o(1)}=o(N)$.
For $1\le l\le T$ and $s$ with both starts in $I$, write
$$
             B_l(s)=S_U(s)-(-1)^l S_U(s+2h_0 l).
$$
Repeat (7) for $B_l(t_z)$ in place of $S_U(t_z)$. The left-hand
coefficient before taking its modulus is the old coefficient times
$1-e(l\beta)$, up to $O(TX^{o(1)}/Z)$. This follows by shifting the
summation interval in $z$ by $l$ and using the uniform bound for $S_U$.
All the shifted arguments still lie in $I$. The mean of
$|1-e(l\beta)|^2$ over $1\le l\le T$ is $2+o(1)$ uniformly since
$T\beta\ge m/2$ and $\beta=o(1)$. Thus the new coefficient has
mean square over $l$ at least $\exp(-O(k))$.


Average the large sieve inequality in Section 5 over $l$, then
sum over $t$ as there. For some **fixed** $l\le T$ this gives
$$
    \sum_{s\in I'} |B_l(s)|^2\ge X\exp(k\sqrt B/4-O(k)),
    \qquad I'=[2.57X,2.63X]\cap\mathbb Z .
$$
Indeed all $t_z$ used in the sum belong to $I'$. By (5) applied
at the two starts, $|B_l|\le X^{o(1)}$. Thus there is a set
$\mathcal B\subset I'$ of $X^{1-o(1)}$ starts with
$|B_l|\ge\exp(k\sqrt B/8-O(k))$.

For this $l$, cancellation of the common terms leaves just the
two ends
$$
 B_l(s)=\left(\sum_{N\le r<N+l}-\sum_{2N\le r<2N+l}\right)
                  (-1)^r U_s(r).
$$
The same identity applies to $A$. Let $\mathcal R$ consist of these
two sets of indices together with $\{N+\lfloor jN/64\rfloor:0\le j\le64\}$.
For $s\in\mathcal B$ and either reference $i$, consider the tests
$$
               C_i(s+(2r-i)h_0+b)>.8
                 \qquad(r\in\mathcal R,\ 0\le b<m).
$$
They lie in $I$ since $Nh_0=o(X)$. If they all pass,
$e(D_\infty(2r;s))$ is within $O(2^{-m})$ of a common unit
factor for all $r$ at the two ends.

Indeed compare adjacent grid points and compare each end index
with the nearest grid endpoint. The compared indices differ by
at most $N/32$. The [two-index comparison](paired-second-order.md#6-counting-starts-below-the-leading-constant)
gives the claimed error for each comparison since all $m$ tests
pass. The argument also covers indices beyond $2N$, as it uses
only the separation bound and membership of the translated starts
in $I$. At most 66 comparisons suffice between any two end indices.

Consequently
$$
 |S_A(s)|+|S_A(s+2h_0l)|\ge |B_l(s)|-O(l2^{-m})
$$
whenever either reference passes all its tests. If at least
half of $\mathcal B$ do so, the first assertion follows, since
a given start occurs at most twice on the left. Otherwise each
reference separately has a failure at half or more of $\mathcal B$.
For fixed $r,b,i$ the translation of $s$ in the test is injective,
and $m|\mathcal R|\le X^{\sigma+o(1)}$. This proves the second
assertion.
