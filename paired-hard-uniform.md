# A uniform bound for an alternating sum with sharp endpoints

We improve the [bound from smooth cutoffs](paired-smooth-short.md#5-a-uniform-bound-with-sharp-endpoints)
by working with the endpoints directly. The main estimate uses two
additive coordinates of a reciprocal, one modulo an integer and one
on the real line. Close sums must agree exactly or be separated by
a multiple of the modulus after clearing denominators. This saves
a power of a large prime factor in a high moment.

## 1. Result and reduction to a divisor sum

Keep the [disjoint progression](paired-disjoint.md), including the
strict pair, the original signs and the odd pairing. Write
$$
 m=\lfloor\log_2 X\rfloor+1,\qquad P=m/10,\qquad
 h=6H=X^{\rho+o(1)},\qquad \rho=.1/\ln2,\qquad N=\lfloor X^{.8}\rfloor .
$$
For every integer interval $[a_0,b_0)\subset[0,3N]$ and either
reference $i=0,1$ put
$$
 \begin{aligned}
 E&=\sum_{a_0\le r<b_0}(-1)^r
   \big((D_m(2r)-D_\infty(2r))-(D_m(i)-D_\infty(i))\big),\\
 A&=\sum_{a_0\le r<b_0}(-1)^r
                \operatorname{ctr}(D_m(2r)-D_m(i)).
 \end{aligned}
$$
Here $\operatorname{ctr}$ selects the representative in $[-1/2,1/2)$.
The product $2^m A$ is an integer.

**Theorem.** Uniformly over all the allowed parameters and starts,
for every $\epsilon>0$,
$$
                            |E|\ll_\epsilon m^{2/3+\epsilon}.       \tag{1}
$$
The bound is unconditional and there is no averaging in $r$.
It applies to $A$ under rationality of $S$, since then $A=E$
at all sufficiently large scales. It also applies under avoidance
of the five forbidden-output tests at all involved starts through
$m+2$ further times, by the
[local estimate](paired-smooth-alternating.md#1-bounds).
We do not know how to show that the actual labels violate (1).

The reference costs $O(1)$ by uniform truncation. As in the
[linear expansion](paired-alternating.md#2-linear-expansion), each
other slot has argument $v=a+hr$ with $2X<v<4X$, retaining the
first $3m$ slots after the truncation. Each sign has summable
geometric weights and the subsequent slots cost $O(N2^{-3m})$.
For these arguments
$$
 V(v)=vF_P(v)-\mathbf1_{(v,\Pi)=1}
      -v\prod_{\substack{p\mid h\\p\mid v}}(1-1/p)
               \sum_{\substack{d\mid v\\(d,h)=1}}\frac{\mu(d)}d .
$$
The small prime factors are constant in $r$. After normalization
by $2^m$, the affine terms cost $O(1)$ in the alternating sum,
and partial summation removes the bounded increasing factor
$v/2^m$ in the last term. Translating $r$ and adjusting $a$, it
therefore suffices to prove (1) for
$$
 \sum_{\substack{d>1\\(d,h)=1}}\frac{\mu(d)}d S_d,\qquad
 S_d=\sum_{r=0}^{M-1}(-1)^r\mathbf1_{d\mid a+hr},
 \qquad 0\le M\le3N,\quad 2X\le a\le a+hM\le4X.                   \tag{2}
$$
We have $|S_d|\le1$ since $d$ is odd. The terms with
$d>X^{.81}$ contribute $O(X^{-.01+o(1)})$ by the divisor bound
on the $M$ arguments.

## 2. Divisors with few available primes

Fix $2/3<\alpha<1$ and
$$
 Z=\exp(m^\alpha),\qquad
 0<\delta<3\alpha-2,\qquad K>4/\delta
$$
with $K$ integral. Take a sufficiently small fixed
$0<\beta<\min(1/(100K),.001)$.
In a dyadic block $D\le d<2D$ cut off at $X^{.81}$ call the primes
in $[Z,D^\beta]$ available. We show that the total cost in (2)
of squarefree $d$ with fewer than $K$ available prime factors
is $O_{\alpha,\delta,K,\beta}(m^\alpha(\ln m)^{K+1})$.

For $D^\beta<Z$ use the bound $O(1)$ per block. Otherwise write
$d=s v$, where $s$ is the product of all the available primes in $d$,
so $s\le D^{.01}$. Put $Y=D/s$. The integer $v$ avoids
$$
        \mathcal P=\{p\le P\}\cup\{Z\le p\le D^\beta\},
$$
where only primes are used. We need the upper bound
$$
    \#\{Y\le v<2Y:p\nmid v\ \text{for every }p\in\mathcal P\}
                  \ll_\beta \frac{Y\ln Z}{\ln P\ln D}.           \tag{3}
$$
Indeed the [elementary upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
at $z=Y^{1/6}$ gives $O(Y/J+z^4)$, with
$$
 J=\sum_{\substack{l\le z\\p\mid l\Rightarrow p\in\mathcal P}}
                              \frac{\mu^2(l)}{\varphi(l)} .
$$
The same proof applies by restricting the auxiliary weights $y_l$
there to this support. The unrestricted product is
$\prod_{p\in\mathcal P}(1-1/p)^{-1}\gg_\beta\ln P\ln D/\ln Z$
by Mertens' theorem. Under its normalized weights, the expectation
of $\ln l$ is $\sum_{p\in\mathcal P}(\ln p)/p\ll\beta\ln D$
by the prime counting upper bound, since $P<Z\le D^\beta$.
As $\ln z\ge .99(\ln D)/6$, choosing $\beta$ small enough retains
at least half the product in $J$ by Markov's inequality. This gives (3).

Sum (3) with weight $1/D$ over the choices of $s$. Their reciprocal
sum is $O_K((\ln m)^K)$ by Mertens' theorem. The bound for the
discarded part follows by summing $1/\ln D$ over the remaining
dyadic blocks. This exclusion takes place **before** introducing
any Fourier frequencies.

## 3. Two endpoint phases and the choice of one prime

For odd $d$ coprime to $h$ the exact Fourier expansion of $S_d$ is
$$
 S_d=\frac1d\sum_{\substack{-d\le j<d\\j\ {\rm odd}}}
 e\left(\frac{ja\overline{2h}}d\right)
       \frac{1-e(jM/(2d))}{1-e(j/(2d))},\qquad
             e(x)=\exp(2\pi i x).
$$
Indeed in the divisibility test use the frequencies $l=0,\ldots,d-1$
on $r+a\bar h$, and set $j=2l-d$. Inverses are taken modulo the
denominator. By reciprocity put
$$
        F(a')=e\left(-\frac{ja'\bar d}{2h}+\frac{ja'}{2hd}\right).
                                                                    \tag{4}
$$
The exponential times the numerator is $F(a)-(-1)^M F(a+hM)$.
Indeed $F(a)=e(ja\overline{2h}/d)$ and $\bar d$ modulo $2h$
is odd, so $F(a+hM)/F(a)=(-1)^M e(jM/(2d))$.
The remaining weight in (2) is
$1/(d^2(1-e(j/(2d))))$, of supremum and total variation
$O(1/(D|j|))$ on the part of the block with $|j|\le d$.
This follows by differentiation and $|1-e(j/(2d))|\gg |j|/d$.
The exact endpoint restrictions in $j$ amount to cutting the
$d$ interval further. It will suffice to bound the sum of (4)
times $\mu(d)$ on arbitrary subintervals.

Fix $D,j,a'$ and set
$$
 g=(ja',2h),\quad q=2h/g,\quad b=-ja'/g,\quad
 T=\frac{|ja'|}{2hD},\quad Q=qT .
$$
Here $(b,q)=1$, and $X^{.04}\le T\le Q\ll X$ for large $X$ since
$D\le X^{.81}$ and $1\le |j|\le 2D$. We interpret the modular
coordinate as zero when $q=1$.
For each dyadic $U$ call the available primes in $[U,2U)$ good if
$$
                   \left\|\frac{\ln Q}{2\ln U}\right\|
                                     \ge m^{-\delta},             \tag{5}
$$
where the norm denotes distance to an integer.

The reciprocal sum of the other available primes is
$O(m^{-\delta}\ln m)$. To verify this, write $R=(\ln Q)/2\asymp m$.
On all these blocks $R/\ln U>1$ for large $X$, since
$U\le D^\beta$ and $\beta<.001$. If it lies within $m^{-\delta}$
of $n$, then $1\le n\ll m^{1-\alpha}$ and the interval of possible
$\ln U$ has length $O(R m^{-\delta}/n^2)$. Each dyadic interval
has prime reciprocal sum $O(1/\ln U)=O(n/R)$ by the prime counting
upper bound. Summing gives
$O(m^{1-2\alpha}+m^{-\delta}\ln m)$, as needed since
$\delta<3\alpha-2<2\alpha-1$.

Among the retained $d$ those with no good prime now have at least
$K$ of the other available primes. Their count is
$O_K(D(m^{-\delta}\ln m)^K)$ by counting multiples of their
products. Even after the Fourier cost $\sum_{1\le |j|\le 2D}1/|j|
\ll m$ and the $O(m)$ blocks, their contribution is $o(1)$.
This second exclusion is allowed to depend on the frequency.

For the rest, write $d=pv$ with $p$ a good prime. Write $\omega_0$
and $\omega_1$ for counts of distinct available and good prime
factors, respectively. Using all possible choices of $p$ gives
the coefficient
$$
        -\mathbf1_{p\ {\rm good}}\,
        \frac{\mu(v)\mathbf1_{(v,h)=1}\mathbf1_{\omega_0(v)\ge K-1}}
                                      {1+\omega_1(v)}             \tag{6}
$$
when $p\nmid v$. Indeed $p>p_*$ for large $X$, and the denominator
is precisely the number of good primes in $d$. The restriction
$p\nmid v$ can be removed at cost $O(D/Z)$ in the unweighted
phase sum, by counting multiples of $p^2$.
Thus (6) separates into two bounded coefficients. The inverse
phase for $d=pv$ also separates as a bilinear pairing, which we
estimate next.

## 4. A double large sieve for two reciprocal coordinates

Fix a good dyadic $U$ and put $V=D/U$, so $UV=D$ exactly.
For now allow arbitrary coefficients $|\lambda_u|,|\nu_v|\le1$
on integers $U\le u<2U$, $V/2\le v\le2V$, respectively, supported
on integers coprime to $h$. In particular all their prime factors
are larger than $P$. We bound
$$
 B=\sum_{u,v}\lambda_u\nu_v\,
    e\left(\frac{b\bar u\bar v}{q}
                     \ \pm T\,\frac Uu\frac Vv\right),             \tag{7}
$$
where inverses are now modulo $q$. The sign is arbitrary.
Here $\ln U\gg m^\alpha$, $\ln V\gg m^\alpha$ because
$Z/2\le U\le D^\beta$. Choose
$$
         k=\left\lceil\frac{\ln Q}{2\ln U}\right\rceil,\qquad
         l=\left\lceil\frac{\ln Q}{2\ln V}\right\rceil .
$$
Both are positive integers $O(m^{1-\alpha})$.

For an ordered $k$-tuple $\mathbf u$ from the first support and
an ordered $l$-tuple $\mathbf v$ from the second, define
$$
 \begin{aligned}
    x&=\sum_i U/u_i,& r&=\sum_i\bar u_i\bmod q,\\
    y&=\sum_i V/v_i,& s&=\sum_i\bar v_i\bmod q .
 \end{aligned}
$$
Two uses of Hölder's inequality give
$$
 \left|\frac B{UV}\right|^{kl}
 \le \frac{C^{kl}}{U^kV^l}
       \left|\sum_{\mathbf u,\mathbf v}
           A_{\mathbf u}B_{\mathbf v}
           e\left(\frac{brs}q\ \pm Txy\right)\right|              \tag{8}
$$
for some coefficients bounded by one and an absolute $C$.
In detail, bound $|B|^k$ by $(C_0 V)^{k-1}$ times the sum over
$v$ of the $k$-th powers of the moduli of the inner sums.
For each $v$ replace the modulus power by a unit factor times
the ordinary $k$-th power and expand over $\mathbf u$. Next raise
the bound to $l$, using Hölder over $\mathbf u$ at cost
$(C_0 U)^{k(l-1)}$ and repeating the same procedure for the
inner sum over $v$. The phase in (8) follows by bilinearity.

Set $T'=8Tkl$, $J=\lceil T'\rceil$. Assign cells by
$$
       x/(2k)=(a_1+\xi)/J,\qquad y/(4l)=(a_2+\eta)/T',
                   \qquad 0\le \xi,\eta<1 .
$$
The integers $a_1,a_2$ lie in $[0,J)$ since $x\le k,\ y\le2l$. Let $E_U$ be the sum of squared tuple
counts in cells $(r,a_1)$ and $E_V$ the corresponding sum for
$(s,a_2)$. Then the absolute sum on the right of (8) is at most
$$
                          C_1\sqrt{qJ E_U E_V}.                    \tag{9}
$$
Indeed $Txy=(a_1+\xi)(a_2+\eta)/J$. Expand the three factors
$e(\pm a_1\eta/J), e(\pm a_2\xi/J), e(\pm\xi\eta/J)$ into their
Taylor series. The sum of the
absolute coefficients is at most $\exp(6\pi)$, and the powers of
$a_1/J,a_2/J,\xi,\eta$ are separated factors of modulus at most one.
For each term sum the new coefficients in their cells.
The matrix $e(brs/q\pm a_1a_2/J)$ has operator norm $\sqrt{qJ}$ by
orthogonality since $(b,q)=1$. The squared Euclidean norms of
the cell coefficients are bounded by $E_U,E_V$, giving (9).

## 5. Energy from spacing and exact equality

For the first support put $z=\sum_i1/u_i$. In each cell,
the $z$ values lie in an interval of length at most
$2k/(JU)\le1/(TU)$. Two distinct values in the same cell
are at distance at least $q/(2U)^{2k}$. Indeed clearing all
$2k$ denominators gives a nonzero integer divisible by $q$
since the sums of inverses agree modulo $q$. Thus each cell
contains at most
$$
                          1+\frac{4^k U^{2k-1}}Q                 \tag{10}
$$
distinct values. For the second support the same bound holds
with $l,V$ since $4l/(T'V)\le1/(TV)$.

The number of pairs with **exactly equal** $z$ values on the first
support is at most
$$
                        U^k\exp(O(k^2\ln m)).                    \tag{11}
$$
Every prime in the product of the $2k$ denominators then divides
at least two of them. Otherwise, after clearing all denominators,
just one term survives modulo that prime. In particular the
product is squarefull. With $d_{2k}(n)$ counting ordered factorizations
into $2k$ positive integers, sum $d_{2k}(n)$ over these squarefull
products through $(2U)^{2k}$. Majorizing by $(2U)^k/\sqrt n$
times the summand and retaining the prime restrictions gives
$$
 (2U)^k\prod_{P<p\le 2U}
   \left(1+\sum_{j\ge2}\binom{2k+j-1}{j}p^{-j/2}\right).
$$
The sum at each prime is $O(k^2/p)$ since successive terms for
$j\ge2$ have ratio $O(k/\sqrt P)=o(1)$.
Mertens' theorem gives (11). This applies to $V,l$ as well.

By Cauchy–Schwarz in each cell, (10) times (11) bounds $E_U$.
If $t_U=\ln Q/(2\ln U)$ then
$$
 \frac{E_U}{U^{2k}}
 \le \exp(O(k^2\ln m))
           \left(U^{-k}+\frac{U^{k-1}}Q\right)
 \le Q^{-1/2}\exp(O(k^2\ln m))\,U^{-\|t_U\|}.                   \tag{12}
$$
Indeed $k=\lceil t_U\rceil$, so the two exponents saved beyond
$Q^{-1/2}$ are $k-t_U$ and $1+t_U-k$. For the second support
we only need the bound $E_V/V^{2l}\le Q^{-1/2}\exp(O(l^2\ln m))$
obtained in the same way.

As $qJ\ll Qkl$, (8), (9) and (12) imply
$$
       \left|\frac B{UV}\right|^{kl}
          \le \exp\left(O((k^2+l^2)\ln m)
                               -\tfrac12\|t_U\|\ln U\right).
$$
The negative term has magnitude $\gg m^{\alpha-\delta}$ by (5),
whereas $(k^2+l^2)\ln m=O(m^{2-2\alpha}\ln m)$.
Since $\delta<3\alpha-2$, taking roots gives, for some $c_0>0$,
$$
             |B|\le D\exp(-c_0 m^{3\alpha-2-\delta}).             \tag{13}
$$

## 6. Returning to the endpoints

For (6) take $u=p$ prime in the fixed good block.
The second support is automatically within $[V/2,2V]$ if
$D\le pv<2D$. To impose any desired subinterval of that product
range in (7), let $a_1,b_1$ be its first and last integers,
omitting empty cases. Use a smooth cutoff in $x=\ln(uv/D)$
equal to one for $a_1\le D\exp x\le b_1$ and zero outside
$[a_1-1/2,b_1+1/2]$ in the product variable. It can be made
by two fixed smooth transitions in $D\exp x$, of width $1/2$.
Its $L^1$ norm and the $L^1$ norm of its derivative are bounded,
and its second derivative has $L^1$ norm $O(D)$. The Fourier
transform has $L^1$ norm $O(\ln(2D))$ by integrating
$O(\min(1,1/|\xi|,D/|\xi|^2))$. Fourier inversion therefore
imposes the restriction at cost $O(\ln(2D))$, since the extra
phase $e(\xi\ln(uv/D))$ separates into two coefficients of
modulus one. Estimate (13) applies uniformly to them.

Thus for each $j$ and endpoint the unweighted Möbius phase
sum on the part with a good prime is bounded on all subintervals
by
$$
        O\left(D/Z + D m^2\exp(-c_0 m^{3\alpha-2-\delta})\right),
$$
including the cost of allowing $p\mid v$ and summing the dyadic
prime blocks. The phase in (7) agrees with (4) because $UV=D$
and the sign is the sign of $j$. Partial summation with the
weight from Section 3 and summation over $j,D$ cost only further
fixed powers of $m$ after canceling $D$. This part is $o(1)$.

The contributions with no good prime after the first exclusion
also cost $o(1)$ by Section 3. The first exclusion cost
$O(m^\alpha(\ln m)^{K+1})$ in total. Taking $\alpha$ strictly
between $2/3$ and $\min(1,2/3+\epsilon)$ proves (1).
