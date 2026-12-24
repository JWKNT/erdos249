# A smooth grid with prescribed spacing

Put
$$
 B=\ln L,\qquad T=\exp(B^{1.32}),\qquad H=T^{.99},\qquad
 V=\operatorname{lcm}(1,\ldots,\lfloor .001L\rfloor).
$$
Fix an integer $k\ge1$ and $0<\lambda\le1$. For all sufficiently
large $L$, take any $0\le x_1<\cdots<x_k\le1$ with successive
gaps at least $\lambda$ and any prime $p_*>2k$. There are integers
$$
         h_i\in I_i=[T(1+x_i),T(1+x_i)+H]\qquad(1\le i\le k)
$$
such that **all** the $h_i$ and $h_j-h_i$ for $i<j$ divide $V$
and none is divisible by $p_*$. The threshold depends only on
$k,\lambda$. In particular
$$
       h_j-h_i=T(x_j-x_i)(1+O_\lambda(T^{-.01})).
$$

We use a weight counting products of primes with one free
integer factor. For simultaneous conditions on pairwise
differences, an ordinary Fourier bound on short intervals suffices.

## 1. The weight

Set $c=\lambda/2$, let $s$ be the least even integer at least
$2B^{.32}$ and use the prime interval
$\mathcal P=(T^a,T^b]\cap\{\text{primes}\}$ with
$$
       a=(1-1/s)/s,\qquad b=(1-1/(2s))/s .
$$
Let $w(m)$ count ordered factorizations
$m=p_1\cdots p_s r$ with all $p_i\in\mathcal P$ and $r$ a positive
integer. Repetition is allowed. For $cT/2\le m\le5T$ the free factor
lies in
$$
 \mathcal R=[T^{1/(3s)},6T^{1/s}]\subset [L^{.15},L^{.6}]
$$
since $(c/2)T^{1/(2s)}\le r\le5T^{1/s}$ and
$(\ln T)/s=(1/2+o(1))B$. Thus every prime factor of $m$ with
$w(m)>0$ is at most $L^{.6}$. Put
$$
  D_0=\exp(B^{.325}),\quad R=\exp(B^{.34}),\quad
  \mu=\left(\sum_{p\in\mathcal P}\frac1p\right)^s.
$$
We have $0\le w(m)\le D_0$ in this range. Indeed any integer
through $5T$ has at most $2s$ distinct prime factors from
$\mathcal P$, and $(2s)^s\le D_0$ eventually. Also
$D_0^{-1}\le\mu\le1$, since Mertens' estimate for prime
reciprocals gives
$$
   \sum_{p\in\mathcal P}\frac1p
      =\ln(b/a)+O(1/\ln(T^a))\sim 1/(2s).
$$

We prove, uniformly over intervals $I\subset[cT,4T]$ of
length at most $3H$, that
$$
   \sup_{\alpha\in\mathbb R}
     \left|\sum_{m\in I\cap\mathbb Z}
                 (w(m)-\mu)e(\alpha m)\right|
         \le H\exp(-B^{.33}),\qquad e(z)=\exp(2\pi i z).       \tag{1}
$$
Throughout the proof the fixed $c$ may enter implied constants.

## 2. Frequencies away from small denominators

Write $Z=\ln T$. By Dirichlet approximation choose coprime
$u,q$ with $1\le q\le\lfloor T^{.97}\rfloor$ and
$$
  |\alpha-u/q|\le1/(q\lfloor T^{.97}\rfloor)\le1/q^2.
$$
First suppose $q>R$. The unweighted exponential sum is
$O(q)$ by the geometric series. In the weighted sum write
$m=vn$, with $v$ the product of the first $s/2$ primes,
$n$ the product of the other primes times $r$. In dyadic
ranges $v\asymp M$, $n\asymp N$ the coefficients on each
variable are at most $D_0$ by the counting bound above.
We may assume $MN\asymp_c T$ and $T^{.4}\le M,N\le T^{.6}$.

Apply Cauchy–Schwarz in $v$ and expand the square of the
$n$ sum. For fixed $n,n'$ with both $vn,vn'\in I$ we have
$|n-n'|\ll H/M$, and the possible $v$ lie in an interval of
length $O(H/N)$. Thus the dyadic contribution $S_{M,N}$ satisfies
$$
 \begin{aligned}
 |S_{M,N}|^2
 &\ll D_0^4 MN\left(\frac HN+
        \sum_{1\le d\ll H/M}\min(H/N,\|\alpha d\|^{-1})\right)\\
 &\ll D_0^4 MN\left(\frac HN+
         \left(1+\frac{H}{Mq}\right)(H/N+qZ)\right).
 \end{aligned}
$$
For the last step divide the $d$ range into blocks of length
$\lfloor q/2\rfloor$. The points in each block are separated
modulo one by at least $1/(2q)$ by the rational approximation.
Dividing by $H^2$ gives $O(D_0^4(R^{-1}+T^{-.01}Z))$.
After taking square roots and summing over $O(Z^2)$ rectangles
this proves (1), since $B^{.34}$ dominates both $B^{.33}$
and $\ln D_0$.

## 3. Small denominators

Suppose $q\le R$ and put $\beta=\alpha-u/q$. Smooth the indicator
of $I$ by convolution with a fixed nonnegative smooth kernel of
integral one supported in $[-1,1]$, rescaled to $[-H/R,H/R]$.
The resulting function $F$ is
bounded by one, supported in $[cT/2,5T]$ on an interval of
length $O(H)$ and has $F^{(j)}\ll_j(R/H)^j$. The replacement
costs $O(D_0 H/R)$ in (1).

Apply Mellin inversion to $f(y)=F(y)e(\beta y)$ on the line
of real part one. Integration by parts gives
$$
  \widehat f(1+it)=\int_0^\infty f(y)y^{it}\,dy
       \ll_j H\left(1+\frac{|t|}{T^{.04}}\right)^{-j}
$$
since $T|\beta|+TR/H\ll T^{.04}$. In particular the portion
$|t|>T^{.06}$ costs $O(HT^{-.1})$ for $j$ sufficiently large,
even against factors bounded by $T^{o(1)}$.

Write $P=p_1\cdots p_s$. Split the tuples of primes according
to $P\equiv z\pmod q$, always a reduced residue since $T^a>R$.
The smoothed weighted sum is
$$
 \frac1{2\pi}\sum_z\int_\mathbb R
       \widehat f(1+it)D_z(t)R_z(t)\,dt,\quad
 D_z(t)=\sum_{P\equiv z\bmod q}P^{-1-it},\quad
 R_z(t)=\sum_{r\in\mathcal R\cap\mathbb Z}e(uzr/q)r^{-1-it},
$$
with tuple multiplicity in $D_z$. We will replace $R_z(t)$ by
$$
             \mathbf1_{q=1}\int_{\mathcal R}r^{-1-it}\,dr       \tag{2}
$$
with total cost $o(H\exp(-B^{.33}))$.

For $|t|\le L^{.04}$ the discrepancy of the periodic phases
against their mean on any interval is $O(q)$. Partial summation
bounds the error in $R_z$ by $O(q(1+|t|)L^{-.15})$. Since
$\sum_z|D_z(t)|\le\mu$, the cost after integration is
$O(HR L^{-.07})$.

For $L^{.04}<|t|\le T^{.06}$ we have, for an absolute $c_0>0$,
$$
                     |R_z(t)|\ll\exp(-c_0 B^{.36}).            \tag{3}
$$
The same estimate holds for (2) by the bound $2/|t|$.
To see (3), take a dyadic interval $U<r\le2U$ meeting
$\mathcal R$ and split into classes $r=q(m+\xi)$ with
$\xi\in\{1/q,\ldots,1\}$. The additive phase is constant within
each class. Put $N=\lfloor U/q\rfloor$, so $\ln N\gg B$.
Up to $O(1)$ boundary terms we need sums over subintervals
of $N<m\le2N$. If $|t|<N$, the first derivative test gives
$$
              \left|\sum_m(m+\xi)^{-it}\right|\ll N/|t| .
$$
Indeed the derivative of $-t\ln(m+\xi)/(2\pi)$ is monotone
with magnitude comparable to $|t|/N$ and below $1/2$.
If $|t|\ge N$, [Ford's Theorem 2](https://www.ford126.web.illinois.edu/wwwpapers/zetabd.pdf#page=4)
gives, for $N<N'\le2N$,
$$
 \left|\sum_{N<m\le N'}(m+\xi)^{-it}\right|
 \le 9.463N\exp\left(-\frac{(\ln N)^3}{133.66(\ln|t|)^2}\right).
$$
For negative $t$ take the complex conjugate. A subinterval sum
is a difference of two such sums. The exponent saves at least
a constant times $B^{3-2(1.32)}=B^{.36}$. Partial summation
introduces the factor $O(1/U)$ for the weight $1/r$ and the
sum over the $q$ classes costs $q$, with $qN\le U$.
The boundary terms cost $O(q/U)$ and there are $O(B)$
dyadic ranges. This proves (3) with a possibly smaller $c_0$.

For integration it remains to use
$$
        \int_{|t|\le T^{.06}}|D_z(t)|\,dt\ll D_0^2 q Z^3 .      \tag{4}
$$
Split $P$ into the two products of $s/2$ primes and sum over
their residue classes with product $z$, at most $q$ choices.
For each half on a dyadic range $m\asymp M$ the coefficients
of $m^{-it}$ are $O(D_0/M)$ and $M\ge T^{.4}$. Its mean square
integral is $O(D_0^2(T^{.06}/M+\ln M))$ by expansion, using
$1/|\ln(m/m')|\ll M/|m-m'|$ off the diagonal.
Cauchy–Schwarz and $O(Z^2)$ pairs of ranges give (4).
Thus (3) costs $O(H D_0^2 R^2 Z^3\exp(-c_0B^{.36}))$ in all,
which proves the asserted replacement.

By Mellin inversion the replacement gives zero for $q>1$.
When $q=1$ it gives
$$
     \sum_P\int_{\mathcal R} f(Pr)\,dr=\mu\int_0^\infty f(y)\,dy ,
$$
since the inserted interval contains the full support for every
$P$. The unweighted smoothed sum equals
$\mathbf1_{q=1}\int f+O(q(1+R+H|\beta|))$ by the periodic
discrepancy estimate. This error and the cost of smoothing
are $o(H\exp(-B^{.33}))$, completing (1).

## 4. All vertices and differences at once

Let $\chi(m)=\mathbf1_{p_*\nmid m}$ and
$E=k+\binom{k}{2}$. Consider the integer box $h_i\in I_i$ and
sum the product
$$
      \prod_i w(h_i)\chi(h_i)
       \prod_{i<j}w(h_j-h_i)\chi(h_j-h_i).
$$
For large $L$ every argument belongs to $[cT,4T]$.
We first replace the weights $w$ by $\mu$, keeping every $\chi$.
The Fourier expansion
$\chi(m)=1-p_*^{-1}\sum_{a=0}^{p_*-1} e(am/p_*)$
has coefficient absolute sum at most two. Thus (1) bounds the
Fourier transform of $(w-\mu)\chi$ on any indicated interval
by $2H\exp(-B^{.33})$, uniformly even when $p_*$ varies.

For an edge $i<j$ fix all variables except $h_i,h_j$.
The remaining factors apart from this edge split into functions
of the two variables separately and a constant. Applying Fourier
inversion to $(w-\mu)\chi$ on $I_j-I_i$ gives an error
$O(D_0^{E-1}H^2\exp(-B^{.33}))$. Indeed, by Cauchy–Schwarz
and Parseval the integral of the product of the absolute values
of the two one-variable Fourier transforms is at most $O(H)$
times the product of their supremum bounds in physical space.
Replace all the edges first. At a vertex $i$, fixing the other
coordinates, the conditions on $h_i$ exclude at most $k$
residue classes modulo $p_*$. The resulting indicator has Fourier
coefficient absolute sum at most $1+k$, so (1) bounds the error
in replacing this weight as well. Summing over the other variables
gives total error
$$
             O_k(D_0^{E-1}H^k\exp(-B^{.33}))=o(D_0^{-E}H^k).
$$
The remaining product sums to $\mu^E$ times the number of
tuples satisfying all the exclusions. Selecting vertices in
order gives at least $H-k(H/p_*+1)-1\ge H/3$ choices each
for large $L$, since $p_*>2k$. Hence the original weighted
total is $\gg_k D_0^{-E}H^k$.

Finally, for each prime $p\le L^{.6}$ take its least power
$p^\nu>\lfloor .001L\rfloor$. Any interval of length at most
$3H$ has $O(HL^{-.4}+L^{.6})$ integers divisible by some
such power, by a union bound over these primes. For each
argument fix all variables except one entering it with
coefficient $1$ or $-1$. Deleting all the offending tuples
therefore costs at most
$$
       O_k(D_0^E H^{k-1}(HL^{-.4}+L^{.6}))=o(D_0^{-E}H^k).
$$
A tuple of positive weight remains. Each argument has only
prime factors through $L^{.6}$ and avoids every forbidden
prime power, so divides $V$. The exclusions also keep all
arguments coprime to $p_*$, as claimed.
