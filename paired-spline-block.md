# A growing exact block with an odd endpoint on smooth combinations

The [Laurent isolation identity](multiplicative-inverse.md) keeps a
free input with coefficient one for fixed block length. Here a single
determinant gives an **odd** coefficient on a growing block. Use the
same prime on the free column and on the diagonal of the remaining
matrix. Put exactly the diagonal power of that prime into the common
multiple. This leaves one free slope, and all other terms on its
column are automatically even after halving the totients. A restriction
on the starting residue restores exact multiplicativity.

We keep the original odd pair and the original integer labels. The
construction works both at individual starts and after alternating
with a fixed cubic spline on a progression of length comparable to
$\sqrt X$. The labels in a combination may overlap.

## 1. Results

Use a [short strict gap](paired-reciprocal.md#1-the-family-and-the-estimates)
$$
       m^3<G\le X\exp(-c m/\sqrt{B\ln B}),
       \qquad m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m
$$
with fixed $c>0$. Keep any allowed auxiliary prime and the
[disjoint lists](paired-disjoint.md#1-the-statistic) with
$h=3H$, $N=\lfloor X^{.8}\rfloor$. Write the actual integer label as
$$
        R_r(t)=2^m\operatorname{ctr}(D_m(2r)-D_m(0)),
                \qquad N\le r<2N,
$$
using the [consecutive interval of starts](paired-alternating.md#1-statement)
for $t$. Set
$$
      d=\left\lfloor c_1
           \sqrt{\frac{m}{B^{3/2}\sqrt{\ln B}}}\right\rfloor
                                                                  \tag{1}
$$
with a sufficiently small $c_1>0$ depending only on $c$.

We construct positive integers $S=X^{o(1)}$, $p\asymp d^2$ with $p$
prime, and a fixed integer combination $Z_j(n)$ of labels $R_r(t+j)$
with $t$ affine in $n$. All coefficients and slopes are independent
of $n$ and $j$. For $T=2\lfloor\sqrt X/2\rfloor$ put
$$
       W(x)=\sum_{\nu=0}^4(-1)^\nu\binom4\nu (x-\nu)_+^3,
       \qquad w_b=(-1)^b T^3 W(b/T),
       \qquad
       \mathcal Z_j(n)=\sum_{b=0}^{4T}w_b Z_j(n+pb).
                                                                  \tag{2}
$$
This is a nonnegative $C^2$ cubic envelope with alternating signs.
The $w_b$ are integers and $\sum_b b^i w_b=0$ for $0\le i\le3$.
At every sufficiently large scale we have
$$
 \boxed{\displaystyle
          v_2(\mathcal Z_j(n))=j+1 \quad(0\le j\le d)
          \quad\text{at } X^{1-o(1)}\text{ distinct } n.}       \tag{3}
$$
The same assertion holds for $Z_j(n)$ alone, on a possibly different
set. All label starts involved lie in $[2.58X,2.60X]$, including
the shifts $j$. At the level of half-totients, the entering terms
themselves vanish exactly for every $1\le j\le d$, while the current
term is odd. The aggregate binary moment of the combination is
nonzero.

Section 6 gives a simultaneous bound on the absolute tail after
summing over the spline. After dividing out $T^3$ the bound is
$2^{-d}X^{3/4+o(1)}$. The division also reduces the parity spacing
by $T^3$. Thus (3) and this upper bound do not exclude rationality.

## 2. A prime on the diagonal and on the free column

Write $a(x)=\varphi(x)/2$ for $x\ge3$ and choose a prime
$$
                  10^6d^2 <p<2\cdot10^6 d^2,\qquad p\equiv3\bmod4
$$
by the prime number theorem in the fixed class. For integers
$0\le l\le d$, $1\le j\le d$ write $k_{jl}=p+j-l$.
In the polynomial ring on the primes through $p+d$ use
$[u]=\prod_q x_q^{v_q(u)}$. Take the signed maximal minors of
$$
                 \big(a(k_{jl})[k_{jl}]\big)_{j,l}
$$
with sign $(-1)^l$ for deleting column $l$. Write these as
$\sum_u z_{u,l}[u]$. Expansion along a repeated row gives
$$
        \sum_{u,l:\,u k_{jl}=v} z_{u,l} a(k_{jl})=0
                      \qquad(1\le j\le d,\ v\ge1).             \tag{4}
$$
Each $u$ is a product of $d$ factors from $[p-d,p+d]$ and
$\sum|z_{u,l}|\le (d+1)!(p+d)^d=\exp(O(d\ln d))$.
Exactly one permutation has $u=p^d$, namely the diagonal after
deleting $l=0$, with $z_{p^d,0}=a(p)^d$ odd. For the same deleted
column every other permutation moves at least two indices, so
$v_p(u)\le d-2$ for every other $u$ there.

Put
$$
       S=\prod_{1\le |v|\le d}(p+v)^{d+2},\qquad
       M=p^d S,\qquad s_u=M/u,\qquad
       A_j(n)=\sum_{u,l}z_{u,l}a(s_u n+p-l+j).
$$
All $s_u$ are integers divisible by four. Indeed the factors other
than $p$ in $u$ use at most $d$ copies from the indicated product.
Also $(S,p)=1$ and
$$
     |\ln(s_u/S)|\le 2d^2/p,\qquad
     \ln S=O(d^2\ln d)\le c m/(2\sqrt{B\ln B})                 \tag{5}
$$
by taking $c_1$ small enough in (1). In particular $SG=o(X)$.

For every positive integer $n$ such that
$$
                  Sn\not\equiv -j\bmod p
                             \qquad(1\le j\le d),               \tag{6}
$$
we have
$$
                           A_j(n)=0\qquad(1\le j\le d).
                                                                  \tag{7}
$$
To verify the factorization at an individual entry, set $v=u k_{jl}$.
The product has $d+1$ factors, one per column, with the row $j$
repeated. At most $d$ factors equal $p$, since the factor from
column zero cannot equal $p$. Thus $M/v$ is integral, divisible by
all prime factors of $k_{jl}$ other than $p$. If $k_{jl}=p$
and $p\nmid M/v$, the $d$ nonzero columns must all be matched to
their diagonals. The remaining factor is $p+j$ from column zero.
Hence $M/v=S/(p+j)$, and (6) says exactly that
$p\nmid (M/v)n+1$ in this case. In all cases
$$
          a(s_u n+p-l+j)=a(k_{jl})\varphi((M/v)n+1).
$$
Now (4) gives (7).

For the current row the different identity
$$
                         A_0(n)\equiv a(Sn+p)\pmod2            \tag{8}
$$
holds for every positive $n$. When $l\ge1$, the factor $p-l$
can be taken out with its complementary factor coprime to it,
since $s_u/(p-l)$ is integral and divisible by every prime of $p-l$.
The complementary input is larger than two, so its totient is even.
When $l=0$ and $u\ne p^d$, we have $p^2\mid s_u$ and can
similarly take out $p$ with an even totient on the complementary
input. This leaves exactly the diagonal coefficient, which is odd.

## 3. The two translations and the spline

Put
$$
    L_0=\left\lfloor\frac{3N}{2S}\right\rfloor,\qquad
    R=2h L_0,\qquad r_u=s_u L_0,\qquad
    F_j(n)=\Delta_G\Delta_R^2 A_j(n),\qquad
    E_j(n)=\sum_{b=0}^{4T} w_b F_j(n+pb).
$$
Here $\Delta_c f(n)=f(n+c)-f(n)$ and $\Delta_R^2$ means applying
$\Delta_R$ twice. By (5), $N\le r_u<2N$ for large $X$.
Take $2.588X\le Sn\le2.592X$. All inputs $s_u n+p-l$ are then
inside $[2.58X,2.60X]$ with a fixed proportional margin. The total
additional shifts in the inputs are $O(SG+hN+SpT+m)=o(X)$.
This allows $n$ to move also by $2p$ in what follows.

The generating polynomial for the $w_b$ is
$$
       \sum_b w_b z^b
           =-z(1-4z+z^2)(1-z+\cdots-z^{T-1})^4 .               \tag{9}
$$
Indeed expand $\sum_{b\ge1}b^3 z^b=z(1+4z+z^2)/(1-z)^4$
and use even $T$. The fourth-order zero at $1$ proves the moment
assertion. Also $W$ is six times the convolution of four indicators
of $[0,1]$, by inclusion-exclusion for the volume under a simplex.
For $0<b<4T$, $w_b$ is odd precisely when $b$ is odd, directly
from (2) since the three interior binomial coefficients are even.
The two endpoint weights are zero. Consequently
$$
              E_0(n)+E_0(n+2p)
               \equiv F_0(n+p)+F_0(n+(4T+1)p)\pmod2 .          \tag{10}
$$

Choose a class of $n\bmod p$ with $p\nmid n$ satisfying (6) also
at $n+\sigma G+\tau R$, $\sigma=0,1$, $\tau=0,1,2$.
At most $6d+1<p$ classes are excluded. In this class (7) gives
$F_j(n+pb)=0$ for all the tested $b$, hence $E_j(n)=0$ for
$1\le j\le d$. The same vanishing holds with $n+2p$ in place of $n$.

By (8), the right side of (10) modulo two is the sum of the
half-totients of
$$
           S(n+p)+p+S v,\qquad
           v=\sigma G+2\tau R+4\omega T p,\quad
                         \sigma,\tau,\omega\in\{0,1\}.          \tag{11}
$$
The $\tau=1$ term here comes from the endpoint of the second
difference, whose middle coefficient is even. The only zero $v$
is at $(0,0,0)$. Require the input there to be prime. At each
distinct nonzero $v$ require two distinct odd primes to divide
the corresponding input. For this purpose take fresh primes in
$[m^3,2m^3]$ avoiding $pS v$, possible by the prime number theorem
and $\ln(pS v)=O(m)$ for each $v$. The congruences put
$S(n+p)+p$ in a reduced class modulo $Sp$ times the product of
the fresh primes. This follows from $(S,p)=1$, $p\nmid n$ and
the exclusions for $v\ne0$. The modulus is $q=X^{o(1)}$ and the interval for the prime has
length $\asymp X$. As in the [proof of (11)](cube.md#61-size-of-the-cube-and-the-prime-progressions),
apply [Thorner and Zaman, Theorem 1.1 and (1.2)](https://arxiv.org/pdf/2108.10878v2#page=1)
directly. The possible exceptional factor is $\gg q^{-1/2}$,
so the main term in log weights is $X^{1-o(1)}$, above
$X^{32/37+1/20}$. The relative error tends to zero since
$\ln q=o(\ln X)$ and the relative interval length is bounded below.
This gives $X^{1-o(1)}$ choices of $n$ in our interval. The prime at
$v=0$ is three modulo four and hence has odd half-totient.
The other seven have even half-totient. Thus $E_0$ is odd at
$n$ or $n+2p$, giving $X^{1-o(1)}$ distinct successful arguments
after a possible shift by $2p$. Also $F_0(n+p)$ itself is odd,
proving the unsmoothed assertion at the level of half-totients.

## 4. Actual proper-divisor labels

Use the following explicit integer combination in (2),
$$
 Z_j(n)=\sum_{u,l} z_{u,l}
          \sum_{\alpha=0}^{s_u-1}\sum_{\beta=0}^{2r_u-1}
 R_{r_u}\big(s_u n+p-l-m+j+\alpha G+\beta h\big).               \tag{12}
$$
Each label has the original gap and signs, and uses the original
reference $i=0$. Formula (5) and the location estimates in Section 3
put all the starts in the required scan. Reduction modulo $2^m$
drops centering in each label. Its uncentered expression uses the
operator $\Delta_G\Delta_h\Delta_{2r_u h}$ on the weighted $V$ list.
Summing over $\alpha,\beta$ in (12) gives
$$
              \Delta_{s_u G}\Delta_{s_u R}^2
$$
on that list, since $s_uR=2r_u h$. The second difference kills
$V(x)+\varphi(x)$ identically by the
[affine sieve formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and $\Pi\mid h$. Returning to the parameter $n$, we obtain
$$
 \begin{aligned}
 Z_j(n)&\equiv -2\sum_{a=0}^{m-1}2^a F_{j-a}(n)\pmod {2^m},\\
 \mathcal Z_j(n)&\equiv -2\sum_{a=0}^{m-1}2^a E_{j-a}(n)
                                                    \pmod {2^m}.
 \end{aligned}                                                   \tag{13}
$$
The definitions of the half-totient sums at negative offsets here
are unchanged and their inputs are positive. On the successful
arguments for $E_0$, the lowest nonvanishing term in the second
line for $0\le j\le d$ is at $a=j$. Its valuation is $j+1<m$.
This proves (3). The first line similarly gives the assertion
without smoothing.

## 5. The binary moment

For each slope put $C_u=\sum_l z_{u,l}2^{p-l}$, so
$C_{p^d}=a(p)^d2^p\ne0$. The aggregate coefficient from the full
translated differences, before shifting the common endpoint by
$j-m$, is
$$
 \sum_u C_u\,2^{s_u n}(2^{s_uG}-1)(2^{s_u R}-1)^2
                           \sum_{b=0}^{4T}w_b2^{s_u p b}.       \tag{14}
$$
It is nonzero. The last sum is nonzero by (9), or by its first
nonzero coefficient $-1$ at $b=1$. For distinct slopes the numbers
$s_un$ differ by at least $X\exp(-O(d\ln d))$, since
$s_u n=Mn/u$ with $u\le(p+d)^d$. All the other factors for each
$u$ together have magnitude at most
$$
        2^{O(p+d\ln d+SG+hN+SpT)}.
$$
The exponent in this bound is $o(X\exp(-C d\ln d))$ for every
fixed $C$ by (1), (5) and the short gap bound. Thus the largest
$s_un$ with $C_u\ne0$ dominates the sum even allowing the
$\exp(O(d\ln d))$ terms. This proves the claim and works as well
without the last factor.

## 6. Size of the remaining smooth sum

On a subset of $X^{1-o(1)}$ successes in (3) one has
$$
             T^{-3}\sum_{j>d}2^{-j}|E_j(n)|
                         \le 2^{-d}X^{3/4+o(1)}.               \tag{15}
$$
We give details since the averaging here is along $n$, and the
slopes and the spline stride need not be coprime.

Average first over the full interval of $n$ in Section 3, extended
by $2p$ at the upper end, of length $Y\asymp X/S$. For every
$s=s_u$ and every translated offset $v$ from the differences,
including $d<j\le4m$, it suffices to estimate
$$
       \sum_b (-1)^b W(b/T)
                         \varphi(s(n+pb)+v)/X .
$$
All arguments $x=s(n+pb)+v$ lie below $4X$. Write
$$
      \varphi(x)=x\prod_{q\mid s,\ q\mid v}(1-1/q)
              \sum_{\substack{l\mid x\\(l,s)=1}}\mu(l)/l
$$
with primes in the product. Expand the divisibility indicators
through $4X$ and reduce the frequencies. The coefficient at a
reduced denominator $l$ has magnitude $O(l^{-2})$ by summing
over multiples. Since $(l,s)=1$, each reduced numerator occurs
once at $n$ for that denominator. The linear factor $x/X$ gives
the weights $W(y)$ and $yW(y)$ with bounded prefactors independent
of $b$. These prefactors may be removed in a norm bound. The
constant frequency vanishes by the moments in Section 3.

For either weight $w(y)$ its transform
$K(\gamma)=\sum_b w(b/T)e(b\gamma)$ satisfies
$|K(\gamma)|\ll T(1+T\|\gamma\|)^{-2}$ by two differences.
Since $4\mid s$, each retained $l$ is odd. With $l'=l/(l,p)$,
the points $pb'/l+1/2$ for $b'\bmod l$ are a shifted grid of
odd denominator $l'$ repeated $l/l'$ times. Summing squared
transforms thus costs
$$
              \ll Tl\min(1,(l'/T)^3)
                   \le Tl\min(1,(l/T)^3).
$$
Indeed the grid distances begin at $1/(2l')$ and increase in
steps of $1/l'$ with multiplicity at most two before repetition.
The [additive large sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
on $n$ now bounds the mean square in a band $D\le l<2D$ by
$$
                \ll (1+D^2/Y)\frac{T}{D^2}
                                     \min(1,(D/T)^3).
$$
Sum the square roots over dyadic bands to get
$O(T^{-1/2}+m\sqrt{T/Y})=X^{-1/4+o(1)}$. The weights $z_{u,l}$
cost $\exp(O(d\ln d))=X^{o(1)}$ altogether. The geometric sum
from $d+1$ then gives the right side of (15) in root mean square.
The part after $4m$ is negligible even pointwise using
$\varphi(x)\le x$ and $\sum_b|w_b|\ll T^4$. Restricting to the
$X^{1-o(1)}$ successes costs only $X^{o(1)}$ in root mean square,
so at least half the successes satisfy (15) with that loss included.

Under rationality the individual centered labels coincide exactly
with the omitted differences, as in the
[alternating test](paired-alternating.md#1-statement). Thus (12)
and the same telescopes as in (13), now on the terms after slot $m$,
give $\mathcal Z_0(n)=2\sum_{j\ge1}2^{-j}E_j(n)$, with positive
sign because the omitted list is subtracted. On (3) that sum
without the factor two would have to be an odd integer. The
bound (15) still permits this. It controls the real size of the
remaining sum after normalizing the spline, leaving its distance
to the odd integers open.
