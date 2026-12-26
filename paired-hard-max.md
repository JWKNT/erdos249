# Alternating sums beyond the reciprocal logarithm

The [construction by prescribing prime divisors](paired-alternating-large.md)
gives a lower bound of order $1/\ln m$ for the maximum of the actual
alternating sums. Here we gain a factor $\ln\ln m$ by choosing the
step. The key is to prescribe **a range of slots** for
each prime. Averaging differences within one box makes the contribution
of all other primes nonnegative on average. A subsequent dilation
separates the four translates in the original comparison.

## 1. Result

Use the strict odd pair, disjoint lists and two references of the
[disjoint construction](paired-disjoint.md#1-the-statistic). In particular
$X$ is an integer scale, $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$,
$P=m/10$, $\Pi=\prod_{p\le P}p$, $N=\lfloor X^{.8}\rfloor$, and
$h=3H=2\Pi p_*$, with $p_*$ an admissible prime. Put
$$
 t=3n-3+j,\qquad 4\mid n,\quad .852X\le n\le .878X,
                 \quad 0\le j\le11 .
$$
These exponents fill an interval $I$ of consecutive integers.
The strict pair gives a gap $G=3g\le .075X$ with $Q_X\mid g$,
$Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$,
and $2^{v_2(G)}\ge m^{1.08}$. Admissibility means that the prime
$p_*\in[m^3,2m^3]$ divides none of the $G+j$ with $|j|\le3m$.
For $\Delta_s f(v)=f(v+s)-f(v)$ use
$$
 V(v)=\sum_{\substack{d\mid v,\ 1<d<v\\(v/d,\Pi)=1}}\varphi(d),
 \qquad
 D_m(r)=\sum_{a=1}^m2^{-a}\Delta_G\Delta_h V(t+hr+a).
$$
For either $i=0,1$ let
$$
 A_{M,q}(t)=\sum_{k=0}^{M-1}(-1)^k
      \operatorname{ctr}\big(D_m(2(N+qk))-D_m(i)\big),
$$
using the length-$m$ sums of nontrivial proper divisors.
Here $\operatorname{ctr}$ takes values in $[-1/2,1/2)$ and
$\|x\|$ is distance to an integer.

**Theorem.** Fix $0<\theta<1$. At every sufficiently large scale,
for every allowed strict pair and auxiliary prime $p_*$ and every
even length
$$
                          m/B^6\le M\le m/1000 ,
$$
there is a positive integer $q=X^{o(1)}$, $qM\le N$, such that
for every center $y$ on the circle and either reference,
$$
 \#\left\{t\in I:\|A_{M,q}(t)-y\|\ge
                   .43\theta\,\frac{\ln B}{B}\right\}
       \ \ge\ X\exp\left(-C_\theta\frac{m\ln B}{B^{1-\theta}}\right).
                                                               \tag{1}
$$
The result uses the original two signs and the same odd pairing.

The argument applies also to the corresponding alternating sum of
omitted tails. Its large values come from a single entering slot,
so (1) remains compatible with rationality. The theorem gives no
fixed positive lower bound on the maximum as $m\to\infty$.

## 2. A common box for many primes

Take
$$
 T=\lfloor 2^{m-\sqrt m}\rfloor,\qquad Z=\lfloor m/B^3\rfloor ,
 \qquad Q=\prod_{p\le Z}p^{\lceil m/(p\ln p\,(\ln B)^2)\rceil},
 \qquad U_0=2hQ .
$$
Then $\ln Q=O(m/\ln B)=o(m)$ by Mertens' estimate and the prime
number theorem, so $\ln U_0=(.1+o(1))m$. We will divide a difference
and the common step $U_0$ by the same divisor of $Q$.

On $|k|<M$ set $w_k=(-1)^k(1-|k|/M)$, and set it to zero elsewhere.
For $e(x)=\exp(2\pi i x)$,
$$
       \sum_k w_k e(kx)
          =M^{-1}\left|\sum_{j=0}^{M-1}e(j(x+1/2))\right|^2\ge0 .
$$
In particular $\sum w_k=0$ by evenness of $M$ and $\sum k w_k=0$
by symmetry. For primes $p>P$ not dividing $U_0$, put
$$
 J_p(d)=\sum_k w_k\mathbf1_{p\mid d+U_0 k},\qquad
 F(d)=\sum_{\substack{P<p\le4T\\p\nmid U_0}}\frac{J_p(d)}p .
$$
We have $|F(d)|\ll B$ uniformly since $2M<p$ and the reciprocal sum
of the primes through $4T$ is $O(B)$.

For every prime $m<p\le m B^\theta$, subdivide the unit interval
into $\lceil Bp/M\rceil$ equal pieces. Assign $x\in[1,T]\cap\mathbb Z$
the piece containing the fractional part of $x\overline{2U_0}/p$,
where the bar is inverse modulo $p$. All these primes are coprime
to $2U_0$. The number of joint boxes is at most $\exp(O_\theta(D))$,
where
$$
                        D=m\ln B/B^{1-\theta}.
$$
Indeed there are $O(m/B^{1-\theta})$ primes, each with $B^{O(1)}$
choices by the lower bound on $M$. Take a largest box $\mathcal C$ and choose $x,x'$ independently
and uniformly from it. Write $d=x-x'$.

For every prime in the subdivision there is an integer $r$ with
$|r|\le M/B$ and $d\equiv 2U_0 r\pmod p$. The unique hit in the
support of $w$ is $k=-2r$, so $J_p(d)\ge1-2/B$. For *all* the
primes in $F$ we have $\mathbb E J_p(d)\ge0$. Indeed the character
expansion is
$$
 \mathbb E J_p(d)=\frac1p\sum_{a\bmod p}
        |\mathbb E e(ax/p)|^2\sum_k w_k e(aU_0 k/p).
$$
It follows that
$$
             \mathbb E F(d)\ge (\theta-o(1))\frac{\ln B}{B}.       \tag{2}
$$
Here $\sum_{m<p\le m B^\theta}1/p\sim\theta\ln B/B$ follows by
partial summation of the prime number theorem.

## 3. Removing small prime factors

Put $J=m/(\ln B)^3$, so $D=o(J)$. Discard differences for which
$$
                  |d|<T e^{-J}\qquad\text{or}\qquad
                       a=(d,Q)>e^J .
$$
Each individual difference has probability at most $1/|\mathcal C|$.
There are $O(T e^{-J}(1+\tau(Q)))$ discarded integers in $[-T,T]$,
by counting multiples of the possible divisors $a$ in the second
case. The standard divisor bound $\tau(Q)\le\exp(O(m/B))$ follows
also by separating primes through $\sqrt m$ from the at most
$O(m/B)$ prime factors with multiplicity above it. Thus the
discarded probability is at most $e^{-J/2}$ eventually.

By (2), $|F|\ll B$ and symmetry, at least
$T\exp(-O_\theta(D))$ **distinct positive** differences remain with
$$
                  F(d)\ge .999\theta\,\frac{\ln B}{B}.           \tag{3}
$$
Indeed the probability of reaching this level is $\gg_\theta
(\ln B)/B^2$ before restricting to positive differences. By pigeonholing
among the divisors of $Q$, retain the same order of count with a common
$a$. Set
$$
                    u=d/a,\qquad W=U_0/a .
$$
For all these $u$, $T e^{-2J}\le u\le T$. For any integer $v$ write
$F_W(v)=\prod_{p\mid W,\ p\mid v}(1-1/p)$. Uniformly we have
$$
                            F_W(u)=1-o(1).                       \tag{4}
$$
In fact if $p\le Z$ divides $u$, its full prescribed power in $Q$
divides $a$, giving
$$
              \sum_{p\le Z,\ p\mid u}1/p
                         \le (\ln a)(\ln B)^2/m\le 1/\ln B .
$$
The primes from $Z$ to $P$ cost $O(\ln B/B)$ in reciprocal sum,
and $1/p_*=o(1)$. This is the reason for the
extra powers in $Q$.

Use intervals of ratio $1+1/B$ to retain a set $\mathcal U$ of at least
$T\exp(-O_\theta(D))$ different $u$ in one interval, since only
$O(1+BJ)$ intervals are needed. Write $u_0=\min\mathcal U$.

## 4. Dilation and the three other translates

Take an integer $c$ in the interval
$$
                 2.630 X/u_0\le c\le 2.631 X/u_0 .
$$
Its number of choices $V_0$ is $\gg 2^{\sqrt m}$, and $c=X^{o(1)}$
uniformly. Set
$$
     U=cW,\qquad q=U/(2h)=cQ/a,\qquad v_k=c(u+Wk).
$$
Then $q$ is a positive integer of size $X^{o(1)}$, $Mq\le N$,
and $MU+Nh=o(X)$. In particular all arguments $v_k+s$ for
$-M\le k\le11M$ and $s=0,h,G,G+h$ lie in $(2X,3X)$.
Also $cu\in[2.630X,(2.631+o(1))X]$ is inside $I$ with margin $\gg X$.

A fixed positive fraction of the choices have $\varphi(c)/c\ge .999$.
For example, first avoid all primes through a sufficiently large
fixed $z$, retaining a fraction $\gg1/\ln z$ by complete periods.
The unconditional mean of $\sum_{p\mid c,\ p>z}1/p$ is
$O(1/z+B/V_0)$, by counting divisibility. Markov's inequality
proves the assertion on choosing $z$ large enough.

Write
$$
        R(v)=\sum_{p\mid v,\ p\nmid U}1/p,\qquad
        \mathcal K=\{-M,\ldots,11M\}.
$$
For fixed $u$, and each of the three nonzero shifts $s=h,G,G+h$,
the mean over **all** choices of $c$ satisfies
$$
                    \mathbb E_c\sum_{k\in\mathcal K}R(v_k+s)
                                   \ll 1/B .                    \tag{5}
$$
To see this, it suffices to count primes $P<p\le4X$ coprime to $W$.
For each $k$ and prime not dividing $u+Wk$, the condition
$p\mid c(u+Wk)+s$ selects one class of $c$ modulo $p$. The total
cost of these terms is
$$
        O\left(M\sum_{p>P}p^{-2}+MB/V_0\right)=O(1/B)
$$
by the prime counting upper bound. If $p\mid u+Wk$, then $p$ must
divide $s$. Such a prime hits at most one $k$ since $12M<P<p$.
All these primes together cost $O(1/B)$ by the bound
$\ln(4X)/(P\ln P)$ for the reciprocal sum over prime factors
above $P$ of a nonzero integer up to $4X$. This proves (5).

Averaging (5) over $u$ and applying Markov's inequality, choose
a single $c$ with $\varphi(c)/c\ge.999$ and retain at least half
the $u$ with
$$
                   \sum_{s=h,G,G+h}\ \sum_{k\in\mathcal K} R(v_k+s)
                                  \ll 1/B .                     \tag{6}
$$
Here and below the three shifts are counted with multiplicity.

For $s=0$, the same bound on prime factors gives $R(v_k)\ll1/B$
pointwise. Also
$$
                 \sum_{k\in\mathcal K} R(v_k)\le\ln 2+o(1).      \tag{7}
$$
Indeed each prime hits at most once. Through $m^2$ use the prime
reciprocal sum on $(P,m^2]$, and for larger primes use the logarithm
$O(Mm)$ of the product of the arguments, giving $O(M/(mB))$.

Finally
$$
              \sum_k w_k R(v_k)=F(d)+O(1/B).                    \tag{8}
$$
Before dilation the linear sum for $u+Wk$ is exactly $F(d)$ since
$d=au$, $U_0=aW$, $a$ has only prime factors through $P$, and the
arguments are positive and below $4T$. Dilation can only remove
terms at primes dividing $c$, of total cost at most
$\sum_{p\mid c,\ p>P}1/p\ll1/B$ by the same one-hit property.

## 5. The entering slot

For a retained $u$ put
$$
                x_k=2^{-m}\Delta_G\Delta_h V(v_k).
$$
We show
$$
             \sum_k w_k x_k\ge 1.31\theta\,\frac{\ln B}{B}.      \tag{9}
$$
For $v=v_k+s$ write $F_U(v)=\prod_{p\mid U,\ p\mid v}(1-1/p)$
and $F_P(v)=\prod_{p\le P,\ p\mid v}(1-1/p)$. By the totient
divisor identity and multiplicativity,
$$
 V(v)= v F_P(v)-\mathbf1_{(v,\Pi)=1}-\varphi(v)
     = v(F_P(v)-F_U(v))-\mathbf1_{(v,\Pi)=1}
           +v F_U(v)\left(1-\prod_{p\mid v,\ p\nmid U}(1-1/p)\right).
$$
Indeed summing $\varphi(d)$ over $d\mid v$ with $(v/d,\Pi)=1$
before removing endpoints gives $v F_P(v)$.
The first two terms on the right are affine in $k$ and vanish
against $w_k$. The parentheses lie between zero and $R(v)$,
and equal $R(v)+O(R(v)^2)$ by expanding the product.
Thus (6) bounds all three nonzero shifts by $O(1/B)$ after
normalization. For $s=0$, (7) and the pointwise bound for $R$
make the total quadratic error $O(1/B)$. Replacing $v_k$ in the
linear prefactor by $cu$ costs $O(MU/X)$. By (8) this gives
$$
              \sum_k w_k x_k=\frac{cu}{2^m} F_U(cu) F(d)+O(1/B).
$$
Here $MU/X$ decays by a power of $X$. By (4),
$F_U(cu)\ge F_W(u)\varphi(c)/c\ge .999-o(1)$, and
$cu/2^m\ge 2.630/2$. Using (3) proves (9).

## 6. Ordinary intervals of the prescribed length

Write $S_l=\sum_{j=0}^{M-1}(-1)^j x_{l+j}$. Since
$$
 w_k=\frac1M\sum_{l=-M+1}^{0}
             (-1)^k\mathbf1_{l\le k<l+M},
$$
some $-M+1\le l\le 0$ has $|S_l|\ge1.31\theta(\ln B)/B$ by (9).
We must also ensure that the large value survives reduction modulo
one. In each $S_l$, the affine terms in Section 5 cost $O(MU/X)$
in total by evenness. All other terms on disjoint intervals in
$\mathcal K$ cost at most $3\ln 2+o(1)$ altogether in absolute
value, by (6), (7) and $v/2^m\le 3$. Therefore among the ten
intervals starting at $l,l+M,\ldots,l+9M$ some sum has magnitude
below $.30$.

By the [uniform proper-divisor bound](paired-disjoint.md#2-disjointness-and-exact-cancellation)
we have $|x_k|\ll 1/B$ throughout $\mathcal K$. Hence
$S_{j+1}+S_j=x_j-x_{j+M}=O(1/B)$. If $|S_l|>.35$, advance the
initial index one at a time to the first magnitude at most $.35$.
At this crossing the magnitude is at least $.35-O(1/B)$.
Otherwise keep the original index. In either case this index and
the next one give opposite signs, both magnitudes in
$[1.29\theta(\ln B)/B,.4]$ for large enough $X$.

For any center $y$ choose one of the two indices, say $j$, giving
the sign of $\operatorname{ctr}(y)$, using either sign at zero.
Then $\|S_j+y\|\ge1.29\theta(\ln B)/B$ since
$|\operatorname{ctr}(y)+S_j|\le.9$. Put
$$
                  t=cu+Uj-2hN-m-1 .
$$
Then $t,t+1\in I$ since $MU+Nh=o(X)$. The
[single entering slot](paired-alternating-large.md#2-a-single-slot)
gives
$$
              A_{M,q}(t+1)-2A_{M,q}(t)\equiv S_j\pmod1 .
$$
Indeed $2hq=U$, the dropped initial terms are integral, and the
reference has total weight zero. At least one of the two times
therefore has distance from $y$ at least $.43\theta(\ln B)/B$.
For each output time there are $O(M)$ possible inputs $u$, since
$j$ and the choice of time determine $u$. As
$\sqrt m+\ln M=o(D)$ and $T\ge X\exp(-O(\sqrt m))$, this proves
(1). The same shift identity holds with $A_{M,q}$ replaced by
the corresponding sum of $D_m-D_\infty$, by direct subtraction of
the recurrences. All intervals stay disjoint by admissibility of
$p_*$ and the [original spacing argument](paired-disjoint.md#2-disjointness-and-exact-cancellation).
