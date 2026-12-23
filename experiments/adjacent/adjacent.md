# Adjacent columns through a square-root-log precision

Keep the endpoint interval and signs in the
[two-column test](first_bit.md). Write
$L=\ln X$, $s=\log_2 X$, $\theta=0.4736$,
$a_i=\varphi(i)/2$ for $i\ge3$ and
$$
 A_i(m)=\sum_{j=0}^{m-1}2^j a_{i-j}\pmod{2^m},\qquad
 W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j}.
$$
For $X\le K\le1.05X$ and $2.4X\le i\le2.7X$ we have
$K+3\le i-K\le 2K+2$ and $W_K(i-K)\equiv A_i(m)$ when $m\le K$.

**Proposition.** Fix $A>0$ and
$$
      0<c<\sqrt{2\theta\cdot 5/12}=0.6282\ldots,\qquad
      d=\lfloor c\sqrt s\rfloor.
$$
At all but $O_{c,A}(X/L^A)$ integer depths in the indicated range there
are at least
$$
                X\,2^{-d^2/2-O_{c,A}(d\ln d)}
$$
primes $p\equiv3\pmod4$ with $W_K(p)\equiv0\pmod{2^d}$, each
working **simultaneously** at every $4\le m\le d$ as follows. Put
$n=p-(d-m+1)$. Both endpoints $K+p,K+n$ are in $[2.4X,2.7X]$,
$a_n$ is even, and
$$
          W_K(p)-W_K(n)\equiv2^{m-1}\pmod{2^m}.                 \tag{1}
$$
In particular the gap is **one** at $m=d$. With the same exceptional
set bound the gap-one assertion holds at every integer precision
between $4$ and $d$, allowing $p$ to vary.

For the stronger $0.64066$ gap-one and $0.79706$ bounded-gap
cutoffs see [the positive approximation](positive.md). For an
$O(\sqrt{\ln\ln X})$ gap without any exceptional depths see
[the variance argument](every.md). Those two proofs use
additional prime or sieve estimates.

For a higher constant and an all-depth result see
[the positive sieve estimate](positive.md) and
[the all-depth construction](every.md).

The new constraint relative to [the prefix result](../support/prefix.md)
is the position of the even column relative to the prime.
[The fixed-gap translation](../bounded_pairs/README.md#3-weighted-consequences)
uses variable depths and need not give a prime anchor.
The precision here is below the logarithmic one needed to prove
irrationality.

## 1. The arithmetic progression and its weight

Write $h=d-3$. We work within a fixed class of $K$ modulo four.
Find an integer $T\in I=[2.45X,2.65X]$ in the class
$u=K+3-h\pmod4$ such that
$$
 v_2(\varphi(T))=4,\qquad
 v_2(\varphi(T+j))\ge e_j=
 \begin{cases}5&-4\le j\le-1,\\j+5&1\le j\le h.\end{cases}
                                                               \tag{2}
$$
Then $v_2(A_T(d+1))=3$. The recurrence
$A_i=2A_{i-1}+a_i$ gives $v_2(A_{T+j}(d+1))=3+j$
for $0\le j\le h$. Taking $p=T+h-K$ gives (1) since
$K+n=T+m-4$. It remains to make $p$ prime with all $a_{p-g}$
even for $1\le g\le h$.

Set $F=4A+100$, $Z=L^F$ and choose fixed constants
$\alpha>1/\theta$ and $B<5/12$ with $\alpha c^2/2<B$.
For each shift in (2) choose a prime $P_j$ in the class
$1+q_j/2\bmod q_j$, with
$$
 q_j=2^{\lceil C_1\log_2 L\rceil+e_j+1},\qquad
 q_j^\alpha/(\ln(q_j^\alpha))^2<P_j\le q_j^\alpha .
$$
The [Harman bound](../../harman.md#1-the-prime-input-including-powers-of-two)
gives $\gg q_j^{\alpha-1}/\ln q_j$ choices. Split the pool with
$e_j=5$ into four disjoint sets. Other pools are already disjoint
by the exact valuations. Let $Q=\prod_j P_j$ and require
$T\equiv-j\pmod{P_j}$ for all $j$. The prime-power formula
gives the divisibilities in (2).

For the equality in (2) use $T=bRP$ with $P\equiv3\pmod4$ prime
and $R$ a product of one or two primes $r$ as follows.

| $u$ | $b$ | required $v_2(r-1)$ for the prime factors of $R$ |
|---:|---:|---:|
| 0 | 4 | 2 |
| 1 | 1 | 1, 2 |
| 2 | 2 | 3 |
| 3 | 1 | 3 |

Each $r$ ranges in $(L^U,2L^U]$ with the given valuation, giving
$\gg_U L^U/\ln L$ choices by the prime number theorem modulo 16.
The constants $U$ and then $C_1$ are large enough that all pools
are disjoint and above $Z$. Since $P\asymp X/(bR)$ is larger than
all these factors, multiplicativity gives the required valuation.
For now allow all integers $P\equiv3\pmod4$. An assignment
$\omega$ of $P_j,r$ gives a single class for $T$ modulo
$N=4bRQ$, with the same residue $u_0=3bR\bmod4b$ across
assignments by the table. Equivalently $P$ is in a reduced
class modulo $4Q$. Uniformly
$$
          \log_2 N=\alpha d^2/2+O_{c,A}(d\ln d),
          \qquad N\le X^{B-\epsilon}                           \tag{3}
$$
for a fixed $\epsilon>0$.

We use the [prime estimate outside exceptional conductors](../pair_translation/README.md#1-short-intervals-outside-exceptional-conductors)
at $Y=X/(bR)$, with exponent $B$ and relative error
$O(L^{-50F})$. For each possible $bR$ delete from every $P_j$
pool the prime divisors of every exceptional conductor for that
$Y$. There are $O(L^{2U+1})$ possible $bR$ and the list at each
has size at most a fixed power of $L$, independent of $C_1$.
Thus taking $C_1$ sufficiently large preserves the pool lower bounds.
For every $q\le Z$, no such conductor can divide $[4Q,q]$,
since otherwise its radical is at most $2q$, contrary to (6)
of the linked estimate. By (3), its condition on length holds
for every interval of $P$ in $I/(bR)$ of length at least
$Y L^{-50F}$ and modulus $[4Q,q]$. On shorter intervals use
the trivial upper bound $Y L^{-50F}/[4Q,q]+1$ for the number
of integers per class.

Sample assignments with probability proportional to $1/N$,
then sample $T$ uniformly in the indicated progression in $I$.
Denote the resulting probability by $\nu$. Define a second,
positive measure $\rho$ by multiplying each contribution to
$\nu(T)$ by
$$
             \frac{\varphi(4Q)}{4Q}\, (\ln P)
                           \mathbf1_{P\text{ prime}} .
$$
In particular $\rho\ll L\nu$. The prime estimate with $q=1$
gives $\rho(I)=1+O(Z^{-20})$ since the number of progression
members is $|I|/N+O(1)$. As in [the zero-anchor construction](../support/prefix.md#3-zero-anchors-at-almost-every-depth),
$$
       \|\rho\|_\infty\le
            X^{-1}2^{d^2/2+O_{c,A}(d\ln d)} .                  \tag{4}
$$
Indeed $\sum_\omega1/N\ge2^{-d^2/2-O_{c,A}(d\ln d)}$ by
multiplying the pool counts divided by their respective upper
prime bounds. Each occurrence in $\nu$ contributes
$O(1/(X\sum_\omega1/N))$, and for fixed $T$ each of the
$O(d)$ prime factors selected from pools has $O(L)$ possibilities.

## 2. A Fourier estimate for the two measures

Write $e(t)=\exp(2\pi i t)$, $\widehat\nu(\xi)=\sum_T\nu(T)e(T\xi)$,
and let $\nu_0$ be uniform on the integers in $I$ congruent to
$u_0\bmod4b$. Then
$$
                   \|\widehat\nu-\widehat\nu_0\|_\infty
                          \ll Z^{-3}.                         \tag{5}
$$
In fact the assignment weights are independent across slots.
In each slot the maximal probability of one choice is
$O_U((\ln L)L^{-U})$ for $r$ and
$O_{\alpha}((\ln q_j)^3 q_j^{1-\alpha})$ for $P_j$.
Make both at most $Z^{-10}$ by the choices of $U,C_1$.
If $|\widehat\nu(\xi)|>2Z^{-3}$, at least $Z^{-3}$ in
assignment weight has progression average of magnitude above
$Z^{-3}$. For each such good assignment, a geometric sum puts
$\xi$ within $O(Z^3/X)$ of a rational with denominator dividing
$N$. There is a good assignment permitting every individual slot
to be changed while retaining goodness. Fibers with only one
good choice cost at most $Z^{-10}$ in good weight per slot.
The least common multiple before and after any one change is at most
$X^{B-\epsilon+o(1)}$, so the nearby rationals must coincide.
Their denominator thus divides $4b$. Near each multiple of
$1/(4b)$ within $O(Z^3/X)$, remove the common phase and compare
the remaining exponential averages to the integral average on $I$.
The discrepancy is $O((1+Z^3)N/X)$ by Riemann summation.
Elsewhere $\widehat\nu_0$ is small by a geometric sum. This proves (5).

Put $J=[1.3X,1.8X]$,
$H(\xi)=\sum_{p\in J\text{ prime}}(\ln p)e(p\xi)$ and
$U_D(t)=\int_D e(tx)\,dx$ for an interval $D$.
On the disjoint major arcs $\xi=a/q+t$, $(a,q)=1$, $q\le Z$,
$|t|\le Z/X$, we have for squarefree $q$
$$
 \widehat\rho(\xi)=
    \eta(q)\frac{\mu(q)}{\varphi(q)}\frac{U_I(t)}{|I|}
                   +O(Z^{-10}),\quad
 \eta(q)=\begin{cases}1 & q\text{ odd},\\
                    (-1)^{u-1} & q\text{ even} .\end{cases}   \tag{6}
$$
Here $\mu$ is the Möbius function. For each assignment use
Section 1's prime estimate in each compatible reduced class
modulo $[4Q,q]$. In the weighted conditional measure the mass
in each such class over any subinterval $I'\subset I$ is
$$
       \frac{|I'|}{|I|}\frac{\varphi(4Q)}{\varphi([4Q,q])}
                       +O(Z^{-40})
$$
by the length bounds there, including the logarithmic cost on
short intervals. The odd part of $q$ sees all the units equally
because $bRQ$ has no odd factor $\le Z$. The factor at two
sees the sign $(-1)^u$ instead of $-1$. Summing and applying
partial summation with variation $O(Z)$ proves (6).
As in [the prime-translate argument](../../typical-four.md#3-prime-translates-at-almost-every-depth),
Siegel–Walfisz gives on **all** major arcs
$$
 H(\xi)=\frac{\mu(q)}{\varphi(q)}U_J(t)+O(XZ^{-10}),
$$
and Vaughan's estimate gives $\sup_{\mathfrak m}|H|\ll X L^4/\sqrt Z$
on the complement $\mathfrak m$.

A direct use of Parseval on $\rho$ would lose a power of $X$.
Instead, for any $g$ of $L^2$ norm one on the circle put
$f=g\overline H\mathbf1_{\mathfrak m}$,
$w(T)=\int f(\xi)e(T\xi)\,d\xi$. Then
$\|f\|_2\ll XL^4/\sqrt Z$, $\|f\|_1\le\|H\|_2\ll\sqrt X L$.
By (5) and expansion of the square,
$$
 \sum_T\nu(T)|w(T)|^2
   \le \|\nu_0\|_\infty\|f\|_2^2+O(Z^{-3}\|f\|_1^2)
   \ll XL^8/Z .
$$
Since $\rho(I)\ll1$ and $\rho\ll L\nu$, Cauchy–Schwarz bounds
$|\sum_T\rho(T)w(T)|^2\ll XL^9/Z$. Duality gives
$$
      \int_{\mathfrak m}|\widehat\rho H|^2\ll XL^9/Z.         \tag{7}
$$

## 3. Counting and retaining prime anchors

The Fourier coefficient of $\widehat\rho\,\overline H$ at
$z=K-h$ counts $T$ with $p=T-z$ prime, with weight
$\rho(T)\ln p$. Replacing the product by its major-arc main
terms and zero elsewhere costs squared $L^2$ error
$O(XL^9/Z+XZ^{-17})$ by (7) and total arc length $O(Z^3/X)$.
For nonsquarefree denominators use $|\widehat\rho|\ll1$.
By Bessel's inequality the coefficient error is at most $L^{-1}$
outside $O(XL^{-A-2})$ depths.

Extending the $t$ integrals to the line costs
$O(Z^{-1}\ln^2(2Z))$ since $|U_D(t)|\ll1/|t|$ and
$\sum_{q\le Z}1/\varphi(q)\ll\ln^2(2Z)$.
The overlap $I\cap(J+z)$ is $I$. Thus the main coefficient is
$$
 \sum_{q\le Z}\frac{\mu(q)^2\eta(q)c_q(z)}{\varphi(q)^2}
          +O(Z^{-1}\ln^2(2Z)),\qquad
 c_q(z)=\sum_{a\bmod q}^{*}e(az/q).
$$
The star denotes units. Summing the absolute tail past $Z$
over $1\le z\le2X$ costs $O(XZ^{-1+o(1)})$ since for
squarefree $q$, $|c_q(z)|\le(q,z)$ and
$\sum_{z\le2X}(q,z)\le 2X\tau(q)$. At two the completed
series has factor two since $u\equiv z+3\pmod4$.
The odd factors give at least
$\prod_{\ell>2\text{ prime}}(1-(\ell-1)^{-2})>0$.
Consequently the $\rho$-mass of prime marks is at least
$\kappa/L$ for some fixed $\kappa>0$ outside $O(XL^{-A-2})$
depths.

For $1\le g\le h$, odd $a_{p-g}$ requires a prime power or
twice one by the [parity classification](../../seven.md#1-prime-endpoints-with-even-current-entries).
Exponents at least two cost $O(h\sqrt X L\|\rho\|_\infty)=o(L^{-1})$
uniformly by (4). Let $V(K)$ be the $\rho$-mass of prime marks
with some $p-g$ prime or twice a prime. For fixed integer
$t>3A+15$, expand the $t$th moment over $T_i$ with weights
$\rho(T_i)$, and over the $h^t$ choices of $g_i$ by a union bound.
For distinct offsets $T_i+h,T_i+h-g_i$, the
[simultaneous sieve](../../exceptional-depths.md#1-simultaneous-marks)
bounds the probability over $K$ in its class by
$O_t(((\ln L)^4/L)^{2t})$. All underlying primes exceed $X/10$.
Any coincident pair of offsets fixes one $T_i$ in terms of another.
Thus
$$
 \mathbb E V(K)^t\ll_t h^t
      \left(((\ln L)^4/L)^{2t}+\|\rho\|_\infty\right).
$$
By Markov the mass exceeds $\kappa/(2L)$ at only
$O(XL^{-A-2})$ depths. The surviving mass and (4) now give
the proposition after summing over the four classes.

For the last assertion repeat with $d$ replaced by any
$4\le d'\le d$. All estimates hold uniformly, using
$O_{c,A}(d\ln d)$ in (3), (4) and the exponent of the final count,
and $d'^2/2$ in the leading terms. The union over $O(\sqrt L)$
precisions fits within the stated exception bound.
