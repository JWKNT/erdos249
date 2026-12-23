# Moving one prime column to prescribe low bits of the current pairing

Let $a_n=\varphi(n)/2$ for $n\ge3$. Fix $0<c<C$ and an integer
$s\ge1$. Take any real interval $J\subset[cX,CX]$ of length at
least $cX$ and any set $\mathcal H$ of at most $s$ **distinct nonzero**
integer offsets, with $|h|\le CX$ and $p+h\ge3$ for all $p\in J$.
The interval and offsets may depend on $X$. Put $\theta=0.4736$ and fix
$$
   0<\alpha<\frac{5}{12(1+s/\theta)},\qquad
   m=2^{\lfloor\alpha\log_2 X\rfloor}.
$$

**Proposition.** For all sufficiently large $X$, for every
$t\bmod m$, there are
$$
               \gg_{c,C,s,\alpha}\frac{X}{m^{s+1}\ln X}        \tag{1}
$$
different primes $p\in J$ such that
$$
     a_p\equiv t\pmod m,\qquad
     a_{p+h}\equiv0\pmod m\quad(h\in\mathcal H).            \tag{2}
$$
In fact one can replace $s$ by $|\mathcal H|$ in (1). A list
with repeats uses the same condition only once. A zero offset is
the prime itself and gets the value $t$, so one cannot ask it
also to vanish unless $t=0$.

## 1. A uniform progression estimate

Fix $0<B<5/12$. For $q\le X^B$ and $(a,q)=1$ we have
$$
       \#\{p\in J:p\equiv a\pmod q\}
              \gg_{c,C,B}\frac{X}{\varphi(q)\ln X}             \tag{3}
$$
except possibly if $q$ is divisible by a member of a set
$\mathcal E(X)$ of $O_{c,C,B}(1)$ integers. The set can be
chosen **without powers of two**. It is independent of $J,a$.

Indeed, apply [Alford, Granville and Pomerance, Theorem 2.1,
pp. 712–715](https://math.dartmouth.edu/~carlp/PDF/paper95.pdf#page=10)
with $A>12/5$ and $\delta>0$ such that $1/A-\delta>B$.
Use their $x=(1+C)X$ and $y$ at the two endpoints of $J$. Their
range $q\le\min(X^{1/A-\delta},yX^{1/A-\delta-1})$ then covers
$q\le X^B$ for large $X$. Choose their relative error below
$c/(8C)$ and subtract the two estimates for the log-weighted
prime counts. This proves (3), with the ordinary prime number
theorem covering $q=1$.

The exceptional integers are defined in that proof just after
(2.8) on p. 714. They are conductors $d\le X^{1/A-\delta}$ of
primitive characters with a zero in
$$
        \Re z\ge1-\rho/\ln X,\qquad |\Im z|\le\nu,
$$
where $\rho,\nu$ are fixed. For $d=2^j$ the zero-free region of
Iwaniec as stated in [Thorner and Zaman, (3.1) and the discussion
before (3.2)](https://arxiv.org/pdf/2108.10878#page=6) excludes
such zeros for large $X$. Indeed $\operatorname{rad}(d)=2$,
so for bounded height the zero-free width is at least a constant
times $(\ln X\ln\ln X)^{-3/4}$, apart from a possible real
exceptional zero. A real primitive character of conductor a power
of two has conductor at most eight and cannot contribute such a
zero for large $X$, by nonvanishing at one. This proves the
claim about $\mathcal E(X)$.

## 2. The prime divisors of the shifted columns

Choose $b_0,b_1$ with
$$
        \alpha/\theta<b_0<b_1,\qquad
        \alpha+s b_1<5/12 .
$$
Fix $B$ strictly between $\alpha+s b_1$ and $5/12$ and take
$\mathcal E(X)$ from (3). Form a pool of primes $r$ in
$[X^{b_0},X^{b_1}]$ with $r\equiv1\pmod{2m}$. Delete the
primes dividing any member of $\mathcal E(X)$ or any $h$ in
$\mathcal H$. This deletes only $O(1)$ primes, since each such
nonzero integer has absolute value $O(X)$ and $r\ge X^{b_0}$.
For the remaining pool $\mathcal R$ we have
$$
                         \sum_{r\in\mathcal R}\frac1r\gg1/m.    \tag{4}
$$
For every $Y\in[X^{(b_0+b_1)/2},X^{b_1}]$ the
[Harman bound for powers of two](../../harman.md#1-the-prime-input-including-powers-of-two)
gives $\gg Y/(m\ln Y)$ primes up to $Y$ in this class. Indeed
$\ln(2m)/\ln Y$ is bounded strictly below $\theta$. Subtracting
at most $1+X^{b_0}/(2m)$ earlier candidates leaves the same lower
bound. Partial summation, integrating this counting function against
$dY/Y^2$ on the indicated interval, gives (4). The deletions cost
$O(X^{-b_0})=o(1/m)$, even with any fixed power of $\ln X$ in
place of the bounded number of deletions.

Assign to the offsets distinct primes $r_h\in\mathcal R$. Solve
$$
        p\equiv 2t+1\pmod{2m},\qquad
        p\equiv -h\pmod{r_h}\quad(h\in\mathcal H).
$$
The resulting class modulo $q=2m\prod_h r_h$ is reduced,
$q\le X^B$, and no exceptional integer divides $q$. Indeed
each exceptional integer has an odd prime factor, and none of
our assigned primes divides it. Thus (3) gives
$\gg X/(m\ln X)\prod_h r_h^{-1}$ prime solutions in $J$.
For these solutions $a_p\equiv t\pmod m$ and
$r_h-1\mid\varphi(p+h)$ even if $r_h$ occurs repeatedly in
$p+h$. This is (2).

In summing the lower bound over assignments, excluding any
previously used primes still leaves a reciprocal sum $\gg1/m$
at each step by (4). Each $p$ is counted $O(1)$ times since
each $p+h\le2CX$ has only $O_{C,b_0}(1)$ prime divisors
$\ge X^{b_0}$. This proves (1).

## 3. Application to two fixed endpoints

Let $i<j$ be endpoints of size $O(X)$, $\Delta=j-i$.
Suppose the admissible depths $K\asymp X$ contain an interval
of length $\gg X$ on which both $i-K,j-K$ are legal columns
in $[K+3,2K+2]$. Put
$$
           F_v=a_{i-K+v}-a_{j-K+v}.
$$
For any fixed integer $w\ge0$ take
$$
  \mathcal H=\{1,\ldots,w\}\cup\{\Delta,\Delta+1,
                      \ldots,\Delta+w\},\qquad s=2w+1.
$$
The two lists may intersect. They contain no zero, since we have
chosen the **earlier** endpoint for the varying prime $p=i-K$.
The proposition, with $J$ the reflected depth interval, gives
(1) distinct depths for each $t$ at which
$$
              F_0\equiv t,\qquad
              F_1\equiv\cdots\equiv F_w\equiv0\pmod m.       \tag{5}
$$
The same proof works for sums. For a reversed difference prescribe
$-t$ instead. With $w=0$ we may take **any** $\alpha<370/2763=0.133912\ldots$.
For $t=1$ the current pairing is odd and exactly one modulo $m$.

If a midpoint condition, exact or approximate, holds at a fixed
precision $d\le\min K$ in that interval, (5) preserves it.
Indeed $W_K(i-K)=\sum_{v=0}^{K-1}2^v a_{i-v}$ modulo $2^d$
depends only on $i,d$, and likewise for $j$. Thus the
[variable precision test](../../rare-pairs.md) and
[quadratic modulus approximation](../../folded-pair.md) retain
their irrationality equivalences with (5) imposed. In the latter
use the proportional interval with constant modulus and error,
where the strict error bound holds throughout.
This does not imply the integer equality $F_0=1$.
