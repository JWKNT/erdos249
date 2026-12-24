# Large prime divisors on a retained forward interval

Use the parameters $L=\ln X$, $B=\lceil\ln L\rceil$,
$h=\lfloor\sqrt L/B\rfloor$, $z=L/B$, $Y=e^{2h}$ and
a set $\mathcal I$ of $J\sim h^{.62}$ positive offsets through
$h$, as in [successive ties](successive-ties.md#3-preparing-the-marked-offsets).
Write
$$
        u=u_0+Wn,\qquad a=cW=X^{o(1)},\qquad
        \mu=\prod_{z<\ell\le Y}
                     \left(1-\frac J{\ell-1}\right),
$$
with $\ell$ prime. Take $N_0=X^{1-o(1)}$ consecutive parameters
$n$ with $2X<cu<2.9X$. As in that construction assume that
$W$ has no prime factors in $(z,Y]$ and
$J\sum_{\ell\mid c,\ \ell>z}1/\ell=o(1)$.
We retain $cu-1$ prime and
$$
   \ell\nmid cu+j\quad(j\in\mathcal I,\quad
                    z<\ell\le Y,\quad \ell\nmid c).               \tag{1}
$$

Fix any $i\in\mathcal I$ with $v_2(cu+i)<v_2(a)$, and let
$t=\lceil C\log_2 B\rceil$ with fixed $C\ge7$.
The number of retained parameters for which some prime
$p>X^{.01}$ divides $cu+i$ with $2^t\mid p-1$ is
$$
         \ll \frac{N_0\mu B^2}{2^t L}
                  \le \frac{N_0\mu B}{L}B^{-6}.                   \tag{2}
$$
The estimate is uniform in the marked shift and the chosen
residues. In particular it allows a prescribed prime above
$Y$ dividing $cu+i$ in the slope, and a power of two in $W$
of exponent $O(B)$. It is a per-shift estimate.

## 1. The progression and the cofactor

Write
$$
    g=(a,cu+i),\qquad (cu+i)/g=r+mn,\qquad
    m=a/g,\qquad (r,m)=1 .
$$
Here $g$ is constant, $m$ is even and $r$ is odd.
As $p>a$ eventually, write $cu+i=g s p$ with
$s\le3X^{.99}/g$ and $(s,m)=1$. Then $s$ is odd and free
of all prime factors in $(z,Y]$ by (1). Primes of $c$ in that
range cannot divide $cu+i$ since $i<z$.

Put $D=(2^t,m)$. The congruence $r+mn\equiv s\bmod 2^t s$
requires $s\equiv r\bmod D$. For each such $s$ it restricts
$n$ to one class of step $2^t s/D$. Thus the parameter for
this progression has length
$$
                  N_s\asymp N_0 D/(2^t s)\ge X^{.009}
$$
for large $X$. The cost of the power of two can be small on
a single progression. Its remaining cost occurs in the class
of $s$.

We claim
$$
   \sum_{\substack{1\le s\le 3X^{.99},\ s\equiv r\bmod D\\
                    \ell\nmid s\ (z<\ell\le Y)}}\frac1s
                   \ll \frac{LB}{D\ln Y}.                       \tag{3}
$$
Through $Y^{C_1}$, for a large fixed $C_1$, even the sum without
prime restrictions is $O(1+(\ln Y)/D)$. This suffices since
$D\le2^t=B^{O(1)}$ and $(\ln Y)^2\ll L/B^2$.
On each larger dyadic interval $[T,2T)$ sieve the progression
modulo $D$ by one root at each prime in $(z,Y]$. By the
[one-root upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
the count is
$$
       \ll (T/D)\prod_{z<\ell\le Y}(1-1/\ell)+(T/D)^{.06}
                      \ll \frac{TB}{D\ln Y}.
$$
Indeed reparameterize by consecutive integers of length
$\asymp T/D$ and choose $C_1$ sufficiently large that $Y$
lies below the permitted fixed power of this length.
There are $O(L)$ intervals, giving (3).

## 2. The two prime conditions

On the progression for $s$, the two prime forms are
$$
                p=(r+mn)/s,\qquad cu-1=gsp-(i+1).
$$
At primes $z<\ell\le Y$ not dividing $c$, the progression step
and $a$ are units, so (1) and $cu-1$ prime forbid exactly
$J+1$ classes. The condition $\ell\nmid p$ is **already included**
at $j=i$. The product over this range is
$$
   \prod_{\substack{z<\ell\le Y\\\ell\nmid c}}
                   \left(1-\frac{J+1}{\ell}\right)
                  \ll \mu\frac B{\ln Y},
$$
since each factor equals $(1-1/\ell)(1-J/(\ell-1))$ and the
omissions cost $1+o(1)$. Use the nonnegative Bonferroni upper
polynomial at even order $\asymp C_2 JB$ with sufficiently
large fixed $C_2$. Its mean on independent residues is at most
twice this product, by the factorial bound on the first
omitted symmetric sum with total weight $O(JB)$.
It expands into at most $(1+(J+1)Y)^{O(JB)}=X^{o(1)}$
progression indicators with coefficients $\pm1$.

At $Y<\ell\le N_s^\epsilon$ omit primes dividing $a s(i+1)$.
Every remaining prime has two distinct forbidden roots.
Indeed the first slope in the new parameter is $m2^t/D$,
the second is $gs$ times that slope and the difference of
the second form and $gs$ times the first is $-(i+1)$.
The omissions have reciprocal sum $O(L/Y)$. Take $\epsilon$
small and below $.01$ so both primes exceed the sieve limit.
The [two-root Selberg square](odd-valuations.md#11-a-sieve-in-one-progression)
has mean $O((\ln Y/L)^2)$ since $\ln N_s\asymp L$.
Multiply the two nonnegative upper bounds as in
[the joint count](close-prime-ties.md#6-occupancy-and-selection).
Their means multiply over disjoint primes and rounding costs
$X^{o(1)}N_s^{.06}$, negligible since $\mu=X^{-o(1)}$.
This bounds the contribution at $s$ by
$$
                   O\left(N_s\mu\frac{B\ln Y}{L^2}\right).
$$
Summing with (3) gives (2).
