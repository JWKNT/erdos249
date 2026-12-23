# The coefficient ratio at adjacent scaled primes

The [adjacent scan](experiments/adjacent/scaled/README.md) found
$B>A$ in every minimum it reported for $+A,-B$ at $t,t-1$.
We give a multiplicative reason why these ratios are feasible,
and a construction in the opposite direction too.

**Theorem.** Fix $m\ge1$, $F=2^m$ and positive coprime integers
$A,B$ with $A$ odd and $B<2A$. Put
$$
                   \rho=\frac{B}{4A-2B}.
$$
For each odd prime $r\le13$ choose a residue $b_r$ other than
$0,F\bmod r$. Define
$$
  U=\sum_{j=1}^{12}2^{-j}\,2^{-\mathbf1_{2\mid j}}
           \prod_{\substack{3\le r\le13,\ r\ \mathrm{prime}\\
                                  b_r+j\equiv0\bmod r}}(1-1/r).
$$
If $\rho<U$, the following holds for either prescribed sign
at every sufficiently large $X$. There are $X^{1-o(1)}$ distinct
$t=Fp\in[2.46X,2.51X]$, with $p\equiv3\bmod8$ prime and
all prime factors of $a_p=(p-1)/2$ greater than $X^{1/5}$, such that
$$
 \begin{aligned}
      F&\mid a_{t-k}\quad (1\le k\le m),\\
      A A_m(t)-B A_m(t-1)&\equiv F/2\pmod F,\\
      0<\ \pm(A s_t-B s_{t-1})&\ll_{m,A,B} X/\ln\ln X .
 \end{aligned}                                                   \tag{1}
$$
Here $a_n=\varphi(n)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod2^m$. Each pair admits
$\gg X/\ln X$ legal depths with odd current pairing by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing),
using a current prime $3\bmod4$ at $t-K$.

For each $1\le m\le5$, the table gives residues in prime order
$3,5,7,11,13$ and a strict lower bound on $U$.
The last column is an upper bound on $\rho$ over all reported
minima at that bit.

| $m$ | Residues | $U>$ | Largest observed $\rho$ below |
|---:|:---|---:|---:|
|1|1,1,1,1,1|0.772|0.758|
|2|2,1,1,1,1|0.647|0.626|
|3|1,1,2,1,1|0.770|0.755|
|4|2,2,1,1,1|0.626|0.614|
|5|1,1,1,1,1|0.772|0.768|

The [exact check](experiments/adjacent/scaled/ratios.py)
verifies all these comparisons. Thus **every observed coefficient
pair at its own precision** occurs infinitely often with (1),
even with the stronger block conditions. Also $A=3,B=1$ gives
$\rho=1/10$ and reverses the orientation. Neither direction
here proves the much smaller real window in the scan, where
$X/\ln\ln X$ is replaced by $F/\log_2 X$.

## 1. Why the ratio matters

Write $V_t=2s_t/t$. Since $2s_{t-1}=s_t+a_t$ and
$a_t=t(1-1/p)/4$,
$$
 \frac{4(A s_t-B s_{t-1})}{(2A-B)t}
             = V_t-\rho(1-1/p).
$$
By the prime-power formula,
$$
    V_t=\sum_{j\ge1}2^{-j}\prod_{r\mid t+j}(1-1/r)+O(1/t)
$$
with the products over primes. The error from replacing
$(t+j)/t$ by one is at most $2/t$.
We will adjust $V_t$ to either side of $\rho$ using a single
residue class for $p$ with modulus $(\ln X)^{O(1)}$.

## 2. Choosing the small primes

Put $Y=\lfloor\ln\ln X\rfloor$, $k=\lceil2\log_2 Y\rceil$,
and $W=Y^\alpha$ with a sufficiently small fixed $\alpha>0$.
At every odd prime $r\le Y$ select $t\bmod r$ other than $0,F$.
This keeps $p$ and $p-1$ nonzero there. Impose the five given
residues first. Choose distinct **fixed** primes
$r_l>F+m+20$, $r_l\equiv1\bmod 2F$, $1\le l\le m$,
using Dirichlet's theorem. Impose $t\equiv l\bmod r_l$.
These are allowed since $0<l<F$. They force the first line
of (1) and miss all twelve forward shifts. For large $X$
these primes are below $W$.

At the remaining odd primes through $W$, avoid all first
twelve forward hits as well as $0,F$, which is possible since
$r\ge17$. Now form the sum through $k$ shifts with the Euler
factors through $W$, including the prime two. Its first twelve
terms sum to $U$ and the rest sum to at most $2^{-12}$.
In the stated application $U$ is much larger than this remainder.
For arbitrary $\rho>0$ in the theorem we will adjust all $k$
terms, using only a fixed number of them to make substantial
changes.

Set the target $T=\rho+4/Y$ or $\rho-4/Y$ according to the sign.
The initial sum is above $T$ for large $X$. Process the primes
$W<r\le Y$ in increasing order. Let $v$ be the largest current
term of the sum. We can either decrease it by $v/r$ or do
nothing. Indeed $r>F+k+2$ eventually, so the chosen shift $j$
gives the allowed residue $-j$, hitting no other shift, and a
blank residue is also available. Make the decrease whenever
it keeps the sum at least $T$.

Throughout this process $v\ge c_\rho>0$: take a fixed $j_0$
with $2^{-j_0}<\rho/4$, so that the first $j_0$ terms carry
at least $\rho/2$ eventually. Choose $\alpha<1/2$ small enough
that $c_\rho\ln(1/(2\alpha))>2$. Mertens' theorem shows that
the primes between $W$ and $\sqrt Y$ cannot all give decreases.
The first skipped prime leaves a surplus at most $1/W$.
Nor can all primes between $Y/2$ and $Y$ give decreases, since
that would remove $\gg_\rho1/\ln Y$ by the prime number theorem.
Hence the final sum $V_*$ using primes through $Y$ lies in
$[T,T+2/Y]$.

## 3. The remaining factors

We give the sieve details since the prime center must still
have $a_p$ free of small divisors. Write
$$
          R=8\prod_{2<r\le Y}r,\qquad x=X/F ,
$$
with the product over primes. The conditions on $p\bmod8$
and $Fp\bmod r$ give a unit class $b\bmod R$. It has
$b\not\equiv1\bmod r$ for every odd prime $r\mid R$.
We have $R\le(\ln X)^{O(1)}$ by the prime number theorem.
Let $\mathcal P$ be the primes $p\in[2.46x,2.51x]$ in this class
with all prime factors of $a_p$ greater than $X^{1/5}$. Then
$$
      |\mathcal P|\gg
      \frac{x}{\varphi(R)\ln x}\frac{\ln Y}{\ln X}
          =X^{1-o(1)}.                                         \tag{2}
$$
Indeed use the [lower linear sieve](one-bit-unit.md#1-a-short-interval-of-rough-shifted-primes)
at level $X^{9/20}$ with sifting limit $X^{1/5}+1$. The ratio
of logarithms tends to $9/4>2$. The local densities are
$1/(r-1)$ away from $R$ and zero on $R$, giving the stated
survival product by Mertens. The dimension-one product upper
bounds for intervals of primes still hold after deleting the
small primes. The sum of absolute remainders is
$O_D(x/(\ln x)^D)$ for any fixed $D$ by Bombieri–Vinogradov
at moduli $Rd$ with $d\le X^{9/20}$ coprime to $R$.

For a shift $1\le j\le k$ the mean over $\mathcal P$ of
$$
                 \sum_{\substack{q>Y\\ q\mid Fp+j}}1/q
$$
is $o(1/Y)$ uniformly, with $q$ prime. Primes $q>X^{1/20}$
contribute $O(X^{-1/20}\ln X)$ pointwise. For each remaining $q$
the new prescribed class $p\equiv-j/F\bmod q$ is reduced and
different from one, since $q>F+k$. Upper-sieve the primes in
this class and $b\bmod R$ at level $X^{1/4}$ and sifting limit
$X^{1/10}$. This is an upper bound since fewer factors of
$a_p$ are excluded. The same dimension-one sieve gives main
bound $O(|\mathcal P|/(q-1))$ by (2), with an absolute
constant for fixed $m$. Omitting $q$ from the sieve product
costs a bounded factor. Errors summed over $q$ are negligible
by Bombieri–Vinogradov, since the moduli $Rqd\le RX^{3/10}$
repeat at most $O(\ln X)$ times, indexed by $q\mid qd$.
Thus the mean is
$O(\sum_{q>Y}q^{-2})+o(1/Y)=o(1/Y)$ by the prime number theorem.

Weight the mean losses by $2^{-j}$ and sum. Since
$1-\prod(1-u_i)\le\sum u_i$ for $0\le u_i\le1$, all but
$o(|\mathcal P|)$ primes lose at most $1/Y$ from the unrecorded
Euler factors through shift $k$. The later shifts cost
$O(Y^{-2})$. Hence $V_t$ lies on the prescribed side of
$\rho(1-1/p)$ at distance $O(1/Y)$ for these primes.
Finally $a_t=(F/2)a_p$ with $a_p$ odd, and the backward
divisibilities give $A_m(t-1)=0$. This proves (1).
