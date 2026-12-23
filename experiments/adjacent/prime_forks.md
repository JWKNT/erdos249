# Two primes and one forward congruence

Let $X$ be large, $L=\ln X$, $B=\ln L$,
$r=\lceil\log_2(XB)\rceil$, $M=2^{r+1}$ and $a_n=\varphi(n)/2$.
Take $J=[2.4X,2.7X]$ and write
$$
                 F(t)=\sum_{u=1}^r2^{r-u}a_{t+u}\pmod M.
$$
The start $t$ itself is **excluded**. Consider the single test
$$
       F(p)=F(q),\qquad p,q\text{ prime},\qquad
       p\equiv3,\quad q\equiv1\pmod4,\qquad p+r,q+r\in J.       \tag{1}
$$

**If (1) occurs at unbounded scales, the series is irrational.**
There is no depth variable or parity filter in (1).
The proof also works with any nonsquare $q\equiv1\bmod4$
in the window, and $p$ can be any odd power of a prime $3\bmod4$.

## 1. Recovering the odd pairing

Every nonsquare integer $v>1$ congruent to one modulo four has
even $a_v$. Indeed if it has two different prime factors this
follows by multiplicativity. A single odd prime power has odd
half-totient only if the prime is $3\bmod4$, in which case
the exponent would have to be even.

For $X\le K\le1.05X$ put $u=p+r-K$, $v=q+r-K$. Both are
in $[K+3,2K+2]$ and
$$
          W_K(u)-W_K(v)\equiv F(p)-F(q)+2^r(a_p-a_q)
                                   \pmod M.                   \tag{2}
$$
Here $a_p$ is odd and $a_q$ even. Thus (1) gives exactly $M/2$.
There are $\gg X/L$ depths for which $u$ is prime $3\bmod4$
by the prime number theorem in a fixed progression. At each
such depth $v\equiv1\bmod4$. Squares cost $O(\sqrt X)$
exceptions, so we retain $\gg X/L$ depths with odd current
pairing using coefficients $+1,-1$.

If $S$ has odd denominator part $Q$, then $Qs_i$ is eventually
integral for $s_i=\sum_{t\ge1}2^{-t}a_{i+t}$. Hence
$QW_K(n)\equiv-Qs_{K+n}\pmod M$ at large depths. Since
$0<s_i\le(i+2)/2$, the midpoint forces $2^r\le 1.35QX+Q$,
contradicting $2^r\ge XB$ as $X\to\infty$.

## 2. Exactly what is left to prove

Let $k=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1$. Use the primes
$p$ with $p+r\in J$ for which $2^k\mid F(p)$. This retains
all but $o(X/L)$ primes of either class. Indeed in the
[prime-centered estimate](../../prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
use the shifts $r-v$ for $0\le v<k$. They are nonzero and
smaller than $\exp(B^2)$, the lower cutoff for the auxiliary
primes in that proof. Consequently all the excluded classes
there remain distinct. Its per-shift error is
$O(X B^{-40}/\ln Y)$ with $\ln Y\asymp L/B$, which suffices
after summation. This application uses the factors $\ell-1$
from the distinct primes $\ell$ dividing each $p+r-v$.

Write $P$ for the number of retained primes, $N=M/2^k$ and
$z_p=F(p)/2^k\bmod N$. We have
$$
       P\asymp X/L,\qquad N=X L^{-2\ln2+o(1)}=o(P).
$$
In particular at least $(P-N)/2$ disjoint pairs match in
the forward record if the classes are ignored. This argument
alone allows **all** of them to have the same class within each pair.

To retain both ways a midpoint can arise, write
$\chi_4(p)=1$ at primes $1\bmod4$ and $-1$ at primes $3\bmod4$.
For each $b\bmod N/2$ group the primes with $z_p\equiv b\bmod N/2$.
Let $P_b^+,P_b^-$ count the two signs of
$$
                     \chi_4(p)(-1)^{\lfloor2z_p/N\rfloor}.
$$
Use $0\le z_p<N$ here. By (2), two primes in the same group
give a midpoint exactly when their signs are opposite. This
includes (1), and also pairs of the same prime class whose
forward records differ by $M/2$. In that latter case use
[the two-form sieve](../../seven.md#1-prime-endpoints-with-even-current-entries)
to ensure the current partner is even at $\gg X/L$ depths
marking the first prime position.

Put $e(t)=\exp(2\pi i t)$. The total number of unordered midpoint
pairs of these prime starts is exactly
$$
 \sum_b P_b^+P_b^- =
 \frac{1}{2N}\left(
 \sum_{\substack{0\le t<N\\t\ \mathrm{even}}}
       \left|\sum_p e(tz_p/N)\right|^2
 -
 \sum_{\substack{0\le t<N\\t\ \mathrm{odd}}}
       \left|\sum_p \chi_4(p)e(tz_p/N)\right|^2
 \right).
$$
Indeed orthogonality on the even frequencies gives
$(N/2)\sum_b(P_b^++P_b^-)^2$, and on the odd frequencies
it gives $(N/2)\sum_b(P_b^+-P_b^-)^2$.
Thus a sufficient estimate at unbounded scales is
$$
 \frac{2}{N}\sum_{t\ \mathrm{odd}\bmod N}
       \left|\sum_p\chi_4(p)e(tz_p/N)\right|^2 < 2P^2/N .
                                                               \tag{3}
$$
The right side is $P L^{2\ln2-1+o(1)}$, larger than the
diagonal $P$ by an unbounded factor. This uses just the zero
frequency in the first sum. We have no proof of (3).
Failure of every midpoint at a scale would give an exact
predictor of $\chi_4(p)$ from $z_p$, with only $N/2=o(P)$
binary choices, one for each $b$.

## 3. Computation for the unmodified totient

The [full table](prime_forks.tsv) uses **all** prime starts in
the interval, with no divisibility filter. Condition (1) holds
at 12 of the 16 tested powers of two, including every one from
$2^{15}$ through $2^{25}$. It fails at $2^{11},2^{12},2^{13},2^{14}$.
These failures only concern the narrower prime-pair test.

At $X=33,554,432$ and $r=27$ we found 2,155 cross-class pairs
agreeing at $r$, of which 1,064 agree in the full forward record.
One can select 1,059 disjoint full pairs. The smallest gap is 198.
An example is
$$
  p=85,037,327,\quad q=85,037,129,\quad F(p)=F(q)=50,180,372 .
$$
At $K=33,554,463$ the column positions are $51,482,891$
and $51,482,693$. The first is prime $3\bmod4$ and the second
has even half-totient. The weighted difference is $2^{27}$
modulo $2^{28}$.

Reproduce in this directory with

~~~sh
c++ -O3 -std=c++17 prime_forks.cpp -o /tmp/prime_forks
/tmp/prime_forks 25 > prime_forks.tsv
python3 -B check_forks.py
~~~

The [scanner](prime_forks.cpp) sorts records by the full residue,
then by prime. In a group containing $u,v$ members of the two
classes, the pair count is $uv$ and a largest matching has
$\min(u,v)$ pairs. A nearest opposite-class pair occurs at a
change of class in sorted order. Sorting again after removing
the last bit gives the low pair count. The [independent check](check_forks.py)
uses trial division and direct summation for all listed witnesses
and for the full counts through $X=32768$.
