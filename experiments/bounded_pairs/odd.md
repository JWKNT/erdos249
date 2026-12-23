# Forcing a fixed odd pairing with just two columns

Write $a_n=\varphi(n)/2$ for $n\ge3$. We want one **fixed** gap $g$
and one **fixed odd** $r$ for which
$$
                |a_{n+g}-a_n|=r                              \tag{1}
$$
infinitely often. The [small-gap certificate](README.md) allows
$r\le69$ but does not determine parity. Here we obtain oddness and
an optimal worst-case bound within a specified prime-tuple method.

## 1. A power of two minus one

For any fixed integer $t\ge1$, there exists $d\in\{t,2t,\ldots,49t\}$
such that infinitely often
$$
     n+2r-\varphi(n+2r)=n-\varphi(n),\qquad r=2^d-1.          \tag{2}
$$
In particular $a_{n+2r}-a_n=r\equiv-1\bmod 2^t$.

Use the 50 forms $2^{it}x-1$, $0\le i\le49$. They are pairwise
nonproportional, and $x=0$ avoids zero for every prime modulus.
By [Ford, Lemma 2](https://ford126.web.illinois.edu/wwwpapers/phink.pdf#page=2),
two fixed forms are simultaneously prime infinitely often. Write
$q$ for the smaller prime and $p$ for the larger. Then
$p=2^d q+(2^d-1)$ for a fixed exponent difference $d$. With
$n=2^{d+1}q$ we have
$$
          2p-n=2(2^d-1)=(p-1)-2^d(q-1)=\varphi(2p)-\varphi(n).
$$
The two indices even have equal cototients.

## 2. Minimizing the worst odd pairing

For some fixed odd $r\le 2^{47}+1$ and $1\le g\le 2(2^{49}+1)$,
(1) holds infinitely often. Take the 50 forms
$$
 x+1,\qquad 2^i x-1\quad(0\le i\le47),\qquad
 2^{48}x-2^{48}-1.                                          \tag{3}
$$
They have distinct roots. The only possible difficulty with
$x=0$ modulo a prime $\ell\le50$ is $\ell\mid 2^{48}+1$.
Then the order of 2 modulo $\ell$ divides 96 but not 48, so
$32\mid\ell-1$, impossible. Larger primes have at most 50
forbidden residues.

For prime hits $P_i=2^i x+b_i$ and $P_j=2^j x+b_j$, $i\le j$,
allowing two rows at exponent zero, put $z_i=(b_i-1)/2$.
The columns $2P_j$ and $2^{j-i+1}P_i$ have
$$
  g=2|b_j-2^{j-i}b_i|,\qquad r=|z_j-2^{j-i}z_i|.             \tag{4}
$$
The $z$ values are $0,-1,\ldots,-1,-2^{47}-1$. For $j<48$
the possible pairings are 1 and $2^{j-i}-1$ with $j>i$ in
the latter case. At $j=48$ they are $2^{47}+1$ and
$|2^{47}+1-2^{48-i}|$. All are odd, within the bound. The gap
bound follows directly from (4), and [the verifier](odd.py)
checks all 1,225 choices. Apply the same two-prime theorem.

### Why this worst case is sharp

Consider any 50 admissible, pairwise nonproportional integral affine
forms $P_i=s_i x+b_i$ of positive slope. For **every** possible
pair of large prime hits, suppose one uses columns $A_i P_i,A_j P_j$,
with positive fixed multipliers allowed to depend on the pair.
Require both differences, of indices and of totients, to be
constant in $x$ and the absolute normalized difference to be odd.
Then some pair has $r\ge2^{47}+1$.

Indeed, translate $x$ so all $b_i$ are odd by admissibility at 2.
Cancellation forces
$$
 A_i s_i=A_j s_j,\qquad
 \varphi(A_i)s_i=\varphi(A_j)s_j.
$$
Odd pairing requires one multiplier totient to be odd, hence 1.
That multiplier is 1 or 2. The other multiplier has the same
totient-to-integer ratio, so respectively it is 1 or a power
of two. In the second case an odd prime divisor would strictly
decrease the ratio from $1/2$. Thus all slopes are the least
slope times powers of two, and the formula for $r$ in (4) holds
also for equal slopes.

Only the least slope can be repeated. At a larger slope the
comparison with a smaller one forces $z_i$ odd, whereas a
same-slope pair needs opposite parities. Even the least slope
occurs at most twice. If it occurs twice, the largest exponent
$J$ is at least 48. The two signed residuals there against the
least slope differ by at least $2^J$, so one has absolute value
at least $2^{47}$. Otherwise the first two exponents are $0,h$
and the largest is $J\ge h+48$. The corresponding two signed
residuals at $J$ have absolute difference
$$
           2^{J-h}|z_h-2^h z_0|\ge2^{48}.
$$
Again at least one has magnitude at least $2^{47}$. Oddness
increases this to $2^{47}+1$.

This is an optimality statement for a construction that must handle
every possible pair. It gives no lower bound on the smallest odd
$r$ that actually recurs.

## 3. The midpoint condition

By [the fixed-pair transfer](README.md#3-weighted-consequences),
each conclusion above persists with the following extra condition.
At unbounded depths $K$ use the two columns in $[K+3,2K+2]$
with coefficients $+1,-1$ oriented for $F_0=r$. For any fixed
$0<c<\sqrt{2(0.4736)\cdot55/82}$ we can insist on
$$
 W_K\equiv2^{m-1}\pmod {2^m},\qquad
 m=\lfloor c\sqrt{\log_2 K}\rfloor.
$$
These coefficients attain the smallest possible nonzero integer
height. The precision is still far below $\lfloor2\log_2 K\rfloor$
in the [irrationality criterion](../../eleven-test.md).
