# An exact sign test on two odd moduli

The odd modulus $2^d+1$ turns a difference of positions into a
**sum** of positive tails. Subtracting the low binary labels
before division lets us use every starting point. The following
criterion uses only the signs of centered residues, with no
search for a repeated label or a later binary split.

Let $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\quad
 P_i=\sum_{n=3}^i2^{i-n}a_n,\quad
 A_k(i)=P_i\bmod 2^k\in[0,2^k),\quad
 s_i=\sum_{n\ge1}2^{-n}a_{i+n}.
$$
Then $P_i+s_i=2^{i-1}(S-3/4)$.

## 1. The finite signs

At integer $X$ set $L=\ln X$, $B=\ln L$ and
$Q=\operatorname{lcm}(1,\ldots,\lfloor\sqrt B\rfloor)$.
Take integers $k=k(X)\ge0$ and $d=d(X)\ge1$ of size $O(L)$
such that, eventually,
$$
 k(X+1)-k(X)\in\{0,1\},\qquad Q(1+X2^{-k})=o(2^d).          \tag{1}
$$
For example, $k=\lfloor2B\rfloor$ and
$d=\lfloor\log_2(X/L^\alpha)\rfloor$ work for $0<\alpha<2\ln 2$,
since $Q\le\lfloor\sqrt B\rfloor!=L^{o(1)}$.

Use the same $k,Q,d$ throughout the test at $X$. Form the small
nonnegative integers
$$
 b_j=\frac{2A_k(j-1)+a_j-A_k(j)}{2^k},
 \qquad X<j\le X+w+d+1,\qquad w=d+\lceil 2\log_2 B\rceil+6.
$$
In fact $b_j=\lfloor(2A_k(j-1)+a_j)/2^k\rfloor$. For
$t\in\{d,d+1\}$, $M_t=2^t+1$, and $X\le i\le X+w$ take the
unique centered residue
$$
 r_{i,t}\equiv Q\sum_{j=1}^{t} 2^{t-j}b_{i+j}\pmod {M_t},
 \qquad -M_t/2<r_{i,t}<M_t/2.                               \tag{2}
$$

**Theorem.** $S$ is irrational if and only if, at unbounded
integer $X$, **at least one** of the residues (2) is nonnegative.
A zero is counted. The test reads the $k+w+d+1$ consecutive
totients at $X-k+1$ through $X+w+d+1$. No prime distribution
estimate is required.

For a shorter read one may change $Q$ to
$\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln B}\rfloor)$,
take $k=\lceil\log_2 X\rceil$ and $d=\lceil\log_2 B\rceil$.
Then $Q=B^{o(1)}$, so (1) holds, and the length is
$\log_2 X+O(\log B)$. With this choice $b_j\le 2$
for all large $X$. These two parameter choices trade the
size of the initial binary label against the size of the two
odd moduli.

## 2. Proof

At this scale define
$$
 V_i=(P_i-A_k(i))/2^k,\qquad u_i=(s_i+A_k(i))/2^k>0.
$$
The recurrences are
$$
 V_{i+1}=2V_i+b_{i+1},\qquad u_{i+1}=2u_i-b_{i+1}.           \tag{3}
$$
Throughout the test $u_i,b_j\ll 1+X2^{-k}$ since
$s_i\le (i+2)/2$. If $S$ is rational, $Q$ eventually contains
its odd denominator part, so $Q(V_i+u_i)$ is integral, hence
$Q u_i$ is integral too. By (3) and $2^t\equiv-1\pmod{M_t}$,
$$
 r_{i,t}\equiv Q(2^t u_i-u_{i+t})
          \equiv -Q(u_i+u_{i+t})\pmod {M_t}.
$$
By (1) the last integer is strictly negative and in the centered
range. This proves necessity of eventual negativity.

Conversely assume all the signs at $X$ are negative. Iterating
the first relation in (3) shows that (2) is the centered reduction
of $Q(V_{i+t}-2^t V_i)$. Therefore
$$
 r_{i+1,t}\equiv 2r_{i,t}+Q(b_{i+1}+b_{i+t+1})\pmod {M_t}.
$$
The expression on the right lies strictly between $-M_t$ and
$M_t/2$ by nonnegativity of the $b$'s and (1). In this interval
only the centered representative of a negative centered residue
is possible. Thus the congruence is an equality for $X\le i<X+w$.

Put $e_{i,t}=r_{i,t}+Q(u_i+u_{i+t})$. By (3),
$e_{i+1,t}=2e_{i,t}$. Since $|e_{X+w,t}|\ll 2^d$, we obtain
$|e_{X,t}|\ll 2^{d-w}\ll B^{-2}$. The delayed terms eliminate:
$$
 2e_{X,d}-e_{X,d+1}
   =2r_{X,d}-r_{X,d+1}+Q(u_X+b_{X+d+1}).
$$
Consequently, with $\|\cdot\|$ denoting distance to the integers,
$$
          \|z_X\|\ll B^{-2},\qquad
          z_X=Q\frac{s_X+A_k(X)}{2^k}.                        \tag{4}
$$

If all the signs are negative at every sufficiently large $X$,
apply (4) at successive scales. Denote next-scale parameters
by primes. For both choices of $Q$, $Q'/Q$ is a positive
integer $\ll\sqrt B$. By (1)
$$
  A_{k'}(X+1)\equiv 2A_k(X)+a_{X+1}\pmod {2^{k'}} .
$$
Using the tail recurrence gives
$$
         z_{X+1}\equiv (Q'/Q)2^{1+k-k'} z_X\pmod1.
$$
By (4) the centered errors now satisfy this as an exact
multiplication, since the product on the right after centering
$z_X$ is $O(B^{-3/2})$. The multiplier is an integer at least
one, while the errors tend to zero. Hence $z_X$ is eventually
integral. This makes $s_X$ rational and so $S$ rational, as
claimed.

This proof does not establish the occurrence of a nonnegative
sign at unbounded scales. It supplies a criterion on the actual
local coefficients.
