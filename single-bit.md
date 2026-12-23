# One selected bit per dyadic interval

Write $[z]_j=\lfloor z/2^j\rfloor\bmod 2$ for bit $j$ of a nonnegative integer, counting from the units bit $j=0$. Choose **any** nonnegative integers $j_m$, one for each interval $2^m\le n<2^{m+1}$. Put
$$
 d_n=[\varphi(n)]_{j_m},\qquad D=\sum_{n\ge1}d_n\,2^{-n}.
$$

**Theorem.** $D$ is irrational if and only if $1\le j_m\le m$ for infinitely many $m$. The selected bit may be near the bottom, the middle or the top of the integer. No growth or regularity condition on the list $j_m$ is needed.

For $n\ge3$, $\varphi(n)$ is even and less than $n$, so only positions $1,\ldots,m$ can contribute. This proves one direction. For the other, fix any positive integer $h$. We show that in every sufficiently large dyadic interval, for **every** $1\le j\le m$, there are two indices congruent modulo $h$ on which bit $j$ differs. This contradicts eventual periodicity of the binary expansion at any proposed period $h$. The two expansions of dyadic rationals are both eventually periodic, so they cause no exception.

## 1. Positions away from the top

Write $s=m-j$. For all sufficiently large $s$, choose a prime $p\equiv3\bmod4$ in $[2^s,2^{s+1})$. This uses only the [prime number theorem in a fixed arithmetic progression](https://arxiv.org/pdf/2108.10878v2#page=1), with modulus four. Then
$$
 n=2^j p,\qquad \varphi(n)=2^{j-1}(p-1)
$$
has bit $j$ equal to one, since $p-1$ is divisible by two exactly once.

Fix two distinct odd primes $r_1,r_2$ not dividing $h$. By the Chinese remainder theorem there is an integer $u\in[2^s,2^{s+1})$ congruent to $p\bmod h$ and divisible by both primes, as soon as $2^s\ge hr_1r_2$. Now $n'=2^j u$ lies in the same interval as $n$ and is congruent to it modulo $h$. Its totient is divisible by $2^{j+1}$, since the power of two in $n'$ supplies at least $j-1$ factors of two and the two odd primes supply at least two more. Thus bit $j$ is zero.

## 2. Positions near the top

Only a fixed finite list $0\le s<s_0(h)$ remains. For each such $s$ choose a fixed open subinterval of $(1,2)$ on which $\lfloor2^s x\rfloor$ is odd. For $s=0$ every such subinterval works. For large $m$, the prime number theorem supplies a prime $p$ with $(p-1)/2^m$ there and $2^m\le p<2^{m+1}$. Hence bit $m-s$ of $\varphi(p)$ is one.

Choose a fixed squarefree integer $R$ coprime to $h$ with $\varphi(R)/R<2^{-s-1}$. This is possible by taking a product of primes outside the finite set dividing $h$ and using divergence of the reciprocal prime sum. There is $n'\in[2^m,2^{m+1})$ divisible by $R$ with $n'\equiv p\bmod h$ for all sufficiently large $m$. Then
$$
 \varphi(n')\le n'\varphi(R)/R<2^{m-s}.
$$
Its selected bit is zero. This proves the claim for all remaining $s$, and hence the theorem.

The selected bit in $D$ has weight one. In the full series it has weight $2^{j_m}$, and contributions from other bit positions can land at the same binary place. The theorem gives no conclusion about their sum.
