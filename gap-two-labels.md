# Prescribing the whole low label at gap two

Write $a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$A_d(n)=\sum_{j=0}^{d-1}2^j a_{n-j}\bmod 2^d$.
There is an absolute $c>0$ such that, at **every** sufficiently
large scale $X$ and $d=\lfloor c\sqrt{\ln X}\rfloor$, the following
holds. Given any residue $v\bmod 2^d$ and either strict sign,
there are at least $X^{0.99}$ primes $p\in[2.45X,2.65X]$ with
$$
     A_d(p)=v,\qquad A_d(p-2)=0,\qquad
                     0<|s_p-s_{p-2}|\le X2^{-d}                 \tag{1}
$$
and $s_p-s_{p-2}$ of the prescribed sign.

For each such $p$, at $\gg X/\ln X$ depths $K\in[X,1.05X]$
the positions $p-K,p-K-2$ have the first prime $3\bmod4$
and the second with even half-totient. Indeed require $p-K$
prime $3\bmod4$ and $2\bmod101$, using the prime number theorem
in this fixed progression. Both positions are legal and their
weighted columns reduce to the two labels. Thus the coefficients
$+1,-1$ give **odd current pairing** and any prescribed difference.
For every $1\le m\le d$ take $v=2^{m-1}$ for an exact midpoint
modulo $2^m$. Different precisions may use different pairs.

The [one-bit result](gap-two.md) gives a larger count for the
first bit with no prescription on the higher bits. Here we impose
a growing number of divisibility conditions without losing the
density at zero. The upper bound on the real error in (1) still
greatly exceeds the modulus. In particular this gives no violation
of the rational lower bound $|s_p-s_{p-2}|\ge2^{m-1}/q$ for a
fixed odd denominator part $q$ at the midpoint.

## 1. Choosing auxiliary primes with small total character sums

Use the smooth prime average $\mathcal P_X$ from
[the prime transfer estimate](prime-transfer.md) with $w$
supported inside $(2.45,2.65)$. Write $Q=X^{1/100}$.
For a prime $r$ define
$$
       B_r=\sum_{\substack{f\le Q\\r\mid f}}\
                    \sum_{\chi\bmod f}^{*}|\mathcal P_X\chi|.
$$
By [estimate (1)](prime-transfer.md#1-a-summable-estimate-for-primitive-twists),
$\sum_{r}B_r\ll\ln X$, since $f$ has $O(\ln X)$ prime factors.

Choose $d+1$ distinct primes $r_1,\ldots,r_{d+1}$ in
$[2^{40d},2^{40d+1}]$ with
$$
            r_j\equiv1\bmod 2^{d+1},\qquad B_{r_j}\le 2^{-20d}.
$$
The [power-of-two progression estimate, Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
gives $\gg2^{39d}/d$ primes before the weight restriction, since
the interval length divided by the totient of the modulus is
$2^{39d}$, and higher prime powers cost $O(d^2 2^{21d})$ in the
weighted count. At most $O(2^{20d}\ln X)$ are lost.

Put
$$
 D_0=101\cdot2^{d+1},\qquad D=D_0\prod_{j=1}^{d+1}r_j.
$$
Take $c$ small enough that $D\le X^{1/400}$.
For the chosen $v$, restrict to the single reduced class
$$
       p\equiv1+2v\bmod 2^{d+1},\qquad p\equiv2\bmod101,\qquad
       p\equiv j\bmod r_j\quad(1\le j\le d+1).                  \tag{2}
$$
Then $a_p\equiv v\bmod2^d$ and $2^d\mid a_{p-j}$ for
$1\le j\le d+1$ by multiplicativity. This proves both label
identities for every prime in the class.

## 2. The conditional law is unchanged in the limit

Write $I_D=\varphi(D)1_{\text{class (2)}}$. For any fixed
squarefree $b$ coprime to 202 and any reduced class $a\bmod b$
we have, uniformly in $v$,
$$
             \mathcal P_X(I_D 1_{p\equiv a\bmod b})
                          \longrightarrow\frac{\int w}{\varphi(b)}.     \tag{3}
$$
Indeed expand into characters of modulus $Db$, eventually with
$(b,D)=1$ and $Db\le Q$. The absolute value of every coefficient
is $1/\varphi(b)$. Terms whose primitive conductor is divisible
by some $r_j$ contribute at most $\sum_j B_{r_j}=o(1)$, since
each primitive character lifts in at most one way. The remaining
terms are just the expansion for $D_0$ instead of $D$.

For modulus $D_0 b$ use [Thorner and Zaman, Corollary 1.4 and Remark 1.5](https://arxiv.org/pdf/2108.10878v2#page=3)
with partial summation. Its logarithm is $O(\sqrt{\ln X})$
and every possible primitive real conductor divides $8\cdot101b$,
since every real character on a power of two factors through
modulus eight. Thus a possible real-zero term contributes $o(1)$
after normalization, since only a fixed finite set of primitive
real characters can occur. This proves (3), including the total
mass formula at $b=1$.

Use $\mathbb E_{X,v}$ for the probability measure proportional
to the smooth prime weights times $I_D$. Write $W_p=8(s_p-s_{p-2})/p$
as in [the one-bit local law](gap-two.md#1-the-local-law-at-a-prime).
Its limiting law is the **same** $W$ as there. Indeed (3) handles
all fixed sets of primes, since the residue modulo two is still
one and the residue at 101 is fixed. For any prime
$r\le X^{1/200}$ not dividing $D$, the character expansion for
a given unit class at $r$ gives conditional probability
$O(1/(r-1))$ by (1) of the transfer estimate, using $rD\le Q$.
The cost of omitting Euler factors above a cutoff $Y>101$ at
a given shift is thus on average
$$
            O(1/Y+d2^{-40d}+(\ln X)X^{-1/200}).                \tag{4}
$$
Here the middle term accounts for all the $r_j$, and for primes
above $X^{1/200}$ count the prime divisors directly. This proves
weak convergence by truncation uniformly in $v$.

## 3. A growing frequency range

We claim uniformly for $|t|\le 2^{2d}$ that
$$
             |\mathbb E_{X,v} e(tW_p)|\ll(1+|t|)^{-4},           \tag{5}
$$
where $e(x)=\exp(2\pi i x)$. For large positive $t$ use the
same truncation $J=\lceil12\log_2 t\rceil$, $Y=t^{12}\le 2^{24d}$
as in [the one-bit Fourier estimate](gap-two.md#2-fourier-decay).
By (4) the expected phase error is $O(t^{-9})$.

Use the [record approximation](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
with parameter $A=2$, omitting the deterministic primes 2 and 101
from the group of records. Every other prime through $Y$ is
coprime to $D$. Both approximating polynomials have conductor
cutoff $Q_0=\exp(CJ\ln Y)$, with $D Q_0\le Q$ after choosing
$c$ sufficiently small. Multiplying a polynomial by $I_D$ in
the prime average preserves the maximum absolute Fourier coefficient
because the groups have coprime moduli and $I_D$ has coefficients
of absolute value one. All resulting conductors are at most
$D Q_0$. Thus the same comparison bound applies to this
conditional prime sample, by (1) of the transfer estimate and
the mass formula (3).

The model coefficients to estimate before multiplication by $I_D$
involve only conductors through $Q_0$. In particular the primes
of those conductors cost $O(t^{-\alpha}(\ln t)^2)$ in the band
of the one-bit calculation, independently of $d$ and $v$.
That calculation gives (5).

Finally apply [the shrinking interval argument](gap-two.md#4-shrinking-the-interval)
with cutoff $2^{2d}$ and width $2^{-d}$. Weak convergence, (5)
and the [strictly positive density at zero](gap-two.md#3-strict-positivity-at-zero)
give conditional probability $\gg2^{-d}$ on either prescribed
side within $|W_p|<2^{-d}$. Each prime has mass
$O(D\ln X/X)$. Thus the count is
$\gg X2^{-d}/(D\ln X)\ge X^{0.99}$ for large $X$.
Equation (2) of the one-bit calculation gives the desired bound
on the real tails.
