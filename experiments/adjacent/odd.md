# Odd moduli at the original record length

Use the integer record
$$
       C(t)=\sum_{j=1}^r2^{r-j}a_{t+j},\qquad
       r=\lceil\log_2(X\ln\ln X)\rceil,\qquad a_n=\varphi(n)/2 .
$$
Thus $F(t)$ of [the prime-fork problem](prime_forks.md)
is its reduction modulo $2^{r+1}$. Odd congruences below are
on **the integer record**, before this reduction.

For every $1\le g<r$ one has
$$
 C(p+g)-2^g C(p)
    =\sum_{i=1}^g 2^{g-i}\big(a_{p+r+i}-2^r a_{p+i}\big).       \tag{1}
$$
This keeps just the two boundaries, even though the record
has order $\ln X$ terms.

## 1. Every fixed odd modulus

Fix an odd $D\ge3$ and any fixed positive multiple $g$ of
$\operatorname{ord}_D(2)$. Take $g$ even. For almost every prime
$p\equiv3\bmod4$ in $I=[2.45X,2.65X]$ we have
$$
                     C(p+g)\equiv C(p)\pmod D .                \tag{2}
$$
Indeed all $2g$ coefficients in (1) are divisible by $D$
for all but $o(X/\ln X)$ such primes. Apply
[the common divisor bound](../../prime-collisions.md#1-a-common-divisor-on-a-short-block)
at the fixed odd prime divisors of $D$, with the shifts
$i,r+i$. The estimate in Section 2 there applies since the
shifts are nonzero and less than its lower prime cutoff.
The same argument works simultaneously for every
$g\le(\ln\ln X)^{10}$ with $2^g\equiv1\bmod D$, using
the error $O((X/\ln X)(\ln\ln X)^{-39})$ per shift.

The partner $q=p+g$ has $a_q$ even outside $o(X/\ln X)$
exceptions for each fixed $g$ by the
[two-form sieve and parity classification](../../seven.md#1-prime-endpoints-with-even-current-entries).
If $4\nmid\operatorname{ord}_D(2)$ one can take $g\equiv2\bmod4$,
so $q\equiv1\bmod4$. Otherwise $q\equiv3\bmod4$.
Even in this last case a full dyadic match at such a composite
$q$ with $a_q$ even would prove irrationality at unbounded scales.
Equation (2) of the prime-fork proof still gives the midpoint,
and the same two-form upper sieve at the translated positions
leaves $\gg X/\ln X$ prime anchors with even partners. It is
enough that $p\ne q$ and $a_p-a_q$ be odd.

**Simultaneous dyadic assertion.** For fixed $g,D$ as above,
at any $d=\lfloor c\sqrt{\log_2 X}\rfloor$ with
$c<\sqrt{2\theta b_*}=0.66649\ldots$ in
[the pool estimate](pools.md), there are at least
$X\,2^{-d^2/2-O_{c,D,g}(d\ln d)}$ such prime starts with
$$
                C(p+g)\equiv C(p)\pmod{D\,2^{d+1}},
                \qquad a_{p+g}\text{ even}.                   \tag{3}
$$
Enforce $2^{d+1}\mid C(p)$ as in the pool proof.
For $1\le i\le g$ require in addition $2^{d+2}\mid
\varphi(p+r+i)$, using the same type of auxiliary primes.
Require $4D\mid\varphi(p+i),\varphi(p+r+i)$ with separate
auxiliary prime factors $1\bmod 4D$ from
$(L^{20000},2L^{20000}]$, $L=\ln X$. The prime number
theorem in this fixed progression permits disjoint pools,
each much larger than $L^{10000}$. Uniform sampling satisfies
(1) of the pool proof. All shift congruences on $p$ are reduced.
The extra cost in the logarithm of the modulus is $O_{D,g,c}(d)$
and the count follows exactly as there. Now (1) gives (3).

## 2. An exponentially growing odd divisor

There is also a version with $q\equiv1\bmod4$ and
$\log_2 D\asymp\sqrt{\log_2 X}$. Let $s=\log_2 X$.
Choose fixed $c>0$, $0<t<c$ with
$$
           \frac{c^2/2+ct}{\theta}+10t^2<b_* .                \tag{4}
$$
Then for every large $X$ there exist $g=(t+o(1))\sqrt s$
with $g\equiv2\bmod4$ and $D=(2^g-1)/3$ such that (3) and
$a_{p+g}$ even hold for at least
$$
                X^{1-c^2/2-ct-2t^2-o(1)}
$$
prime starts $p\equiv3\bmod4$ in $I$. Thus the starts have the two prescribed residue classes,
with the second composite.

To choose $g$, put $G=t\sqrt s$, $Y=2^{5G}$. Among $g=2h$
with prime $G/2<h<(1+1/\ln G)G/2$, the odd integers
$D=(4^h-1)/3$ are pairwise coprime by the geometric gcd
formula. There are $\gg G/(\ln G)^2$ choices by the prime
number theorem with logarithmic saving. At scale $Y$ the
[log-free zero-density estimate](../../prime-center.md#2-removing-possible-exceptional-conductors)
gives $G^{o(1)}$ conductors up to $3Y$ with a zero at
height at most $3Y$ and real part at least
$1-\sqrt{\ln G}/\ln Y$. Conductors dividing 4 do not occur
by the fixed-modulus zero-free argument there. Every other
listed conductor divides at most one of the $4D$. Choose a
$g$ with no such conductor dividing $4D$.

There are $\gg Y/(D\ln Y)$ primes in $(Y,2Y]$ congruent to
$1\bmod4D$. Indeed use [the Chen–Gupta–Li estimate](../../prime-center.md#3-primes-in-the-retained-classes)
with modulus $R=4D=Y^{1/5+o(1)}$ and interval length $Y$.
In particular $P^+(R)\le R<Y^{13/30-\epsilon/2}/R$ for
small fixed $\epsilon$, and the zero-free width times $\ln Y$
tends to infinity.

Divide this set into $2g$ disjoint pools for the odd-modulus
requests in Section 1, and use reciprocal prime weights.
For the dyadic requests use the pools there with
$\alpha>1/\theta$ sufficiently close to $1/\theta$.
To ensure disjointness, in each dyadic
pool meeting the odd-modulus list, put at most half its
intersection aside for that list and retain the rest for the
dyadic choice. Taking the floor in each intersection retains
at least half the original odd list minus $O(d+g)$ primes
after including its points outside all dyadic pools.
Repeated dyadic exponents are first split evenly among their
$O(d+g)$ slots. These polynomial losses are harmless by the
padding in the pool proof. All probabilities still satisfy
its (1). For the new pools each individual probability is at
most $Y^{-4/5+o(1)}$.

The nominal log modulus to base two is at most
$$
      \alpha(d^2/2+gd)+2g\log_2(2Y)+o(s) < b_*s
$$
with a fixed margin by (4). Here the $g$ extra dyadic
exponents are $d+2$ as in Section 1. Each new odd pool has
reciprocal sum at least $1/(D\,s^{O(1)})$.
Applying the pool estimate and accounting for multiplicity
as there gives the stated exponent. Equation (1) proves the
congruence exactly. This extra odd factor does not increase
the number of matching dyadic bits.
