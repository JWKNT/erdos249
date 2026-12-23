# A finite lower bound on the bounded-gap tuple construction

Consider 50 admissible positive-slope affine forms $a_i n+b_i$
with integer coefficients. Suppose **one slope $A$ is a multiple
of all the others**, and each $d_i=A/a_i$ has no prime factor
outside $\{2,3\}$. For every pair of prime hits allow two columns
formed by multiplying the respective primes by fixed positive
integers chosen separately for that pair. Require bounded distance
between their arguments and a fixed nonzero difference of totients
on prime values, as polynomial identities.

**Result.** The smallest achievable maximum absolute totient
difference in this class is **138**. The [tuple](README.md)
attains it, with $A=576$. The lower bound is computer-assisted.
It does not cover other slope ratios, tuples without such a
dominating slope or methods using more information than the two
unspecified hits.

## 1. Exact cost

Restrict $n$ to a common allowed parity, retaining admissibility
by invertibility at odd primes. This doubles all slopes without
changing any ratios, and the new intercepts are odd. Use the
new notation $a_i n+2x_i+1$ and $A$. Put $z_i=d_i x_i$.

For levels $d,e$ let $g=(d,e)$ and $u=d/g$, $v=e/g$.
The multipliers must be $\lambda u,\lambda v$ for bounded distance.
For the leading terms of the totients to cancel, the multipliers
must have equal totient-to-argument ratios. This is equivalent to
having the same prime support. Indeed after removing common primes
from the products of $(p-1)/p$, the largest remaining prime
cannot cancel. Since $(u,v)=1$, $\lambda$ must be a multiple of
$\operatorname{rad}(uv)$. For large prime hits the resulting
absolute difference of totients divided by two is
$$
 \varphi(\lambda)|z_i-z_j|/g .
$$
The smallest possible coefficient is attained by
$\lambda=\operatorname{rad}(uv)$. Its totient is 2 when the
exponents of 3 in $d,e$ differ, and 1 otherwise. Thus it suffices
to exclude 50 **distinct** locations with
$$
 |z_i-z_j|\le T\gcd(d_i,d_j)/c_{ij},\qquad T=68,\qquad
 c_{ij}=1+\mathbf 1_{v_3(d_i)\ne v_3(d_j)},                   \tag{1}
$$
Here the constant $T$ bounds half the totient difference.

## 2. Finite relaxation

Shift each $z_i$ by the same multiple $A t$. This is the change
$n\mapsto n+2t$. Choose $t$ so that all new intercepts are
nonzero modulo 3, using admissibility there. Let $Z,Z+D$ be the
extreme locations of level 1, allowing $D=0$. In relative
coordinates $z=z_i-Z$ we have $0\le D\le T$, every location lies
in $[D-T,T]$, and levels divisible by 3 lie in
$[D-T/2,T/2]$, by (1).

Truncate each level $2^j3^k$ to
$d=2^{\min(j,7)}3^{\min(k,3)}$. Set $N=128\cdot27$ and
$w=Z\bmod N$. Every retained level must satisfy $d\mid w+z$.
A truncated level with $128\mid d$ or $27\mid d$ is a wildcard,
subject to no further congruence tests. This is a relaxation.
The use of truncated levels in (1) loses no possibility. If
the gcd drops, the new gcd is at least 27 and the resulting
distance allowance exceeds the whole range. Otherwise $c_{ij}$
can only decrease.

For all other levels $3d\mid N$, so the condition at 3 is
$1+2(w+z)/d\not\equiv0\bmod3$. At each prime $5\le p\le47$
the residues
$$
                        2(w+z)+d\pmod p
$$
must omit some class. Indeed multiplying the affine forms by the
levels makes their slopes equal to $A$, and replacing $Z$ by $w$
translates all intercepts by the same amount after multiplication.
Even when $p\mid A$ the original intercepts must omit zero.
No compatibility between the omitted classes at different primes
is needed for this necessary condition.

## 3. Enumeration

Run [exhaust.cpp](exhaust.cpp) with C++17.

```sh
c++ -O3 -std=c++17 -Wall -Wextra -pedantic exhaust.cpp -o exhaust
./exhaust
```

For all $69\cdot3456$ boxes $(D,w)$ form the lists of allowed
locations by level. Branch on an omitted residue at each prime.
If one choice removes nothing, no other choice can do better.
The following tests prune branches.

* Both extreme locations must survive at level 1. At least 50
  distinct locations must remain.
* If fewer than 50 locations have any option other than a pure
  positive power of 3, at least one pure power of 3 must be used.
  Try each possible such location in turn. All pure powers of
  2, including 1, must lie within distance $T/2$ of that location.
  Even allowing the other levels freely, some such choice must
  leave at least 50 positions.

Finally, the search takes or skips each position, testing all
surviving level choices against previously taken positions using
(1). It even permits either extreme position to be skipped at this
stage. The [run](result.txt) finds no survivor. Since nonzero
totient differences at large arguments are even, this excludes
every bound strictly below 138 in the stated class.

As a positive control, setting $T=69$ in the source and recompiling
gives a survivor at $D=37$, $w=158$. Survival in this relaxation
is only a necessary test. The actual upper bound comes from the
separate 50-form certificate.
