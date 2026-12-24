# Actual unit splits next to two consecutive powers of two

Write
$$
 a_n=\varphi(n)/2,\qquad P_n=\sum_{i=3}^n2^{n-i}a_i,\qquad
 s_n=\sum_{i\ge1}2^{-i}a_{n+i},\qquad f(n)=\varphi(n)/n,\qquad
 V_n=2s_n/n.
$$
The [interval of limits](power-limits.md) lets $V_{2^j}$
approach $1/2$ from either side. It leaves the bit of the unit
pair unspecified. We obtain an actual midpoint by controlling
both adjacent differences, at **two consecutive powers at once**.

## 1. Statement

Fix an integer $H\ge1$, a tolerance $\epsilon>0$, and four signs
$\sigma_{l,d}\in\{-1,1\}$ for $l,d=0,1$. A set of positive lower
density of exponents $j$ has the following properties at both
$N=2^{j+l}$, $l=0,1$.

* For $d=0,1$ we have
  $$
           0<\sigma_{l,d}(s_{N+d}-s_{N+d-1})<\epsilon N.       \tag{1}
  $$
* Set $r=v_2(a_{N+1})$, $t=v_2(P_{N-1})$. Then
  $H\le r<j+l-2$ and $t\ge H$. The adjacent pair selected by
  $$
       d=\mathbf1_{t>r},\qquad m=1+\min(t,r)
  $$
  gives the exact midpoint
  $$
      P_{N+d}-P_{N+d-1}\equiv2^{m-1}\pmod{2^m}.               \tag{2}
  $$
  Thus $H<m\le j+l-2$. To select the pair one need only read
  $P_{N-1}$ modulo $2^{r+1}$.

The signs of the two selected differences may therefore be
prescribed independently by making the two signs at each power
the same. In fact for either power one can arrange odd current
pairing at $\gg N/\ln N$ depths **for both possible pairs**.
Take $K\in[0.38N,0.40N]$ with $N-K$ prime $11\bmod20$.
Its predecessor is divisible by five and two, and its successor
by four. Both have even half-totients for these large arguments.
The selected positions $N+d-K,N+d-1-K$ are legal and the
depth-$K$ columns reduce to the corresponding labels modulo
$2^m$, as in the [adjacent criterion](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase).
The two powers use separate depths.

The result holds even with $j\equiv50\bmod D_0$ for any fixed
positive integer $D_0$. In every interval of $P$ consecutive
integers in $[J,2J]$, for sufficiently large $J$ and
$P\ge C\ln\ln J$, a proportion at least $c>0$ works, where
$c,C$ may depend on the fixed parameters. Taking successively
smaller tolerances and larger $H$ gives $m\to\infty$ and
absolute error $o(N)$ along a sequence. We have no bound
tending to zero for the error divided by $2^m$.

## 2. Four independent directions

Let $b=2^{50}$ and use the two coordinates $C=1,2$.
For a positive shift $i$ put $F_{C,i}=f(Cb+i)$.
For each $k\in\{-1,0,1,3\}$ multiply every $F_{C,i}$
with $i=C2^k$ integral by a freely chosen number in $[0,1]$.
The multiplier for a given $k$ is the same for both $C$.
Denote the resulting numbers by $F'_{C,i}$.

We claim that for every finite list of positive shifts, the values
$f(C2^j+i)$ simultaneously approximate the $F'_{C,i}$ arbitrarily
closely, with the frequency and congruence assertion of Section 1.
We give the details of the adaptation of
[the independent directions for prime bases](power-boxes.md#2-adding-one-direction-without-changing-the-others)
to the even base two.

At each prime $\ell$ give the exponent a value $u_\ell=50$,
except on a finite set $S$ of odd primes exceeding $D_0$.
For an integer $d$ let $u(d)$ combine these values modulo the
prime powers exactly dividing $d$. For each odd prime $p$ let
$d_p$ be the order of two modulo $p$. Include $1-1/p$ in
the model product at $(C,i)$ if $C2^{u(d_p)}=-i\bmod p$.
At two use the usual parity factor. The original products for
$S=\varnothing$ are exactly $F_{C,i}$.

Fix an old assignment and a direction $k$. Change a finite
set $Z$ of odd primes above $Y$ from $50$ to $k$, taking
$Y$ greater than all of $S$, $D_0$ and $|50-k|$.
For $p\nmid 2Ci$ at a hit, the orders of
$-i/(C2^{50})$ and $-i/(C2^k)$ modulo $p$ divide the part of
$d_p$ supported on $S\cup Z$ and the part outside $Z$,
respectively. Thus the product of the orders is at most
$p(p-1)_S$, where the subscript denotes the largest divisor
supported on $S$. For $i\ne C2^{50},C2^k$ this gives a set
of possible hits of convergent reciprocal sum, uniformly in
$Z$. Indeed the primes with $(p-1)_S>(\ln p)^2$ have convergent
reciprocal sum by summing over $S$-supported integers $w>1$
the bound $O(w^{-1/2})$ for $1<p<\exp(\sqrt w)$ in class one
modulo $w$. At all other primes one of the two orders is at most
$\sqrt p\ln p$, and the
[small-order bound](power-limits.md#1-a-small-order-estimate)
applies to both fixed rationals. At $i=C2^{50}$ no odd prime hits,
since $2^{u(d_p)-50}$ has odd order. All hits through $Y$ are
unchanged. This proves that the other products change by $o(1)$
uniformly as $Y\to\infty$. Taking $Z$ empty and an unused direction
also proves convergence for each fixed assignment.

At the exceptional shift $i=C2^k$ the hit condition is
$2^{u(d_p)-k}=-1\bmod p$, equivalently
$$
 \begin{aligned}
   v_2(d_p)&=e=1+v_2(50-k),\\
   u_\ell&\equiv k\pmod{\ell^a}
                 \qquad(\ell^a\Vert d_p,\ \ell\text{ odd}).
 \end{aligned}
$$
For $k=-1,0,1,3$ the respective $e$ are $1,2,1,1$.
For $e=1$ use primes $p\equiv3\bmod8$ and for $e=2$ use
$p\equiv5\bmod8$. In each case two is a quadratic nonresidue
and $v_2(p-1)=e$, so $v_2(d_p)=e$. Also prescribe
$p\equiv2\bmod\ell$ for each odd prime through $Y$.
By the prime number theorem for fixed progressions this gives a
divergent reciprocal sum. All odd prime divisors of $d_p$ then
exceed $Y$. Appending primes to $Z$ above $Y$ in increasing order
eventually gives each such hit and never loses an old hit.
Only finitely many of these primes can have order $2^e$.

The cost at a single step appending $\ell$ is $o(1)$ uniformly
as $Y\to\infty$. Each new prime hit has $\ell\mid d_p$ and
$d_p$ supported on primes through $\ell$, since outside $S\cup Z$
the coordinate is 50. Up to $\exp(\sqrt\ell)$ use the reciprocal
bound $O(\ell^{-1/2})$ in class one modulo $\ell$.
Above this cutoff use the [smooth-order tail bound](power-rate.md#2-a-uniform-bound-for-changing-a-single-prime-coordinate)
at smoothness $\ell$ for base two, or the calculation at the end
of [Section 4 of the interval theorem](power-limits.md#4-varying-the-exceptional-shift).
Consequently any prescribed multiplier in $[0,1]$ can be
approximated at this shift, including the same multiplier at
both coordinates when integral. Performing the four operations
successively, taking each new $Y$ sufficiently large after fixing
the preceding assignment, gives the desired model products
to any prescribed accuracy.

## 3. Actual exponents and additional divisibility

For a fixed assignment choose a large fixed $R$ and
$D=\operatorname{lcm}(1,\ldots,R)^6$. On $j\equiv u(D)\bmod D$
the Euler products restricted to two and all $p$ with $d_p\mid D$
are the corresponding finite model products. They converge to the
full ones as $R$ grows. For $R$ sufficiently large $D_0\mid D$
and $u(D)\equiv50\bmod D_0$.

For clarity, the [omitted-prime bound](power-rate.md#1-retaining-the-primes-with-fully-prescribed-order)
applies to each fixed $C,i$, with $R$ fixed first. In an interval
of $P$ exponents in $[J,2J]$ the mean reciprocal cost on this class
is
$$
                \ll_{C,i} \frac{\ln R}{R}
                          +\frac{D\ln\ln J}{P}+\frac1J .       \tag{3}
$$
Above $J^2$ count prime factors. For smaller omitted primes the
frequency of a hit is at most
$\gcd(d_p,D)/d_p+O(D/P)$. The first term summed with weight $1/p$
is $O(\ln R/R)$ by the cited proof, and the second gives the middle
term of (3). Thus choose $R$ large and then $P/\ln\ln J$ sufficiently
large. By Markov's inequality at least half the class satisfies
the desired accuracy at every one of a fixed finite list of shifts.
The class itself has $\gg P/D$ members. This establishes the claim
in Section 2.

There is a useful additional freedom. Any open conditions on the
finite list of positive-shift products achieved at an exponent
$j_0$ recur on arbitrarily large exponents in **any** fixed
progression through $j_0$, with the same type of frequency bound.
Indeed use the constant assignment $u_\ell=j_0$ at every prime,
and take $R$ large so the progression modulus divides $D$.
The retained products eventually include all prime factors of
the fixed numbers $C2^{j_0}+i$, and (3) applies unchanged.
This argument uses positive shifts, so those numbers are nonzero.

Consequently we may additionally require
$$
          2^H\mid a_{C2^j+i}\qquad
          (C=1,2,\quad i=-H,\ldots,-1,1).                    \tag{4}
$$
In fact choose a large successful exponent $j_0$ satisfying the open
conditions. For every indicated integer $C2^{j_0}+i$ freeze every
exact odd prime power $p^a$ dividing it by refining the progression
through $j_0$ modulo the order of two modulo $p^{a+1}$.
All previous congruences are retained. At sufficiently large
exponents in this progression each of these integers must have
another odd prime factor, since its valuation at two is eventually
$v_2(i)$ while the integer grows. Use the recurrence of the
open conditions to choose such an exponent. Iterate $H+1$
times, keeping the last progression and discarding a finite initial
segment. Each argument now has at least $H+1$ distinct odd prime
factors, proving (4). Only finitely many refinements were needed
for the fixed parameters. In particular the final open conditions
still hold with the asserted frequency.

## 4. A four-variable calculation

For $N=2^{j+l}$, $l=0,1$, we have
$$
 \frac{s_N-s_{N-1}}N=\frac{V_N-1/2}{4},\qquad
 \frac{s_{N+1}-s_N}N=\frac{V_N-(1+1/N)f(N+1)}2 .
$$
It suffices to approach a full neighborhood of $1/2$ in all four
coordinates $V_N,f(N+1)$ simultaneously. The normalized tail $V_N$
differs from $\sum_{i\ge1}2^{-i}f(N+i)$ by at most $2/N$.
Thus any strict conditions obtained in the model can be imposed
by open conditions on a sufficiently long finite list of products,
leaving room for the geometric remainder and this $2/N$.

Let
$$
        U=\sum_{i\ge3,\ i\ne8}2^{-i}f(b+i),\qquad
        V=\sum_{i\ge3,\ i\notin\{4,16\}}2^{-i}f(2b+i).
$$
Write $x,y,z,w$ for the adjusted products at
$b+1,2b+1,b+2,b+8$, respectively. The four directions have
distinct indices $0,-1,1,3$. The products at $2b+2,2b+4,2b+16$
then equal $x/2,z,w$ by the doubling law and the shared multipliers.
The two normalized tail coordinates are therefore
$$
          U+x/2+z/4+w/256,\qquad
          V+y/2+x/8+z/16+w/65536.
$$
For all four target values $1/2$ we set $x=y=1/2$ and solve
$$
           w=\frac{65536}{63}(V-U/4-1/8),\qquad
           z=1-4U-w/64 .                                      \tag{5}
$$
All four variables are strictly inside their intervals
$[0,f(b+1)]$, $[0,f(2b+1)]$, $[0,f(b+2)]$, $[0,f(b+8)]$.
Indeed
$$
 \begin{gathered}
 .246<w<.267,\qquad .297<z<.298,\\
 f(b+1)>.77,\quad f(2b+1)>.66,\quad
 f(b+2)>.325,\quad f(b+8)>.332 .
 \end{gathered}
$$
Here is reproducible rational arithmetic for these bounds. Keep
the first 24 shifts and primes through $50\,000$. Each integer
in the calculation is below $2^{52}$ and has at most three prime
factors above the cutoff, counted with multiplicity. The loss
in a truncated Euler product is at most $3/50000$. For either
sum beginning at three the upper error is $2^{-24}$ and the
lower error is $3/(4\cdot50000)$.

```python
from fractions import Fraction as F

b = 2**50
cut = 50000
prime = [True] * (cut+1)
for p in range(2,cut+1):
    if prime[p]:
        for n in range(2*p,cut+1,p):
            prime[n] = False

def product(n):
    v = F(1)
    for p in range(2,cut+1):
        if prime[p] and n % p == 0:
            v *= F(p-1,p)
    return v

for n,a in [(b+1,770),(2*b+1,660),(b+2,325),(b+8,332)]:
    assert product(n)-F(3,cut) > F(a,1000)
u = sum(product(b+i)/2**i for i in range(3,25) if i != 8)
v = sum(product(2*b+i)/2**i for i in range(3,25) if i not in (4,16))
for U in (u-F(3,4*cut),u+F(1,2**24)):
    for V in (v-F(3,4*cut),v+F(1,2**24)):
        w = F(65536,63)*(V-U/4-F(1,8))
        z = 1-4*U-w/64
        assert F(246,1000) < w < F(267,1000)
        assert F(297,1000) < z < F(298,1000)
```

The two tail rows have nonsingular minor in $z,w$ as (5) shows.
By continuity the four target coordinates can be perturbed
arbitrarily in a sufficiently small neighborhood. In particular we
can prescribe the four signed errors in (1) in absolute size between
$\delta N$ and $3\delta N/2$ for a sufficiently small fixed
$\delta>0$ with $5\delta<\min(\epsilon,1/4)$.
Apply Sections 2–3 for these open conditions, including (4).

## 5. The exact bit and a remaining obstruction

For either $N$ write $D_0'=s_N-s_{N-1}$, $D_1'=s_{N+1}-s_N$.
The recurrence gives
$$
                   a_{N+1}-a_N=2D_0'-D_1'.
$$
By the chosen windows the right side is nonzero and of magnitude
below $5\delta N<N/4$. As $a_N=N/4=2^{j+l-2}$, this gives
$r<j+l-2$ and $v_2(a_{N+1}-a_N)=r$. By (4) we have $r,t\ge H$.
Set
$$
           L_0=P_N-P_{N-1}=P_{N-1}+a_N,\qquad
           L_1=P_{N+1}-P_N=2L_0+a_{N+1}-a_N .
$$
If $t\le r$, then $v_2(L_0)=t$. Otherwise $v_2(L_1)=r$.
This proves (2).

There is a quantitative obstruction to making **both** errors
small at the bit selected here. For any such $r,t$,
$$
         \max(|D_0'|,|D_1'|)\ge 2^r/3\ge 2^{m-1}/3 .
$$
Even the smaller error in the comparable windows used above is
at least two thirds of the larger one. In particular the selected
error divided by $2^m$ is at least $1/9$ in these windows. The open neighborhood
also permits very different error sizes, but this does not tell us
which of the two pairs will supply the bit, or how large $m$ is
relative to $\log_2 N$. Those limitations remain for the actual sum.

## 6. Testing the other side

Write $m_d=1+v_2(L_d)$ for $d=0,1$. Both differences $L_d$
are positive as the prefixes increase. The choice in Section 1
always gives the **smaller precision**. If $t=r$ then
$m_0=m_1=r+1$. If $t<r$ then $m_0=t+1$ and $m_1\ge t+2$.
If $t>r$ then $m_1=r+1$ and $m_0\ge r+2$. All three cases
follow from $L_1=2L_0+a_{N+1}-a_N$ and $r<j+l-2$.

In the comparable windows in Section 4, whenever $t\ne r$
the opposite side therefore has normalized error at most
$3/4$ of the selected side's error at their respective bits.
This statement about ratios uses the full prefixes. To use
that other bit in a depth-$K$ column we also need $m_{1-d}\le K$.
There is a useful test even without this last bound. If
$2^b\mid L_{1-d}$ for any $b\le K$, rationality with odd
denominator part $q$ would eventually imply
$$
      q D_{1-d}'\in2^b\mathbb Z,\qquad
                  q\ge\frac{2^b}{|D_{1-d}'|}.
$$
Indeed subtract the two identities for $P_i+s_i$. The strict
signs exclude zero. Thus it would suffice to make the last
ratio unbounded, even if the next nonzero bit lay beyond the
usable precision. We have no such lower bound on $b$.

### Checking both sides

The [unit scan](experiments/adjacent/dyadic_units.py) uses the
[earlier double calculation of local totients](experiments/adjacent/dyadic.md#exact-checks-and-reproduction)
for $N=2^j$, $11\le j\le50$. For every exponent it checks
both bits directly from the last $j$ terms and uses one common
depth for the two pairs. Here $N-K$ is prime $3\bmod4$ with
even predecessor entry, so its successor also has even entry.
We include **all** these exponents without imposing the windows
of Section 4. We observed $t<j-2$ throughout. Even for the
one exponent in this range with $r\ge j-2$, the formula
$m=1+\min(t,r)$ on the selected side follows from $t<j-2$.

| Sample | Pairs | Normalized error below one | Least normalized error, rounded |
|---|---:|---:|---:|
| Both sides | 80 | 1 | 0.209219 |
| Side selected by $t>r$ as in Section 1 | 40 | 0 | 15.359112 |

The selection chose the smaller normalized error in only three
of the forty cases ($j=44,45,47$). At $j=11$ the pair on the
left has $m_0=8$ with $K=825$, while the selected pair on the
right has $m_1=2$. The left pair gives the minimum over the
whole sample. The estimates at this small scale give no
evidence of vanishing normalized error along these powers.

In the [table](experiments/adjacent/dyadic_units.tsv), the
normalized absolute error lies between `lo/denom` and
`hi/denom`. The bounds use $2^{160}s_{N-1}=z+s_{N+159}$
with known integer $z$ and $0<s_{N+159}\le(N+161)/2$.
Compute $D_0'=s_{N-1}-a_N$ and
$D_1'=2s_{N-1}-a_N-a_{N+1}$ before division by the modulus.
All decisions use integers or rational numbers.

Run from `experiments/adjacent`.

```sh
python3 -B dyadic_units.py > /tmp/dyadic_units.tsv
cmp /tmp/dyadic_units.tsv dyadic_units.tsv
```
