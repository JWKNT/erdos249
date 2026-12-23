# Independent signs on consecutive powers of one fixed prime

Use $a_n=\varphi(n)/2$, $s_n=\sum_{i\ge1}2^{-i}a_{n+i}$,
$A_m(n)=\sum_{i=0}^{m-1}2^i a_{n-i}\bmod 2^m$,
$f(n)=\varphi(n)/n$ and $V_n=2s_n/n$.

**Unit pairs.** Fix a bit $m\ge1$ and a run length $h\ge1$.
There are infinitely many primes $b$ with the following property.
For **every** $\epsilon>0$ and every word of $h$ signs, a set
of positive lower density of starting exponents $j$ realizes the
whole word. At $n=b^{j+t}$ for every $0\le t<h$ we have
$$
 \begin{gathered}
 A_m(2n)=2^{m-1},\qquad A_m(2n-1)=0,\\
             0<\pm(s_{2n}-s_{2n-1})<\epsilon n .               \tag{1}
 \end{gathered}
$$
Each pair has odd current pairing at $\gg n/\ln n$ legal depths,
chosen separately. The base is fixed before choosing the signs
or tolerance. At the first bit these examples work.

| Base $b$ | Consecutive powers $h$ |
|--:|--:|
| 31 | 2 |
| 211 | 118 |
| 631 | 4,096 |

**Choice at each power.** For the existence assertion at any
$m,h$, we can choose the same base to allow replacing (1)
at any subset of the powers by
$$
       A_m(n)=2^{m-1},\qquad A_m(n-1)=0,\qquad
                  0<\pm(3s_n-2s_{n-1})<\epsilon n .             \tag{2}
$$
The sign and the choice of test are both free at each power.
We ask for **one** test per power. The explicit table is for (1).
For simultaneous tests at the same power with varying base see
[the earlier prime sieve](power-sieve.md).

The construction also yields arbitrarily long arithmetic
progressions of exponents at the **same** base $31$ with one
fixed spacing for each length, as proved in Section 6.
The density bounds may depend on every fixed parameter including
the window width. This controls relative error. An irrationality
proof still needs much stronger absolute control.

## 1. A vector of tail limits

Fix a prime $b\ge5$, any finite list of positive integers $C$,
and a finite set $\mathcal K$ of integers $k\ne1$, possibly
negative. Put
$$
       U_C=\sum_{i\ge1}2^{-i}f(Cb+i).
$$
For arbitrary **independent** numbers $x_k\in[0,1]$, the vector
with coordinates
$$
   U_C-\sum_{\substack{k\in\mathcal K\\Cb^k\in\mathbb Z}}
           x_k\,2^{-Cb^k} f(Cb+Cb^k)                            \tag{3}
$$
is approached by $(V_{Cb^j})_C$. More precisely every neighborhood
is visited with positive lower density of $j$, even with
$j=1\bmod H$ for any fixed positive integer $H$.

Thus we can remove any prescribed fraction of the Euler product
at each shift $i=Cb^k$ separately. The fraction for a given $k$
is shared across $C$. The [single direction](power-limits.md)
is $k=0$. The proof proceeds one $k$ at a time.

For every odd prime $\ell$ give the exponent an integer value
$u_\ell$, equal to one outside a finite set $S$. Always use
$u_2=1$. For an integer $d>0$ let $u(d)$ be the residue which
equals $u_\ell$ modulo each prime power $\ell^a\Vert d$.
For primes $r\nmid b$ put $d_r=\operatorname{ord}_r b$,
$B_r=b^{u(d_r)}\bmod r$, and put $B_b=0$. Define
$$
          F_{C,i}=\prod_{r:\ CB_r=-i\bmod r}(1-1/r).
$$
Initially this is $f(Cb+i)$. For any fixed assignment the
reciprocal sum of its hit primes converges at each fixed $C,i$.
Indeed away from primes dividing $2bCi$ a hit implies that the
order of $-i/(Cb)$ is supported on $S$, since the exponent
$u(d_r)-1$ vanishes on all other prime power coordinates.
When $i=Cb$ the order would be two, which is impossible.
Otherwise the [smooth-order estimate (3)](power-rate.md#2-a-uniform-bound-for-changing-a-single-prime-coordinate)
applies with a fixed smoothness bound containing $S$.

With all primes in $S$ greater than $H$ the vector
$(\sum_i2^{-i}F_{C,i})_C$ is approached with the stated density.
To see this, take $D=\operatorname{lcm}(1,\ldots,R)^6$ for a
large fixed $R$, and $j=u(D)\bmod D$. The products using primes
$r=b$ or $d_r\mid D$ converge to the displayed ones as $R$
increases, since the prescriptions are compatible and every
fixed prime is eventually included. The tails after a finite
list of shifts are uniformly small. On this class in $[N,2N]$,
for $N$ sufficiently large depending on $R$, the mean omitted
error is $O_{b,C}(\ln R/R)$ by
[the uniform comparison (2)](power-rate.md#1-retaining-the-primes-with-fully-prescribed-order).
Its proof works for fixed $R$ followed by $N\to\infty$, since
the rounding term $D\ln\ln N/N$ tends to zero. Use Markov's
inequality and a union bound, then dyadic intervals. The same
argument works in every sufficiently long interval as in that
comparison with $P\ge(\ln\ln N)^{1+\gamma}$.

## 2. Adding one direction without changing the others

Fix an old assignment with finite support $S$, and fix $k\ne1$.
Choose $Y$ larger than all of $S$ and than $H,b,|k-1|$.
Change a finite set $Z$ of primes above $Y$ from one to $k$.

At a hit away from $2bCi$ the orders of $-i/(Cb)$ and
$-i/(Cb^k)$ divide, respectively, the part of $d_r$ supported
on $S\cup Z$ and the part outside $Z$. Thus the product of
the orders is at most
$$
                    r\,(r-1)_S ,
$$
where $(r-1)_S$ is the largest divisor supported on $S$.
If $i\ne Cb,Cb^k$, both rationals differ from $\pm1$.
Primes with $(r-1)_S>(\ln r)^2$ have convergent reciprocal sum.
Indeed for each $S$-supported value $w>1$ of this divisor, sum
over $1<r\le\exp(\sqrt w)$ with $r=1\bmod w$ to get
$O(w^{-1/2})$. The sum over $w$ converges by the finite Euler
product. At the remaining primes one of the two orders is at
most $\sqrt r\ln r$. The [small-order lemma (4)](power-limits.md#1-a-small-order-estimate)
again gives a convergent reciprocal sum, independent of $Z$.
The case $i=Cb$ was excluded directly in Section 1.

All hits at $r\le Y$ are unchanged. Consequently the effect on
each fixed shift other than $Cb^k$ tends uniformly to zero as
$Y\to\infty$. This covers the old state too by taking $Z$
empty. We need only finitely many shifts for any given accuracy.

Suppose now $i=Cb^k$ is integral. For large $r$ the condition
is $b^{u(d_r)-k}=-1\bmod r$. This says precisely that
$$
 v_2(d_r)=e:=1+v_2(1-k),\qquad
    u_\ell=k\bmod\ell^a
       \quad\text{for every odd }\ell^a\Vert d_r .              \tag{4}
$$
Indeed the element must have order two and the exponent at
two is $1-k$. No old hit is lost on enlarging $Z$. All new
hits above $Y$ are shared across the exceptional shifts for
the different $C$, taking $Y$ larger than their fixed factors.

Append primes above $Y$ in increasing order. The product
over new hits tends to zero. For this, impose on primes $r$
the class $1+2^e\bmod 2^{e+1}$ and choose a unit class
different from one modulo $b$ making $b$ a quadratic nonresidue
modulo $r$ by quadratic reciprocity. This is possible since
$b\ge5$. Also take $r=2\bmod\ell$ at each odd prime $\ell\le Y$
other than $b$. Then $v_2(d_r)=e$ and all odd prime factors
of $d_r$ exceed $Y$. Thus (4) eventually holds. Only finitely
many already have order $2^e$. The prescribed progression has
divergent prime reciprocal sum by the prime number theorem for
fixed progressions.

The change in the product on appending $\ell$ is $o(1)$
uniformly as $Y\to\infty$. A newly hit prime has $\ell\mid d_r$
and $d_r$ supported through $\ell$, by (4) and $\ell> |k-1|$.
Through $\exp(\sqrt\ell)$ the progression $r=1\bmod\ell$
costs $O(1/\sqrt\ell)$ in reciprocal sum. Above it apply
the smooth-order estimate of Section 1 to $b$ with smoothness
bound $\ell$, giving $o(1)$.

We may therefore approximate any multiplier $1-x_k$ of the
current exceptional products, with arbitrarily small change
at all other prescribed shifts. For each successive $k$ the
previous assignment is fixed and finite before choosing $Y$.
Truncate the geometric sums, including all exceptional shifts,
and make the errors at each of the finitely many steps as small
as desired. The operations on the ideal products are diagonal
contractions at distinct shifts. Their errors add at most, so
Section 1 proves (3).

## 3. A triangular system for consecutive powers

Choose $c_t=2$ for test (1) and $c_t=1$ for test (2).
Write $C_t=c_t b^t$, $T_b=(1-1/b)/2$, and
$$
       U_t^*=U_{C_t},\qquad
       W_t^*=2^{-c_t} f(c_t(b^{t+1}+1)).
$$
At $n=b^{j+t}$, multiplicativity gives
$a_n=a_{2n}=nT_b$. The recurrence $2s_{i-1}=s_i+a_i$ yields
$$
 \frac{s_{2n}-s_{2n-1}}n=\frac{V_{2n}-T_b}{2},\qquad
 \frac{3s_n-2s_{n-1}}n=V_n-T_b .
$$
Take $\mathcal K=\{-s:0\le s<h\}$ in (3).
Since $b\nmid c_t$, the direction $-s$ affects precisely the
coordinates with $t\ge s$. The attainable limit vector is
$$
        U_t^*-\sum_{s\le t} M_{ts}x_{-s},\qquad
        M_{ts}=2^{-c_t b^{t-s}}f(C_t b+c_t b^{t-s}),
        \qquad M_{tt}=W_t^*.                                   \tag{5}
$$
For $s<t$ all the shifts are distinct integers at least $c_t b$,
so $\sum_{s<t}M_{ts}\le 2^{1-c_t b}$.

In particular the following strict inequalities suffice:
$$
 U_t^*-T_b>2^{1-c_t b},\qquad T_b>U_t^*-W_t^*
                    \quad(0\le t<h).                          \tag{6}
$$
To hit $T_b$ in every coordinate solve (5) in increasing order
of $t$. After subtracting the earlier contributions the remaining
decrease needed lies strictly between zero and $W_t^*$.
Thus $0<x_{-t}<1$. These inequalities persist throughout an
open neighborhood of the target vector. Choose a vector in that
neighborhood slightly to the requested side at each coordinate,
then use (3) with a small enough tolerance. This gives the strict
signed windows simultaneously.

## 4. Primes for any fixed bit and run length

For $c=1,2$ the model at $b=1$ has values
$$
    U_c^\circ=\sum_{i\ge1}2^{-i}f(c+i),\qquad
    W_c^\circ=2^{-c}f(2c).
$$
Summation through 16 terms with remainder at most $2^{-16}$ gives
$$
 .5616<U_1^\circ<.5618,\qquad .6232<U_2^\circ<.6235,
 \qquad W_1^\circ=1/4,\qquad W_2^\circ=1/8.
$$
Thus $1/2$ is strictly interior to both intervals
$[U_c^\circ-W_c^\circ,U_c^\circ]$.

For fixed $h,m$, we can approximate these data arbitrarily
closely by $(U_t^*,W_t^*)$ for both choices of every $c_t$,
with arbitrarily large primes $b$ satisfying
$$
 b=1+2^m\bmod 2^{m+1},\qquad
    cb^{t+1}=i\bmod r_{t,c,i}
     \quad(0\le t<h,\ c=1,2,\ 1\le i\le m),                   \tag{7}
$$
where the $r_{t,c,i}$ are distinct primes $1\bmod2^{m+1}$.
Here are details. Fix a large truncation $J$, then a large
$Y>J+2$. Require $b=1\bmod r$ for all odd primes through $Y$.
At two the base is also odd. Thus all retained local factors
through $Y$ are exactly as in the model. Choose the primes in
(7) arbitrarily large above $Y$, with a unit root for each
condition, by [the polynomial root supply](power-sieve.md#1-auxiliary-primes-carrying-polynomial-roots)
applied with fixed sufficiently large precision. Fix one such
root for each prime. Their total reciprocal cost can be made
arbitrarily small, even if all are forward hits.

These prescriptions define one fixed reduced progression,
say modulo $D'$. Average over primes $b\in[B,2B]$ in it.
For any remaining prime $Y<r\le\sqrt B$, a given polynomial
$cb^{t+1}+i$ for $i\le J$ has at most $h$ roots modulo $r$.
By the [Brun–Titchmarsh argument](prime-power-units.md#2-the-two-limiting-coordinates-as-the-base-varies)
for the fixed progression, the frequency is $O(h/(r-1))$
for all sufficiently large $B$. Summing with reciprocal weights
gives $O(h/Y)$ per polynomial. Each polynomial value has only
$O_h(1)$ prime factors above $\sqrt B$. The finite list is
therefore simultaneously approximated as claimed, taking
$J,Y$, the auxiliary primes and $B$ large in order.
In fact this gives a positive relative lower density among primes
for any fixed required accuracy. Since $T_b\to1/2$, (6) holds
for all choices with sufficiently close approximations.

Fix such a base. Take $H$ divisible by the orders of $b$ at
all the primes in (7). Then $j=1\bmod H$ implies
$2^m\mid a_{cb^{j+t}-i}$ by (7), for every indicated $t,c,i$.
Also $a_{b^{j+t}}=a_{2b^{j+t}}=b^{j+t-1}(b-1)/2$ has
valuation $m-1$. This proves all the label assertions. At either
endpoint $p=n$ or $2n$, choose $K\in[0.4p,0.42p]$ with $p-K$
prime $11\bmod20$. Its half-totient is odd, while $p-K-1$
is a multiple of five and has even half-totient. This gives
the claimed legal depths and odd pairing by the prime number
theorem in a fixed progression.

## 5. Explicit unit runs

The [integer and rational check](experiments/adjacent/power_runs.py)
proves (6) for $c_t=2$ in the table above. At every exponent
the smaller of $U_t^*-T_b$ and $T_b-(U_t^*-W_t^*)$ has the
following lower bound, larger than $2^{1-2b}$.

| $b$ | $h$ | Lower bound |
|--:|--:|--:|
| 31 | 2 | 0.00515955 |
| 211 | 118 | 0.00001505 |
| 631 | 4,096 | 0.00003265 |

The check retains $J=20$ shifts and Euler factors at primes
through $2^d$, increasing $d$ where necessary. Each argument
has at most $\lfloor\log_2(2b^{t+1}+J)/d\rfloor$ distinct
larger factors. Their total reciprocal sum bounds the possible
relative loss. For the upper bound on $U_t^*-W_t^*$ simply
omit shift two, use the partial products as upper bounds and
add $2^{-J}$.

Each listed base is prime $3\bmod4$, so $a_{2n}$ is odd.
The integer $2n-1$ is $1\bmod4$ and is a nonsquare since it is
$-1\bmod b$. Its half-totient is even. Indeed an odd integer
above one with odd half-totient must be a power of a single
prime $3\bmod4$, and such a power is $1\bmod4$ only for an
even exponent. Thus the labels in (1) hold for every positive
exponent here.

## 6. Arbitrary lengths at base 31 with a fixed spacing

For every $h$ there is a positive integer $d$ such that the
unit assertion for $b=31$ holds at all $n=31^{j+td}$,
$0\le t<h$, simultaneously. The spacing $d$ can be taken
arbitrarily large before choosing the signs or tolerance.

It suffices to approximate the initial Euler products for
$2b^{1+td}+i$ by those at $2b+i$ on a sufficiently long fixed
list of shifts. The positive margins at $t=0$ from Section 5
then give (6), and the proof of (5) with indices $td$ and
directions $-sd$ works unchanged.

Choose $R$ large and fixed, $D=\operatorname{lcm}(1,\ldots,R)^6$
and $d=Dv$, averaging $v$ in $[X,2X]$ as $X\to\infty$.
For every fixed $1\le t<h$ the exponent $1+tDv$ is a subclass
of $j=1\bmod D$ of relative density $1/t$ in the corresponding
exponent interval. The [comparison of omitted factors](power-rate.md#1-retaining-the-primes-with-fully-prescribed-order)
bounds the mean reciprocal cost at a fixed shift by
$O(t\ln R/R)+o_{X\to\infty}(1)$ on that subclass. The retained
products equal the initial ones since $R$ exceeds every $2b+i$
in the list. A union bound and Markov's inequality prove the
simultaneous approximation. This fixes $d$, as required.
