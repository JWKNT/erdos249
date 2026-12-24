# Visibility before the two prime tests

Use the notation of [the smooth two-prime return](smooth-two-primes.md).
In particular
$$
 A=97268380,\quad B=78144110,\quad D=2530\cdot31250,
 \quad \mathcal S=\{2,5,11,23\},\qquad n=Ax,\quad v=Bx-1.
$$
A **hit** means that $x$ is supported on $\mathcal S$, satisfies
(1) there and gives both primes $p=(Ax+1)/9,\ q=(Bx-1)/3$.
Write $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ and $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
The entering level is $m(x)=1+v_2(P_{n-1}-P_{v-1})$.

## 1. A dense restriction and a sufficient count

Fix $0<\delta\le10^{-4}$, a sufficiently large constant $T\ge10^6$
and any fixed positive multiple $R$ of $18,256,312,36$ and every
$r-1$ for primes $r\le T$ outside $\mathcal S$. Use the candidates
$$
 x=D^{-1}\left(\prod_{\ell\in\mathcal S}\ell^{b_\ell}\right)^R,
                  \qquad b_\ell\ge1.
$$
They satisfy the required congruences and pass the prime tests
modulo every prime through $T$, as in Section 4 of the linked note.
Call a candidate good if
$$
 \sum_{\substack{r>T,\ r\mid w\\ r\text{ prime}}}\frac1r
              <\delta\qquad
 w\in\{n+1,v,v+2,v+3,\ldots,v+10\}.                            \tag{1}
$$
At fixed $\delta$, in exponent boxes $1\le b_\ell\le Z$ the lower
limiting proportion of good candidates tends to one as $T\to\infty$,
uniformly in the choice of the fixed multiple $R$ after taking the
limit in $Z$. This allows any further fixed finite sieve by enlarging $R$.

The following bounds apply **without assuming primality**. At every
sufficiently large good candidate,
$$
 \begin{aligned}
 H_0&=2(a_n-a_v)+a_{n+1}-a_{v+1},\qquad |H_0|\le\delta v,\\
 a_n-a_v&<-v/10,\qquad t(x)=s_{n-1}-s_{v-1}<-v/8000 .
 \end{aligned}                                                  \tag{2}
$$
Among good candidates $x\le Y$, at most
$$
                  \frac{\ln Y}{\ln(4/3)}+O(1)                 \tag{3}
$$
can have $m(x)>\lfloor .497v\rfloor$. In particular there are
$\asymp_{\delta,T,R}(\ln Y)^4$ good candidates with visible entering
level through $Y$ for sufficiently large fixed $T,R$, by inscribing
and enclosing exponent boxes. The relative remainder in (2) may be
taken arbitrarily small. These statements alone do not force an
exact return or the interior drop.

At each **hit** with $m(x)\le\lfloor .497v\rfloor$, all three
levels $(m(x),3,m(x)+2)$ are visible. In fact take depths
$.498v\le K\le.499v$. Both $n-1-K,v-1-K$ are in $[K+5,2K+2]$
at large sizes, and the
[prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing for $\gg v/\ln v$ choices.
A sufficient hypothesis for infinitely many such returns is that
the count of good hits through $Y$ exceeds $\ln Y/\ln(4/3)$ by an
unbounded amount. More generally, it suffices to have arbitrarily
large good hits $x$ with **any** second hit $x<x'\le4x/3$, even
outside this exponent family.

Under **rationality of $S$**, every sufficiently large good candidate
satisfies $m(x)\le\log_2 v+O_S(1)$. Thus in that case infinitude of
good hits alone suffices for visible strict returns. None of the
statements gives a prime-pair lower bound.

## 2. Real separation for candidates

The factors $p,q$ are positive integers coprime to three. Define
$E(u)=u-1-\varphi(u)$. Subtracting the two prime formulas in
[Section 2 of the construction](smooth-two-primes.md#2-exact-cancellation)
from their multiplicative versions gives
$$
 H_0=2E(q)-3E(p),\qquad a_n-a_v=\varphi(A)x/2-\varphi(q).
$$
Since $p,q$ have no prime factors through $T$, (1) gives
$0\le E(u)\le\delta u$ for each. Now $2q=2v/3$, $3p=(n+1)/3<v$,
and $\varphi(A)/(2B)<.212$. This gives the first two bounds in (2).
The tail recurrence gives
$$
        t(x)=\tfrac14(s_{n+1}-s_{v+1}+H_0).
$$
Put $f(w)=\varphi(w)/w$ and
$$
 F(C,h)=\prod_{\ell\in\mathcal S,\ \ell\mid h}(1-1/\ell)
         \prod_{\substack{r\notin\mathcal S,\ r\mid C+31250h\\r\text{ prime}}}
                         (1-1/r).
$$
For $2\le j\le10$ the factors through $T$ of $f(n+j)$ and
$f(v+j)$ give exactly $F(38446,j)$ and $F(30887,j-1)$ respectively.
Indeed outside $\mathcal S$ one can substitute $x=1/D$ modulo
each such prime, and the resulting numerators are below $T$.
Inside $\mathcal S$ use the divisibility of $Ax,Bx$.
Hence the first product bounds $f(n+j)$ from above and the
second, less $\delta$, bounds $f(v+j)$ from below by (1).

The finite calculation is
$$
 -.003907<\sum_{j=2}^{10}2^{1-j}
  \left(\frac{38446}{30887}F(38446,j)-F(30887,j-1)\right)<-.003906.
$$
The [exact checker](experiments/adjacent/returns/smooth.py) computes
this sum using rational arithmetic. The prime sets are as follows.

| $j$ | $n+j$ | $v+j$ |
|---|---|---|
| 2 | 2,17,2969 | 62137 |
| 3 | 33049 | 2,3,7,4447 |
| 4 | 2,3,27241 | 5419 |
| 5 | 5,24337 | 2,155887 |
| 6 | 2,7,16139 | 3,5,29,239 |
| 7 | 3,21433 | 2,13,107,157 |
| 8 | 2,144223 | 191,1307 |
| 9 | 13,29,53 | 2,3,93629 |
| 10 | 2,3,5,67,97 | 7,17,43,61 |

Using $n/v=38446/30887+O(1/v)$ and keeping only the positive
part of the discarded terms,
$$
 \frac{8t(x)}v
   \le -.003906+3\delta+1.25\cdot2^{-9}+O(1/v)<-.001 .
$$
This proves (2). In particular the real difference does not vanish
even if $H_0=0$.

## 3. Large entering levels must be far apart

Let $d=n-v$, $H=\lfloor.497v\rfloor$ and $b=v-2-H$. If the
entering level exceeds $H$, then
$z=(P_{n-1}-P_{v-1})/2^H$ is integral. Since
$P_i+s_i=2^{i-1}(S-3/4)$, we have
$$
 S-3/4=\frac{z}{2^b(2^d-1)}
            +\frac{t(x)}{2^{v-2}(2^d-1)}.                    \tag{4}
$$
Suppose this also holds at any integer $x'$ with $x<x'\le4x/3$,
using primes on symbols to denote the second parameters.
The two rational approximants, if distinct, differ by at least
$1/(2^{b'}(2^d-1)(2^{d'}-1))$. But the sum of their errors times
this denominator is
$$
          O\left(v 2^{v'-v-H'+d'}\right)=o(1).
$$
Indeed $d'<.245v'$ eventually and $v'\le4v/3+O(1)$, so the exponent
is at most $.748v'-v+O(1)$. The trivial bound $|t(x)|\le2v$
suffices at both points. Thus the approximants agree, forcing
$$
            t(x')=2^{v'-v}\frac{2^{d'}-1}{2^d-1}t(x).
$$
If $x$ is good this is impossible by (2) since $v'-v\ge B$ and
$|t(x')|\le2v'$. This proves the spacing and hence (3).

Finally if $S-3/4$ has denominator $2^e Q$ with $Q$ odd,
$$
 Q t(x)= 2^{v-2}(2^d-1)Q(S-3/4)-Q(P_{n-1}-P_{v-1})
$$
is an integer divisible by $2^{\min(v-2-e,m(x)-1)}$ for large $v$.
By (2) its magnitude lies between zero and $2Qv$, strictly at
the lower end. This gives the logarithmic bound on $m(x)$.

## 4. Why (1) retains a dense pool

Write $U=\prod_{\ell\in\mathcal S}\ell^{b_\ell}$. For a prime
$r>T$, the condition $r\mid w$ in (1) requires $U^R\equiv C\bmod r$,
where $C=-31250/38446$ for $w=n+1$, and
$C=-31250(j-1)/30887$ for $w=v+j$ with $j=0,2,\ldots,10$.
All these rationals are nonzero and different from $\pm1$.
Let $g_r$ be the least common multiple of the four orders of
$\ell^R$ modulo $r$. Necessarily $C^{g_r}\equiv1\bmod r$.
Some individual order is at least $g_r^{1/4}$, so varying that
exponent with the rest fixed bounds the probability by
$g_r^{-1/4}+1/Z$.

For $P<r\le2P$, the possible primes with $g_r\le P^{1/4}$
divide the nonzero integer
$$
          \prod_{1\le g\le P^{1/4}}
           \left(\operatorname{num}(C)^g-\operatorname{den}(C)^g\right).
$$
Its absolute logarithmic size is $O(P^{1/2})$, independent of $R$.
Their reciprocal contribution is therefore $O(P^{-1/2})$.
For all remaining primes the first probability term saves $P^{-1/16}$.
Sum over dyadic ranges, and for the $1/Z$ term sum reciprocals
through $\exp(O_R(Z))$, an upper bound on $w$. The resulting
expectation of the sum in (1) is
$O(T^{-1/16})+O_R(\ln(2Z)/Z)$ by Mertens' theorem. Markov's
inequality and the eleven choices of $w$ prove the density claim.
This is a statement about candidates, with no estimate for
their relative frequency among actual prime hits.
