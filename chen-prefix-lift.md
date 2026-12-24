# Lifting a strict return while both entering prefixes have valuation three

There is a conditional route around the loss of the low prefix bits
in [the optimal tilt](chen-optimal-tilt.md). It uses a growing
prime tuple. The part proved unconditionally is the construction of
an admissible system and the unique binary lifting rule. The congruence
on the entering difference comes from actual cancellation, even though
the two separate prefixes have bounded valuation.

[Section 6](#6-five-prime-forms-at-fixed-precision) gives a second
version with just five prime forms, at the cost of losing the
quantitative growth rate.

Write $L=\ln X$, $B=\ln L$, $a_j=\varphi(j)/2$ for $j\ge3$,
$P_2=0$, $P_j=2P_{j-1}+a_j$, $s_j=\sum_{i\ge1}2^{-i}a_{j+i}$,
and $\Delta f_i=f_{n+i}-f_{v+i}$. Fix $0<\eta<112/223$ and an integer
$r\to\infty$ with $r\le\eta L/B$.

**Hypothesis.** For the progression constructed below, the $k$ distinct
affine prime candidates give at least
$$
                       X\exp(-kB-o(L))
$$
simultaneous hits in the parameter interval. This asks for a lower
bound just on that system. Its coefficients are $\exp(O(L/B))$,
its interval has length $X^{1-o(1)}$, and its local prime densities
are consistent with this bound. This goes beyond qualitative
Dickson for fixed lists.

**Conditional conclusion.** At every sufficiently large scale there are
at least $X\exp(-kB-o(L))$ disjoint pairs $2.4X<v<n<2.7X$, where
$$
 k=3+2(r+1)-\lfloor(r+1)/112\rfloor ,
$$
with
$$
\begin{gathered}
 2\Delta a_0+\Delta a_1=0,\qquad v_2(\Delta a_0)=1,\\
 v_2(P_{n-1})=v_2(P_{v-1})=3,\qquad
 v_2(\Delta P_{-1})=r,\\
 \Delta P_1=4\Delta P_{-1},\qquad
 \Delta s_1=4\Delta s_{-1}\asymp X .
\end{gathered}                                                      \tag{1}
$$
Thus the three visible levels are $r+1,2,r+3$, with common normalized
endpoint error $\asymp X2^{-r}$. There are $\gg X/L$ legal depths with
the odd pairing per pair. Taking $r=o(L/B)$ gives $X^{1-o(1)}$ pairs,
and taking $r=\lfloor\eta L/B\rfloor$ gives $X^{1-223\eta/112-o(1)}$
pairs. These gains concern the normalized error only. Even the latter
choice leaves it divergent.

## 1. The four positions

Use the [variable-gap identity](variable-return.md#1-two-successive-prime-problems)
at the fixed primes $7,103=16\cdot7-9$. Put
$$
 n=224x\in[2.63X,2.67X],\qquad v=206x,
 \qquad x\equiv3\bmod4,\qquad 224x+1\equiv27\bmod81.
$$
The last congruence is a unit class modulo $81$. Require
$$
                  x,\qquad (224x+1)/27,\qquad (206x+1)/9
$$
to be prime. The last quotient equals three times the middle one
minus $2x$, so both quotients are units at three. Then
$\Delta a_0=-3(x-1)$ and $\Delta a_1=6(x-1)$, giving the first
and both factor-four identities in (1). The ranges of $n$ and $v$
are disjoint and in $[2.4X,2.7X]$.

Set $Y=1000L/B$. At each of the $2(r+1)$ backward arguments
$w=n-i,v-i$, $1\le i\le r+1$, let $h_w$ be its entire odd part
supported on primes through $Y$. Prescribe this part by congruences
below. Also write $e_w=v_2(w)$ and require
$$
                         w/(2^{e_w}h_w)
$$
to be prime. We will prescribe $e_w$ after all the odd parts have
been fixed.

## 2. The odd primes

In addition to keeping the three initial prime candidates units
at all odd primes through $Y$, impose
$$
 h_{v-1}=1,\qquad 17\mid h_{n-1},\qquad h_{n-2}=3,\qquad
 3\mid h_{v-2},\qquad 8\mid\varphi(h_{n-3}).
$$
Avoid divisibility of $n+2$ by all odd primes through $Y$ except
possibly five. For each $j=2,\ldots,9$ force
$\varphi(v+j)/(v+j)<1/100$ by requiring divisibility by a fixed
finite set of large odd primes whose Euler factors have product
below $1/100$.

Here are the local checks. At three, $n\equiv v\equiv-1\bmod3$
and $n-2\equiv24\bmod81$. Take $x=2\bmod5$. At $17$ take $x=6$,
giving $n=1$, $v=12$ modulo $17$. For $n-3$ prescribe divisibility
by a sufficiently large fixed prime $1\bmod8$, available by
Dirichlet's theorem. For this and for the disjoint finite sets
for $v+j$, omit primes dividing the slopes or nonzero determinants
with any of the three candidates, $v-1,n-2,n+2$, after clearing
denominators. The corresponding roots are distinct from each
prescribed root, in particular $224j\ne 206\cdot2$.
Existence of the finite sets follows by divergence of the reciprocal
prime sum. Every remaining odd prime at least seven excludes at
most six residues for these six avoidance conditions. None of
the forms vanishes identically there.

Finally lift each prescribed residue to ensure that every backward
argument has fixed valuation at that odd prime $\ell$. For example,
if the initial modulus is $\ell^a$ with $a=1$ or $4$, lift to
$\ell^{a+d}$ with $d$ least such that $\ell^d>1000(r+1)$.
At most $224$ lifts per argument would give a zero modulo
$\ell^{a+d}$, so a simultaneous choice exists. The product of
the odd moduli has logarithm $O(Y)$ by $\pi(Y)\ll Y/\ln Y$.
In particular the prescribed odd parts are all $\exp(O(Y))$.

## 3. A unit derivative for the prefix difference

For $x\equiv3\bmod4$, write $w=ax-i$ with $a=224$ or $206$.
Freeze the odd part $h=h_w$ from Section 2. In the binary calculation
use the formal half-totient
$$
 b_w(x)=
 \begin{cases}
 \dfrac{\varphi(h)}2(w/h-1),&i\text{ odd},\\
 \dfrac{\varphi(h)}4(w/h-2^{v_2(w)}),&i\text{ even}.
 \end{cases}                                                       \tag{2}
$$
These expressions are evaluated with odd denominators inverted
modulo powers of two, and are integral at two. For even $i$,
$w/h-2^{v_2(w)}$ is divisible by $2^{v_2(w)+1}$. We can use positive
representatives $x$ large enough that $w>0$. Upon a simultaneous
prime hit, (2) gives exactly $a_w$ by multiplicativity since the
remaining prime exceeds $Y$.

Set $D(x)=\sum_{i=1}^{r+1}2^{i-1}(b_{n-i}(x)-b_{v-i}(x))$.
For $k'\ge2$ and any integer $z$ with positive arguments,
$$
                  D(x+2^{k'}z)-D(x)\equiv 2^{k'}z\bmod 2^{k'+1}. \tag{3}
$$
Indeed the $v-1$ term is $103x-1$, with odd slope, and $n-1$
has even slope in (2). For even $i$, the argument changes by a
multiple of $2^{k'+1}$. Its exact two-power part either stays
unchanged or both old and new parts are multiples of $2^{k'+1}$.
Thus the change in (2) is divisible by $2^{k'-1}$, sufficient
for every $i\ge3$. At $i=2$ both odd parts are multiples of three,
giving the extra factor two needed there. The remaining odd indices
are immediate from the first line of (2).

We have $D(x)=0\bmod4$ initially. At $i=1$ the $n$ term vanishes
modulo four by $17\mid h_{n-1}$ and $103x-1=0\bmod4$.
At $i=2$ both terms are even. More precisely the separate prefix
sum on the $n$ side is $8\bmod16$. The first term is zero there
by the factor $17$. The second is twice
$$
                  b_{n-2}(x)=(112x-1)/3-1\equiv4\bmod8.
$$
The third is zero after weighting by four since
$8\mid\varphi(h_{n-3})$, and the fourth is zero after weighting by
eight since $4\mid n-4$. Higher terms have weight divisible by $16$.

By (3) exactly one lift at each bit gives
$D(x)\equiv 2^r\bmod 2^{r+1}$. To fix all $e_w$ lift further by a
factor $2^d>1000(r+1)$, the least such power. The same root count
as in Section 2 avoids zero at this final modulus for all arguments.
This preserves (3)'s target and fixes the two-parts. The exact
prefixes modulo $2^{r+1}$ now give the claimed entering valuations,
since all earlier terms have weight divisible by $2^{r+1}$.

## 4. The tuple and the real error

Combine the moduli by CRT and parametrize $x$ on the resulting
progression. Its step is $\exp(O(Y))$, so all normalized candidates
are affine forms with integer coefficients of that size or smaller,
and units at every prime through $Y$. The only repetitions of roots
come from $i/224=j/206$, or $i=112l,j=103l$ with $l$ positive integral.
In this case the forms after division are identical since the ratio
$112/103$ is supported through $Y$. This proves the formula for $k$.
Above $Y$ no slope is divisible by the prime, and at most $k<Y$
residues are forbidden. Thus the system is admissible. The usual
local factors $(1-\nu(p)/p)/(1-1/p)^k$, with $\nu(p)$ the number
of forbidden residues, have product at least $\exp(-O(k^2/Y))$
by summing the logarithmic lower bound $-O(k^2/p^2)$ above $Y$.
The product converges for each system by distinctness of the roots.
This checks the size of the proposed lower bound, without proving it.

At $n+2$ the primes above $Y$ contribute a reciprocal sum at most
$\ln(3X)/(Y\ln Y)<1/100$, so $\varphi(n+2)/(n+2)>.39$.
Consequently $s_{n+1}>.09n$ from the first term alone. At $v$
the eight forced Euler products give
$$
 s_{v+1}\le (v+9)/200+\sum_{h>8}2^{-h}(v+1+h)/2<.01v .
$$
This proves the sign and size assertion. The entering and returning
levels are $o(X)$ and the middle level follows by the recurrence
$P_i=2P_{i-1}+a_i$. The [translated-prime argument](two-unit-return.md#6-returning-to-the-two-columns)
gives the odd pairing at $\gg X/L$ depths in $[X,1.03X]$.
Different hits are disjoint since both slopes are positive and
the two ranges are separated.

## 5. Systems of size independent of the ambient scale

One more prime allows $Y$ and all coefficients to depend only on
$r$. Take $Y=\max(1000r,Y_0)$ with $Y_0$ a fixed bound for the
prescribed primes of Section 2. Include $n+2$ when lifting the
odd residues there, so its valuation at five is fixed as well.
The bound on the forbidden lifts still holds, using at most
$224(2r+3)$ of them. The two-part of $n+2$ is exactly two.
Add the normalized prime candidate $(n+2)/(2h_{n+2})$, with its
new odd part supported on five. It has a distinct root, is a unit
through $Y$ and keeps the tuple admissible. Its primality gives
$\varphi(n+2)/(n+2)>.39$ for large hits without using $Y\ln Y$
to bound a reciprocal sum.

The conclusions therefore hold with the corresponding hypothesis
on $k+1$ forms of size $\exp(O(r))$. Qualitative Dickson alone
would give arbitrarily large examples of (1) at each fixed $r\ge4$
via these fixed lists, although without a rate relating $r$ to $X$.

## 6. Five prime forms at fixed precision

For any fixed $r\ge4$, Dickson's conjecture **for five forms**
suffices for infinitely many pairs with both individual valuations
three and exact levels $r+1,2,r+3$. This version gives
$0<|\Delta s_{-1}|\ll X$ without the lower bound of order $X$.
We give the construction separately because the five forms are
independent of how many prefix bits we seek to match.

Keep the two centers, the congruences on $x$ and the three initial
prime candidates of Section 1. Add just
$$
                (224x-1)/41,\qquad 206x-1.
$$
Require $x\equiv13\bmod41$, so $224x\equiv1$ and $206x\equiv13$
there. Lift once modulo $41^2$ to make the new quotient a unit.
The other four candidates remain units at 41. The class modulo 81
already makes all five candidates units at three. Take $x=2\bmod5$
for the same reason at five.

For $i=2,\ldots,r+1$ on each side choose a fresh large prime
$1\bmod 2^{r+2}$ dividing the corresponding backward argument
$n-i$ or $v-i$. These exist by Dirichlet's theorem. Exclude
primes dividing the slopes and determinants against the five
prime candidates. All these determinants are nonzero since none
of the additional backward roots $i/224,i/206$ equals $1/224$
or $1/206$, and the first three roots are nonpositive.
The imposed divisibilities force $2^{r+1}\mid a_{n-i},a_{v-i}$
by multiplicativity, even if a prime divides its argument twice.

At simultaneous prime hits, the only contributions to the two
prefixes modulo $2^{r+1}$ are therefore
$$
 U(x)=20\left(\frac{224x-1}{41}-1\right),\qquad V(x)=103x-1.
$$
Since $(224x-1)/41\equiv3\bmod4$, $v_2(U)=3$. The slope of
$U-V$ is an odd unit at two. Hence
$$
                       U(x)-V(x)\equiv2^r\bmod 2^{r+1}
$$
prescribes a unique class of $x$ modulo $2^{r+1}$. Reducing
modulo four gives $103x-1\equiv0$, exactly $x\equiv3\bmod4$.
Thus $v_2(V)=3$ as well and every prime candidate is odd.
Combine all classes by CRT. Every remaining prime is at least
seven and excludes at most five residues, since a slope divisible
by the prime leaves a nonzero constant. The five forms in the
progression parameter have distinct roots and are admissible.

For each hit take $X$ the nearest integer to $n/2.65$. The
identity in Section 1 and the translated-prime argument give
the claimed visible levels and odd pairing at $\gg X/\ln X$
depths. Finally $\Delta s_{-1}=0$ would imply
$$
     S-3/4=\frac{\Delta P_{-1}}{2^{n-2}-2^{v-2}}.
$$
The denominator of the reduced fraction would have two-part
$2^{v-2-r}$, so at most one hit for this fixed $r$ can have zero
error. No estimate for how fast $r$ can grow relative to $\ln X$
follows from the five-form hypothesis.

## 7. A numerical instance of the five forms

For $x=2851764607$ all five numbers are prime. Here
$$
  (n,v)=(638795271968,587463509042),\quad
  (P_{n-1},P_{v-1})\equiv(56,24)\pmod{64}.
$$
Both valuations equal three. Their difference has valuation five
and the levels are $6,2,8$. At depth $K=241054819688$ the two
current half-totients are $198870226139$ and $170265191040$,
so the pairing with $(+1,-1)$ is odd.

The [integer verifier](experiments/adjacent/returns/prefix_lift.py)
checks primality by trial division, verifies the levels and nonzero
tail, and checks the binary lift separately for $4\le r\le1024$.
For this example the terms before the immediate predecessor sum
to zero modulo 64 on each side. This is weaker than imposing
individual vanishing by the auxiliary primes in Section 6 and
suffices for the same calculation.
