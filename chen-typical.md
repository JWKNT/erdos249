# The entering level of matched Chen blocks

Write $L=\ln X$, $B=\ln L$, $b=\sqrt{6B/\ln B}$,
$a=2B-b(\ln B-\ln\ln B+\tfrac12\ln(3/\pi))$, and
$V(n)=1+v_2(P_{n-1})$. We work with the representations and
notation of [the collision argument](chen-collision.md), with
$Y=L^5$, keeping one active status and $n\in[2.4X,2.7X]$.
A center is active if $(n+1)/d$ has two prime factors,
and inactive if it is prime. Section 5 retains the larger group.

**Result.** Take $a_j=\varphi(j)/2$, $P_2=0$,
$P_j=2P_{j-1}+a_j$, $s_j=\sum_{i\ge1}2^{-i}a_{j+i}$ and
$W(n)=2a_n+a_{n+1}$. For two distinct centers $n,n'$, write
$\Delta f_j=f_{n+j}-f_{n'+j}$, $M_j=1+v_2(\Delta P_j)$,
$e_j=\Delta s_j/2^{M_j}$. We construct a filtered sample of
at least $X/L^{34/7+o(1)}$ centers as in the
[two-position construction](two-unit-return.md).
There are at least $X/L^{33/7+o(1)}$ ordered pairs of distinct
centers within it with $W(n)=W(n')$. Among **these matches**
a proportion $1-o(1)$ satisfy
$$
  M_{-1}=a+O(b),\qquad M_0=o(B),\qquad M_1=M_{-1}+2,\qquad
             |e_1|=|e_{-1}|=X/L^{2\ln2+o(1)}.
$$
Thus the visible drop and exact recovery are typical here,
but the normalized errors of these pairs tend to infinity.
The filtering of individual centers is part of the statement.
There is no assertion about all equal-sum pairs of integers.

## 1. A typical set for individual centers

Fix a coprime multiplier pair $c,d$ from the product family.
Thus $c,d$ are squarefree with $c$ odd, $2\Vert d$, and
$c,d\le L^{O(1)}$. Put $Z=\exp((\ln B)^2)$, $Y_0=X^{1/B^6}$,
$J=1+\lfloor3B\rfloor$ and $H=(\ln B)^2$.
For $1\le j\le J$ define
$$
 U_j(n)=v_2(\varphi(n-j)),\qquad
 R_j(n)=\sum_{Z<p\le Y_0,\ p\mid n-j}v_2(p-1).
$$
For any fixed $\epsilon>0$, choose a sufficiently large fixed $C$.
Except for at most $\epsilon X/(cdL^2)$ centers in the progression
$c\mid n,d\mid n+1$ with $n/c,(n+1)/d$ free of prime factors
below $X^\delta$, we have
$$
 \begin{gathered}
       0\le U_j(n)-R_j(n)\le H\qquad(1\le j\le J),\\
 V(n)=\min_{1\le j\le J}(U_j(n)+j-1)\in[a-Cb,a+Cb],
       \qquad \text{the minimum is unique}.                    \tag{1}
 \end{gathered}
$$
Here and throughout $\delta>0$ is fixed and can be decreased.

We explain the elementary sieve comparison used here and below.
On a parameter interval of length $M\ge X^{\delta_0}$, $\delta_0>0$
fixed, suppose $r\le4$ distinct-root affine forms must be
$X^\delta$-rough. Sieve to $X^\kappa$ for a fixed sufficiently
small $\kappa<\delta$, using the upper bound construction of
[the one-dimensional sieve](chen-collision.md#2-the-one-dimensional-sieve)
on $Y_0<p<X^\kappa$. Use the true excluded roots, including
at exceptional primes unless deliberately dropped. For $p\le Y_0$
record all distinct nonconstant roots of the sieved forms and
of any $O(B)$ further affine forms. Deterministic divisibilities
are recorded separately. Call a residue nonempty if it is one
of these roots. In the independent model take uniform independent
residues at each prime. For every event of the further records,
its count on the required rough sample is bounded above by
$$
 \ll M\prod_{p<X^\kappa}(1-r_p/p)\,
    \Pr_{\rm ind}(\text{event}\mid\text{no sieved roots through }Y_0)
      +O_A(M L^{-A})                                           \tag{2}
$$
for any fixed $A$, where $r_p$ is the number of excluded roots.
If there is a full exclusion at any prime the count is zero.

Indeed the model mean number of nonempty primes is $O(B^2)$.
For each exact pattern with at most $m=\lceil B^3\rceil$ nonempty
primes impose those positive records and use the even one of
the two Bonferroni orders $m-1,m$ on the remaining primes. Bound
the overflow by the binomial coefficient of order $m$ in the
number of nonempty primes. The total independent excess is
$\ll e^{O(B^2)}(O(B^2))^m/m!=o(L^{-A})$.
Multiply by the nonnegative upper sieve for the other primes.
The small-prime moduli in the expansion are bounded by
$Y_0^{2m}=X^{o(1)}$, with at most $(O(B))^{2m}=X^{o(1)}$
terms for each modulus by assigning a residue and a prescribed
or extra status at each prime. For the other primes the upper
sieve expansion has at most $X^{\delta_0/2}$ terms by taking
$\kappa$ small, and model mean $\ll$ its survival product.
Hence CRT and rounding cost $X^{\delta_0/2+o(1)}$, proving (2).

For (1) take the parameter of the progression of step $cd$.
The two candidate forms have determinant of magnitude one,
and their product factor in (2) is $\asymp L^{-2}$ because
$\sum_{p\mid cd}1/p=O(1)$ by the product construction.
At every $Z<p\le Y_0$ the predecessor roots are distinct from
one another and from the two candidates. The prime factors of
$cd$ are $\ll B^{7/2}$, and the offsets are distinct of size
$O(B)$. In the conditional model each of the $J$ predecessor
roots has probability $1/(p-2)$.

We record a useful generalization for later. Let $\mathcal P$
be the primes in $(Z,Y_0]$ excluding divisors of an integer
$D_*$ with $\ln |D_*|\le L^{O(1)}$, $D_*\ne0$. If at each
$p\in\mathcal P$ the $O(B)$ designated marks are disjoint,
each with probability $1/(p-r)$ for fixed $r\le4$, their
weighted sums with weights $w(p)=v_2(p-1)$ couple to independent
compound Poisson variables of parameter $B$ and mark law
$\Pr(w=i)=2^{-i}$, within $H$ simultaneously outside probability
$O_A(B^{-A})$ for every fixed $A$. Indeed independent Poisson
replacement at each prime as in [the prime comparison](prime-poisson.md)
costs $O(\sum_{p>Z}B^2/p^2)=O_A(B^{-A})$. By equations (2)–(5)
there the discrepancy in the mark means per coordinate, weighted
by $2^{i/4}$, is $O(\ln B)$. The deletion of divisors of $D_*$
costs this much as well, by the same prime estimates through
$L^C$ with $C$ sufficiently large and the bound $O(p^{-3/4})$
for each remaining summand. Exponential Markov for the unmatched
Poisson marks and a union bound give the claimed coupling.

To bound contributions outside $(Z,Y_0]$ in (1) we detail the
actual arithmetic, using mass $cdL^2/X$ per rough parameter.

* The power of two contributes at most $H/4$ off mass $o(1)$
  by the upper sieve on a progression of modulus $2^{\lfloor H/4\rfloor-1}$
  in the parameter, since $2\Vert cd$. Odd primes dividing $cd$
  that divide $n-j$ divide $j(j+1)$, so their total contribution
  is $O(\ln B)$.
* For all other omitted odd primes through $X^{.1}$ the sum of
  $2^{w(p)/4}/p$ is $O(\ln B)$ by the same prime estimates.
  A squarefree product $d_0\le X^{.3}$ of them dividing $n-j$
  costs mass $\ll d_0^{-1}\prod_{p\mid d_0}(1-2/p)^{-1}$
  by sieving one residue class. Hence their combined actual
  contribution is below $H/4$ except for mass $O_A(B^{-A})$.
  Indeed split the divisors into at most six groups of product
  $\le X^{.3}$ by filling consecutively. Every completed group
  except the last has product $>X^{.2}$. Sum the preceding bound
  with weights $\prod_{p\mid d_0}2^{w(p)/4}$ over eligible subsets.
  The Euler product is $B^{O(1)}$, whereas any offending case
  has a subset contributing at least $2^{H/96}$.
* For a prime divisor $p>X^{.1}$ with $p\equiv1\bmod 2^h$,
  $h=\lfloor H/50\rfloor$, write $n-j=mp$, $m\le3X^{.9}$.
  The progression for $n$ requires $mp\equiv-j\bmod c$ and
  $mp\equiv-j-1\bmod d$. Thus $(m,cd)\le j(j+1)$ and $p$
  lies in at most one class modulo
  $[cd/(m,cd),2^h]\ge cd\,2^{h-1}/(j(j+1))$.
  In this progression up to $3X/m$ sieve $p,mp+j,mp+j+1$
  through a sufficiently small fixed power of $X$, omitting
  primes dividing $2mcdj(j+1)$ and primes through 3.
  This is legitimate because the last two numbers divided by
  $c,d$ respectively are rough. There are three distinct roots
  elsewhere and the interval length is $\gg X^{.09}$.
  The cost of omitting primes is $B^{O(1)}$ by Mertens, splitting
  at $L^2$. The upper sieve gives
  $\ll B^{O(1)}X/(mcd\,2^h L^3)$ choices. Sum over $m$ and $j$.
  The removed mass is $o(1)$ and the remaining large primes
  together contribute less than $H/4$ per position.

Thus outside negligible mass the first line of (1) holds.
Using (2) and the coupling with no excluded primes, the
[penalized minimum law](poisson-extremes.md) now yields the
second line. Indeed $H=o(b)$, the model has a gap larger than
$4H$ with probability $1-o(1)$, and its normalized minimum is
tight. Later positions cannot compete since $a+Cb<3B$.

## 2. An anti-concentration factor on each line

Fix two representations and their common progression of
$T=2p+\varphi(\ell)(q-1)$ as in
[the step calculation](chen-collision.md#3-four-distinct-forms-and-the-step-of-the-progression).
For clarity take no congruence on $p-p'$. Both centers $n,n'$
and the four candidate primes $p,q,p',q'$ are affine functions of
the progression parameter on an interval of length $M\ge X^{\delta_0}$
for some fixed $\delta_0>0$, with coefficients $X^{O(1)}$.
We may count on the enlarged interval used in (6) of that note.
Assume all rational roots of $n-j,n'-j$ for $-1\le j\le J$
are pairwise distinct. Let $\mathfrak S$ be
$$
   \prod_{r\mid D_4}(1-1/r)^{-4},
$$
over prime divisors of the product $D_4$ of the slopes and
pairwise determinants of the four prime forms. On this line
the number of prime hits satisfying (1) for both centers and
$V(n)=V(n')$ is
$$
            \ll \mathfrak S\, M L^{-4} B^{-1/2+o(1)}.           \tag{3}
$$

Indeed use (2) for the four candidate forms with the $2J$
predecessors as the further records. At primes outside the
slope and determinant product $D_*$ of the full list there are
disjoint marks of probability $1/(r-4)$ for each predecessor,
conditionally on no candidate hit. The product $D_*$ has
$\ln|D_*|=O(B^2L)$, so the preceding Poisson comparison applies.
At the excluded primes in $(Z,Y_0]$ condition on **all** their
outcomes in the independent model. This supplies arbitrary
nonnegative shifts $d_1,\ldots,d_{2J}$ to the model sums, including
possible deterministic divisibilities. The good primes remain
independent.

On (1), if the two minima are equal at $u\in[a-Cb,a+Cb]$ and
attained at $j,j'$, then $R_j(n),R_{j'}(n')$ lie within $H$
of $u-j+1,u-j'+1$ respectively. This necessary event depends
only on the retained records, so we can apply (2). After
coupling, the corresponding independent Poisson sums must lie
within $2H$ of $u-j+1-d_j$ and $u-j'+1-d_{J+j'}$.
By the global single-point bound in
[the exponential tilt estimate](poisson-extremes.md#1-a-single-exponential-tilt)
the probability at $j$ is
$\ll_C H b^{-2}\exp(-j/b)$ since $d_j\ge0$.
For $j'$ the same bound applies independently.
Summing over $j,j'$ and the $O_C(b)$ possible levels $u$ costs
$O_C(H^2/b)=B^{-1/2+o(1)}$. The coupling error is negligible.
The sieve survival product is $\ll \mathfrak S L^{-4}$.
This proves (3).

## 3. Thinning the multipliers without a loss in congruence counts

There is a choice of the [product family](chen-collision.md#1-the-product-family)
with $N=Y^{5/7+o(1)}$ members, common totient $F=Y^{1+o(1)}$,
$c/F=1+o(1)$ uniformly, $v_2(F)=o(B)$, and $\gg N^2$ coprime
ordered pairs. In addition, writing $\beta=.68$, there is a modulus
$U$ with all members in one **unit** class modulo $U$, and
$$
  \#\{c\in\mathcal C:c\equiv h\bmod m\}
       \le N(m/(m,U))^{-\beta}
     \qquad ((h,m)=1,\quad m\le 10Y).                          \tag{4}
$$
The original estimate with the larger exponent $5/7$ and the
extra loss $Y^{o(1)}$ still follows separately by the split-off
argument there, since the retained size is $Y^{5/7+o(1)}$ and
we retain products of at most $s$ primes.

Start with the full initial totient class, before deleting any
popular primes. Its products have $s=\lfloor\ln Y/\ln(5y)\rfloor$
factors in $[y,5y]$, $y=(\ln Y)^{7/2}$. Start with $U=1$
and removed product $z=1$. Perform either operation as long as
possible.

* If a prime occurs in a fraction greater than $1/(4s)$,
  restrict to these multiples, divide it out and multiply $z$ by
  that prime. This is a unit modulo $U$, so the current common
  residue class remains a unit class after division.
* If (4) fails with the current cardinality in place of $N$,
  restrict to that class and replace $U$ by $[m,U]$.

Writing $\alpha=5/7$, the cardinality after either operation is
at least $Y^{\alpha+o(1)}(zU)^{-\beta}$, since
$(4s)^{-1}\ge y^{-\beta}$. If $zU\le Y$ it is at most
$Y^{o(1)}(Y/(zU))^\alpha$. Indeed split off
$\lfloor\ln U/\ln(5y)\rfloor$ prime factors from each remaining
product, as in the proof of the original congruence estimate.
If there are fewer factors, there is at most one possible product
in the specified class. Otherwise the
split-off product is at most $U$ and uniquely determined by
the remaining factors. With $j$ factors already in $z$, the
number of remaining factors after splitting is at most
$\ln(Y/(zU))/\ln(5y)+1$. The binomial estimate in that proof gives
the asserted upper bound uniformly. Thus whenever $zU\le Y$ we
have $zU=Y^{o(1)}$. A first step to $zU>Y$ would give
$zU\le Y^{1+o(1)}$ and hence cardinality at least
$Y^{\alpha-\beta+o(1)}$, impossible since the remaining products
are below $U$. Both operations increase $zU$ by at least two.
This proves termination, the size claim and (4). The popular
prime condition ensures that at most one quarter of the family
shares any prime with any given member. All products remain
squarefree in one totient class, and $s/y=o(1)$ gives the
uniform comparison with $F$.

## 4. Summing the line bounds

In the sample with (1) imposed on each center, take pairs of
distinct centers with equal $T$ and the same active status.
The number with $V(n)=V(n')$ is
$$
      \ll \frac{XN^4}{F^3L^4}\,B^{-1/2+o(1)} .                  \tag{5}
$$
Without the equality of levels the same proof gives the exponent
$o(1)$ in place of $-1/2+o(1)$.

We use $A=c+2d$, $H_1=2d\ell+c\varphi(\ell)$,
$g=(H_1,H'_1)$, denoting quantities for the second representation
by primes. The fixed multiplier pair has $c\asymp d\asymp F$.
The length of the enlarged progression in (3) is
$\asymp Xg/(F^3\ell\ell')$, by [the collision calculation](chen-collision.md)
with $k=0$, now retaining the actual common size $F$.
In particular we must bound the sum of
$g\mathfrak S/(\ell\ell')$.
Throughout, a prime divisor product of the form
$\prod_{r\mid Q}(1-1/r)^{-O(1)}$ is $B^{O(1)}$ if
$0<|Q|\le X^{O(1)}$ and $B^{o(1)}$ if $0<|Q|\le L^{O(1)}$,
by Mertens and splitting at $L^2$ and $B^2$ respectively.
The four prime forms have distinct rational roots on every
contributing line by Section 3 of that calculation. For lines where
some further roots coincide we use the upper sieve without the
factor $B^{-1/2+o(1)}$.

**Two inactive slots.** Here $g=(A,A')$ is odd and the arithmetic
in [Section 6](chen-collision.md#6-two-inactive-slots) gives
$c\equiv c'$, $d\equiv d'$ and $c+2d\equiv0\bmod g$.
All these multipliers are units modulo $g$.
Moreover $(g,U)\mid 5$ since $c,d/2$ agree in a unit class
modulo $U$. For fixed $g\le10Y$, choose $c$ freely, after which
$d/2,c',d'/2$ have prescribed unit classes modulo $g$.
By (4) the number is $\ll N^4 g^{-3\beta}$.
Thus the sum of $g^{1+\theta}$ over contributing multiplier
quadruples is $O(N^4)$ for $\theta=.01$, since
$1+\theta-3\beta<-1$. Here $\mathfrak S=B^{o(1)}$ since
the step and intercepts, beginning within one step of zero in
$T$, are polylogarithmic.

The root of $n-j$ in the $T$ variable, for $-1\le j\le J$, is
$$
           -\varphi(\ell)+\frac{2j}{c}
                 +\frac{(j+1)\varphi(\ell)}{d\ell}.             \tag{6}
$$
This follows from (5) of the collision calculation. In the inactive
case $\ell=1$, equality with the primed root at $h$ fixes $c'$
given $c,d,d'$ if $h\ne0$ and fixes $d'$ given $c,d,c'$ if $h=0$.
Within either list all roots are distinct. Thus coincident-root
quadruples number $O(B^2N^3)$, and by Hölder their total $g$-weight
is $O(N^4(B^2/N)^{\theta/(1+\theta)})$. This is negligible even
without (3).

**Two active slots.** Equal multipliers cost at most
$N^2L^{1+o(1)}$ in the required weighted sum by
[Section 7](chen-collision.md#7-two-active-slots-with-the-same-multipliers)
and $\mathfrak S\le B^{O(1)}$. This is negligible. Otherwise
[Section 4](chen-collision.md#4-a-fixed-determinant) gives
$g\mid D_0$ for a nonzero integer of size $L^{O(1)}$ depending
only on the four multipliers. The corrections to $-\varphi(\ell)$
in (6) are $O(B/F)=o(1)$, so a common root forces $\ell=\ell'$.
The sum of $g\mathfrak S/(\ell\ell')$ on this diagonal is
$O(X^{-\delta+o(1)})$ per multiplier choice.

For different active multipliers it remains to show, uniformly,
$$
            \sum_{\ell,\ell'} \frac{g\mathfrak S}{\ell\ell'}
                         \ll B^{o(1)} .                        \tag{7}
$$
Here and below only contributing lines enter the original sum.
We explain in detail why primes larger than every fixed power of
$B$ in $D_4$ cause no logarithmic loss.

Write the four candidate forms in $T$ as in (5) of the collision
calculation before division by $H_1,H'_1$, and denote their
numerators by $A_iT+B_i$, $1\le i\le4$. Put
$$
 P(\ell,\ell')=H_1 H'_1\prod_i A_i\prod_{i<j}(A_iB_j-A_jB_i).
$$
Here in the active case $\varphi(\ell)=\ell-1$, so this is a
fixed-degree polynomial with integer coefficients $L^{O(1)}$.
Every prime of $D_4$ divides its value. Indeed after
$T=T_0+(H_1 H'_1/g)t$ the slopes and determinants of the
numerators acquire just the step factor, and the final divisions
introduce no new primes. If any line contributes then $P$ is
not the zero polynomial. Fix a nonzero coefficient $P_0$.

Put $K_0=2D_0P_0$. Its prime factors cost $B^{o(1)}$ in
$\mathfrak S$. For every remaining prime, the polynomial is
nonzero modulo that prime and has $O(r)$ zeros in
$(\mathbb Z/r\mathbb Z)^2$ for modulus $r$ prime, by the
one-variable root bound applied to coefficients and then fibers.
Expand the upper factors $1+C_1/r$ for a sufficiently large
absolute $C_1$. Then
$$
 \mathfrak S\le B^{o(1)}
    \sum_{s\mid P(\ell,\ell'),\ (s,K_0)=1,\ s\ \mathrm{squarefree}}
                     C_1^{\omega(s)}/s.
$$
Terms with $s>X^{\delta/4}$ cost $X^{-\delta/4+o(1)}$
pointwise by the divisor bound since $0<|P(\ell,\ell')|\le X^{O(1)}$
on contributing pairs. Their total cost is negligible since
$g\le |D_0|$.

Bound $g$ by $\sum_{m\mid D_0,\ m\mid H_1,H'_1}m$.
Both $H_1=A\ell-c$ and $H'_1=A'\ell'-c'$ are primitive
in their respective variables, so for each such $m$ we have
one class for each prime if consistent. For the remaining $s$
the additional condition $s\mid P$ allows at most
$C_2^{\omega(s)}s$ pairs of classes mod $s$, for an absolute
$C_2$. Since $(m,s)=1$ combine by CRT. For a unit class modulo
$u=ms\le X^{\delta/3}$ the sum of reciprocal primes in the
active range is $O_\delta(1/\varphi(u))$. This follows directly
from [Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
on dyadic intervals, each costing $O_\delta(1/(L\varphi(u)))$.
Nonunit classes contain no eligible prime.
The remaining upper bound for (7) is therefore
$$
 B^{o(1)}
 \sum_{m\mid D_0}\frac m{\varphi(m)^2}
 \sum_{s\ \mathrm{squarefree}}
               \frac{(C_1 C_2)^{\omega(s)}}{\varphi(s)^2}
                 \ll B^{o(1)}.
$$
The second series converges and the first sum is bounded by
$\prod_{r\mid D_0}(1+O(1/r))$ over primes, as required.
This proves (7), and summing (3) proves (5).

## 5. Consequence

Apply [the uniform Chen estimate](chen-uniform.md) with the
restriction on the upper size of the smaller prime factor used in
the Chen sample. For completeness, to remove $\ell>X^{1/2-\delta}$
first use the estimate with every prime factor above $X^{.08}$.
For each such larger $\ell\le\sqrt{3X/d}$, parameterize
$cp+1=d\ell q$ on one progression. The two candidate forms
have determinant of magnitude one and slope primes from
$cd\ell$ only. The elementary upper sieve therefore costs
$\ll X/(cd\ell L^2)$ uniformly. The reciprocal sum over this
band is $O(\delta)+o(1)$ by Mertens. Take $\delta$ sufficiently
small and then fix it.

Apply the filter (1) with $\epsilon$ small and retain the more
numerous active status over the entire sample. There remain
$\gg XN^2/(F^2L^2)$ distinct centers. Indeed the small parts
$c,d$ are recovered by stripping the large primes from $n,n+1$,
and $\ell<q$ whenever active. Since the common $T$ takes
$O(X/F)$ values, the count of ordered distinct equal-$T$ pairs
is
$$
                     \gg XN^4/(F^3L^4).
$$
Here $N^2/(FL^2)=L^{1/7+o(1)}\to\infty$ makes the diagonal
negligible. By (5) at most a fraction $B^{-1/2+o(1)}$
have equal entering levels. For $k=\lfloor B/2\rfloor$,
[the original congruence estimate](chen-collision.md)
discards an $L^{-(\ln 2)/2+o(1)}$ fraction to ensure
$p\not\equiv p'\bmod 2^k$. Thus almost every ordered pair of distinct centers
with equal $T$ in this filtered sample has
$$
 \begin{aligned}
 M_{-1}&=1+v_2(P_{n-1}-P_{n'-1})
       =\min(V(n),V(n'))=a+O(b),\\
 M_0&=v_2(F)+v_2(p-p')\le(.5+o(1))B,\qquad M_1=M_{-1}+2.
 \end{aligned}
$$
The second line follows by the strict inequality of levels and
the exact return. The proof does not make a relative estimate
for all pairs meeting an exceptional center removed by (1).
It guarantees the natural order of the entering level on a
large family whose order of magnitude matches the lower bound
from the second moment.

## 6. Typical size of the endpoint error

For every fixed $\epsilon>0$ the bound for the $p$ congruence
also applies at $k=\lfloor\epsilon B\rfloor$. Since
$v_2(F)=o(B)$ this gives $M_0=o(B)$ off a vanishing proportion
by diagonalization.

We claim that $|\Delta s_1|\ge X L^{-\epsilon}$ off a
vanishing fraction of the matches for each fixed $\epsilon>0$.
Use [the real window on a line](chen-windows.md#1-a-window-on-one-line)
with $D=\epsilon B$ on the lines in Section 4. As in
[the count of exceptional lines](chen-windows.md#4-how-many-lines-can-fail-the-determinant-test),
intervals with fewer than $X^\delta$ points cost
$X^{1-\delta+o(1)}$ in total since the number of lines is
at most $X^{1-2\delta+o(1)}$.

For clarity, the multiplier scale here is $Y=L^5$. On inactive
lines all nonzero determinants of the tail forms have logarithms
$O(B)$ and there are $O(B^4)$ of them, so the determinant
condition is automatic. On active lines with different multipliers
the proof of the exceptional-line estimate works without change.
The nonzero polynomial coefficients have logarithms of absolute
value $O(B)$. The full dyadic boxes now have side lengths at
least $X^{.08}/2$, still larger than the $L^{2\lceil B^7\rceil}$
moduli used in that estimate. The exceptional proportion is at
most $\exp(-B^3)$ per box and $g\le L^{O(1)}$. Using the progression lengths
in Section 4 their total contribution is at most
$XL^{O(1)}\exp(-B^3)$. Active lines with the same multipliers
already contribute only a vanishing fraction by Section 4.

On the other lines apply the real window bound. The sum of
$g/(\ell\ell')$ over the allowed choices is $\ll N^4 B^{o(1)}$
by Section 4, so the count in the window is at most
$$
             \frac{XN^4}{F^3L^4} L^{-\epsilon+o(1)} .
$$
This proves the claim. Now $|\Delta s_1|\ll X$ always.
Combining the claim with Section 5 and allowing $\epsilon$
to decrease sufficiently slowly gives the displayed estimate
for the normalized errors since $2^{M_1}=L^{2\ln2+o(1)}$.
All three levels are visible and the [translated-prime proof](two-unit-return.md#6-returning-to-the-two-columns)
gives odd current pairing at $\gg X/L$ legal depths per pair.

This is consistent with the [closer matches at larger multiplier
scales](chen-tradeoff.md). The latter argument selects pairs using
a narrower window, extra prefix bits or both.
