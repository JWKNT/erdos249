# Matching half-totient parities beyond logarithmic length

The [two half-integer tests](chen-bracket.md) allow a stretch
of length $\delta\ln X$ free of odd half-totients at both sites.
We can match the two parity strings over a stretch whose length
divided by $\ln X$ tends to infinity. Ones may occur, but they
occur in the same places on both sides. This keeps **both unit
signs** and gives an even prefix difference at every translated
test in the stretch. Each common one supplies two extra primality
conditions in the count of bad pairs.

## 1. Statement

Use $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$. Fix positive
$\sigma,\gamma,\alpha,\beta,\lambda,u$ with
$$
 \sigma+\gamma+\alpha+\beta+\lambda<2,\qquad
                      u<\zeta(2)\sigma^2/2.
$$
Set
$$
 R_0=\lfloor2B-B^{4/5}\rfloor,\quad
 R=R_0+\lceil uQ/\ln2\rceil,\qquad h=\lfloor\alpha B\rfloor.
$$
As in [the interval theorem](chen-interval.md), take
$H=\lfloor X\exp(-c_* L/B)\rfloor$ for small fixed $c_*>0$.
Let $C_T=10+u$ and
$$
               N=\lfloor c L B/\ln B\rfloor
$$
with $c>0$ sufficiently small. In **any** length-$H$ interval
in $[2.4X,2.7X]$, prescribe an integer $U$ with $N\le U\le9H$.

At every sufficiently large integer scale there are $X^{1-o(1)}$
disjoint pairs $n>v$ in this interval with the following properties,
uniformly in the interval and $U$. Write
$S=\sum_{i\ge1}2^{-i}\varphi(i)$, $a_i=\varphi(i)/2$ for $i\ge3$,
$e_i=a_i\bmod2$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ and $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$.
Set
$$
 P(t)=P_{n+t-1}-P_{v+t-1},\quad T(t)=T_{n+t}-T_{v+t},
                    \quad A=a_n-a_v .
$$

* We have $2A+a_{n+1}-a_{v+1}=0$, $4\mid n-v$, $A\ne0$,
  $m=1+v_2(P(0))>R$ and $r=1+v_2(A)\le R-\gamma B$.
  The levels are $m,r,m+2$, with
  $\max(m+2,n-v,|A|)\ll Xe^{-2c_* L/B}$ and the two individual
  prefix valuations $(2+o(1))B$. Every gap in the collection
  occurs at least $\exp(c_*L/(2B))$ times.
* At each $s\in\{0,U\}$ the parity strings agree,
  $$
       e_{n+s-1-d}=e_{v+s-1-d}\quad(0\le d<N).
                                                               \tag{1}
  $$
  Thus $P(s-d)$ is even throughout, since $P_i\equiv a_i\pmod2$.
  There are integers
  $J_0\in2^h\mathbb Z\setminus\{0\}$ and $J_U\in\mathbb Z$ with
  $$
      \tfrac14 Xe^{-C_T Q}<|T(0)|\le X,\qquad
      |T(0)-J_0|\le2^{-\beta B},\qquad |T(U)-J_U|\le2^{-\lambda B}.
                                                               \tag{2}
  $$
* At $\gg X/L$ choices of original depth $K\in[X,1.03X]$ the
  same positions $+(n-1-K),-(v-1-K)$ give odd current pairing
  and remain legal at all stated depths.

**The resulting test.** Set $\beta_0=\beta,\ \beta_U=\lambda$.
At either end $s$, the single test
$$
          P(s)+J_s\not\equiv0\pmod{2^N}                        \tag{3}
$$
is equivalent to having some $0\le d<N$ with
$$
     \operatorname{dist}(T(s-d),2\mathbb Z+1)
                                     \le 2^{-d-\beta_s B}.      \tag{4}
$$
The translated prefix difference is even at that depth, with no
change to either sign. More precisely, on (3) take
$d=v_2(P(s)+J_s)$, so $d\ge h$ when $s=0$.
Indeed $P(s-d)+T(s-d)=2^{-d}(P(s)+T(s))$ and (1) gives the
parity of the new prefix. If (3) fails, the same calculation
gives an even integer to that accuracy at every such shift,
excluding (4) for large $X$.

Failure of (3) reads the rounded difference exactly from the
last $N$ prefix entries by taking the centered representative
of $-P(s)$ modulo $2^N$, since $|J_s|=O(X)=o(2^N)$.
At $s=0$ failure also implies $m=1+v_2(J_0)\le\log_2 X+O(1)$.

**Contiguous windows.** Choose $U=N$. Then $P(t)$ is even for
every $-N<t\le N$. If (3) fails at both ends we necessarily have
$$
         2^N\mid P(0)+J_0,\qquad
              |T(0)-J_0|\le2^{-N-\lambda B}.                  \tag{5}
$$
Indeed divide the approximation to $P(N)+T(N)$ by $2^N$.
The resulting integer is $P(0)+J_0$ by uniqueness of nearest
integer. Conversely (5) implies both failures by multiplying
the approximation forward and using uniqueness again. Thus
even a discrepancy in $T(0)$ smaller than every fixed inverse
power of $X$ can trigger the odd test if it exceeds
$2^{-N-\lambda B}$. Both failures can be checked using the last
$N$ prefix terms and the two roundings in (2). Each rounding
can be read by truncation at $\lceil2\log_2 X\rceil$ terms
since the omitted tails are $O(1/X)$.

One success at unbounded scales would prove irrationality.
Indeed if $S$ has odd denominator part $q$, the identity
$$
         P(t)+T(t)=(2^{n+t-2}-2^{v+t-2})(S-3/4)
$$
shows that $qT(s-d)$ is an even integer for every indicated
$d$ eventually, since $P(s-d)$ is even and $v+s-d-2$ tends
uniformly to infinity. Thus $T(s-d)$ is at distance at least
$1/q$ from every odd integer, excluding (4). The construction does not
prove a success or that irrationality implies (3).

## 2. Recording a sparse set of markers

Take the unweighted [supply and line setup](chen-interval.md#4-the-shortened-collision-count)
with slot count $\lfloor\sigma B\rfloor$. Use the notation
$G,\mathfrak P$ there and put $M=H\mathfrak P/L^2$. In particular
$$
   \mathfrak P\ge e^{-O(B^2)},\quad G=e^{O(B^2)},\qquad
   \ln(G\mathfrak P/L^2)\ge(\zeta(2)\sigma^2/2+o(1))Q.
$$
The sample of $\gg M$ centers $i$ has one type and satisfies
the individual prefix band from that proof. At fixed
multipliers the two forms $i/c_1$ and $(i+1)/d_*$ are
$X^{.09}$-rough, with $c_1,d_*\ge X^{\epsilon_0}$,
$2\Vert d_*$, $c_1$ odd. All centers are odd. Here $c_1$
denotes the first multiplier, distinct from the constant $c$.

Use the set of $2N$ offsets
$$
     \mathcal J=\{s-1-d:s=0,U,\quad 0\le d<N\}.
$$
A marker at $i+j$ means $e_{i+j}=1$. By multiplicativity, above
four this requires an odd prime power or twice one, with underlying
prime $3\bmod4$. The cases of exponent at least two cost at most
$O(N\sqrt X L)=o(M)$ centers, since for each exponent $2\le a\ll L$
there are $O(\sqrt X)$ possible bases through $4X$. Remove all
such centers. There is no marker at $j=0,1$ since both $i$ and
$i+1$ have at least two distinct odd prime divisors.

For the remaining centers the sum of the numbers of markers is
$O(MN/L)$. To see this, at a fixed $j\ne0,1$ use the
[three-root upper sieve](chen-bracket.md#1-pairs-with-a-second-rounding-condition)
on the progression of length $\asymp H/(c_1d_*)$ for $i$.
Away from primes dividing $2c_1d_*j(j-1)$ we have three distinct
roots and at odd primes dividing $j(j-1)$ but not the multipliers
we still have the original two roots. The count is at most
$$
       \ll \frac{H}{c_1d_*L^3}g(j)g(j-1),\qquad
       g(d)=\prod_{p\mid d,\ p>3}(1+1/(p-3)).
$$
Indeed the odd multiplier factors have bounded reciprocal sum.
For any interval of $N$ consecutive integers of absolute
value $\le 4X$, the sum of $g(d)^2$ over its nonzero elements
divided by $N$ is bounded uniformly. Primes $>N$
in each product have reciprocal sum $O(L/(N\ln N))=o(1)$.
For smaller primes expand by squarefree divisors. The mean is at
most
$$
 \prod_{3<p\le N}(1+(g(p)^2-1)/p)
               +\frac1N\prod_{3<p\le N}g(p)^2=O(1)
$$
by Mertens. Thus Cauchy–Schwarz and summation of the reciprocal
weights give the claim even for the block near $U$.

By Markov, $\gg M$ centers have at most $C_0 N/L$ markers,
with $C_0$ fixed independently of small fixed $c$. Keep one
count $m_0\le C_0 c B/\ln B$ occurring at $\gg M/B$ centers.
There are at most
$$
             D_0=\binom{2N}{m_0}\le
                   L^{m_0}\exp(O(m_0\ln B))                    \tag{6}
$$
possible sets of positions. For $m_0>0$ this follows from
$\binom{2N}{m_0}\le (2\mathrm e N/m_0)^{m_0}$ and $N\le LB$.
For $m_0=0$ there is one pattern. In particular
$\ln D_0\le(C_0 c+o(1))Q$. We record the pattern in the key.

## 3. The extra prime tests on collision lines

Use the lines for the condition $W(n)=W(v)$, where
$W(i)=2a_i+a_{i+1}$, with the added congruence
$$
       2^k\mid C(p-1)-C'(p'-1),\qquad
       k=\lfloor R-\gamma B-\lfloor\sigma B\rfloor\rfloor .
$$
Here $n=c_1p$, $v=c_1'p'$, $C=\varphi(c_1)/G$, and
$C'=\varphi(c_1')/G$. By
[the line length and determinant estimates](chen-short.md#3-the-length-and-determinant-estimates)
with $H$ replacing $X$ in the length numerator, after a loss of
$O(X^{1-\delta_1})$ candidate pairs for fixed $\delta_1>0$ we can
assume long lines of length $V\ge X^{\delta_1}$, distinct fixed
tuples, and distinct last free primes $t,t'$. The total length
of the retained lines before sieving is
$$
                 \ll HG\mathfrak P^2 2^{-k} B^{O(1)}.          \tag{7}
$$
This uses (4)–(5) of the linked length estimates and bounded
reciprocal sums over the auxiliary primes. By
[nonconstancy of the gap](chen-repeated.md#4-counting-at-a-fixed-gap),
at most one parameter per line gives any prescribed signed gap.
Indeed the last prime $t$ occurs in the reduced denominator of the
reciprocal slope of $n$ and not in that of $v$. Thus we can
also discard all pairs with $n-v\in\mathcal J-\mathcal J$
at fixed power cost, using $O(N^2)=X^{o(1)}$ gaps and the
power saving in the line count.

For each prescribed pattern of $m_0$ offsets, retain the four
original prime tests and require $2m_0$ additional forms to be
prime. At a marked offset $j$ on the first side this form is
$n+j$ if $j$ is even and $(n+j)/2$ if $j$ is odd, since $n$
is odd. Use the same rule on the second side. First restrict
the parameter to parity classes giving odd $n,v$, so all
displayed forms have integer coefficients. This costs at most
a constant factor, with the long-line exponent decreased if needed.
All these integer affine forms have distinct rational roots
on any contributing long line. For the original four use the
linked line proof. For the additional forms note that on a
long contributing interval all forms have content one. Indeed
their values must be prime at some common point, and throughout
the interval each form has comparable positive size to its
value there. The slope is therefore smaller than that prime.
Thus a common rational root forces identical primitive forms,
since they are positive at the common parameter.
Each new value has size $\gg X$, whereas each of the original
four has size $o(X)$, by the large multipliers. Two new
values cannot agree either. The underlying arguments all lie
in $[2.3X,2.8X]$ eventually, so none is twice another.
Equality without doubling is excluded by distinct offsets on
one side and the discarded gaps across sides.

We give the elementary sieve detail for the growing dimension
$r_*=4+2m_0$. Uniformly on such a line the count is
$$
               \ll V L^{-r_*}\exp(O(r_*\ln B)).               \tag{8}
$$
In fact use the [prime-band upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
with cutoff $Z=V^{a_0/r_*}$ for sufficiently small fixed $a_0>0$,
below all required prime values. Omit primes through $2r_*$
and those dividing the nonzero product of slopes and pairwise
determinants. The latter product has logarithm $O(r_*^2L)$
by the polynomial coefficient bounds, also after the congruence.
At all other primes there are exactly $r_*$ forbidden classes.
On the band $(Z^{2^{-j-1}},Z^{2^{-j}}]$ use the even
Bonferroni order $2(C_2 r_*+j)$ with a large fixed integer
$C_2$. The sum of $r_*/p$ there is $O(r_*)$ and survival is
at least $\exp(-O(r_*))$. The first omitted factorial term
divided by survival is $O(e^{-r_*-j})$ by taking $C_2$ large.
The product of the means is therefore within a bounded factor
of the product of the true survivals in the independent model.
Expanded moduli are at most $Z^{4C_2r_*+4}$ with at most
$r_*^{\omega(d)}\le d$ classes per modulus $d$, since all
primes exceed $2r_*$. Take $a_0(4C_2+4)\le1/4$. Each modulus
is then at most $V^{1/4}$ and CRT rounding costs
$O(\sum_{d\le V^{1/4}}d)=O(V^{1/2})$. The survival product is at most
$$
      \left(\frac{O(B)}{\ln Z}\right)^{r_*}.
$$
Indeed $1-r_*/p\le(1-1/p)^{r_*}$ and the omitted primes
cost $O(B)$ before exponentiation by splitting at $L^2$ and
using Mertens. Since $\ln Z\gg L/r_*$ and $r_*=O(B)$ this
proves (8). The rounding error is negligible since
$r_*\ln L=O(B^2)=o(\ln V)$.

Multiply (8) by (7) and sum over the $D_0$ possible common
patterns. The number of bad congruences among same-pattern
pairs is at most
$$
 \ll \frac{HG\mathfrak P^2}{L^4}\,
       2^{-k}D_0 L^{-2m_0}\exp(O((m_0+1)\ln B))
                  +O(X^{1-\delta_1}) .                         \tag{9}
$$
Here and below decrease $\delta_1$ as necessary. The prime
positions give a net saving because we have **two** tests per
recorded position.

## 4. Matching

Use the [interval matching key](chen-interval.md#5-matching-and-visibility)
with real width parameter $w=0$, and append the common marker
pattern and $\lfloor 2^{\lambda B}\{T_{i+U}\}\rfloor$.
The proof with $w=0$ simply omits the real size bin. We have
$|T(0)|\le X$ by $4T(0)=T_{n+2}-T_{v+2}$ on a match.
Use a half bin width and tails computed with error $O(1/X)$
if finite tests are preferred. The number of keys is at most
a constant times
$$
      K_*=(H/G)2^{R-R_0+h+(\beta+\lambda)B}D_0 .
$$
By (6),
$$
 \ln\frac{M}{BK_*}\ge
     (\zeta(2)\sigma^2/2-u-C_0c+o(1))Q.
$$
Choose $c$ so small that the coefficient is positive.
Thus any fixed positive fraction of
the retained sample gives $\gg M^2/(B^2K_*)$ off-diagonal
matches. Dividing (9) by this bound introduces the pattern
factor $D_0^2 L^{-2m_0}\le\exp(O(m_0\ln B))$.
The resulting ratio is bounded by
$$
   2^{R-R_0+h+(\beta+\lambda)B-k}
                 \exp(O((m_0+1)\ln B))+o(1)=o(1).
$$
Indeed the exponent in base two is
$(\sigma+\gamma+\alpha+\beta+\lambda-2+o(1))B$, while
$(m_0+1)\ln B\le C_0cB+o(B)$, and we choose $c$ sufficiently
small in that order. The fixed power errors are negligible
since $M^2/(B^2K_*)=X^{1-o(1)}$.

To remove $4|T(0)|\le Xe^{-C_T Q}$ use
[the unmarked interval collision bound (5)](chen-interval.md#4-the-shortened-collision-count)
at $k=0$ and window parameter $C_T Q$, ignoring the pattern.
The ratio is $\ll B^2 2^{R-R_0+h+(\beta+\lambda)B}D_0
\exp(-C_T Q+O(\sqrt B))=o(1)$ by (6) and the choice of
$C_T$. A maximal matching therefore gives $\gg M/B$ disjoint
pairs with all the pattern and rounding conditions. Avoiding
the bad congruence gives $A\ne0$ and $r\le R-\gamma B$ because
$2A=G(C(p-1)-C'(p'-1))$ and $v_2(G)=\lfloor\sigma B\rfloor$.

The gap and increment bounds and the visibility deletion
follow as in [the interval argument](chen-interval.md#5-matching-and-visibility).
The ratio of real bounds costs $O(Q)$ deletions on each of
$X^{o(1)}$ intervals. Gaps occurring fewer than
$e^{c_*L/(2B)}$ times cost $O(Xe^{-3c_*L/(2B)})=o(M/B)$
pairs. The same physical positions remain legal from
$K-N$ to $K+9H+2$ by the linear slack in $X\le K\le1.03X$
and $2.4X\le v<n\le2.7X$. The odd pairing follows from
[the translated-prime bound](two-unit-return.md#6-returning-to-the-two-columns).
For a common gap take the earliest pair as the starting copy.
Every other copy is its translate by at most $H$. Increasing the
depth by that translation keeps the two physical positions fixed.
The same legality check holds up to $K+10H+2$, so the starting
choices of $K$ work simultaneously for all these copies.
