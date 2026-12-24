# Repeated translates of the middle totient

This gives two extra tests beyond the counts in
[the double fiber argument](double-fiber.md). One looks for a
translation pattern in the **actual integer totients**, with no
prefixes or real tails in its definition. The other uses a large prime
factor of the middle integer. The improvements below require extra hypotheses.
We do not presently know the needed arithmetic bounds on the
samples from [the counting lemma](double-fiber-count.md). The
strongest large-prime threshold here is in Section 4.

Use $a_i=\varphi(i)/2$ and the prefixes $P_i$ and tails $s_i$ of
[the double fiber argument](double-fiber.md). Let $\mathcal E$ be a
set of $X^{1-o(1)}$ integers in $[2.4X,2.7X]$ with all $a_n$ distinct.
Write
$$
 L_n=a_{n-1},\qquad R_n=a_{n+1},\qquad
 |L(\mathcal E)|\le X^{\alpha+o(1)},\qquad
 |R(\mathcal E)|\le X^{\beta+o(1)},\qquad
 \lambda=1-\alpha-\beta>0 .
$$
The two numerical choices below are $(\alpha,\beta)=(3/8,0)$
using the smooth shifted primes input, and $(39/64,3/8)$ from
[partial smoothness](partial-smooth.md) without that input.

## 1. A consequence of failing to split

Fix $0<\rho<1-\alpha$. Our favorable conclusion is
$X^{1-o(1)}$ disjoint pairs, each satisfying one of two conditions.

* $L_n=L_{n'}$, with a split at $n-2,n'-2$ and
  $|s_{n-1}-s_{n'-1}|\le X^{1-\rho}$,
* $R_n=R_{n'}$, with a split at $n,n'$ and
  $|s_{n+1}-s_{n'+1}|\le X^{1-\rho}$.

Thus the split doubles exactly and has normalized error at most
$X^{1-\rho}/2^{m+1}$ at both depths for initial level $m$.
We require $\lfloor\sqrt{\ln X}\rfloor<m\le
D=\lceil\log_2(16X)\rceil$ and can have the full-order and
odd-pairing conclusions of [Section 2 there](double-fiber.md#2-the-two-possible-splits)
with a common side and level. This version only requires equality
of the incoming totient on the chosen side.

Here is a dichotomy for each such sample at a large scale. Either
we obtain that conclusion, or for **every fixed $k\ge2$** there
exist distinct nonzero integers $d_2,\ldots,d_k$ of absolute value
at most $2X$ and fixed values $h_1,\ldots,h_k$ of $R$ such that
at least
$$
 X^{k-(k-1)\alpha-k\beta-(2k-1)\rho-o(1)}                    \tag{1}
$$
different ordered tuples in $\mathcal E^k$ satisfy
$$
 L_{n_1}=\cdots=L_{n_k},\qquad R_{n_i}=h_i,\qquad
 a_{n_i}=a_{n_1}+d_i\quad(2\le i\le k).                    \tag{2}
$$
Here $R_{n_1}=h_1$ is required too. The tuples can be taken disjoint
and their common left values take at least
$$
 X^{k-(k-1)\alpha-k\beta-2k\rho-o(1)}                       \tag{3}
$$
distinct values. At $\rho=\lambda/2+\eta$ the two exponents
are $\alpha+\lambda/2-(2k-1)\eta$ and $\alpha-2k\eta$.

**Proof.** First space the centers by $\lceil(\ln X)^3\rceil$
using a residue class. Fix the low $\lfloor\sqrt{\ln X}\rfloor$
bits of each of $P_{n-2},P_n$ throughout by pigeonholing. Retain
$X^{1-o(1)}$ centers. Take a maximal matching using either favorable
comparison, requiring full order. If at least half the centers are
matched, keep one side and one level and transfer to the current
parity exactly as in [the double fiber argument](double-fiber.md#2-the-two-possible-splits).
Otherwise let $\mathcal F$ be the unmatched centers.

Use the labels
$$
         A_n=P_{n-2}\bmod 2^D,\qquad B_n=P_n\bmod 2^D.
$$
For each fixed $L$, there are at most $X^{\rho+o(1)}$ values of $A$
on $\mathcal F$ with $L_n=L$. Indeed put $s_{n-1}$ in bins of
width $X^{1-\rho}$. In any one bin fix one center. Every distinct
label there fails the order test against it by maximality. The
[fixed endpoint estimate](full-order-errors.md#2-a-fixed-endpoint-on-either-side)
as used in the linked proof bounds these exceptions by
$O((\ln X)^2)$ labels, and the next depth has the same denominator.
Similarly there are at most $X^{\rho+o(1)}$ values of $B$ for each
fixed $R$.

Form a bipartite graph with the centers as edges
$$
                   (L_n,A_n)\longleftrightarrow(R_n,B_n).
$$
The graph is simple since
$$
           B_n-4A_n=2L_n+a_n\pmod{2^D}                        \tag{4}
$$
recovers $a_n$ exactly. In a fixed row $(L,A)$ even the $B$ values
alone are distinct. The $N=X^{1-o(1)}$ edges occupy at most
$H=X^{\alpha+\rho+o(1)}$ rows. At least half the edges are in
rows of degree $\ge N/(2H)$, tending to infinity by assumption.
Counting ordered $k$-tuples of distinct edges in one row gives
$\gg_k N^k/H^{k-1}$ tuples. Keep one most frequent ordered vector of
right vertices, at a cost of at most $X^{k(\beta+\rho)+o(1)}$.
Every surviving row gives one tuple, and different rows are disjoint.
By (4), $a_{n_i}-a_{n_1}\equiv B_{n_i}-B_{n_1}\bmod 2^D$.
There is a unique lift in $[-2X,2X]$ so these differences are common
to all the tuples. Dividing the tuple count by the maximum number
of rows with the same $L$ proves (3).

The estimate remains true for either side if $L,R$ and $\alpha,\beta$
are interchanged throughout and the translation test uses a common
$R$ with prescribed $L$ values. In that case (4) computes the
differences as $-4\Delta A-2\Delta L$.

## 2. What arithmetic input would suffice?

For example suppose the maximum count in (2), over distinct nonzero
$d_i$ and arbitrary $h_i$, is $\le X^{\theta+o(1)}$. Then the
favorable conclusion follows for
$$
 \rho<\min\left(1-\alpha,\,
     \frac{k-(k-1)\alpha-k\beta-\theta}{2k-1}\right).          \tag{5}
$$
Taking $\theta=0$ gives $\rho<23/56$ at $k=4$ for the first
sample and $\rho<41/192$ at $k=2$ for the second. The required
uniform bound is strong. Even a bound of $X^{\alpha-\epsilon}$
on the number of possible common left values at $k=2$ would
improve $\lambda/2$ by any fixed amount below $\epsilon/4$,
by (3).

Only an upper bound on the number of disjoint tuples is needed.
For an averaged version let $F(d,h)$ count tuples in (2) and put
$s=k-(k-1)(\alpha+\rho)$. If
$$
       \sum_{d,h} F(d,h)^p
       \le X^{p s-(p-1)k(\beta+\rho)-\epsilon}
                                                               \tag{6}
$$
for some constants $p>1$, $\epsilon>0$, this suffices as well.
To see it, each right-vertex vector in the proof contributes at
most $F(d,h)$ stars. Given $d,h$, the first label $B_{n_1}$ determines
all the other labels, so this crude estimate alone could lose a
factor $X^\rho$. Instead observe that each **tuple of centers**
occurs only once among the stars. Their total count is thus bounded
by the sum of $F(d,h)$ over at most $X^{k(\beta+\rho)+o(1)}$
distinct patterns. Hölder and (6) contradict the lower bound
$X^{s-o(1)}$.

**Four distinct centers.** A particularly simple obstruction is
obtained at $k=p=2$. Fix $\rho=\lambda/2+\eta$ with
$0<\eta<\alpha/4$. If the favorable conclusion fails, there are
at least $X^{2-4\eta-o(1)}$ ordered quadruples of pairwise
distinct centers with
$$
 \begin{aligned}
   \varphi(n_1)-\varphi(n_2)&=\varphi(n_3)-\varphi(n_4),\\
   L_{n_1}=L_{n_2}&\ne L_{n_3}=L_{n_4},\\
   R_{n_1}=R_{n_3},&\qquad R_{n_2}=R_{n_4}.
 \end{aligned}
$$
When $\eta<\beta/2$ we may also demand $R_{n_1}\ne R_{n_2}$.
To see this, take the $U\ge X^{2-\alpha-\rho-o(1)}$ ordered
two-edge stars in the high-degree rows of Section 1. In the
latter case discard stars with equal right values. This costs
a vanishing fraction since each row has degree at least
$X^{1-\alpha-\rho-o(1)}$ but at most $X^{\rho+o(1)}$ neighbors
with any one right value. Pair stars with the same ordered
right vertices. Cauchy–Schwarz gives at least
$U^2 X^{-2(\beta+\rho)-o(1)}$ pairs. For each star at most
$X^{\rho+o(1)}$ choices of the second star have the same left
value. This loss is negligible because
$2-\alpha-4\rho-2\beta=\alpha-4\eta>0$. The remaining rows are
distinct so all four centers are distinct. Equation (4) gives the
exact equality of differences. Substitution of $\rho$ gives
the claimed exponent.

For the partial smoothness sample, any fixed power saving below
$X^2$ for this count with both inequalities between opposite
values would therefore improve $127/128$. The count depends
only on three consecutive totients at each center.

A [finite search](experiments/adjacent/translate.md) over whole
dyadic intervals found 28 examples up to swapping rows and
reversing the sign. For example $4272-2640=6480-4848$ occurs
at $6265,4719,8029,5663$ with the required neighboring values.
The search imposes both inequalities. It gives no power bound.

## 3. An arithmetic test using the middle cofactor

Suppose that for each $n$ one has chosen $j=j(n)\mid n-1$ with
three bounds for fixed $J,\tau,\omega\ge0$.

* there are $\le X^{J+o(1)}$ choices of $j$,
* for each $j$ there are $\le X^{\tau+o(1)}$ choices of $L_n$,
* for each $j$ there are $\le X^{\omega+o(1)}$ different residues
  $\varphi(n)\bmod j$.

Then the favorable conclusion follows for every fixed
$$
 \rho<\min\left(1-J-\tau-\omega,\,
       \frac{2-J-2\tau-\omega-2\beta}{4}\right).               \tag{7}
$$
In particular, for fixed $0<\omega<1/2$ the residue bound holds
if every $n$ has a prime factor $p>X^{1-\omega}$. Indeed $n=wp$ with
$w\ll X^\omega$ and $p\nmid w$. Since $(w,j)=1$,
$$
              \varphi(n)\equiv\varphi(w)(w^{-1}-1)\pmod j .
$$
The same test applies if this condition holds on a subset of
$X^{1-o(1)}$ centers.

For the proof use the unmatched graph of Section 1 but refine each
row by $j$ and $\varphi(n)\bmod j$, using at most
$X^{J+\tau+\omega+\rho+o(1)}$ rows. The first constraint in (7)
ensures growing average degree. Thus ordered pairs of distinct edges
in one refined row number at least $X^{2-J-\tau-\omega-\rho-o(1)}$.
Keep one most frequent pair of right vertices. By (4) the middle
difference $d=a_{n_2}-a_{n_1}$ is fixed and nonzero, hence
$j\mid 2d$. This gives $X^{o(1)}$ choices of $j$ by the divisor
bound. For fixed $j$ there are at most $X^{\tau+\rho+o(1)}$
choices of the **original** row $(L,A)$. Each determines at most
one pair for the two fixed right vertices, even without specifying
the extra residue. The upper bound on the number of pairs is thus
$X^{2(\beta+\rho)+\tau+\rho+o(1)}$, a contradiction by (7).

Take $n-1=qj$ in [the double fiber count](double-fiber-count.md).
Here $J=3/8,\tau=0$ since $\varphi(q)$ is fixed and
$(q,j)$ has $X^{o(1)}$ possibilities per $j$. In
[partial smoothness](partial-smooth.md), $J=3/8$ and
$\tau=15/64$ since $\varphi(q)$ has $X^{15/64+o(1)}$
possibilities. This gives the following conditional improvements.

| Sample | Sufficient range of $\rho$ | Strict gain over $\lambda/2$ possible for |
| --- | --- | --- |
| Smooth predecessors | $\rho<\min(5/8-\omega,13/32-\omega/4)$ | $\omega<5/16$ |
| Partial smoothness | $\rho<\min(25/64-\omega,13/128-\omega/4)$ | $\omega<3/8$ |

Equivalently, if the comparisons fail at a given $\rho$ strictly
inside either range, the corresponding samples cannot have
$X^{1-o(1)}$ centers with $P^+(n)>X^{1-\omega}$. This restriction
concerns the actual middle integers. The counting lemmas control
$\omega(n)$, the number of distinct prime factors, which alone
does not give the required lower bound for the largest prime factor.

## 4. A sufficient large-prime threshold for the middle

Here is a separate reduction. Suppose for some fixed $0\le g<11/32$
we have $X^{1-o(1)}$ centers as in
[the double fiber count](double-fiber-count.md), with distinct
middle totients, one right neighbor totient, and for each center
$$
 j\mid n-1,\quad j=X^{3/8+o(1)},\quad
 n=mP,\quad m\le X^g,\quad P\ \text{prime},\quad
 \omega(n)=O(\ln\ln X).
$$
Assume for each $j$ there are $X^{o(1)}$ left neighbor totients.
The $j$ data and the bound on $\omega$ are built into the proof
there. The condition $m\le X^g$ is **additional**, and is not
proved here.

Then we can obtain the disjoint pairs and order tests as in
[the two-coordinate argument](double-fiber.md#2-the-two-possible-splits),
requiring equality of the incoming half-totient at the selected
side only, for any fixed real saving $r>0$ and lower bit fraction $b>0$ with
$$
 r+b<\max\left\{
   \frac{13/8-2g}4,
   \frac{13/8-\max(5/8,2g)}3\right\}.
$$
In other words, $|\Delta s_{i+1}|\le X^{1-r}$ and the first level
satisfies $m_{\rm split}>b\log_2X$. The right side exceeds $5/16$ throughout the indicated range.
For $g\le5/16$ one can reach at least $1/3$ in the limit, and
for a prime middle it gives $13/32$. One can take the better of
this bound and (7), since the label counting in Section 3 also
works with $\rho=r+b$ by counting low-bit classes within each bin.

To see this, space the centers as there, put $s=r+b$, and take
a maximal matching using either side separately. For a left edge
require the same $j$ and same left neighbor totient. For a right
edge use the common right neighbor totient. In each case require
only the selected side's real bin, low-bit class and full order
tests. Suppose $X^{1-o(1)}$ centers remain unmatched.
Put $D=\lceil\log_2(16X)\rceil$. Among these centers the number
of different $U=P_n\bmod 2^D$ is at most $X^{s+o(1)}$ globally,
and likewise for $V=P_{n-2}\bmod 2^D$ within each fixed $j$ and
fixed left neighbor totient. Indeed, for each bin and low-bit
class, compare to a fixed center there. Besides its own label
only $O((\ln X)^2)$ exceptional labels are possible, by the
fixed endpoint bound used in the matching proof.

By Cauchy there are at least $X^{13/8-s-o(1)}$ ordered pairs
of different unmatched centers sharing $j$, left neighbor
totient and $V$. By the prefix identity their nonzero differences
$d=\varphi(n)-\varphi(n')$ satisfy
$d\equiv2(U-U')\pmod{2^{D+1}}$. The size bound on $d$ determines
it uniquely from $U,U'$. Thus there are at most $X^{2s+o(1)}$
different $d$.

For given $m,m',d$, the common $j$ divides
$$
 dmm'-\varphi(m)(1-m)m'+\varphi(m')(1-m')m ,
$$
by substituting $n=mP\equiv1\bmod j$ and similarly for $n'$.
Even if this integer vanishes there are only $X^{o(1)}$ choices
of $j$. Indeed $\varphi(m)/m-\varphi(m')/m'$ is then an integer,
so the two ratios coincide since both lie in $(0,1]$. Calling
the common ratio $f$ gives $d=f(n-n')$ in this case. Thus
$j\mid n-n'=d/f\ne0$ is again a divisor of a fixed integer.

For fixed $U,U',m,m',j$ the number of pairs is at most
$X^{s+o(1)}$, by choosing the left neighbor totient and $V$,
since the two labels together with the left neighbor recover
the middle totient and hence the center. This gives upper bound
$X^{2g+3s+o(1)}$ for the pair count.

Alternatively, for fixed $d,m,m',j$ count solutions of
$$
         \varphi(m)(P-1)-\varphi(m')(P'-1)=d.
$$
Both $P,P'$ are in fixed classes modulo $j$, so successive
possible $P$ are spaced by at least
$j\varphi(m')/\gcd(\varphi(m),\varphi(m'))$. The number of pairs
is at most
$$
 1+X^{5/8+o(1)}
          \frac{\gcd(\varphi(m),\varphi(m'))}{mm'} .
$$
Here we used $P\ll X/m$ and $m'/\varphi(m')\le X^{o(1)}$.
The sum of the fractions over the allowed $m,m'$ is $X^{o(1)}$.
Indeed each totient $a=\varphi(m)$ occurs $X^{o(1)}$ times by
the bound on $\omega$ and the ordered-factorization argument in
[the count](double-fiber-count.md#3-counting-and-keeping-the-middle-argument-simple).
Use $1/m\le1/a$ and
$$
 \sum_{a,b\le X}\frac{(a,b)}{ab}
 \le\sum_{h\le X}\frac1h\left(\sum_{k\le X/h}1/k\right)^2
 \ll (1+\ln X)^3 .
$$
Summing over $d$ gives a second upper bound
$X^{2s+\max(5/8,2g)+o(1)}$ for the pair count. Comparing both
upper bounds to the Cauchy lower bound gives the claimed range.
As in the original matching argument we may then select the
side and level and obtain odd pairing at common depths.

## 5. Keeping the two-depth choice under a uniform bound

Suppose the quadruple count of Section 2 with both inequalities
is $O(X^{2-\delta})$ for some fixed $\delta>0$ over the **whole**
interval $[2.4X,2.7X]$, requiring four different middle values.
Then for the partial smoothness construction we can keep the
[nearby depth conclusion](fiber-depths.md), with real saving
$1/128+\eta$ for every fixed $0<\eta<\min(\delta/4,\alpha/4,\beta/2)$.

Indeed, take the full measure of that argument with its parameters
diagonalized sufficiently slowly for the base exponents. In
particular $Z=X^{1-o(1)}$, the prime translate estimate holds
outside $o(X)$ depths and the neighbor counts obey the bounds
of the partial smoothness sample. After the deletion by $\omega(n)$,
make a maximal matching of distinct centers in each spacing class
using either comparison from Section 1 with the stated real saving
and the $\lfloor\sqrt{\ln X}\rfloor$ low bits. If the unmatched
mass were $\gg Z$ on a subsequence, keep one representative per
middle totient and pigeonhole on spacing class and both low-bit
classes. These losses are subpower. The remaining $X^{1-o(1)}$
centers admit no favorable edge. Section 2 now forces at least
$X^{2-4\eta-o(1)}$ quadruples with distinct middle values, violating
the hypothesis. Thus the unmatched mass is $o(Z)$. The transfer to
odd pairing in [Section 5 of the depth argument](fiber-depths.md#5-matching-without-losing-the-prime-positions)
goes through unchanged.
