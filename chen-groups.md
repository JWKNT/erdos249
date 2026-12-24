# Simultaneous strict returns and differences of their errors

Set $S=\sum_{n\ge1}\varphi(n)2^{-n}$ and use $L=\ln X$, $B=\ln L$, $b=\ln B$ and $Q=B^2/b$, and write
$$
 a_i=\varphi(i)/2,\qquad P_2=0,\qquad P_i=2P_{i-1}+a_i\quad(i\ge3),
 \qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j}.
$$
For signed centers let $(W,P,A,T)$ denote the sums with those signs
of $2a_i+a_{i+1},P_{i-1},a_i,s_{i-1}$ respectively. Thus when $W=0$
the labels and real errors at three successive depths are
$$
         (P,2P+A,4P),\qquad(T,2T-A,4T).
$$
We strengthen the [groups with prescribed slope](chen-slopes.md)
by choosing one distinguished member. The conclusions then hold for
**every balanced signed sum containing this member**, even when the number of participating
members grows with the group size. The groups can have more members than
any fixed power of $\ln X$.

## 1. Statement

Fix $\theta\in\mathbb R$, $A_*>0$, $0<\kappa<\pi^2/3$ and
$0<\gamma<(\pi^2/3-\kappa)/4$. For a sufficiently small fixed
$c>0$ put
$$
 Y=X\exp(-cL/B),\qquad H=\lfloor\exp(\gamma Q)\rfloor.
$$
In **any interval of length $Y$** in $[2.4X,2.7X]$ we obtain
$X^{1-o(1)}$ disjoint groups, each consisting of an anchor and
$H$ partners. All centers in one group have the same value of
$2a_i+a_{i+1}$. Take any vector $y$ of coefficients in
$\{0,1,-1\}$ on this group with coefficient one on the anchor
and $\sum_i y_i=0$. Write $N(y)=\sum_i i y_i$. Then
$$
 \begin{gathered}
      W(y)=0,\qquad A(y)\ne0,\qquad N(y)\ne0,\qquad
      |A(y)/N(y)-\theta|\le L^{-A_*},\\
      0<|4T(y)|\le X\exp(-\kappa Q),\\
      1+v_2(P(y))=m,\qquad 1+v_2(A(y))=m',\qquad
      m-m'\ge B^{9/10},\qquad m=o(Y).                         \tag{1}
 \end{gathered}
$$
The levels $m,m',m+2$ are **the same for all these vectors**.
If the vectors need only have support $\le L^C$ for any fixed
$C\ge1$, one can use any $0<\gamma<\pi^2/3-\kappa$.
For a given group there are $\gg X/L^{1+o(1)}$ common depths
$K\in[X,1.03X]$ at which the anchor alone has odd $a_{i-1-K}$.
All returns use the same positions $i-1-K$ through the three
steps, with visible levels and exactly equal signed normalized
errors at the two ends. In particular every two-position return
against the anchor has these properties.

Here is one consequence for the original series. Put
$D=\lceil 10Y\rceil$ and let $X$ run over integers. For any
fixed $A_1>0$, the following is equivalent to irrationality of $S$.

* At unbounded scales two vectors from the same group satisfy
  $$
       |T(y)-T(y')|\le X^{-A_1},\qquad
       P(y)\not\equiv P(y')\pmod {2^D}.                       \tag{2}
  $$
  Each can be required to have support $O_{A_1,\gamma}(L/Q)$.
  The groups can be restricted to
  $[\lfloor2.5X\rfloor,\lfloor2.5X\rfloor+Y]$.

One may use a finite test on tails, as specified in Section 6.
The close real differences alone are unconditional. In the irrational
case on unbounded scales the high residues of **all** the vectors
of every group in the specified interval are distinct. Under rationality,
two errors this close must be exactly equal eventually. The individual
absolute errors in (1) still have only a subpower saving. The difference in (2)
cancels the anchor, so this criterion does not give a strict drop
for that difference.

## 2. Localizing the prime count

We use [the short-gap proof](chen-short.md) with a short interval
in its Chen estimate. Take the first choice
$s=\lfloor2B+2\pi B/\sqrt b\rfloor$, the same size parameter
$R=X^{\epsilon_0/s}$ and the same auxiliary prime sizes. Take $c$ small
enough that $X/R=o(Y)$. We justify all changes to the prime
distribution input in this section.

Put $h=Y/X$. Use the [large multiplier proof](chen-large-uniform.md)
at scale $2X$, with its $Q$ denoted here by $Q_*= (2X)^{\kappa_*}$.
In its Section 1 use instead the box
$$
      (1-\Re\rho)\ln(2X)\le1000\ln\ln(2X),\qquad
              |\Im\rho|\le h^{-1}L^{1100}.
$$
For $f\le X^{c/B}$ there is at most one primitive character with
such a zero, by the [classical zero-free region and uniqueness at
the lcm](chen-large-uniform.md#4-a-version-using-only-the-classical-zero-free-region)
since the logarithm of the product of the lcm and the height bound is
$\le (3c+o(1))L/B$. Take $c$ sufficiently small. Exclude its
largest prime $p_*$, when present, from all multipliers, marks and
sieve moduli as there. It tends to infinity when present.
The zeta function has no zero in this box by its classical
zero-free region. For all conductors through $Q_*$ having a
primitive character with a zero in the box, exclude every prime
factor above $\exp(B^{12})$ from the multiplier primes and
assignment primes. This set has size $L^{O(1)}$ by the log-free
density estimate of the linked proof. The extra assignment
exclusions change the moment sums there by $o(1)$ even summed
over the positions and with any fixed power of $B$ in the
weights, since all marks exceed $\exp(B^{14})$.

For $X^{1/4}\le U\le 8X$ and an interval $I\subset[U,2U]$
of length $\asymp h_1 U$, where $hL^{-26}\le h_1\le 2h$,
the two estimates (3) of that proof hold with $U$ on the right
replaced by $h_1 U$ and good meaning no primitive zero in the
new box. Indeed the smoothed transform there also has the bound
$O(h_1/L)$ by the length of the support, and the smoothing
radius $X^{-.005}$ is much smaller than $h_1$. Up to height
$X^{.01}$ the count in strip $j\le(1-\Re\rho)\ln(2X)<j+1$
is $O(e^{.03(j+1)})$ and the normalized contribution per zero is
$$
          \ll e^{-.24j} L^{-1}\min(h_1,(1+|\Im\rho|)^{-1}).
$$
Use the first bound for the unrestricted sum. Good conductors
have either $j>1000B-O(1)$ or the second bound gains at least
$L^{-1000}$ relative to $h_1$. The remaining terms in the linked
proof save fixed powers, hence absorb $h_1^{-1}=X^{o(1)}$.
This includes conductor one, giving the prime number theorem
on all these intervals.

Let $u$ be either slope, including the extra progression modulus
from [the additional progression lemma](chen-prog.md). Its
odd prime factors all exceed $\exp(B^{12})$ and $v_2(u)\le1$.
For a bad conductor $f$ either $A_u(f)=0$ as defined in
[the large multiplier proof](chen-large-uniform.md#1-the-smoothness-restriction-and-character-sums)
or $f>X^{c/B}$ and $(f,u)\le 2$. Thus (4) there holds with
$U$ replaced on the right by $h_1 U$. This proves the required
small-conductor estimate on the original prime variable, since
the parameter interval now has length $\asymp hx$ with $x$ the
old scale.

For the switched estimate of [Section 2.2 there](chen-large-uniform.md#22-switched-products)
take boxes of side ratios $1+\Delta$, $\Delta=hL^{-25}$.
Boundary boxes now cost $O(hx L^{-23}+x^{1/2})$ by the same
interval argument. There are $O(L/\Delta)$ choices for the
first coordinate box and $O(h/\Delta)$ for the other at each
first choice, since the allowed products span relative width
$O(h)$. The contribution of the small primitive conductors
on an interior box is $O(\Delta^2 x L^{-170})$ by the new (4)
on its prime variable and $O(\Delta M)$ choices of the variable
of size $M$. This sums to $O(hx L^{-169})$. All the fixed power
savings, including those for large conductors, survive the
$X^{o(1)}$ boxes. For the switched total main terms count the
third prime on a relative interval of length $\asymp h$ by the
conductor-one estimate. As in the
[original triple ranges](chen-uniform.md#2-two-distribution-estimates),
at fixed first two primes the lower bound on the third prime
is automatic. The reciprocal Riemann sums and numerical margins
are unchanged. In particular the endpoints can be kept fixed
in the definitions of the regions, since they affect the log
variables by only $O(1/L)$.

The exceptional-prime removal and the upper-band removal still
have intervals of lengths at least $X^{.49}$ after the indicated
progressions, as $h=X^{-o(1)}$. This proves the lower bound of
[Section 2 of the short-gap argument](chen-short.md#2-large-primes-in-the-chen-multipliers)
with $Y$ replacing $X$ in the numerator. The rounding in the
predecessor comparison costs only $h^{-1}$ times the original
power-saving error. All statements are uniform in the location
of the interval.

## 3. Keeping the partners even together

Use the two first primes as in
[the slope construction](chen-slopes.md#1-choosing-two-primes-to-control-the-slope)
with its grid of $J=\lfloor L\rfloor$ parameters $t$, with
$A_*+2$ in place of $A$. The joint first-slot region identifies
the grid point, with the stated short-interval prime counts.
Recall $G=2^sG_o$, $\varphi(c_1)=GC$, $\varphi(d)=GD_1$ for
the multipliers now called $c_1,d$. We add a tag. For a prime
$$
             e^{B^{3/4}}<\ell<2e^{B^{3/4}}
$$
require $C\equiv1\pmod\ell$ and spread the values of
$c_1\bmod\ell$. All odd prime factors of the multipliers are
larger than $\ell$, as are all prime factors of $C,D_1$,
and $\ell$ is coprime to $G$. We can choose $\ell$ different
from $p_*$.

Use two more distinguished slots in $c_1$, in the intervals
$[R^{1.51},R^{1.55}]$ and $[R^{1.61},R^{1.65}]$. All remaining
ordinary slots on both sides use $[R^{1.7},R^2]$. Each slot
uses primes $p=1+2u_i v$ with the same rough residual $v$ as
in [the slot estimate](chen-short.md#1-a-larger-pool-of-primes).
Choose the remaining slots first. At the two extra slots write
$x,x'$ for the prime residues modulo $\ell$. Prescribing $C$
amounts to
$$
                 (x-1)(x'-1)=d_0\pmod\ell
$$
for a known unit $d_0$, since $C$ is the product of the residuals
in $c_1$. Take all solutions with $x,x'$ units, of which there
are $\ell+O(1)$. For a given value of $c_1\bmod\ell$ there
are at most two choices, since $xx'$ is then fixed and so is
$x+x'$.

At either extra slot the reciprocal supply is
$\gg 1/(\ell B u_i)$ per allowed residue. Indeed the same
Siegel–Walfisz argument applies with the extra factor $\ell$
in the modulus, omitting this sieving prime as its hit on $v$
is already forbidden by the residue. This costs a bounded factor
in the survival product. The coprimality failure probabilities in
the [slope argument](chen-slopes.md#1-choosing-two-primes-to-control-the-slope)
stay $o(1)$. At either extra slot the old conditional bounds
on the chance of divisibility by a fixed prime above $L^{100}$
or choice of a fixed prime cost at most one extra factor
$O(\ell)$, from the lower bound on supply. These bounds are
uniform after fixing earlier slots, and the two final choices
are independent conditional on their prescribed residues.

Here are details ensuring balance of the reciprocal weights.
In each slot for each $u_i$ and each required region and residue,
trim the reciprocal sum to the same sufficiently small fixed
constant times the stated lower bound. Use the first partial
sum in increasing prime order reaching this value. All relative
overshoots are $\le X^{-\Omega(1/s)}$, since each summand is
$\le 1/R$ and all targets are at least $L^{-O(1)}$. Thus
before the coprimality deletions every ordered allocation has
comparable total weight uniformly in the grid point. The sum
of products of the two last slot weights is also comparable
independently of earlier choices, with any specified tag costing
a fraction $O(1/\ell)$. So the earlier coprimality estimates
are preserved under this extra weighting, and the final two
slots meet them by the conditional bounds above. Keep the
pairs surviving all coprimality deletions. Each has the same
ordered multiplicity $(s-3)!(s-1)!$ by permutation of the ordinary
slots, since the marked slots are recognizable from the sizes.
The extra prescriptions and trimming are invariant under these
permutations.

Write $\mathfrak P=\sum 1/(c_1 d)$ over the retained pairs.
The mass for any one grid point is $O(\mathfrak P/L)$ and
that for any one tag $c_1\bmod\ell$ is $O(\mathfrak P/\ell)$.
All changes cost only $O_{A_*}(B)$ in the log lower bound (2)
of the short-gap construction.

Also take the first auxiliary prime $z_1\equiv1\pmod\ell$.
Its reciprocal sum is now $\asymp1/\ell$. In fact the prime number
theorem in this progression and $9\bmod16$ follows from
Siegel–Walfisz. For the other exclusions on $z_1-1$, apply
Brun–Titchmarsh with the extra factor $\ell$, retaining the
same relative bounds. The prime $\ell$ itself is allowed to
divide $z_1-1$ and adds only one to its exceptional divisor count.
For the count of those divisors one may use $B^7-1$ as threshold
for the other primes. All subsequent auxiliary primes have the
same supplies as before.

For any center $n=c_1 p$ of the resulting sample, the formula
for $2W(n)/G$ in the
[variable multiplier proof](chen-variable.md#2-a-uniform-collision-bound)
now gives
$$
              W(n)/G\equiv p-1\pmod\ell .
$$
Indeed $\ell\mid z_1-1$, and $C\equiv1$. Thus at fixed $W$
the tag determines $n\bmod\ell$ **injectively**, since
$p$ is prime larger than $\ell$.

## 4. Large keys with several kinds of separation

Use the weights of [the short-gap proof](chen-short.md#2-large-primes-in-the-chen-multipliers).
Keep one prime or semiprime type of larger total mass. With
$R_0=s+\lceil3B^{9/10}\rceil$ we have $2^{R_0}\mid P_{n-1}$,
individual weights $\omega(n)\le\mathcal H=\exp(o(Q))$ and
total weight $\gg M=Y\mathfrak P/(\ell L^2)$.
Use the key
$$
        \left(W(n),\left\lfloor 2s_{n+1}e^{\kappa Q}/X\right\rfloor\right).
$$
There are $O(A_0)$ keys, $A_0=(Y/G)\exp(\kappa Q)$.
Indeed $W(n)/n=5/4+O(1/R)$, and $X/R=o(Y)$.
By the supply calculation,
$$
          M/(A_0\mathcal H)
              \ge\exp((\pi^2/3-\kappa-o(1))Q).                \tag{3}
$$

In [(6) of the short-gap proof](chen-short.md#5-weighted-collision-bound)
replace $X\mathfrak P^2$ in the numerator by
$Y\mathfrak P^2/\ell^2$. Indeed the common integer parameter
$2W/G$ now has range of length $O(Y/G)$, giving exactly the
factor $h$ in the line length bound. This still allows all the
same thresholds there, with the fixed exponent margins reduced
slightly if necessary. The auxiliary prime summations give the
factor $1/\ell^2$ by the restriction on $z_1$ on both sides.
In exceptional cases with a power saving one may omit it.
For the other exceptions in Section 4 there the relative savings
$\exp(-B^3)$ or smaller still suffice. The real window and the
assignment estimates on each surviving line are unchanged.
In particular the restriction $z_1\equiv1\bmod\ell$ is covered
by the original allowance on exceptional divisors. This also
applies to any restriction to a single grid point or tag, with
its own $\mathfrak P$ in the numerator and otherwise negligible
power-saving errors if the restricted sample is tiny.

In any remaining subset of total mass $\gg M$, the sum of squared
key masses is $\gg M^2/A_0$. Remove keys with mass less than
$\mathcal H\exp(\lambda Q)$ where
$$
                4\gamma<\lambda<\pi^2/3-\kappa .
$$
These account for $o(M)$ mass by (3). In the remaining keys
count ordered pairs with product weights. The fraction of pairs
having any one of the following defects is at most
$\exp(-\Omega(B^{3/4}))$.

* The centers coincide. The individual cap and minimum mass
  give this directly.
* The grid points agree, or the tags agree. Sum the restricted
  upper bounds at $k=0$ and window exponent $\kappa Q$,
  using $\sum \mathfrak P_j^2\le\mathfrak P\max_j\mathfrak P_j$
  for either partition. This costs
  $O((1/L+1/\ell)\exp(O(\sqrt B)))$.
* We have $2^{s-1+k}\mid a_n-a_v$ where
  $k=\lfloor R_0-s-B^{9/10}\rfloor$.
  This costs $2^{-k}\exp(O(\sqrt B))$ at the same window exponent.
* We have $|s_{n+1}-s_{v+1}|\le Xe^{-\kappa Q}/L$. Use $k=0$
  and window exponent $\kappa Q+B$, costing
  $\exp(-B+O(\sqrt B))$.

Consequently some retained key has the stated fraction bound
within that key. Normalize its weights to a probability measure.
Every single grid point, tag and indicated residue of $a_n$ has
mass $o(1)$, by taking the square root. The same holds for any
interval of length $Xe^{-\kappa Q}/L$ in the tail $s_{n+1}$.

Split this key at the first bit where the labels $P_{n-1}$
differ. This exists since these labels are strictly increasing.
Call the bit level $m$ starting at one, so $m>R_0$. Choose
any anchor in the smaller mass class. In the larger class
discard the anchor's grid point, its tag, its residue of $a_n$
modulo $2^{s-1+k}$ and the interval of radius
$Xe^{-\kappa Q}/(2L)$ about its tail. Mass $\gg1$ remains.
Every surviving comparison with the anchor has entering level
$m$ and middle level $1+v_2(a_i-a_j)\le s+k-1$, and a nonzero
real difference. Retain one tag and one residue modulo $2^{s-1+k}$
by pigeonholing. This costs a factor $\exp(O(B))$ in mass.
In particular the middle level $m'$ is the same for all surviving
partners.

## 5. Keeping all balanced sums

Write $U=X/R$ and $E=X\exp(-\kappa Q)$. In any one key the
$n$ and $a_n$ values each span $O(U)$, and the $s_{n+1}$
span at most $E/2$. Pigeonhole the partners by the three values
in intervals of lengths respectively
$$
      \frac{U}{H L^{A_*+5}},\qquad
      \frac{U}{H L^{A_*+5}},\qquad
      \frac{E}{H L^3}.
$$
At most $H^3\exp(O_{A_*}(B))$ boxes are used. By the mass
threshold in Section 4, a heaviest box contains at least
$\exp((\lambda-3\gamma)Q-O_{A_*}(B))$ centers. This suffices
to select $H$ partners whenever $\lambda>4\gamma$.

For a vector $y$ of the statement the partner coefficients sum
to $-1$. Thus $P(y)$ modulo $2^m$ is the same as for any
one comparison with the anchor. The residue of $A(y)$ modulo
$2^{s-1+k}$ is also the same, proving the levels in (1).
The estimates on the three intervals show that $N(y)$ and
$A(y)$ differ from those of such a comparison by at most
$U/L^{A_*+5}$ each, and $4T(y)$ by at most $E/L^3$.
Here we used the exact factor of four for the tails since
$W(y)=0$. The anchor and each partner have different grid
points. Hence [the two-prime expansion](chen-slopes.md#3-reading-the-slope-from-multiplicativity)
gives a distance $\gg U/L$ and slope within $L^{-A_*-2}$
of $\theta$ on each such pair. The perturbations give (1),
with $E/(3L)<|4T(y)|\le E$. In particular the individual
absolute errors remain large, even though their differences may be small.

Delete the group and repeat until less than half the original
mass remains. There are $\gg M/((H+1)\mathcal H)=X^{1-o(1)}$
disjoint groups. The [two-approximant argument](chen-slopes.md#4-visibility-and-simultaneous-odd-pairing)
applies to one chosen pair in each group since their entering
level is common to all the anchored vectors. It discards
$O(R(1+\kappa Q))=X^{o(1)}$ groups at most to give $m=O(U)$
in every remaining group. This is $o(Y)$.

At the anchor $i$ choose $i-1-K$ prime $3\bmod4$, with
$K\equiv j-1\bmod\ell$ for the common partner residue $j$.
This specifies a reduced class modulo $4\ell$ because the
tags differ. Siegel–Walfisz gives $\gg X/(\ell L)$ such
depths. At every partner $j$ the integer $j-1-K$ is now
divisible by $\ell$ and is larger than $2\ell$.
By the [classification of odd half-totients](halfway.md#2-two-positions-within-42k-of-the-target)
it can have odd half-totient only if it is a power of $\ell$
or twice such a power. For each partner this excludes $O(L)$
more depths, and $HL=o(X/(\ell L))$. Thus the same depths work
for all the vectors, with the levels visible by $m+2=o(Y)$.
Counting incidences also gives $\gg X/(\ell L)$ common depths
each admitting $X^{1-o(1)}$ groups.

For the version restricted to support $\le L^C$, replace $H$ in
the three interval denominators by $L^C$. There are then
$\exp(O_{C,A_*}(B))$ boxes, so any $\gamma<\lambda<\pi^2/3-\kappa$
suffices in Sections 4 and 5. The argument on the signed sums uses
only the number of participating centers. The depth calculation
is unaffected, since $H=X^{o(1)}$ still.

## 6. A test by comparing anchored sums

Put $b_X=\lfloor2.5X\rfloor$ and use the groups in
$[b_X,b_X+Y]$. For $D=\lceil10Y\rceil$ the level test
in (2) uses the $D$ preceding half-totients at each center.
For a finite test of the tail inequality use
$$
         J=\lceil(A_1+4)\log_2 X\rceil
$$
terms of each $s_{i-1}$, and test the difference against
$X^{-A_1}/2$. Since $H=X^{o(1)}$, replacing the tails by
these truncations changes their signed difference by
$O(H(X+J)2^{-J})=o(X^{-A_1})$. The stronger target
$X^{-A_1}/4$ on the true difference will suffice.

If $S$ is rational with odd denominator part $q$, then
$q(P(y)+T(y))$ is divisible by $2^D$ for all these vectors
at sufficiently large scales. Indeed
$$
            P_{i-1}+s_{i-1}=2^{i-2}(S-3/4).
$$
The two close tail sums must agree exactly since their
difference multiplied by $q$ is integral. Hence the two
high residues must also agree.

Conversely let $S$ be irrational. At unbounded integer scales
we have
$$
 \|j 2^{b_X-2-D}(S-3/4)\|_{\mathbb R/\mathbb Z}
       > 2^{-4Y}\qquad (1\le j\le 2^{2Y}).                   \tag{4}
$$
Indeed $Y=X^{1-c/B}$ is increasing with derivative $o(1)$,
so the exponent $b_X-2-D$ increases by between one and three
eventually. If (4) failed for all large scales, successive
nearest integers $p,p'$ with multipliers $j,j'$ and exponent
increase $d$ would satisfy
$$
     |2^d p j'-p' j|\le 8\cdot2^{2Y(X+1)-4Y(X)}
                             +2^{2Y(X)-4Y(X+1)}<1 .
$$
The rationals $p/(j2^{b_X-2-D})$ would agree eventually
and tend to $S-3/4$, a contradiction.

On such scales any two different vectors from one group
give a nonzero integer
$$
            J_0=\sum_i(y_i-y_i')2^{i-b_X},\qquad
                       0<|J_0|\le 2^{2Y}.
$$
In fact $2\Vert i+1$ for all centers, so the exponents are
congruent modulo four and the largest occupied power dominates
all lower terms even with coefficients bounded by two.
If their $P$ residues agreed modulo $2^D$, (4) would fail
with $j=|J_0|$, since the tails divided by $2^D$ contribute
at most $O(HX2^{-D})<2^{-4Y}$. This proves simultaneous
separation.

Finally fix the anchor and $k-1$ partners with positive signs,
where
$$
          k=\left\lceil\frac{(A_1+3)L}{\gamma Q}\right\rceil .
$$
Choose $k$ other partners with negative signs in all possible
ways. This gives $\binom{H-k+1}k\ge X^{A_1+2}$ vectors eventually
since $\ln k=O(B)=o(Q)$. Their tails lie in an interval of
length at most $X$, so two have difference at most $X^{-A_1}/4$
for large $X$. Their high residues differ at every scale of
(4). This proves the criterion, also with the finite tail test.
In the unrestricted version taking $k=\lfloor H/3\rfloor$ instead gives
$|T(y)-T(y')|\le X\exp(-\Omega(H))$ by the same argument.
One can truncate at $O(H)$ terms for that version.

A simpler finite test uses only the count of high residues,
without testing the tails. More than $X^2$ distinct $P(y)$
modulo $2^D$ from one group at unbounded scales is equivalent
to irrationality. Indeed in the rational case $qT(y)$ is integral
of size $O(qX)$ and determines that residue. In the irrational
case use (4) and the same subset count. For either version the
groups can be taken in the explicit interval above. For a finite
search one can impose $i\equiv1\bmod4$, equal $W_i$, common
levels $m,m',m+2$ with $m<D$, and the odd anchor, without
any preliminary conditions on infinite real tails. These conditions
are guaranteed by Sections 1–5 and the test above still applies.
Neither test has been shown to succeed on unbounded scales.

## 7. Keeping all pairwise drops

Here is an alternative when requiring strict drops between
**every two** members. Retain the interval of Section 1.
For any fixed $A_2>0$ one can get $X^{1-o(1)}$ disjoint groups
of size $L^{2\ln 2-o(1)}$ with all pairwise slope bounds and
strict visible drops and $0<|4T|\le X L^{-A_2}$ on every pair.
One designated anchor per group still has $\gg X/L^{1+o(1)}$
depths of simultaneous odd pairing against all other members.
The common-level and arbitrary-sum assertions are omitted here.

Use the second choice $s=\lfloor\nu\sqrt{B\ln B}\rfloor$
from [the short-gap proof](chen-short.md#1-a-larger-pool-of-primes)
with no tilt, $R_0=\lfloor2B-B^{4/5}\rfloor$, and choose
$\zeta(2)\nu^2>A_2+10$. To cover the extra cost of the grid
below one can increase $\nu$ further as a function of $A_*$.
All estimates in Sections 2 and 3 still hold. In particular
the smaller $s$ increases $R$, and all choices of primes
are still in the same fixed upper ranges.

Take the grid size $J=\lfloor L^3\rfloor$ and the first-slot
interval tolerance $L^{-A_*-12}$. The errors in the slope
expansion after division by the minimum spacing are
$O_\theta(L^{-A_*-9})$. The aggregate cost in the log supply
from all marker restrictions is $O_{A_*}(B)$ independently
of fixed $\nu$, since both first slots cost
$O((A_*+13)B)$ and all other restrictions cost $o(B)$.
In the key replace $\kappa Q$ by $A_2 B$. Thus by (2) of the
short-gap proof the surplus $M/A_0$ can be made $>L^8$.
Use the same deletion of light keys, with threshold $L^4$.

In a key mark a pair bad if the centers or their grid points
coincide, if $2^{s-1+k}\mid a_n-a_v$ with
$k=\lfloor R_0-s-B^{4/5}\rfloor$, or if their tail distance
at $n+1,v+1$ is at most $XL^{-A_2-3}$. The weighted fraction
of such pairs over the retained keys is at most
$$
                (L^{-3}+2^{-k})\exp(O(\sqrt B)).
$$
Separately the fraction with a common tag is at most
$\exp(O(\sqrt B))/\ell+O(L^{-4})$. Both estimates follow
as in Section 4. A key simultaneously meeting the two bounds
up to a factor of four exists by Markov's inequality.

Draw $N=\lfloor 2^k\exp(-B^{3/4})\rfloor$ members of this
key independently with replacement. The expected number of
bad pairs is $o(N)$, and of common-tag pairs is $o(N^2)$.
Thus a choice exists with both bounds. Remove one endpoint
of every bad pair and keep the remaining $N-o(N)$ members.
No tag covers a positive fraction, but one covers
$\gg N/\ell=L^{2\ln 2-o(1)}$ members. Use these and one
other member of different tag as anchor. Iterate as in Section 5.
For visibility, take one offending pair per defective group
and discard the entire group. The ratio of the two tail bounds
is at most $L^3$, so there are only $O(R(1+B))$ such groups
by the same argument. This proves the variant.
