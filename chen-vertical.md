# An exact strict return and its descent through powers of three

We use the [short-gap construction](chen-short.md) with a large
power of three on the second argument. This has a cost in the
supply but no corresponding leading loss in the collision bound.
A necessary congruence between the other two multipliers cancels
the extra common factor of the steps.

## 1. An array of visible drops

Write $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$,
$R_0=\lfloor2B-B^{4/5}\rfloor$, $a_j=\varphi(j)/2$,
$P_2=0$, $P_j=2P_{j-1}+a_j$ for $j\ge3$, and
$T_j=\sum_{i\ge0}2^{-1-i}a_{j+i}$. Fix $0<\sigma<2$,
$0<\eta<2-\sigma$ and $0<\tau<\zeta(2)\sigma^2/(2\ln 3)$.
Choose any integer $1\le A\le\tau Q$. At every sufficiently
large scale $X$ there are $X^{1-o(1)}$ disjoint pairs
$2.49X\le v<n\le2.51X$ with
$$
 n+1=3^A b,\qquad v+1=3^A b',\qquad b\equiv b'\not\equiv0\pmod3.
$$
Form the rows
$$
 (x_*,y_*)=(n,v),\qquad (x_i,y_i)=(3^i b,3^i b')\quad(0\le i\le A)
$$
and set $X_*=X$, $X_i=X/3^{A-i}$. Write
$D_i=a_{x_i}-a_{y_i}$, $E_i=T_{x_i}-T_{y_i}$,
$M_i=1+v_2(P_{x_i-1}-P_{y_i-1})$, allowing index $*$.

* There is a strict return $2D_*+D_A=0$, $D_*\ne0$ with
  original levels $M_*,r,M_*+2$, where $r=1+v_2(D_*)$,
  $r\ge(\sigma-o(1))B$ and $r\le R_0-\eta B$.
  The real difference after the two steps is exactly $4E_*$.
* All the following relations hold **on the same pair**.
  $$
      D_*=-3^{A-1}D_0,\qquad
      D_i=2\cdot3^{i-1}D_0\quad(1\le i\le A).
  $$
  In particular $3^{A-1}\mid D_*$. At every $0\le i<A$
  the entering level $M_i$ drops in one step to
  $r_i=r+\mathbf1_{i\ge1}$. For the next
  $\lfloor\eta B/2\rfloor$ steps the levels are exactly
  $r_i+1,r_i+2,\ldots$.
* For all $i\in\{*,0,\ldots,A-1\}$,
  $$
     R_0<M_i\ll X_i e^{-cL/B},\qquad
     0<x_i-y_i\ll X_i e^{-cL/B},\qquad
     |E_i|>X_i e^{-4L^{1/5}}
  $$
  with fixed $c>0$. Both individual prefixes $P_{x_i-1},P_{y_i-1}$
  are divisible by $2^{R_0}$. The individual half-totients at
  the $R_0$ preceding arguments on either side are divisible by
  the same power, and for $0\le i<A$ so are those at the
  $R_0$ following arguments.
  Each of these rows has odd current pairing
  at $\gg X_i/L$ choices of legal depth, the same two signs and
  positions working throughout its stated levels. The depths
  and the physical positions may differ between rows.

One may additionally require equality of **any prescribed tag**
of the two centers taking at most
$2^{(2-\sigma-\eta-\epsilon)B}$ possible values, with any fixed
$0<\epsilon<2-\sigma-\eta$. This includes tags formed from all
the rows together. The tag can depend on $X$ but must be a
function of one center at a time. None of the real lower bounds
alone forces a small normalized error.

## 2. Modifying the supply

Let $s$ be an **odd** integer with $s=\sigma B+O(1)$.
Take the slot primes and common divisor $G=2^sG_o$ of
[the short-gap proof, Sections 1–2](chen-short.md#1-a-larger-pool-of-primes)
with its same sufficiently separated constant exponents.
Omit three from the repeated-prime allocation. The
[allocation count](chen-divisors.md#5-an-improvement-using-repeated-small-primes)
allows this omission, costing $O((\ln s)^2)$ in the logarithm.
Every slot prime is $-1\bmod3$ since the residual is free of
primes through $L^{100}$. Denote the original multipliers by
$c,d$, where $2\Vert d$, and write
$$
            \varphi(c)=GC,\qquad \varphi(d)=GD.
$$
In particular $3\nmid cdCD$. Replace $d$ by
$d^+=3^A d$ and use
$\mathfrak P=\sum_{c,d}1/(cd^+)$.
The reciprocal mass estimate (2) there gives
$$
 \mathfrak P\ge e^{-O(B^2)},\qquad
 \ln(G\mathfrak P/L^2)
       \ge (\zeta(2)\sigma^2/2-\tau\ln3+o(1))Q.                 \tag{1}
$$

Choose the three auxiliary primes $z_i$ as there with the extra
condition $z_i=-1\bmod3$. This costs only a constant factor
by the prime number theorem in the fixed class modulo 48,
and the original exclusions still cost $o(1)$ in reciprocal
weight. We obtain $\gg M=X\mathfrak P/L^2$ centers
$$
          n=cp,\qquad n+1=d^+z_1z_2z_3w
$$
in $[2.49X,2.51X]$ with $p$ prime and $w$ of prime or semiprime
type as in the cited proof. The Chen estimate has no
squarefreeness condition on $d^+$. Three is below its conductor
cutoff and different from the possible omitted prime eventually.
The added factor has size $X^{o(1)}$, so all the strict exponent
margins in Section 2 there are unchanged. Its local factor is
bounded. The representation is recovered by removing the
prescribed power of three and using the same separate factor ranges.
Keep the larger type.

For each center impose divisibility by $2^{R_0}$ on the individual
half-totients at the following arguments,
$$
     n-j,\qquad (n+1)/3^h\pm j
        \quad(1\le j\le R_0,\quad 1\le h\le A).
$$
Apply [the ordinary predecessor estimate](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
one argument at a time. At primes $L^{20}<p_0\le X^{1/B^4}$
omit divisors of $cd^+z_1z_2z_3$ and, for the divided arguments,
of $1\pm j3^h$. These integers are nonzero and there are $O(L)$
distinct excluded primes in total per argument. The cost in
either of the first two mark moments is $o(1)$, since
$(\ln p_0)^2/p_0\ll B^2/L^{20}$ here. The argument tested
now gives a single root distinct from the two rough roots
$n=0,-1$. The progression length at fixed multipliers and
auxiliary primes is $\asymp X/(cd^+z_1z_2z_3)\gg X^{.98}$.
Thus the same comparison and lower deviation estimate give a
loss of at most
$$
       \ll \frac{X}{cd^+z_1z_2z_3L^2}
                              B^{O(1)}e^{-\Omega(B^{3/5})}
$$
per argument. The $O(B^3)$ tests cost $o(M)$ in total.
This ensures all the asserted lower bounds on the entering
levels. The row $A$ starts at the drop of the top row.

## 3. Lines and the extra common factor

We prove, for $0\le k\le 3B$, the upper bound
$$
 \#\{(n,v): n\ne v,\ W(n)=W(v),\quad 2^k\mid C(p-1)-C'(p'-1)\}
       \ll \frac{XG\mathfrak P^2}{L^4}\,2^{-k} B^{O(1)},       \tag{2}
$$
where $W(n)=2a_n+a_{n+1}$ and primes on symbols refer to
the other tuple. In Sections 3 and 4 we use local notation
$u,b,H$ for factors on the lines, unrelated to the index $b$
in Section 1. Use the prime type $j=2,t=z_3,q=w$ or the
semiprime type $j=3,w=tq,t<q$. Set
$$
  Z_*=\prod_{i\le j}z_i,\quad S=3^{A-1},\quad
  u=3d Z_*,\quad b=2D\prod_{i\le j}(z_i-1),\quad
  A_0=2Cu+cb,\quad H=A_0t-cb.
$$
Then
$$
 cp+1=Sutq,\qquad T=2W(n)/G=2C(p-1)+Sb(t-1)(q-1).
$$
In particular $(Cu,cb)$ has no odd prime divisor. This holds at
three by the extra class imposed on the $z_i$, and elsewhere by
the slot and auxiliary coprimalities. We have $v_2(u)=1$,
$v_2(b)=1+3j$, $(A_0,cb)=4$, $4\Vert H$, $3\nmid A_0$.

Use the [common progression calculation](chen-variable.md#2-a-uniform-collision-bound)
with $Su,Sb,SA_0,SH$ in place of its $u,b,A,H$.
The common step in $T$ is $SHH'/g$ for $g=(H,H')$.
The extra congruence increases it by $2^k/J$, where
$$
 E=Cut\,c'b'(t'-1)-C'u't'\,cb(t-1),\qquad J=(2^k,E/g).
$$
In fact the change of the difference on a common step is $SE/g$
and $S$ is odd. Thus the parameter length, including rounding, is
$$
       \ll \frac{XG}{cd^+c'd^{+\prime}2^k}
                    \frac{SgJ}{Z_*Z_*'tt'}.                   \tag{3}
$$
Here $SH\asymp cd^+Z_*t/G$ and $T\ll X/G$.
As in [the length estimates](chen-short.md#3-the-length-and-determinant-estimates)
the bound exceeds $X^\delta$ even replacing $SgJ$ by one,
since the semiprime cutoff is $X^{1/2-\delta}$ and all earlier
exponents are sufficiently small compared with $\delta$.

We check the coprimality details for the divisor sum in (3).
For fixed data through $z_j$, set
$$
 R=2C(1+1/c)-\frac{2SCub}{A_0},\qquad
 D_0=(cA_0)(c'A_0')(R-R').
$$
From the expression for $T$ we have
$S A_0 H q=c A_0(T+R)+c S b H$, so $g\mid D_0$.
The reduced denominator of $R$ is $c A_0/4$, since three does
not divide $A_0$ or $c$ and the usual numerator coprimalities
hold for $u,b$. The [Laurent coefficient proof](chen-variable.md#3-a-fixed-determinant-and-its-zero-set)
therefore gives $D_0=0$ only for identical fixed tuples.
More explicitly its formula (7) formed with $u,b$ has only
its $K$ multiplied by the common $S$. Equality of the linear
and reciprocal coefficients gives exactly the same (8).
The constant term comparison at the second largest prime set
to one is unchanged since $K$ then vanishes. Recovering the
smaller factors from $u$ recovers $d$ by removing three.
The cleared coefficients when eliminating $z_h$ for $h=j,j-1$
are bounded by $X^{O(\epsilon_{h-1})+o(1)}$, including the extra
factor $S$, so the same root bounds apply.

For nonidentical data $|D_0|\le X^{O(\epsilon_j)}
\le T_{\min}^{1/10}$, with $T_{\min}=X^{\epsilon_3}$ for
$j=2$ and $X^{.09}$ for $j=3$. The argument of
[(5) in the length estimates](chen-short.md#3-the-length-and-determinant-estimates)
now gives
$$
                   \sum_{t,t'}gJ/(tt')\le B^{O(1)}.            \tag{4}
$$
Indeed every odd divisor $m$ of $g$ prescribes one class
of each prime modulo $m$ by $(A_0,cb)=4$. The test
$2^{i+2}\mid E$ for fixed $t'$ prescribes $t$ modulo
$2^{\max(0,i-3j)}$ since $v_2(C'u'cb)=2+3j$.
Brun–Titchmarsh gives the same divisor sum as there.
The identical-data case costs $O(X^{1-\delta_1})$ in the
total count for some $\delta_1>0$, using the diagonal
estimate (10) of the [progression proof](chen-variable.md#4-summing-the-progression-weights)
on $H,H'$ with the same saving $1/X^{\epsilon_1}$ from
squaring the auxiliary weights. The extra $S=X^{o(1)}$
does not affect this saving. In that case $t=t'$ with the
same $T$ would give the very same center. For nonidentical
data we likewise discard $t=t'$ at fixed power cost by
$g\le |D_0|$ and $\sum_t t^{-2}\ll1/T_{\min}$. We may discard
lines of length $<X^{\delta/2}$ at fixed power cost by the
number of lines $\le X^{1-2\delta+O(\epsilon_3)+o(1)}$.

The four prime forms on the remaining contributing lines have
distinct roots. In the [distinct-root proof](chen-variable.md#2-a-uniform-collision-bound)
the two corrections are $b(t-1)/(ut)$ and $-2C/c$ after
the common scaling cancels. A coincidence of two $p$ roots
requires $t=t'$, already removed. A coincidence of two $q$
roots first gives $c=c'$, $C=C'$ by reduction and
$b(t-1)=b'(t'-1)$. Then $Hq=H'q'$ forces $q=q'$ and
$H=H'$ by their sizes, hence $ut=u't'$, again impossible.
The four-form upper sieve therefore costs at most
$L^{-4}B^{O(1)}$ relative to length as in the linked proofs.
Indeed the exceptional product of slopes and determinants
has logarithm $O(L)$, giving a factor $B^{O(1)}$ by Mertens.

## 4. Cancelling the extra factor in (3)

A compatible pair necessarily has
$$
             C(1+1/c)\equiv C'(1+1/c')\pmod S .                \tag{5}
$$
Indeed $cp\equiv-1\pmod S$ and $T\equiv2C(p-1)\pmod S$.
This condition precedes all auxiliary choices.

Under the reciprocal distribution on two multiplier pairs,
(5) has probability $\ll B^{O(1)}/S$. To check it, work
conditionally on the allocations before the bounded-cost
coprimality filters. The number of ordered representations
is the same for each multiplier pair, so this suffices.
Fix every slot except the last prime $x$ of $c=c_0x$. With
its slot allocation $u_i$ write
$C=C_0(x-1)/(2u_i)$ where $C_0$ is the product of the other
residuals. Both $C_0$ and $2u_i$ are units at three.
We have $x=-1\bmod3$ and $c_0=1\bmod3$ since $s$ is odd.
On this class the map
$$
            x\longmapsto (x-1)(1+1/(c_0x))
$$
is injective modulo $S$. Indeed the difference of two values
equals $(x-y)(1+1/(c_0xy))$ with the second factor a unit
at three. Thus a single class modulo $S$ is possible, together
with the original $x=1\bmod 2u_i$. Brun–Titchmarsh on the
dyadic subintervals of the slot range gives reciprocal weight
$O(1/\varphi(2u_i S))$, since $2u_i S=X^{o(1/B)}$.
The original slot mass is $\gg 1/(Bu_i)$, giving the claimed
probability.

Sum (3) using (4), the bounded auxiliary reciprocal masses,
(5) and the four-form upper sieve. This proves (2).
In particular for $k=0$ the total unsieved length of the
retained lines is $\ll XG\mathfrak P^2 B^{O(1)}$.

## 5. Simultaneous matching and visibility

Use the key consisting of $W(n)$, the class of $(n+1)/3^A$
modulo three and the prescribed tag. Since $G\mid2W(n)$,
the number of keys is
$$
            O\big((X/G)2^{(2-\sigma-\eta-\epsilon)B}\big).
$$
This is $o(M)$ by (1). Thus every fixed positive fraction of
our centers gives by Cauchy–Schwarz at least a constant times
$$
              \frac{XG\mathfrak P^2}{L^4}
                               2^{-(2-\sigma-\eta-\epsilon)B}  \tag{6}
$$
off-diagonal matches. Taking
$k=\lfloor R_0-\eta B-s\rfloor$ in (2) removes a negligible
fraction of this bound. Indeed $k=(2-\sigma-\eta-o(1))B$.
For the remaining matches
$D_*=(G/2)(C(p-1)-C'(p'-1))$ is nonzero and
$s\le r\le s+k\le R_0-\eta B$. We also have
$2D_*+D_A=0$ by equality of the keys.

We next discard pairs with $|E_i|\le X_i e^{-4L^{1/5}}$
at even one of the required rows. Use the lines in Section 3
at $k=0$. For each fixed row, the two arguments $x_i-2,y_i-2$
are integer affine functions of the progression variable, since
$3^A$ divides both $n+1$ and $v+1$ throughout the progression.
They have positive slopes, coefficients bounded by a fixed power
of $X_i=X^{1-o(1)}$ on taking the first parameter as origin,
and values in $[2.4X_i,2.7X_i]$. They are distinct on contributing
lines because some parameter gives $n\ne v$. Apply
[the real separation bound, including equal slopes](chen-tail.md)
at scale $X_i$, with its $s_{x_i-1}=T_{x_i}$. Its small window
contains ours, and the length is at least $X^{\delta/2}$.
Thus the exceptional count, summed over all rows, is
$$
    \ll (A+1)XG\mathfrak P^2 B^{O(1)}e^{-c_1 L^{1/5}}
                       +O(X^{1-\delta_1})
$$
for some $c_1>0$. This too is negligible compared to (6).
A maximal disjoint matching therefore gives $\gg M=X^{1-o(1)}$
pairs, since otherwise the unused centers would still supply
an edge.

The prime-power law gives $D_i=2\cdot3^{i-1}D_0$ for
$1\le i\le A$, proving the relations in Section 1. Here
$D_0$ again denotes the bottom increment. The individual
predecessor conditions make both entering prefixes multiples
of $2^{R_0}$ for every row other than $A$. Therefore the
next level is exactly $r_i$ for $0\le i<A$ and $r$ for
the top row $*$. The individual successor conditions give
the asserted one-bit increases in the lower rows by the
recurrence $P_j=2P_{j-1}+a_j$. In the top row the two
increments cancel with weights $2,1$, giving the recovery and
the factor four for the tails by $T_{j+1}=2T_j-a_j$.

Finally let $R=X^{\epsilon_0/s}$ be the lower end of the slot
range. All prime divisors of $n$ and of $(n+1)/(2\cdot3^A)$
are at least $R$. Thus uniformly
$$
             W(n)/n=1+1/6+O(s/R),
$$
using $\varphi(2\cdot3^A)/(2\cdot3^A)=1/3$.
Consequently $x_i-y_i\ll X_i s/R$ at all rows.
Apply the [visibility argument](chen-precision.md#4-visibility-and-odd-pairing)
separately at each required row. The pairs remain disjoint in
that row by injectivity. Partition the larger sites into intervals
of length a large constant times $X_i s/R$. The ratio of the real
upper and lower bounds is at most $O(\exp(4L^{1/5}))$.
The two-approximant argument therefore costs $O(1+L^{1/5})$
pairs per interval to ensure $M_i\ll X_i s/R$.
There are $X^{o(1)}$ intervals even after summing over
the rows. Decrease $c>0$ to absorb the factor $s$.
The [translated-prime sieve](two-unit-return.md#6-returning-to-the-two-columns)
now gives the individual odd pairings at depths between
$X_i$ and $1.03X_i$, with enough slack for every stated step.

## 6. Locating the top pair

We can require both $n,v$ to lie in any prescribed interval of
length $H=\lfloor X\exp(-c_0 L/B)\rfloor$ inside $[2.49X,2.51X]$,
for sufficiently small fixed $c_0>0$. Here are the changes to the
[short interval proof](chen-interval.md#2-a-prime-estimate-at-the-shorter-length).

At height $(X/H)L^{1000}$ there is no bad conductor
with $f/(f,3^A)\le L^{500}$ in the zero strip of that proof. Indeed
$f\le3^A L^{500}$ and $\ln f=O(B^2)$, so by taking $c_0$ sufficiently small,
$$
        13\ln(f((X/H)L^{1000}+3))\cdot 1000B/L<1 .
$$
This excludes the nonexceptional zeros by the classical region
used there. For a possible exceptional **primitive real** character
we have $f\le 3 L^{500}$ because the odd part of a
primitive real conductor is squarefree, and the same Siegel
bound applies.

Exclude all prime factors except two and three of every bad
conductor from the slot and auxiliary prime choices. There are
still only $L^{O(1)}$ exclusions. For either multiplier $h$ the
remaining bad conductors have $f/(f,h)>L^{500}/2$, since
$h$ has at most one factor two and at most $A$ factors three.
Thus (3) of that proof and its short interval Chen count apply,
with the bounded extra local factor at three. The individual
predecessor and successor tests still have parameter length
$\gg X^{.98}$ by taking the same small exponents with slack.

Take $c_0$ small enough that $Xs/R=o(H)$. In Section 5 we
then have only $O(H/G)$ possibilities for $W$ by its linear
approximation. The supply and the bounds (2) and (6)
all acquire the same factor $H/X$. Indeed the range of $T$
on a contributing line is now $O(H/G)$, so (3) acquires
this factor too. Its lower margin before rounding is still
a fixed power. The short-line and diagonal exceptions remain
negligible since $X/H=X^{o(1)}$. The rest of the argument
is unchanged.
