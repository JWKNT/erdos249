# A fixed sum of multipliers leaves only proper divisors

The two-position test can cancel the part of **every** forward
coefficient obtained by treating its remaining factor as prime.
The cancellation uses equal sums of the multipliers. The omitted
increment still varies, since one multiplier is prime and the
other is a prime times a fixed square.

At scale $X$ the remaining totient queries, apart from known small
factors, are at arguments at most $O(X/\ln X)$ with no prime factor
below $\eta\ln X$. The original windows have arguments of order $X$.
We can discard another $\asymp\sqrt{\ln X}$ slots at the far ends.
The necessary half-period shifts still cover all but $O(\ln\ln X)$
levels in a range of length $\asymp\sqrt{\ln X}$.

## 1. The fixed sum

Use $a_i=\varphi(i)/2$ for $i\ge3$ and put
$$
 L=\ln X,\quad Y=\eta L,\quad h=\lfloor c\sqrt L\rfloor,\quad t=3h,
 \quad Q=\text{odd part of }(\lfloor\sqrt{\ln L}\rfloor)! ,
 \quad F=\lceil\log_2(2^{15} QX)\rceil .
$$
Here $\eta,c>0$ are sufficiently small absolute constants.
Take a prime $100L<\ell<200L$ and $B=\ell^2$. For each
multiplier $w$ write
$$
 N=6w,\quad A_j(w)=a_{9N+j}-a_{8N+j},\quad
 m_{b,j}(w)=6bw+j\quad (b=8,9).
$$

**Supply.** At every sufficiently large $X$ we can fix an integer
$H$ and a family of representations
$$
 H=p+Br,\qquad p,r\text{ prime},\quad
 p\equiv r\equiv3\bmod4,\qquad X<p,Br\le1.01X .                  \tag{1}
$$
All $w=p,Br$ are in the same progression. In this family we have
the following unconditional properties.

1. The two positions for every multiplier have unit signs and
   odd pairing, with a common positive position. The visible
   levels start at $m\in[h,2h+o(h)]$, drop to $2$ for $p$
   and $2+v_2(\ell-1)$ for $Br$, then rise by one for $t$
   steps. We can fix the entering level separately on each type.
   As in the [one-sided drop](chen-exterior-drop.md), this is
   recovery over several steps.
2. For every $b$ and $t<j\le F$ we have
   $m_{b,j}(w)=d_{b,j}z_{b,j}(w)$ with the **same** $d_{b,j}$
   for all multipliers of either type. Here $d_{b,j}$ contains
   precisely the prime powers of the argument at primes $\le Y$,
   and $z_{b,j}(w)>1$ has no prime factor $\le Y$.
3. There are $2^{h-O(\ln L)}$ or more distinct values of
   $r\bmod 2^h$. We may take a single representation per class.

The square $B$ has two uses. It is a square in the reduced residue
group used for prime supply. In the omitted increment
$B-\varphi(B)=\ell$ is odd.

## 2. The test

For $m=m_{b,j}(w)=dz$ as above write
$$
 V_{b,j}(w)=\varphi(d)
           \sum_{\substack{a\mid z\\1<a<z}}\varphi(a),\qquad
 D(w)=\frac Q2\sum_{j=t+1}^{F-h}2^{-j}
                          (V_{9,j}(w)-V_{8,j}(w)).
$$
This uses only the proper divisors indicated and small factors.
Indeed $d\le X^{.01}$ below, and each $a\le z/Y\le 56X/Y$.
In particular $V$ vanishes for prime $z$. The observation on a
representation is $D(p)+D(Br)$.

**Necessary condition.** Write $\|x\|_M=\operatorname{dist}(x,M\mathbb Z)$.
If $S=\sum_{i\ge1}\varphi(i)2^{-i}$ is rational then eventually
for every two representations in this family
$$
 \left\| D(p)+D(Br)-D(p')-D(Br')+Q\ell(r-r')\right\|_{2^h}
                         <1/16.                                \tag{2}
$$
In particular if $k=v_2(r-r')<h$, the difference of the two
observations must be within $1/16$ of $2^k$ modulo $2^{k+1}$.
All but $O(\ln L)$ values of $0\le k<h$ occur. Indeed the
number of represented classes can at most double at each
lifting step from $2^k$ to $2^{k+1}$, and cannot increase
if there is no pair with this valuation.

One failure at each of unbounded scales would prove irrationality.
Even finding two different represented classes whose observations
agree within $1/2$ modulo $2^h$ would suffice, since the required
difference is a nonzero integer modulo $2^h$. We have no proof of
such a collision.

To verify (2), first keep the full length $F$ in $D$, denoting
the result by $D_*(w)$. The [one-sided recurrence](chen-exterior-drop.md#2-the-shorter-observation)
under rationality gives
$$
 \left\| E(w)+Q A_0(w)\right\|_{2^h}<1/512,\qquad
 E(w)=Q\sum_{j=t+1}^{F}2^{-j} A_j(w).                           \tag{3}
$$
Indeed Section 3 gives $2^h\mid P_{9N-1}-P_{8N-1}$, where
$P_2=0$ and $P_i=2P_{i-1}+a_i$, and $2^{t+h}\mid A_j$ for
$1\le j\le t$. The omitted tail costs at most
$Q(9N+F+2)2^{-F}<1/512$, and $Q$ eventually absorbs any
fixed odd denominator.

The exact divisor identity gives
$$
       2a_m=\varphi(d)(z-1)-V_{b,j}(w) .
$$
The first term is affine in $w$ with coefficients common to
the entire family. Thus $E(w)+D_*(w)$ is affine in $w$ and
its sum over a representation is independent of the representation.
Multiplicativity at the omitted centers gives
$$
 \begin{aligned}
 A_0(w)&=\varphi(w),\\
 A_0(p)+A_0(Br)&=p-1+(B-\ell)(r-1)
                 = H-1-B+\ell-\ell r .
 \end{aligned}
$$
Subtract (3) for two representations. This proves (2) with
$D_*$ and error $4/512$. In Section 4 we select the family so
that replacing $D_*$ by $D$ in the difference costs $o(1)$.
If one keeps the extra $h$ slots, Section 4 only needs the
elementary counting of representations.

## 3. Common prime powers and a visible drop

Set
$$
 W=\prod_{q\le Y,\ q\ {\rm prime}}q^{\lceil4\log_q L\rceil}.
$$
By the prime number theorem $\ln W=O(\eta L)$ for fixed small
$\eta$ and large $X$. Choose a prime $h<i_0<2h$. For each
$b=8,9$ and $-4h\le j\le3h$, except $j=0$ and $(b,j)=(9,-i_0)$,
impose
$$
                 6bw+j\equiv0\pmod{q_{b,j}}
$$
with distinct primes $q_{b,j}\equiv1\bmod 2^{4h+1}$ of size
$2^{O(h)}$. Take two disjoint lists, with products $R_1,R_2$,
by [the construction using Linnik's theorem](chen-exterior-drop.md#3-choosing-multipliers-by-congruences).
The concurrent modulus $W R_1 R_2$ is at most $X^\delta$ for
any needed sufficiently small fixed $\delta<.01$ on choosing
$\eta,c$ small enough. The lists avoid $W$ and $\ell$.
Each prescription keeps $54w-i_0$ a unit at all its assigned
primes, since a collision would force $9j+b i_0=0$.

We explain why one prescription and one reduced class for $w$
modulo $W$ work **simultaneously** for primes $p$ and for $Br$.
Use [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
at the same modulus $WR_1R_2$ on the intervals $(X,1.01X]$ and
$(X/B,1.01X/B]$. Both scales are $X^{1-o(1)}$. As in the
[two-list proof](chen-exterior-drop.md#3-choosing-multipliers-by-congruences),
the relative error is below $1/2$ when $\delta$ is sufficiently
small and the main term factor is at least one. The possible
exceptional real character is a character of the common modulus.
Its value on $B$ is one. Thus a favorable class for $w$ gives
favorable classes both for $p$ and for $r=B^{-1}w$ modulo
the concurrent modulus.

If an exceptional character involves a list, leave that list
free and take half the reduced extensions with value $-1$.
Otherwise leave the second list free. An exceptional character
supported on $W$ has a nontrivial odd component eventually,
as primitive real characters supported just at two have conductor
at most eight. We can then choose the $W$ class with value $-1$
while requiring $w\equiv3\bmod4$, retaining half of those classes
before the following exclusions. Without an exceptional character
there is no sign restriction.

At every $q\mid W$, with $u_q=v_q(W)$, avoid
$$
                   q^{u_q}\mid 6bw+j
           \quad(b=8,9,\quad t<j\le F)
$$
and avoid $q^{u_q}\mid 54w-i_0$. Each congruence excludes a
proportion $O(L^{-4})$ of the reduced classes with $w\equiv3\bmod4$
since $(6b,q^{u_q})$ is bounded. The total exclusion is $O(L^{-2})$.
Also require $g=(W,54w-i_0)$ to satisfy $\ln g\le(\ln L)^2$.
Indeed the expectation of $\ln g$ on these reduced classes before
the sign and avoidance restrictions is
$O(\sum_{q\le Y}(\ln q)/q)=O(\ln L)$ by summing the prime powers,
so this removes only $o(1)$ of the original classes.

Consequently one can fix a class first at $W$ and then at the
imposed list $R_i$, giving a common progression $w\equiv w_0\bmod M$
with $M=WR_i$. Summing the extension bounds gives
$$
       \gg X/(ML)\text{ choices of }p,\qquad
       \gg X/(BML)\text{ choices of }r.                        \tag{4}
$$
All the required $d_{b,j}$ now divide $W$ and are fixed. This
also ensures $z_{b,j}>1$.

To check visibility, parametrize $p$ or $r$ in its progression
modulo $M$. Then $(54w-i_0)/g$ is an odd primitive linear form
of size $O(X)$ on an interval of length $\gg X/(BM)$.
Indeed at primes of $W$ we removed their full contributions,
at an assigned prime use the avoidance above, and at two,
three and $\ell$ use $(6\ell,i_0)=1$. The slope has valuation
$1+v_2(W)=O(\ln L)$. The
[exceptional predecessor proof](chen-exterior-drop.md#4-just-one-untreated-predecessor)
now applies with cutoff $\lfloor(\log_2 L)^2\rfloor$.
Explicitly the probability of at least that many distinct prime
factors is $O_A(L^{-A})$ by counting the products of the
smallest half. With $s=\lfloor(\log_2 L)^2\rfloor$, a prime
factor $1\bmod 2^s$ up to $\sqrt{56X}$ costs $O(2^{-s}L)$,
and one above costs $O(2^{1+v_2(W)-s}L+BM/\sqrt X)$ by counting
the complementary factors. Reinserting $g$ costs at most
$\log_2 g$ in the valuation. Thus we may retain (4) with
$v_2(\varphi(54w-i_0))=o(h)$ throughout.

Only this predecessor contributes below bit $4h$ of the entering
prefix difference, giving level $i_0+v_2(a_{54w-i_0})$.
The increment $A_0=\varphi(w)$ and the next $t$ divisibilities
give the stated drop and rises. For a common positive position
take a prime $U\equiv3\bmod4$ in $[32.8X,32.9X]$ with
$U\equiv6w_0\bmod5$. Such primes exist by the prime number
theorem in this fixed progression. Then $5\mid U-N$ for
every multiplier, so $a_U-a_{U-N}$ is odd. At depth
$K=9N-1-U$ the centers are $9N,8N$. The positions $U,U-N$
remain in $[k+3,2k+2]$ with linear slack for $K\le k\le K+t+1$.

## 4. Many decompositions and the last slots

By (4) the pairs of primes number $\gg X^2/(BM^2 L^2)$.
Their sums $H$ have at most $O(X/M)$ choices, since
$H\equiv2w_0\bmod M$. Fix one with $\gg X/(BML^2)$ pairs.
Here $r$ lies in a single progression modulo $M$, and
$p=H-Br$ is determined. A class of $r$ modulo $2^h$ costs
a factor $2^{h-v_2(W)}$ in counting integers on this progression.
This already proves the claim about distinct classes for the
full observation $D_*$, since $v_2(W)=O(\ln L)$.

For the shorter version divide the full $r$ interval
$(X/B,1.01X/B]$ into $\lfloor X^{1/10}\rfloor$ equal intervals
and retain one where the selected pairs have density $\gg L^{-2}$
among progression integers. They number at least $X^{.88}$.
All pairs of retained $r$ give $|w-w'|=O(X^{.9})$ on each
corresponding side $p,p'$ or $Br,Br'$.

Record the prime divisors through $Z=2^{4h}$ of the $4h$ arguments
$m_{b,j}(p),m_{b,j}(Br)$ with $F-h<j\le F$.
We use the [integer comparison for prime records](chen-exterior-words.md#3-counting-with-a-fixed-record-of-small-prime-divisors)
on this interval. In detail, conditional on any admissible extension
$r\bmod 2^h$ there are $\gg X^{.87}$ progression integers.
The divisibility tests for primes dividing $M$ are fixed, and
at any other prime the nonconstant tests use at most $4h$
residues. For all $Y<q\le Z$ not dividing $M$, compare with
independent uniform residues. The total variation error is
$o(L^{-4})$ uniformly in the dyadic extension. Indeed divide
into blocks $(Z^{2^{-i-1}},Z^{2^{-i}}]$ cut off at $Y$.
Each block has model mean $O(h)$ hits by the prime reciprocal
sum, with individual probabilities $\le4h/Y<1/2$. The even
Bonferroni truncations of order $C h+O(1)$ in the linked proof
give total model error $o(L^{-4})$ for large fixed $C$.
The total number of expanded terms is $\exp(O_C(h^2))$
by summing the log endpoints, so the counting error is
$o(L^{-4})$ as well on choosing $c$ sufficiently small.
This uses only integers as a majorant for the selected pairs.

The model record is independent of the uniform dyadic extension.
If every record on the selected pairs had fewer than
$2^{h-v_2(W)}/L^3$ represented dyadic classes, take the list of
those classes for each record. The chance for a uniform progression
integer to land in its record's list would be at most
$L^{-3}+o(L^{-3})$, including the comparison and the negligible
rounding of extension counts. This contradicts density $\gg L^{-2}$.
Keep a record meeting at least that many classes and one pair
per class. Fixing both entering levels by pigeonholing costs
a further factor $O(h^2)$, still leaving $2^{h-O(\ln L)}$
classes.

For a slot in this last block the totient at $m$ differs from
$m\prod_{q\le Z,\ q\mid m}(1-1/q)$ by $O(XL/Z)$, since there
are $O(L)$ distinct prime divisors. The products are identical
on corresponding sides. Consequently the change in each $V$
between representations is $O(X^{.9}+XL/Z)$, using also the
affine term in Section 2. In the difference of observations,
discarding these last slots costs
$$
     O\big(Q2^{h-F}(X^{.9}+XL/Z)\big)=o(1).
$$
This proves (2) and the asserted supply.

## 5. Which input digits remain

One can keep only bits in positions
$$
     \max(0,j-G)\le i<j+1+h,\qquad
                 G=\lceil\log_2(1024QF)\rceil
$$
of each nonnegative $V_{b,j}$, preserving place values. The upper
bits vanish modulo $2^h$ after multiplication by $Q2^{-j-1}$.
The lower bits cost at most $4QF2^{-G}$ over the four rows
and two sites per row. Thus (2) still holds with bound $1/8$.
This restriction concerns the divisor **sum** at a slot, not
each separate divisor before summing. Factoring the original
arguments is still required to use the formula directly.

## 6. Finite checks

[Integer verifier](experiments/adjacent/returns/exterior_divisors.py).
Use $X=2^{28}$, $B=25$, $Y=2$, $Q=1$, $h=6$, $t=1$ and $F=43$.
Use the full observation $D_*$ and the wider range $(X,1.18X]$.
These finite examples impose the needed prefix and increment
congruences directly. They do not claim the longer rise or the
asymptotic prime supply. The verifier computes the proper divisor
sums and checks their cancellation against the full half-totient
observations independently.

For example,
$$
       298220627+25\cdot11254283=310391027+25\cdot10767467
                                 =579577702 .
$$
All four multipliers enter at level seven. The prime multipliers
continue at levels two and three. The square times prime multipliers
continue at four and five. The common positive position is
$9311730971$ and all four pairings are odd. The powers of two
dividing corresponding arguments agree at **every** slot.
The difference of the two observations modulo $64$ is
$19364924641666/2^{44}$, about $1.101$, with total truncation
error below $.0072$. The midpoint prediction would require $32$.

Two more comparisons at $H=567511782,581079294$ give residues
about $35.433,46.925$, respectively, with the same error bound
and midpoint. These are violations at one scale for $Q=1$.
A hypothetical fixed denominator need only be absorbed eventually.
