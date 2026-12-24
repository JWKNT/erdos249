# Separating the increments of translates with the same gap

The [repeated-gap theorem](chen-repeated.md) supplies many
disjoint pairs with the same gap, exact two-step recovery and an
individual strict drop. We show that the first increments can be
made **pairwise distinct**, even while matching the extra prefix
and real-tail bits there.

## 1. Result

Use the notation and parameters of
[the theorem](chen-repeated.md#1-result). In particular
$L=\ln X$, $B=\ln L$, $S_0=\sqrt{B\ln B}$, $H=\lfloor Xe^{-cL/S_0}\rfloor$
and $I\subset[2.4X,2.7X]$ has length $H$. Use
$a_i=\varphi(i)/2$, $W(i)=2a_i+a_{i+1}$, and the
[prefix and tail notation](chen-rounding.md#1-one-pair).
There is a constant $\theta>0$ such that one can keep all the
conclusions of the repeated-gap theorem and require the following
in every such interval $I$.
For at least $X^\rho$ gaps $g$ there are at least
$\exp(cL/S_0)$ disjoint pairs $n>v$ from the matching with
$n-v=g$, such that on these pairs
$$
  |A-\widetilde A|\ge X^\theta
  \quad\text{for any two different pairs},\qquad
  A=a_n-a_v.                                                     \tag{1}
$$
The constants $c,\rho$ can be decreased. We can still take
$b=\lfloor cL/(10S_0)\rfloor$ and require for all these comparisons
$$
 P-\widetilde P\equiv0\pmod{2^b},\qquad
 \operatorname{dist}(T-\widetilde T,2^b\mathbb Z)\le 2^{-b}.
$$
Here $P=P_{n-1}-P_{v-1}$ and $T=T_n-T_v$. In particular the
four-site difference has a nonzero first increment and its
two-step prefix update is exactly $4(P-\widetilde P)$, since
the combined $W$ vanishes. We have no bound forcing the valuation
of that increment below $b$.

The stronger intermediate assertion is useful. Fix any $0<\eta<1$.
We can arrange the constants so that on the matching, equality
of the gap and $|A-\widetilde A|\le X^{1-\eta}$ force the same
**ordered** pair of multipliers $(c_1,c_2)$ in
$n=c_1p_1$, $v=c_2p_2$. For each fixed $(g,A)$ there is at
most one pair. A spacing argument within each ordered multiplier
pair will give (1) throughout the matching. We also get
$\min(g,|A|)\gg X\exp(-C L/S_0)$ on every retained pair, for
a fixed $C>0$.

## 2. Parameters and the cost of deletions

Use the [multipliers and line estimates](chen-short.md)
in the proof of the repeated-gap theorem. Use distinct subscripts
1 and 2 for the sides $N_1=n$, $N_2=v$ of one pair. Thus
$$
 N_i=c_i p_i,\qquad N_i+1=d_i z_{i,1}z_{i,2}z_{i,3}w_i,
 \qquad Z_j\le z_{i,j}\le Z_j^2,\qquad Z_j=X^{\epsilon_j}.
$$
Here $p_i$ and the $z_{i,j}$ are primes, and $w_i$ is prime or
a product of two distinct primes exceeding $X^{.09}$. The two
sides have the same type. Set
$$
 r_i=\frac{\varphi(c_i)}{c_i},\qquad
 s_i=\frac{\varphi(d_i)}{d_i},\qquad
 x=z_{1,1},\quad y=z_{2,1},\quad Z=Z_1.
$$
Each $c_i$ is a product of $s$ distinct odd slot primes, and
$d_i$ is twice such a product. We use $r_i$ for these ratios only.
Write $R_*=X^{\epsilon_0/s}$
for the slot scale, $s=\lfloor\nu\sqrt{B\ln B}\rfloor$. Choose
$$
 0<\epsilon_0\ll\sigma\ll\epsilon_1\ll\epsilon_2
          \ll\min(\eta,\epsilon_3)
$$
by taking each earlier exponent sufficiently small compared to
the later ones. Keep every smallness condition of the linked
proofs, including the imposed upper bound on $c$ in the interval
length. In the estimates below a rational height is the larger
of the absolute numerator and denominator in reduced form.
Bounds $X^{O(\epsilon_i)}$ involving rational heights use only a
bounded number of field operations, with absolute implied
constants. In particular the constants do not depend on ratios
of the chosen exponents.

As in [the repeated-gap proof](chen-repeated.md#3-supply-and-collisions)
discard lines with identical fixed tuples, with $t=t'$ or with
short parameter length. The notation $t$ here is that of the
[progression estimate](chen-short.md#3-the-length-and-determinant-estimates),
so it is $z_{i,3}$ or the smaller prime factor of $w_i$.
For any further restriction on the earlier factors
$c_1,d_1,c_2,d_2,x,y$, the number of surviving candidate matches
subject to it, before any real or prefix tests, is
$$
 \ll HG B^{O(1)}
   \sum\frac1{c_1d_1c_2d_2xy}.                                 \tag{2}
$$
In fact sum the [length bound](chen-short.md#3-the-length-and-determinant-estimates)
(4) at $k=0$, using $H$ in place of $X$ as in
[the interval proof](chen-interval.md#4-the-shortened-collision-count).
The sum in $t,t'$ with their gcd weight is $B^{O(1)}$ by
(5) of the length proof. The other fixed auxiliary primes have
bounded reciprocal sums. Integer rounding is already covered by
the length bound. This uses the line counts before sieving for
the remaining four primes.

It suffices to remove $o(M^2/N)$ matches, where $M,N$ are as in
[the repeated-gap proof](chen-repeated.md#3-supply-and-collisions).
Since $G\le \exp(O(B\ln B))$, $M^2/N\ge H\exp(-O(B\ln B))$,
any fixed power saving in the sum in (2) suffices. So does
$R_*^{-1+o(1)}$. The unrestricted sum on the right of (2) is
$O(L^4)$ even summing
over all positive integers $c_i,d_i\le 2X^{2\epsilon_0}$
and primes $x,y$ in their ranges.

We may require that the odd parts of all four multipliers
$c_1,d_1,c_2,d_2$ are pairwise coprime. Every shared odd prime
is at least $R_*$, so the excluded harmonic weight is
$O(L^4\sum_{h\ge R_*}h^{-2})$. We also require
$$
 \min\big\{|r_1-r_2|,\ |2(r_1-r_2)+s_1-s_2|,
                   |r_2s_1-r_1s_2|\big\}>R_*^{-5}.                \tag{3}
$$
For this deletion, fix $c_2,d_1,d_2$ and factor $c_1=c_0 p$
with $p$ a slot prime. For fixed $c_0$ the values
$(\varphi(c_0)/c_0)(1-1/p)$ for distinct $p\in[R_*,R_*^2]$
have spacing at least $1/(2R_*^4)$, since $c_0$ is a product
of $s-1$ different primes $\ge R_*$. All three expressions
inside the absolute values are affine in $r_1$, with slopes of
magnitude at least $1/3$ for large $X$ since $s_2=1/2+o(1)$.
Thus at most three choices of $p$ can fail (3). The reciprocal
cost is $O(L^4/R_*)$ after summing the other integers.
In particular $|r_1-r_2|>X^{-\epsilon_0/2}$ eventually.

## 3. Two exact rational quantities

For positive $s'_1,s'_2$ define
$$
 D(s'_1,s'_2)=2(r_1-r_2)+s'_1-s'_2,\qquad
 K(s'_1,s'_2)=\frac{r_2s'_1-r_1s'_2}{D(s'_1,s'_2)}.
$$
Use the two stages
$$
 (s'_1,s'_2)=(s_1,s_2),\qquad
 (s'_1,s'_2)=\big(s_1(1-1/x),s_2(1-1/y)\big),
$$
writing $D_0,K_0$ and $D_1,K_1$ for the respective results.
By (3), $|D_0|>R_*^{-5}$.
The change at stage 1 is $O(1/Z)$, giving
$|D_1|\gg R_*^{-5}$. Both $K_j$ have heights $\le X^{O(\epsilon_j)}$.
Also the reduced denominator of $r_i$ is $c_i$. Indeed the
[slot construction](chen-short.md#1-a-larger-pool-of-primes)
gives $(c_i,\varphi(c_i)/G)=1$ and the prime factors of $G$
are smaller than all slot primes.

At stage $j=0,1$, multiplicativity gives
$$
 2W(N_i)=(2r_i+s'_i)N_i+O(X^{1-\epsilon_{j+1}}).
$$
Indeed $\varphi(N_i)=r_iN_i-\varphi(c_i)$ exactly. In
$\varphi(N_i+1)$ the omitted Euler factors differ from one by
$O(X^{-\epsilon_{j+1}})$ in total. The error also includes
replacing $N_i+1$ by $N_i$. As $W(N_1)=W(N_2)$ and $g=N_1-N_2$,
$$
 D_jN_1+(2r_2+s'_2)g=O(X^{1-\epsilon_{j+1}}).
$$
Already at stage zero this implies $g\gg XR_*^{-5}$
by $N_1\asymp X$ and the bound on $D_0$. Substituting the
resulting expression for $g$ into
$2A=(r_1-r_2)N_1+r_2g-\varphi(c_1)+\varphi(c_2)$ gives
$$
  2A=-\frac{r_2s_1-r_1s_2}{2r_2+s_2}N_1+O(X^{1-\epsilon_1}).
$$
Hence $|A|\gg XR_*^{-5}$ as well, by (3). This proves the
claimed lower bounds since $s\sim\nu S_0$. Eliminating $N_1$
instead, at either stage, gives
$$
           2A/g=K_j+O(X^{-\epsilon_{j+1}+O(\epsilon_0)}).
                                                                    \tag{4}
$$
Thus two pairs with the same gap and $|A-\widetilde A|\le X^{1-\eta}$
have exactly equal $K_j$ at both stages. Distinct rationals of
height $\le X^{O(\epsilon_j)}$ are separated by at least
$X^{-O(\epsilon_j)}$, larger than both errors and
$2X^{1-\eta}/g$.

## 4. Reducing a rational identity to a quadratic

Put $K=K_0$ and
$$
 a=\frac{(r_1-K)s_2}{D_0},\qquad
 b_0=-\frac{(r_2-K)s_1}{D_0},\qquad
 R_i=\frac1{r_i-K},\qquad U=x/b_0,\quad V=y/a.
$$
These are defined with $a b_0\ne0$, since
$r_i-K=(r_1-r_2)(2r_i+s_i)/D_0$. Direct subtraction gives
$$
 K_1-K=\frac{a x+b_0 y}{xy+(s_2/D_0)x-(s_1/D_0)y}
       =\frac{U+V}{UV+R_1U+R_2V}.                              \tag{5}
$$
In particular the denominator in (5) is nonzero. Clear a common
positive denominator $h_0\le X^{O(\epsilon_0)}$ in
$U+V$ and $UV+R_1U+R_2V$ to get integer polynomials
$$
 N_*=A_0x+B_0y,\qquad Q_*=C_0xy+E_0x+F_0y.
$$
All coefficients are bounded in magnitude by $X^{O(\epsilon_0)}$,
and $A_0 B_0 C_0\ne0$.

We may delete the pairs for which $\gcd(N_*,Q_*)>X^\sigma$. To see this,
fix the four multipliers and $y$. The gcd divides
$$
 A_0Q_*-(C_0y+E_0)N_*
       =y(A_0F_0-B_0E_0-B_0 C_0 y).
$$
The right side is nonzero because $y\ge Z$ exceeds the bound
for the possible nonzero root. It has size $X^{O(1)}$ and hence
$X^{o(1)}$ divisors. A divisor above $X^\sigma$ of $N_*$
prescribes at most one class of $x$ modulo that divisor divided
by its gcd with $A_0$, of step at least $X^{\sigma-O(\epsilon_0)}$.
On summing over dyadic ranges of $x$ the reciprocal cost is
$$
      X^{o(1)}(X^{-\sigma+O(\epsilon_0)}+Z^{-1}).
$$
This suffices in (2), including the possibility $N_*=0$.

Compare only surviving pairs. Use tildes throughout for the
second pair. If both $K_j$ agree, equality in (5) implies
$$
 \widetilde U+\widetilde V=\lambda(U+V),\qquad
 \widetilde U\widetilde V+
   \widetilde R_1\widetilde U+\widetilde R_2\widetilde V
    =\lambda(UV+R_1 U+R_2 V).                                  \tag{6}
$$
The scalar $\lambda\ne0$ is a rational of height at most
$X^{\sigma+O(\epsilon_0)}$. Indeed the two integer vectors
$(N_*,Q_*)$ are proportional to the same primitive vector and
each has content at most $X^\sigma$. Undoing the two factors
$h_0$ gives the claim, allowing either sign.

Eliminate $\widetilde V$ in (6). The discriminant of the monic
quadratic for $\widetilde U$ must be a rational square. It is
$$
 \begin{aligned}
 \Delta={}&[\lambda(U+V)+\widetilde R_1-\widetilde R_2]^2\\
 &-4\lambda[UV+(R_1-\widetilde R_2)U+(R_2-\widetilde R_2)V]\\
 ={}& (\lambda U+(\lambda-2)V+S-2R_1)^2+\Gamma(V),
 \qquad S=\widetilde R_1+\widetilde R_2,
 \end{aligned}
$$
where
$$
 \Gamma(V)=4(\lambda-1)V^2+
 2[\lambda(S-2R_2)-(\lambda-2)(S-2R_1)]V
 +(\widetilde R_1-\widetilde R_2)^2-(S-2R_1)^2.                 \tag{7}
$$

## 5. The exceptional set and the identity case

For each possible choice of the four original multipliers, we
now delete every pair that could have a comparison (6) with
$\Gamma$ a nonzero polynomial. The possible four multipliers of
the comparison and the possible $\lambda$ together have cardinality
at most $X^{2\sigma+O(\epsilon_0)}$. There is **no** sum over
$\widetilde x,\widetilde y$ in this deletion.

For each of those choices at most two $y$ have $\Gamma(V)=0$,
at a cost $O(1/Z)$ in reciprocal weight in $x,y$. For any
other fixed $y$, put $D=\lambda U+(\lambda-2)V+S-2R_1$.
After clearing denominators we have an equation
$$
                        w^2-(hD)^2=h^2\Gamma(V)\ne0
$$
with $hD$ integral, $h^2\Gamma(V)$ a fixed integer and $w$
integral whenever $\Delta$ is a rational square. Indeed take
$h$ the product of the denominators of the coefficients of
$D$ and $\Gamma$ as polynomials in $x,y$. Thus $h=X^{O(1)}$
by the rational height bounds, and $h^2\Delta$ is an
integer and a rational square. The nonzero right side has size
$X^{O(1)}$, so factoring it as $(w-hD)(w+hD)$ gives only
$X^{o(1)}$ possibilities for $hD$. Each determines $x$ since
$\lambda/b_0\ne0$. This argument also includes discriminant
zero. The reciprocal cost is therefore $X^{o(1)}/Z$ for $x,y$
together, uniformly in the earlier choices. After the union bound
the cost in the sum in (2) is at most
$X^{-\epsilon_1+2\sigma+O(\epsilon_0)+o(1)}$. This is a fixed
power saving.

It remains to take $\Gamma$ identically zero. The quadratic
coefficient gives $\lambda=1$, and the linear one then gives
$S=R_1+R_2$. The constant term gives
$$
      (\widetilde R_1-\widetilde R_2)^2=(R_1-R_2)^2.
$$
The unordered pairs of $R_i$ therefore agree. Since $K$ agrees,
the unordered pairs of $r_i$ agree. Their reduced denominators
are exactly $c_i$. A reversal of the order is impossible. Indeed
a reversal in the formula for $2A$ preceding (4) would give
$$
 2(A-\widetilde A)
  =(r_1-r_2)(N_1+\widetilde N_1-g)
     -2\varphi(c_1)+2\varphi(c_2).
$$
Its absolute value is $\gg X^{1-\epsilon_0/2}$ by (3) and
$N_1+\widetilde N_1-g=N_2+\widetilde N_1\asymp X$, contradicting
$|A-\widetilde A|\le X^{1-\eta}$. This proves the stronger
intermediate assertion. In particular each fixed $g,A$ determines
the ordered multipliers $c_1,c_2$ and then $N_1$ and $N_2$ uniquely.

## 6. Separation and extra bits

Perform all deletions before taking the maximal matching.
The preceding relative bounds allow the original supply,
matching and visibility arguments without change. For a fixed
gap, group by ordered pair of multipliers. Two different pairs
in the same group have $N_1-\widetilde N_1=N_2-\widetilde N_2$
a nonzero multiple of $c_1c_2$, by coprimality. Thus
$$
  2|A-\widetilde A|
       =|r_1-r_2|\,|N_1-\widetilde N_1|
       > X^{-\epsilon_0/2} c_1c_2\ge X^{3\epsilon_0/2}.
$$
Different groups have separation greater than $X^{1-\eta}$.
Taking, for example, $\theta=\epsilon_0$ with
$\epsilon_0<1-\eta$ proves (1).

Finally use the [count at fixed gap](chen-repeated.md#4-counting-at-a-fixed-gap)
and select a subfamily in one color per gap, without removing
the other colors from the full matching. Explicitly the colors
record $P\bmod2^b$ and $\lfloor 2^b(T\bmod2^b)\rfloor$, where
the real remainder lies in $[0,2^b)$. Gaps with fewer than
$2^{3b}e^{cL/S_0}$ pairs now cost
$O(Xe^{-4cL/S_0}2^{3b}e^{cL/S_0})=o(M)$ in total. Each
remaining gap has multiplicity at most $X^{1-\delta}$ by the
line count there. Hence at least $X^{\delta/2}$ gaps retain
$e^{cL/S_0}$ pairs in a single color. Subtraction gives the
two asserted precisions.

## 7. An optional bound at fixed gap and fixed residue

One further deletion gives an explicit bound near each real
increment. Put $D_*=\lceil B^2\rceil$. For every integer $k\ge0$,
fixed gap, residue class of $A$ modulo $2^k$, and interval
of increments of length $U\le X^{1-\eta}$ the number of pairs
in the matching is at most
$$
                   1+2U X^{-3\epsilon_0/2}
                              2^{-\max(0,k-D_*)}.              \tag{8}
$$

To prove this let
$$
                   h_*=(\varphi(c_1)c_2-\varphi(c_2)c_1)/2.
$$
We can require $v_2(h_*)\le D_*$. As in the proof of (3),
write $c_1=c_0 p$ at one slot. At fixed $c_0,c_2$,
$$
      2h_*=(\varphi(c_0)c_2-\varphi(c_2)c_0)p
                     -\varphi(c_0)c_2.
$$
The slope has valuation $s-1$, since the slot primes have
$v_2(p-1)=1$, and $c_0,c_2$ are odd with $s-1,s$ slots.
Thus the exceptional $p$ lie in a single class modulo
$2^{D_*+3-s}$. Even summing over integers in dyadic intervals
of $[R_*,R_*^2]$ gives reciprocal cost
$O(L2^{s-D_*}+1/R_*)$. Summing the other integers costs
$O(L^4)$, which still gives a negligible deletion in (2).
This restriction, too, is imposed before the maximal matching.

Every pair counted in (8) has the same ordered $c_1,c_2$ by
Section 5. The spacing computation in Section 6 puts their
increments in one class modulo $|h_*|$, where
$|h_*|>X^{3\epsilon_0/2}/2$. Intersecting this class with the
specified class modulo $2^k$ gives (8) by the least common
multiple. Covering the full increment range by intervals also
gives the global bound at fixed gap and residue
$$
       O\big(X^\eta+X^{1-3\epsilon_0/2}2^{-\max(0,k-D_*)}\big).
$$
This estimate does not imply a split at the shorter precision $b$.
