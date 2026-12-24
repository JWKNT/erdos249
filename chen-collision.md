# Collisions between prime and almost-prime blocks

Let $L=\ln X$, $Y=L^{A+o(1)}$ with $A>0$ fixed, and
$0<\delta<1/4$ fixed. Take $0\le k=O(\ln L)$ integral.
Let $\mathcal C$ consist of $N=Y^{\alpha+o(1)}$ odd integers
of size $Y^{1+o(1)}$ with $1/2<\alpha\le1$, satisfying
$$
  \#\{c\in\mathcal C:c\equiv b\pmod m\}
     \le Y^{o(1)}N m^{-\alpha}
        \qquad (1\le m\le Y,\ (b,m)=1).                       \tag{1}
$$
Take ordered pairs of representations
$$
       n=cp,\qquad n+1=d\ell q,\qquad n\asymp X,
$$
and similarly with primes on the symbols for the second representation.
Here $c\in\mathcal C$, $d\in 2\mathcal C$, $(c,d)=1$,
$p,q$ are primes, and either $\ell=1$ or $\ell$ is a prime in
$[X^\delta,X^{1/2-\delta}]$. Call the latter case active.
One may restrict the multiplier pairs arbitrarily.

Put $b=\varphi(\ell)$ and $T=2p+b(q-1)$. The total number of pairs with
$$
       n\ne n',\qquad T=T',\qquad p\equiv p'\pmod {2^k}
$$
is at most
$$
   \frac{X N^4 L^{o(1)}}{Y^3 L^4 2^k}
       \left(1+\frac{L}{N^2}\right).                           \tag{2}
$$
If $\varphi(c)=\varphi(d)=F$ is common to the entire sample, then
$2W(n)/F=T-2$ for $W(n)=\varphi(n)+\varphi(n+1)/2$,
and $\varphi(n)-\varphi(n')=F(p-p')$. This holds since
$p,q$ exceed all multipliers and $q>\ell$. Without the congruence
and under the same assumptions on $\mathcal C$, the bound
$X N^4 L^{o(1)}(1+L/N^2)/(Y^3 L^4)$ follows by taking $k=0$.

## 1. The product family

Use the [coprime product construction](power-returns.md#2-coprime-products-in-a-single-totient-class)
at scale $Y$ with prime size $y=(\ln Y)^{7/2}$.
The exponent $2/7$ is strictly larger than
$15/(32\sqrt{\mathrm e})$, so the unconditional prime input
there suffices with a smoothness exponent between these two.
Use its initial restriction on the two-parts of the predecessors,
so that each contributes $o(\ln y)$ to the two-adic valuation.
Take products of $s=\lfloor\ln Y/\ln(5y)\rfloor$ distinct pool
primes, thin to one totient, and apply the deletion argument
there for pairs. The resulting products have
$s-o(s)$ prime factors, sizes $Y^{1+o(1)}$ and common totient
$F=Y^{1+o(1)}$ with $v_2(F)=o(\ln Y)$, $N=Y^{5/7+o(1)}$ and $\gg N^2$
coprime pairs. Doubling an odd product preserves its totient.

This family satisfies (1) with $\alpha=5/7$. Given $m\le Y$,
split off $j=\lfloor\ln m/\ln(5y)\rfloor$ prime factors from
each product in the specified class. If fewer than $j$ factors
are present, the whole product is below $m$, giving at most one
possibility. Otherwise the remaining product has at most $s-j$
factors. There are at most
$$
        \sum_{i\le s-j}\binom{\lfloor5y\rfloor}{i}
                 \le Y^{o(1)}(Y/m)^{5/7}
$$
choices for it, uniformly in $m$. Indeed with $v=s-j>0$ the log
of the sum is at most
$v\ln(5\mathrm e y/s)+v\ln(s/v)+O(\ln(s+1))$,
where $v\ln(s/v)=O(s)=o(\ln Y)$ and
$\ln(5\mathrm e y/s)=(5/7+o(1))\ln(5y)$.
For every choice the split-off part is determined by its residue
modulo $m$, since the remaining product is a unit there and the
split-off part is positive and at most $m$. This proves (1).
For $Y=L^5$ we have $L/N^2=L^{-43/7+o(1)}$.

## 2. The one-dimensional sieve

We give an elementary upper bound sufficient throughout.
For $1\le r\le 4$ integral affine forms of nonzero slope with
distinct roots let $D$ be the nonzero product of their slopes
and pairwise determinants. Suppose $|D|\le X^{O(1)}$.
On an interval of length $V$, $1\le V\le X^{O(1)}$, the number
of parameters giving primes all above $V^\sigma$ is
$$
                    \ll L^{o(1)}V/(\ln(2V))^r                 \tag{3}
$$
for a sufficiently small absolute $\sigma>0$.

Indeed sieve at primes $2r<p\le Z=V^\sigma$ outside $D$, excluding
$r$ distinct classes per prime. Group the primes in
$(Z^{2^{-i-1}},Z^{2^{-i}}]$ for integers $i\ge0$. In each group
use the even Bonferroni truncation of degree $2(C+i)$ for a
large fixed integer $C$. These nonnegative upper bounds can be
multiplied. The sum of $r/p$ per group is bounded by an absolute
constant $B$ by Mertens, so its independent survival probability
is bounded below by an absolute constant. The independent mean
of the truncation exceeds this probability by at most
$B^{2(C+i)+1}/(2(C+i)+1)!$. Thus the product of the means is
bounded by a constant times the product of the survival probabilities.
The expanded moduli are at most $Z^{4C+4}$, with at most
$r^{\omega(m)}$ classes of coefficient of magnitude one per
modulus $m$. CRT rounding therefore costs $O(V^{1/2})$ if
$\sigma$ is small enough. By Mertens the main bound is (3),
since $\prod_{p\mid D}(1-1/p)^{-1}=L^{o(1)}$ uniformly by
splitting at $L$. Bounded $V$ is immediate.

In particular, for primes $\ell$ in the active range and a
prescribed class modulo $m\le L^{O(1)}$,
$$
                    \sum_{\ell}\frac1\ell\le L^{o(1)}/m .       \tag{4}
$$
Apply (3) with one form on the class in each dyadic interval of
length $V\gg X^\delta$, using parameter length $O(V/m)$.
There are $O(L)$ such intervals and each costs $L^{-1+o(1)}/m$.

## 3. Four distinct forms and the step of the progression

Write
$$
       a=c+2d,\qquad H=2d\ell+cb,\qquad
       g=(H,H'),\qquad E=d\ell c'b'-d'\ell'cb .
$$
For fixed $c,d,\ell$ all integral solutions of
$cp+1=d\ell q$ have steps $(d\ell,c)$ in $(p,q)$,
since $(c,d\ell)=1$. The step of $T$ is $H$.
Explicitly
$$
       Hp=d\ell T+b(d\ell-1),\qquad Hq=cT+cb+2 .                 \tag{5}
$$
On the intersection of the two progressions the step of $T$ is
$HH'/g$, and that of $p-p'$ is
$$
                  \Delta=(d\ell H'-d'\ell'H)/g=E/g .
$$
If the congruence on $p-p'$ is consistent, it multiplies the step
of $T$ by $2^k/J$, where $J=(2^k,\Delta)$.

All four forms have distinct roots whenever a nondiagonal
solution exists. The roots in $T$ are
$-b+b/(d\ell)$ and $-b-2/c$, and their primed versions.
The positive corrections and negative corrections have magnitudes
$o(1)$, so there is no cross equality. Equal roots of the
same type require $b=b'$, hence $\ell=\ell'$. For two $p$ roots
one also has $d=d'$, so (5) gives $Hp=H'p'$. Since $p,p'$
are primes larger than $H,H'$, this forces $p=p'$ and $H=H'$,
hence $c=c'$. For two $q$ roots one has $c=c'$ and $Hq=H'q'$.
Again $q,q'\ge X^{1/2+\delta-o(1)}$ exceed
$H,H'\le X^{1/2-\delta+o(1)}$, so we get $d=d'$ and only
the diagonal.

Since $T\le XY^{-1+o(1)}$, (3) on the resulting progression
bounds the number per fixed $c,d,c',d',\ell,\ell'$ by
$$
          \ll \frac{X L^{-4+o(1)}}{Y^3 2^k}
                       \frac{g J}{\ell\ell'} .                \tag{6}
$$
Indeed $H=Y^{1+o(1)}\ell$, $H'=Y^{1+o(1)}\ell'$. The parameter
interval from $0<T\le XY^{-1+o(1)}$ has length at least
$X^{2\delta-o(1)}$ even after the congruence. We count only
primes above the threshold in (3), as required by their sizes
at the solutions of interest. Taking a first $T$ in the progression
within one step of zero makes all coefficients polynomially bounded.

## 4. A fixed determinant

In the active case $H=a\ell-c$ and (5) implies
$$
                H\mid acT+2(a-cd).
$$
Indeed $a(cT+cb+2)=acT+2(a-cd)+cH$.
In the inactive case $H=a$ and $H\mid cT+c+2$.
Call the two respective linear expressions $RT+S$. Thus
$$
                   g\mid R'S-RS'.                              \tag{7}
$$
For active slots $S/R=2/c-2d/a$ is negative for large $X$
and for inactive slots $S/R=1+2/c$ is positive.
In two inactive slots equal ratios imply $c=c'$ and coincident
$q$ roots, already excluded.

In two active slots equality of the ratios implies
$(c,d)=(c',d')$. Indeed
$$
                  1+S/R=\frac{2a+c^2}{ca}
$$
is in lowest terms since $a,c$ are odd and coprime. Thus $ca=c'a'$
and $2a+c^2=2a'+c'^2$. For $P=ca=Y^{2+o(1)}$ the function
$2P/x+x^2$ is strictly increasing throughout the range between
$c,c'=Y^{1+o(1)}$. This proves the assertion.
In all other contributing cases $g$ divides a fixed nonzero
integer of magnitude at most $Y^{4+o(1)}$.

## 5. At least one active slot and nonzero determinant

Fix the multipliers. Let $g_o$ be the odd part of $g$ and
$J_0=\lceil 5\log_2 Y\rceil$. By (7),
$$
     gJ\le g_o\sum_{j=0}^{k+J_0}2^j 1_{2^j\mid E}.              \tag{8}
$$
Sum by all odd divisors $m$ of the nonzero determinant in (7)
in place of $g_o$, requiring $m\mid H,H'$. There are $L^{o(1)}$
such divisors. Every active slot then has one prescribed residue
class modulo $m$ if consistent since $(a,c)=1$.

If just the first slot is active, $v_2(E)=1$, since $b$ is even,
$b'=1$ and $v_2(d)=v_2(d')=1$. Thus (4) cancels the weight $m$
in (8), at cost $L^{o(1)}$ in total. The reverse case is identical.
If both slots are active, on odd residues
$$
      E/(\ell\ell')=dc'(1-1/\ell')-d'c(1-1/\ell).
$$
For $j\ge2$ and fixed $\ell'$ the condition $2^j\mid E$
fixes $\ell$ modulo $2^{j-1}$ if consistent, by dividing by two
and using the odd coefficient of $1/\ell$.
Together with the two odd classes the reciprocal sum over both
primes is at most $L^{o(1)}/(m^2 2^j)$ by (4), also for $j=0,1$
with an absolute factor. Summing (8) gives
$$
         \sum_{\ell,\ell'}\frac{gJ}{\ell\ell'}\le L^{o(1)}
$$
for every such fixed multiplier tuple.

## 6. Two inactive slots

Here $g=(a,a')$ is odd and $\Delta=(dc'-d'c)/g$.
Whenever the progressions meet, (5) gives
$$
       c(T+1)\equiv c'(T+1)\equiv -2\pmod g,
       \qquad c'\equiv c\pmod g .
$$
Since $g\mid c+2d$ and $g\mid c'+2d'$ we have $d\equiv d'\pmod g$
as well. Both multipliers are units modulo $g$.

Use now the compatibility at two. With $J=(2^k,\Delta)$,
$p\equiv p'\pmod J$ and $q\equiv q'\pmod J$ by equality
of $T=2p+q-1$. Thus
$$
           cp+1\equiv dq,\qquad c'p+1\equiv d'q,\qquad
           dc'-d'c\equiv0\pmod J .
$$
Multiplying the first two congruences by $c',c$ and subtracting
gives $c'\equiv c\pmod J$. Using $d',d$ gives $d'\equiv d\pmod J$.
Consequently both multipliers agree modulo $gJ$. This modulus
is at most $Y^{1+o(1)}$, since identical multiplier pairs would
give only the diagonal.

Fix $c,d$ and sum over all $g\mid a$, $J\mid2^k$, costing
$L^{o(1)}$ choices. By (1) there are at most
$L^{o(1)}N^2(gJ)^{-2\alpha}$ choices for $c',d'$.
Indeed $c'$ is fixed modulo $gJ$ and $d'/2$ modulo
$gJ/(2,J)$, both in unit classes. For a modulus between $Y$ and
$Y^{1+o(1)}$ the same bound follows by the trivial interval count.
Since $2\alpha>1$ this gives
$$
                     \sum gJ\le L^{o(1)}N^4
$$
over all contributing inactive multiplier tuples.

## 7. Two active slots with the same multipliers

Fix $c,d$ and take $\ell<\ell'$ by symmetry. Equality is
diagonal. Since $(a,c)=1$, $g\mid\ell'-\ell$ and
$$
                      \Delta=cd(\ell'-\ell)/g .
$$
For fixed $\ell$ overcount by all $g\mid H$, and for
$0\le j\le k$ count $2^j\mid\Delta$ by writing
$$
               \ell'=\ell+g 2^{\max(0,j-1)} t,\qquad t\ge1.
$$
For $Q=g2^{\max(0,j-1)}$ sum over $t\asymp V$ dyadically.
The single-form sieve (3) gives
$$
  \sum_{\ell'=\ell+Qt}\frac1{\ell'}
    \ll \frac{L^{o(1)}}{Q}
               \sum_{V\text{ dyadic},\ V\le X}\frac1{\ln(2V)}
    \le \frac{L^{o(1)}}{Q}.
$$
Here $\ell'$ is prime and exceeds $t$.
The weight $g2^j$ is absorbed. Consequently the sum of
$gJ/(\ell\ell')$ in this case for these multipliers is at most
$$
                   L^{o(1)}\sum_\ell\frac{\tau(a\ell-c)}\ell
                   \le L^{1+o(1)}.                            \tag{9}
$$
To see the last inequality, for $V<\ell\le 2V$ count divisors
$m\le\sqrt{2aV}$ and double. Each requires one class modulo
$m$, or is impossible. Since $V/m\ge X^{\delta/2-o(1)}$,
(3) gives $\ll V L^{-1+o(1)}/m$ primes per class. Thus the
reciprocal sum with the divisor weight costs $L^{o(1)}$ per
dyadic interval and there are $O(L)$ intervals.

Summing (9) over at most $N^2$ multiplier pairs and combining
with Sections 5 and 6 in (6) proves (2).
