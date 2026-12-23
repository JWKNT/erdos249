# Which prime multipliers admit a translated three-column unit?

**Precision update.** The [near-frequency count](precision.md) extends the weighted midpoint in Section 2
to $0<c<0.6711763498\ldots$ with the same counts.

Write $d(A)=\varphi(A)/A$ and $\operatorname{rad}(A)=\prod_{p\mid A}p$.
Consider three columns of the form $Av,Bw,Cp$, where $A,B,C$
are fixed positive integers and $v,w,p$ are large primes.
We require the current pairing with coefficients $\pm1$ to
be an exact unit **preserved by common translation**. This
means the value given by the prime formulas is the same
when the three column indices all increase by the same amount.
The condition is necessary if two distinct translations of the
same pattern with the same signs and multipliers both give one.

**Classification.** Up to an overall sign and reordering, take
the signs $+,+,-$. Then $C=1$, and one of the following holds.

1. Both $A,B$ are positive powers of two.
2. Up to interchanging $A,B$, their radicals are $2p_0,p_0R$.
   Here $R$ is an odd squarefree integer with
   $$
   g=2\varphi(R)-R>0,\quad g\mid R,\qquad
   p_0=1+2R/g\text{ prime},\qquad p_0\nmid R.                 \tag{1}
   $$

Every such choice actually works for $F_0=1$ and gives the
midpoint at [the three-column precision](three.md) for many
depths, as proved below. In contrast, the formal translate
condition for two columns of opposite signs forces equal
densities, so an odd unit requires both multipliers to be 1
or both to be powers of two.

## 1. Necessity

The three signs cannot be equal because the totients grow.
As $\varphi(Av)=d(A)Av-\varphi(A)$, cancellation of the
translation coefficient requires
$$
                     d(A)+d(B)=d(C).                          \tag{2}
$$
Some multiplier is 1 or 2. Otherwise every totient is divisible
by four since the primes are odd. The density 1 can only occur
on the right. The density $1/2$ occurs precisely for positive
powers of two, and all other densities have nonnegative
2-adic valuation. Indeed an odd prime factor contributes an
even numerator and only the prime 2 contributes an even
denominator. Thus if $1/2$ occurs, it must occur twice,
giving case 1 with $C=1$.

In the remaining case $C=1$. Exactly one summand in (2) has
2-adic valuation zero. Its multiplier has radical $2p_0$ with
a prime $p_0\equiv3\bmod4$. Its density is $(p_0-1)/(2p_0)$.
The other density is $(p_0+1)/(2p_0)>1/2$. Its multiplier
must be odd and divisible by $p_0$ since the reduced denominator
contains $p_0$. Removing that prime from the radical leaves
an odd squarefree $R$ with
$$
                 \frac{\varphi(R)}R=\frac{p_0+1}{2(p_0-1)}.
$$
This gives (1) because $g$ is odd. Conversely (1) gives (2)
directly. The prime $p_0$ in (1) is automatically $3\bmod4$.

[All solutions](radicals.tsv) of (1) with $R<2^{25}$ number
eight. The first three radical pairs are $(6,3),(14,21),(62,465)$.
Restricting to $g=1$ would miss four of the eight. To reproduce
the list using [the sieve](radicals.cpp), run

```sh
c++ -O3 -Wall -Wextra -std=c++17 radicals.cpp -o radicals
./radicals 25 > radicals.tsv
```

The limit here is on $R$, so a radical in the output can be much
larger. The sieve tests primes up to $2R+1$ and uses 64-bit
products for $p_0R$.

## 2. Sufficiency and the weighted midpoint

Fix a listed pair of multipliers, allowing arbitrary exponents
on the primes of the specified radicals. Take
$$
             p=\varphi(A)(v-1)+\varphi(B)(w-1)-1.
$$
Whenever $v,w,p$ are large primes, the columns $Av,Bw,p$ with
signs $+,+,-$ satisfy $F_0=1$. This is a common-translation
identity by (2). It includes, for example, the pattern
$6v,3w,2v+2w-5$. We give the details ensuring the same lower
bound for endpoint triples and depths as in [the three-column
theorem](three.md), with constants allowed to depend on $A,B$.

Take independent integer variables $v,w$ in the box
$$
              .84X\le Av\le .85X,\qquad .94X\le Bw\le .95X.
$$
Write $a=Bw-Av$ and $b=\varphi(A)+\varphi(B)+1$. Then
$$
                   p=Av+d(B)a-b.
$$
Thus the endpoint offsets from the first column, in increasing
order, are $0,d(B)a-b,a$, with both gaps $\gg_{A,B}X$.
The interval checks for $K$ are the same as in the linked proof.

Let $N(a)$ count prime translations for a fixed $a$. We have
$$
              \sum_a N(a)\gg X^2/(\ln X)^3,\qquad
              \sum_a N(a)^2\ll X^3/(\ln X)^6.
$$
Indeed the three forms $v,w,p$ have pairwise nonproportional
gradients, and at every prime modulus $v=w=1$ gives values
$1,1,-1$. For the second moment write $h=\gcd(A,B)$. All pairs
with equal $a$ are given by
$$
             v'=v+(B/h)z,\qquad w'=w+(A/h)z
$$
for an integer $z=O(X)$. In the six-form system the copy of
each form has a nonzero added coefficient on $z$. As in
[Section 1](three.md#1-the-prime-identity-and-the-number-of-shapes),
put the other copy of the target role by itself and group the
remaining forms by role. Restricting to $z=0$ in each of those
two groups verifies complexity at most two. The box conditions
on both translates give a convex region. The same Green–Tao
estimate applies, with only finitely many extra primes dividing
the fixed minors. Thus $\gg X$ different $a$ give
$\gg X/(\ln X)^3$ depths per endpoint triple.

Finally, split $a$ into its residue classes modulo $B$ and write
$a=Bu+r$. Retain classes for which $d(B)r$ is integral, which
include all the actual shapes. As functions of $u$ the two
nonzero offsets have slopes $\varphi(B),B$. The assigned
auxiliary primes in [the averaging argument](large-sieve.md)
eventually exceed both fixed slopes. They are therefore units
modulo each assigned prime, as required for the frequency
multiplicity bound and the count of compatible shapes at fixed
center. The shape interval for $u$ in each class has length
comparable to $X$. Consequently all but $o(X)$ shapes in
these classes have the first label at the midpoint and both
others zero at the required number of translations, by
[Section 2](three.md#2-imposing-the-three-labels). Intersecting
with the good prime shapes proves sufficiency.
