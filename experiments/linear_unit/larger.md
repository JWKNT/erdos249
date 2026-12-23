# Four more bits with 39 columns

Write $a_n=\varphi(n)/2$, $F_0(y)=\sum y_na_n$ and
$W_K(y)=\sum_n y_n\sum_{j=1}^K2^{K-j}a_{n+j}$.

**Theorem.** On a fixed progression, for all but $o(X)$ of its
depths $K\in[X,1.01X]$, every residue modulo every power of two
$$
                              M\le 67K/4
$$
is attained by $W_K(y)$ with $F_0(y)=1$ on 39 distinct positions
in $[K+3,2K+2]$, with signs $\pm1$. In particular one may take
$m=\lfloor\log_2 K\rfloor+4$ bits. The progression has a very
large fixed modulus.

We use the [mixed sum argument](full.md#4-the-mixed-sum).
The gain comes from using several fixed sets of prime multipliers
on the **same** progression of depths. Their continuous ranges
cover the target interval. The [growing support supplement](growing.md)
uses the same identities for moduli up to a fixed positive multiple
of $K^2$.

## 1. A cycle with four odd left endpoints

Let
$$
 A=(372,369,308,305),\quad R=\operatorname{lcm}_j A_j=1074579660,
 \quad L=6R=6447477960,\quad t=4252287732+Lu,
$$
$$
 (n_1,n_2,n_3,n_4)=
      \left(\frac t{372},\frac{t+3}{369},\frac t{308},\frac{t+3}{305}\right).
$$
Take $K\equiv1\bmod \operatorname{rad}(L)$, with further fixed
restrictions below. Put $e=(1,-1,-1,1)$ and
$$
                    Y(u)=\sum_j e_j([n_j+1]-2[n_j]).
$$
Each row in the table gives two positions equal to the two
multipliers times $g$. The final column gives the common ratio
of their totients to $\varphi(g)$ under the indicated conditions.

| Arguments | Multipliers | $g$ | Conditions | Ratio |
|---|---|---|---|---:|
| $n_1,n_3$ | $77,93$ | $148453+225090u$ | $(g,3\cdot7\cdot11\cdot31)=1$ | 60 |
| $n_2,n_4$ | $305,369$ | $37783+57288u$ | $(g,3\cdot5\cdot41\cdot61)=1$ | 240 |
| $n_1+1,n_2+1$ | $123,124$ | $92934+140910u$ | $6\mid g$, $(g,31\cdot41)=1$ | 120 |
| $n_3+1,n_4+1$ | $305,308$ | $45266+68634u$ | $2\mid g$, $(g,5\cdot7\cdot11\cdot61)=1$ | 240 |

Thus $F_0(Y)=0$ by pairwise cancellations. The positions are
legal if $607X<t<609X$. The ranges of the four $n_j$ over this
interval are disjoint with proportional gaps, since
$609/607<\min_{j<4} A_j/A_{j+1}$. In each range the step is
greater than 1, so distinct integer parameters have disjoint
physical positions.

At a prime $q\mid L$, impose the cofactor conditions and require
$q\nmid K+n_j+1$ for all four $j$. The following counts refer
to the original parameter $u$. They follow by direct substitution,
as in [the integer check](range_check.py).

| $q$ | 2 | 3 | 5 | 7 | 11 | 31 | 41 | 61 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Allowed classes | 2 | 3 | 2 | 4 | 8 | 28 | 38 | 58 |

At 5 the allowed classes are $0,2$. The four arguments $K+n_j+1$
are $1,1,2,2\bmod 3$ respectively.

## 2. Three copies with independently chosen real densities

For each copy fix pairwise coprime squarefree products $E_j$ of
primes above 1000, with $E_1=1$ and the other three nonempty.
Use different primes throughout all copies and all configurations.
Primes above 1000 avoid all the denominators and their nonzero
differences in this construction.
Put $E=\prod E_j$ within a copy. For each $p\mid E_j$ prescribe
$K,u\bmod p$ such that $p\mid K+n_j+1$ but none of the other
three arguments vanishes. This is possible since the slopes
$L/A_j$ are distinct units modulo $p$. Choose $u$ avoiding the
three possible coincidences and then determine $K$. By CRT
this gives one progression of depths and a class $u=u_0+Ex$
for each copy. Require all four
$$
              P_j=(K+n_j+1)/E_j
$$
to be prime, and retain the cofactor conditions. The candidates
are odd. Let $\rho_j=\varphi(E_j)/E_j$. At good parameters
and for any $M=2^m$ with $m\le K$,
$$
 \begin{aligned}
 W_K(Y)&\equiv V(K,x)=\frac12\sum_j e_j\varphi(E_j)(P_j-1)
                                                 \pmod M,\\
 V(K,x)&=C(K)+3hx,\qquad
 h=\sum_j e_j\frac R{A_j}\frac E{E_j}\varphi(E_j).
 \end{aligned}             \tag{1}
$$
This follows by applying $W_K(n+1)-2W_K(n)\equiv a_{K+n+1}$.
The constant $C(K)$ is integral and (1) defines an integer $V$
even without primality.

We can approximate arbitrary targets in $(0,1)$ for each
$\rho_2,\rho_3,\rho_4$ while arranging the next three properties
in a configuration of three copies, indexed by $i$.

1. The three $h_i$ are odd, pairwise coprime and coprime to $R$.
2. The sum of the three $C_i(K)$ has any one specified residue
   modulo 3 throughout the progression.
3. The three $\rho_4$ are $3,3,4\bmod 5$, respectively, with
   rational residues interpreted by inversion.

Here are explicit rules for the auxiliary primes. Require every
prime used in $E_2$ to be $2\bmod 3$, and every prime used in
$E_3,E_4$ to be $1\bmod 3$. Require all of them to be
$2\bmod 5\cdot7\cdot11\cdot31\cdot41\cdot61$. In later copies
of the same configuration also require these primes to be
$1\bmod |h_i|$ for each earlier step. These classes are compatible
by the coprimality check below. In each fixed reduced class the
reciprocal prime sum diverges by partial summation from the
[prime number theorem in progressions, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html).
Take primes sufficiently large to make each change in the density
arbitrarily small. Stop after crossing the desired ratio and add at
most three primes to prescribe the number of factors modulo 4.

For property 1, $R/A_1$ is odd and each other term has an even
totient. At each odd prime $q\mid R$ exactly one denominator $A_j$
has the maximal power of $q$, and the corresponding
$\varphi(E_j)$ is a unit. In particular $j=2$ at $q=3$.
Thus $h$ is a unit there. At each prime dividing an earlier step
only the first summand survives and it is a unit. This proves
property 1 inductively. For property 2 the first term of $V$
vanishes modulo 3 because $P_1\equiv1$ there. The last two
vanish by their totients. For $r=\omega(E_2)$ one has
$\varphi(E_2)\equiv1$ and $P_2\equiv(-1)^r\bmod3$.
Hence $V\equiv C(K)$ is 0 or 1 according as $r$ is even or odd.
Choosing the parity in each copy gives the three possible sums.
Property 3 follows from $\rho_4\equiv 3^{\omega(E_4)}\bmod5$
by using counts $1,1,2\bmod4$.

## 3. Local conditions on the divided equation

For every integer $b$ consider the plane
$$
                       h_1x_1+h_2x_2+h_3x_3=b.               \tag{2}
$$
The goal on the right side of (1), summed over the three copies,
will be $\sum_i C_i(K)+3b$. For every prime $q$ we can satisfy
(2) modulo $q$ together with all cofactor and prime nonvanishing
conditions. At 2 and 3 all classes are allowed by §1 and all
coefficients are units. At 5, in the original $u$ parameter the
two allowed classes in each copy differ by 2. The differences
in the corresponding $h_i x_i$ classes are therefore
$$
       2h_i/E\equiv 2(R/305)\rho_4\pmod5,
$$
since only the last term in $h_i$ survives. Up to a common nonzero
factor these differences are $3,3,4$. Their subset sums cover
$\mathbb Z/5$, giving every target regardless of the translations.

At every other prime dividing $L$ more than half the classes are
allowed by §1. At a prime of $E$ in its own copy only one class
is prohibited, since the selected form has unit slope after
division and the other three are nonzero by construction. At
all remaining primes outside $L$ for a copy, at most four classes
are prohibited and $q\ge13$. Thus outside $2,3,5$ more than half
the classes are always allowed in each copy. Two unit coefficients
suffice by adding two sets larger than half the field. For all
sufficiently large $q$ the allowed fraction of the plane is at
least $1-12/q$, since each parameter is uniform on it.

## 4. Covering a long real interval

Put $\kappa=K/X$. In each copy use a smooth cutoff in $LEx/X$
supported in $(607,609)$ and equal to one around 608.
The difference between $t$ and $LEx$ is fixed, so legality and
disjointness in §1 hold for large $X$ by compact support. At
$LEx/X=608$ the contribution $V/X$, up to $O(1/X)$, is
$$
         T(\kappa,\rho)=\frac12\sum_j e_j\rho_j
                                    (\kappa+608/A_j).        \tag{3}
$$
The derivative in the scaled parameter $LEx/X$ is
$\frac12\sum_j e_j\rho_j/A_j$.

For each $1\le\kappa\le1.01$ and $0\le r\le67\kappa/8$ we can
choose densities strictly inside $(0,1)$ in the last three
roles, with the same real targets in each copy, so that $3T=r$
and the displayed derivative is nonzero. Indeed set
$(\rho_2,\rho_3,\rho_4)=(1-y,1-y,y)$ and vary $y$ from 0 to 1.
At 0 the sum is negative. At 1 it is
$$
       \frac32(2\kappa+608/372+608/305)>67\kappa/8.
$$
The solution is interior. If the derivative vanishes, perturb
$\rho_2,\rho_3$ preserving (3). The derivative changes because
$A_2\ne A_3$ and $\kappa>0$.

In particular the target is met with a fixed margin in the
cutoffs. This remains true on an open neighborhood of
$(\kappa,r)$ and for all sufficiently accurate simultaneous
approximations to the densities. To see this, keep two parameters
at 608 and solve for the first by its nonzero derivative.
Take a finite subcover of the compact target region, shrinking
the neighborhoods first to preserve a strict margin. For each
chosen neighborhood realize the target densities by §2 in three
configurations, one per residue modulo 3. This uses only finitely
many auxiliary primes, so the CRT prescriptions are simultaneous
on a single fixed progression. Additional restrictions modulo
primes outside $L$ and all chosen auxiliary products are harmless.

For every integer $0\le r'\le67K/8$ choose a neighborhood
covering $(K/X,r'/X)$ and the configuration with
$\sum C_i(K)\equiv r'\bmod3$. Take $b=(r'-\sum C_i(K))/3$.
The fixed $O(1/X)$ errors in (3) are harmless for large $X$.
Equation (2) thus has a real box of side $\gg X$ in two free
coordinates inside the cutoffs, uniformly in all these choices.

## 5. Obtaining distinct columns

The [mixed sum proof](full.md#4-the-mixed-sum)
now applies to (2). To spell out the inputs, all progressions
and densities are fixed. Within each copy the four ratios of
parameter slope to depth slope are proportional to the distinct
numbers $1/A_j$. This gives the nonproportional gradients for the
fourth moment in [the Fourier argument](README.md#1-the-parameter-sum)
and a nonzero discriminant polynomial in the depth parameter
for its restriction estimate. All prime arguments in the cutoffs
are comparable to $X$. Each single-variable prime form has both
coefficients at most $4X$ in magnitude for large $X$. Section 3
gives local nonvanishing and the positive uniform lower bound for
the comparison on the primitive plane (2). The three nonzero
integer dilations in the Fourier integral are $h_i$. Consequently
for all but $o(X)$ depths every required plane has
$\gg X^2/(\ln X)^{12}$ good triples, simultaneously for the
finitely many configurations.

The very same parameter count works in
[the larger-modulus correction argument](corrections.md#2-four-positions-as-a-single-object).
In that proof replace the initial interval by $|r|\le 67K/8$,
using the configurations of §4 and reversing all signs if needed.
Each fixed step $3h_i$ is nonzero, and any two parameters on
(2) determine the third. Thus the bounds on replacement cost
there hold over this wider interval, on our new progression.

The three copies have total current pairing zero and weighted
residue $r'$. Reversing all signs supplies negative values.
For the theorem work at the largest power of two $M\le67K/4$,
so $M\asymp X$. The
[replacement on four pairs](README.md#2-replacing-doubled-columns-without-increasing-the-count)
applies with separate pools per copy and four labels determining
$x_i$ up to $O(1)$ choices by (1), since the step $3h_i$ is fixed
and nonzero. Any two parameters on (2) determine the third.
One obtains 36 distinct signed columns and may exclude three
positions in advance. Add the
[three initial columns](README.md#3-the-three-initial-columns)
with pairing one, correcting the difference to any target via
a centered representative of magnitude $\le67K/8$. Reduction
gives every smaller power of two.

## 6. How much more range can these cycles give?

For a fixed choice of the three initial positions and signs,
three copies of **any** correction of the form $G(n_1)-G(n_2)
-G(n_3)+G(n_4)$, with $G(n)=[n+1]-2[n]$, can only attain all
residues if $M\le18K+19$. This applies when replacements preserve
the weighted residue and $M=2^m$, $m\le K$. Indeed each copy
has a representative in $[-3K-3,3K+3]$, since its residue is
a signed sum of two positive and two negative entries
$a_{K+n_j+1}$ between 0 and $(3K+3)/2$. Reversal of all signs
is harmless. With $r$ copies this gives $M\le6r(K+1)+1$,
or cost $12r\ge 2(M-1)/(K+1)$ if each copy costs 12.
This is a limitation of this family, not a lower bound for
arbitrary signed vectors.
