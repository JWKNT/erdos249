# Recovering the full linear modulus with 39 columns

Use $F_0,W_K$ and signed columns as in the
[39-column argument](README.md). We obtain the following improvement.

**Theorem.** There is a fixed arithmetic progression such that for
all but $o(X)$ of its depths $K\in[X,1.01X]$, for every power of
two $M\le K$ and every residue $z\bmod M$, there are **39 distinct
columns** in $[K+3,2K+2]$ with signs $\pm1$ giving
$$
                  F_0=1,\qquad W_K\equiv z\pmod M.            \tag{1}
$$
In particular the full $m=\lfloor\log_2 K\rfloor$ bits work at
the same depth. The progression in this proof has a very large
fixed modulus. Its density is positive but we give no practical
threshold for the assertion.

The proof uses three different four-pair identities. The first
provides an odd step, and the other two each span more than half
the depth interval's upper endpoint in the weighted coordinate.
We arrange local compatibility of the three steps so that the
Fourier argument for three summands still applies.

## 1. Two sets of positions

Start with depths
$$
 K=27545598477+Nk,\qquad
 N=232415983800=8\cdot27\cdot25\cdot7\cdot11\cdot13\cdot19\cdot31\cdot73 .
$$
We further restrict this progression below. For each copy use
$$
 G(n)=[n+1]-2[n],\qquad Y=G(n_1)-G(n_2)-G(n_3)+G(n_4).
$$
The required four equalities of totients are between positions
$1,3$ and $2,4$ on the left, and $1,2$ and $3,4$ on the right.
They give $F_0(Y)=0$ and let us use the same substitutions as in
[Section 2](README.md#2-replacing-doubled-columns-without-increasing-the-count).
If $K+n_i+1=c_i P_i$ with fixed $c_i$ and primes $P_i>c_i$,
the weighted coordinate is
$$
        W_K(Y)\equiv
        \frac12\sum_i e_i\varphi(c_i)(P_i-1)\pmod M,
        \qquad e=(1,-1,-1,1).                                \tag{2}
$$

**First copy.** Use the [first set of positions and cofactor
conditions](cycle.md#1-the-identity), with $L=167567400$ and
$t=281132670+Lu$. Change the prime multipliers to
$c=(1,1,36,6)$. The linear step in $u$ in (2) is
$$
 H_1=\frac L2\left(\frac1{130}-\frac1{124}
                      -\frac1{315}+\frac1{297}\right)
          =-15065=-5\cdot23\cdot131.
$$

**Second and third copies.** Put $L'=60584160$, $s=9+15v$,
$t'=1122959280+L's$. Use the four left positions
$$
 (n_1,n_2,n_3,n_4)=\left(\frac{t'}{304},\frac{t'+12}{292},
                            \frac{t'}{285},\frac{t'+12}{273}\right).
$$
Each row gives the two arguments as multiples of $g$, and their
common totient divided by $\varphi(g)$ under the listed conditions.

| Arguments | Multipliers | $g$ | Conditions | Ratio |
|---|---|---|---|---:|
| $n_1,n_3$ | $15,16$ | $246263+13286s$ | $(g,30)=1$ | 8 |
| $n_2,n_4$ | $273,292$ | $14087+760s$ | $(g,2\cdot3\cdot7\cdot13\cdot73)=1$ | 144 |
| $n_1+1,n_2+1$ | $73,76$ | $50602+2730s$ | $2\mid g$, $(g,19\cdot73)=1$ | 72 |
| $n_3+1,n_4+1$ | $91,95$ | $43299+2336s$ | $(g,5\cdot7\cdot13\cdot19)=1$ | 72 |

Use base prime multipliers $c'=(1,1,30,6)$. In each copy enlarge
these to $(E_1,E_2,30,6E_4)$ as follows.

## 2. Choosing the steps

Use separate squarefree products $E_i$, $i=1,2,4$, in each
of the last two copies, all six pairwise coprime and supported
on primes above 1000. In each copy write
$$
 E=E_1 E_2 E_4,\qquad J=15L'E,\qquad
 \rho_i=\varphi(E_i)/E_i,\qquad
 \rho_1,\rho_4<.001,\qquad \rho_2>.999 .
$$
We will work with $v=v_0+Ex$, producing the step
$$
 H=\frac J2\left(\frac{\rho_1}{304}-\frac{\rho_2}{292}
              -\frac4{15\cdot285}+\frac{\rho_4}{3\cdot273}\right).
                                                               \tag{3}
$$
The four signed terms are integers. The third is $-425152E$,
with $425152=2^6\cdot7\cdot13\cdot73$. In the other three terms
the coefficients of $(E/E_i)\varphi(E_i)$ are respectively
$1494675,-1556100,554800$.

For the second copy take all primes $1\bmod 3|H_1|$ and also
$2\bmod 7\cdot13\cdot73$. For $E_2$ take just one prime.
For the other products the required small densities follow from
[divergence of the sum of reciprocal primes in a reduced
progression](https://upcommons.upc.edu/server/api/core/bitstreams/4e96d5bc-e348-4274-bbec-1a9b577024f0/content#page=63).
This choice gives a step $H_2$ coprime to $3|H_1|$, by the third
term. It is also coprime to $7,13,73$. Indeed modulo 7 and 13
only the fourth term is nonzero, and modulo 73 only the second
is nonzero.

For the third copy take new primes larger than $|H_2|+1000$
and $1\bmod |H_1 H_2|$, again one prime for $E_2$. The resulting
$H_3$ satisfies $H_3\equiv-425152 E\bmod |H_1 H_2|$ with the
new product $E$. Thus **at every odd prime at least two of the
three steps are units**. The first step is odd. The large steps
both satisfy
$$
       236|H|/J
       \ \ge\ 118\left(\frac{.999}{292}+\frac4{15\cdot285}
                -\frac{.001}{304}-\frac{.001}{819}\right)>.513 .
                                                               \tag{4}
$$

To choose the required progressions, for each $p\mid E_i$
prescribe $K,v\bmod p$ so that $p\mid K+n_i+1$ and none of
the other three arguments in this copy vanishes modulo $p$.
The four slopes $15L'/A_j$ with $A=(304,292,285,273)$ are
distinct units modulo $p$, so at most three values of $v$
give a coincidence, after which $K$ is determined. Apply CRT
using the disjoint prime sets of the two copies. This gives
the promised refinement of $K$, and a class $v=v_0+Ex$ in
each copy. Use $x_2,x_3$ for the two independent parameters,
$x_1=u$ for the first. Hence the sum of (2) over the copies
has the form
$$
                     C(K)+H_1x_1+H_2x_2+H_3x_3,              \tag{5}
$$
with $C(K)$ integral since all the prime candidates are odd.

## 3. Local admissibility

At each prime $\ell$ and fixed depth in the progression, allow
the parameters in each copy passing the cofactor conditions at
$\ell$ with all four candidate primes nonzero modulo $\ell$.
For $\ell=2$ every parameter is allowed. For every odd $\ell$
**more than half** the classes are allowed in each copy.

Here are the checks. Before the extra factors of Section 2,
all base forms are integral. For primes dividing $N$ the table
lists the indices of forms varying with $u$ or $v$ modulo $\ell$.
All constant forms are nonzero modulo $\ell$. At 3 both varying
forms exclude just the same class, zero.

| $\ell$ | First copy | Second or third copy |
|---:|---|---|
| 2 | none | none |
| 3 | 3,4 | 3,4 |
| 5 | none | 3 |
| 7 | 3 | 4 |
| 11 | 4 | 1,2,3,4 |
| 13 | 1 | 4 |
| 19 | 1,2,3,4 | 1,3 |
| 31 | 2 | 1,2,3,4 |
| 73 | 1,2,3,4 | 2 |

The cofactor conditions at $2,3,5$ hold identically. Those in
the first copy exclude at most two further classes at each of
$7,11,13,31$. For the last two copies they exclude at most two
further classes at $7,13,19,73$. This proves the claim for
$\ell\mid N$, since the new progressions and extra divisors
use only units at these primes. The [arithmetic check](full_check.py)
verifies the base data.

At each prime $p\mid E_i$ for the copy in question, three forms
are nonzero by construction. The remaining form has parameter
slope $J/(A_i c'_i E_i)$ coprime to $p$, so excludes one class.
At all other primes outside $N$ the four parameter slopes are
units and at most four classes are forbidden. Those primes are
at least 17.

Consequently for any integer $b$ and any prime $\ell$ there
are allowed classes satisfying
$$
                  H_1x_1+H_2x_2+H_3x_3=b\pmod\ell .          \tag{6}
$$
For odd $\ell$ fix the third parameter after selecting two unit
coefficients. The two corresponding allowed sets, after scaling,
each contain more than half the field, so their sum covers it.
At 2 use $H_1$. For large $\ell$ the fraction of solutions of
(6) satisfying all restrictions is at least $1-12/\ell$ since
each individual parameter is uniform on the solution plane.

## 4. The mixed sum

Use the first copy with a smooth cutoff in $Lx_1/X$, equal
to one on $[140,190]$ and supported in $(139,191)$. For each
other copy use a smooth cutoff in $Jx_i/X$, equal to one on
$[309,545]$ and supported in $(308,545.5)$. The additive constants
in $t,t'$ are fixed. All physical positions are legal throughout
the supports for large $X$, since $308/304>1.01$ and $545.5/273<2$.
For the two large copies write $J_2,J_3$ for their respective $J$.

Write $b_*$ for the value of $\sum H_i x_i$ at the real centers
of the intervals where the weights are one. For every integer
$$
                         |b-b_*|\le .506X                    \tag{7}
$$
the real plane $\sum H_i x_i=b$ meets the interiors of these
intervals with a margin proportional to $X$ in every coordinate.
Indeed fix $x_1$ at its center and give each large copy half
the required change. By (4) each has room for more than $.256X$
on either side. Constants here may depend on the fixed steps.

We claim that for all but $o(X)$ depths of the refined progression,
**every** $b$ in (7) has $\gg X^2/(\ln X)^{12}$ solutions in the
supports with all three parameters good in their respective copies.
Here is the adaptation of
[the parameter sum proof](README.md#1-the-parameter-sum).

1. Define $f_{i,k},g_{i,k}$ as in (3) there with the coefficients,
   cofactor conditions and weights of copy $i$. Use $k$ now for
   the integer parameter of the refined depth progression. For
   each copy the fourth moment estimate (5) there holds. In the
   four-variable moment calculation the ratios of parameter
   slope to depth slope within the copy are proportional to
   $1/A_j$ for its four distinct denominators. Thus all sixteen
   gradients remain pairwise nonproportional. The $5/2$ estimate
   (6) there also holds. The four forms in a single parameter
   have coefficients of size at most $4X$ for large $X$, since
   the depth is at most $1.01X$, all divisors are positive and
   all other constants are fixed. Their discriminant as a
   polynomial of the depth parameter is nonzero, and Section 3
   verifies local nonvanishing. All constants are allowed to
   depend on the fixed progressions.
2. For the periodic comparison count on the integer plane
   $\sum H_i x_i=b$, the normalized main term is $\gg X^2$,
   uniformly in $b,k$ and the fixed prime cutoff $Z$ once $X$
   is sufficiently large in terms of $Z$. Indeed the coefficient
   row is primitive, so complete it to a unimodular integer
   matrix and use its last two output coordinates as free
   integer variables. Their box inside the three cutoffs can
   be chosen of side $\gg X$ by the real margin above, since the
   inverse matrix is fixed. Modulo each prime the free variables
   parametrize (6) bijectively. Use CRT as in (4) there with
   Section 3 of this proof. The finitely many small factors are
   positive uniformly, and at large primes the product of lower
   factors $(1-12/\ell)(1-1/\ell)^{-12}$ is bounded below.
3. In the Fourier integral use
   $\prod_{i=1}^3\widehat f_{i,k}(H_i\xi)$ and the corresponding
   product for $g$. Each nonzero integer dilation preserves
   circle measure. Telescope the difference into three products,
   each with one difference factor. The identical interpolation
   and Hölder estimates as in the linked proof give a mean error,
   uniform in $b$ by absolute integration, of
   $O(X^2(1/Z+o_Z(1))^{1/9})$. The implied constant is independent
   of $Z$. This proves the claim by letting $Z$ tend to infinity.

## 5. Distinct columns and the target

Work at the largest power of two $M\le K$. Take the three initial
columns of [Section 3](README.md#3-the-three-initial-columns) there.
Choose $b$ in (7) to correct their weighted sum to $z$ after
adding $C(K)+b$. This is possible since the length in (7) is
$1.012X> K$.

Apply [the pair replacement proof](README.md#2-replacing-doubled-columns-without-increasing-the-count)
with separate pools for the three copies. The four labels of
a copy now determine its parameter up to $O(1)$ choices, since
its step $H_i\ne0$ is fixed, $M\asymp X$, and its parameter
is $O(X)$. On the plane any two parameters determine the third.
Coincidences of physical positions between two copies still cost
$O(X)$ triples since each position is injective in its parameter.
Thus all exceptional counts and the matching table apply unchanged.
We obtain 36 distinct signed columns in addition to the initial
three, proving (1). Reducing modulo smaller powers gives the
simultaneous statement.

This reaches a linear modulus. To contradict the
[rational lower bound](../../halfway.md#1-why-the-midpoint-is-special)
by the same support estimate, one would need an unbounded
ratio of modulus to depth.
