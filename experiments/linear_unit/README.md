# Thirty-nine signed columns at a linear modulus

**Update.** [Combining three different steps](full.md) recovers all 20 bits
on a different fixed progression of depths.

Put $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
 F_0(y)=\sum_n y_na_n,\qquad
 W_K(y)=\sum_n y_n\sum_{j=1}^K 2^{K-j}a_{n+j}.
$$

**Theorem.** Let $L=167567400$. For all but $o(X)$ of the depths
$$
          K=397+Lk\in[X,1.01X],
          \qquad M=2^{\lfloor\log_2 K\rfloor-20},
$$
**every** residue $z\bmod M$ occurs with
$$
                      F_0(y)=1,\qquad W_K(y)\equiv z\pmod M
$$
on 39 distinct positions in $[K+3,2K+2]$, each with sign $\pm1$.
The same depths work for all residues. We can also use any power
of two $\le 1.01X/2^{20}$. In particular we obtain the midpoint
with $K/2^{21}<M\le K/2^{20}$. The fixed ratio is small.
For the irrationality test it would suffice to obtain a midpoint
with $M/K$ unbounded and bounded support.

The construction uses three initial columns and three copies of a
[four-pair identity](cycle.md#1-the-identity). We prove the three
parameters can have any sum in a long interval. We then remove the
coefficients of size two by treating pairs of equal totients as
single objects. This keeps the total cost $3+3\cdot12=39$.

## 1. The parameter sum

Use $n_i(u),Y(u),P_i(k,u)$ and the four cofactor conditions of
[the identity](cycle.md#1-the-identity). Call $u$ good if these
conditions hold and all four $P_i(k,u)$ are prime. Then
$$
          F_0(Y(u))=0,\qquad W_K(Y(u))\equiv-11752-7005u\pmod M .
                                                               \tag{1}
$$
We will prove the following assertion for all but $o(X)$ of the
indicated $k$. For each integer $b$ in
$$
                    410 X/L\le b\le577 X/L                   \tag{2}
$$
there are $\gg X^2/(\ln X)^{12}$ ordered triples of good parameters
$u,v,w$ with
$$
             u+v+w=b,\qquad 133X<Lu,Lv,Lw<196X.
$$
These bounds ensure legality of all positions for large $X$.
The interval in (2) has length $167 X/L>1.01X/2^{20}$.
Because 7005 is odd, the sum of the three residues in (1)
can therefore give every residue modulo $M$.

### A periodic comparison

Fix a smooth $0\le\psi\le1$ supported in $(133/L,196/L)$ and
equal to one on $[135/L,194/L]$. Let $C(u)$ be the indicator of
the cofactor conditions. By the local checks in
[the difference argument](cycle.md#2-almost-all-differences),
this is periodic with period dividing $7\cdot11\cdot13\cdot31$.
Put $P(k,u)=\prod_iP_i(k,u)$ and, for fixed $Z\ge31$, set
$$
 \begin{aligned}
 f_k(u)&=\psi(u/X) C(u)(\ln X)^4
                          \prod_{i=1}^4{\bf1}_{P_i(k,u)\ {\rm prime}},\\
 g_k(u)&=\psi(u/X) C(u)
              \prod_{\ell\le Z}
              \frac{{\bf1}_{\ell\nmid P(k,u)}}{(1-1/\ell)^4}
                   \qquad(\ell\text{ prime}).
 \end{aligned}                                                \tag{3}
$$
Write $*$ for ordinary convolution over the integers. Uniformly in
$k$ and $b$ from (2), for $X$ sufficiently large in terms of $Z$,
$$
                         (g_k*g_k*g_k)(b)\gg X^2              \tag{4}
$$
with a constant independent of $Z$. Indeed take $u,v$ in a
sufficiently short interval around $b/3$ of length proportional
to $X$ so all three weights $\psi$ equal one. At $\ell=2,3,5$
there are no forbidden classes. At $\ell=7,11,13,31$ at most
three classes are forbidden per parameter, leaving more than
half the classes. Thus every target is a sum of three allowed
classes. At every other prime there are at most four forbidden
classes and $\ell\ge17$. The density of pairs with all three
parameters allowed is at least $1-12/\ell$. For these latter
primes the local weights give the lower factor
$(1-12/\ell)(1-1/\ell)^{-12}=1+O(\ell^{-2})$, with positive
product. Count pairs by the Chinese remainder theorem with the
fixed modulus $\prod_{\ell\le Z}\ell$ to get (4).

### A fourth moment averaged over depths

Write $\widehat f(\xi)=\sum_u f(u)\exp(2\pi i u\xi)$ on
$\mathbb R/\mathbb Z$, and average uniformly over the indicated
$k$. Then
$$
          \mathbb E_k\|\widehat f_k-\widehat g_k\|_4^4
                        \ll X^3(1/Z+o_Z(1)).                 \tag{5}
$$
Expand by orthogonality at the four parameters
$u,v,w,u+v-w$, with $u,v,w$ independent. In the four variables
$k,u,v,w$ the sixteen resulting prime forms have pairwise
nonproportional gradients. After normalizing the $k$ coefficient
to one, the remaining vector is one of the four different
parameter directions multiplied by one of
$1/130,1/124,1/105,1/99$. The same holds for every subsystem.

More explicitly, for each of the sixteen choices of $f$ or $g$
in the expansion, condition on all four variables modulo
$B=\prod_{\ell\le Z}\ell$. In a class failing a cofactor or
small-prime condition the product is zero for large $X$.
In any remaining class apply the
[finite-complexity linear forms theorem](cycle.md#2-almost-all-differences)
to just the forms from $f$. Every prime argument on the support
is comparable to $X$, so $\ln X$ is interchangeable with the log
weight at relative error $o(1)$. The smooth weights are allowed
by approximation with step functions on fixed boxes, using
nonnegativity. Equivalently one can partition a common bounding
box into smaller boxes and intersect with the four linear
support constraints. For fixed $Z$ these systems have fixed
coefficients. The case of no prime forms uses ordinary summation.

At $\ell\le Z$ the prime factors from $f$ supply exactly the same
local weight as those from $g$, by nonvanishing in the class.
Beyond $Z$ the Euler product for each subsystem is $1+O(1/Z)$,
by independence in pairs modulo each prime, taking $Z$ above
the finitely many exceptional minors. Thus all sixteen main terms
agree up to these errors with the all-$g$ term. That term after
averaging is $O(X^3)$ with a uniform constant. Indeed its local
factors averaged over all four variables are $1+O(1/\ell^2)$
outside the fixed exceptional primes by the same pairwise
independence, and the cofactor restrictions only decrease them.
The leading terms cancel by the expansion of $(1-1)^4$.
This proves (5).

### A bound below the third moment

Let $p=5/2$. We have
$$
      \mathbb E_k\big(\|\widehat f_k\|_p^p+\|\widehat g_k\|_p^p\big)
                             \ll X^{p-1},                     \tag{6}
$$
with constant independent of fixed $Z$ for all sufficiently large
$X$ depending on $Z$. We give details because the fourth moment
alone would only directly control four summands.

Let $\Delta(k)$ be the product of the four $u$ coefficients
and all six two-by-two determinants of the $u$ coefficients
and constant terms of $P_i(k,u)$ as forms in $u$. Each determinant
is affine in $k$ with nonzero slope by the four distinct ratios
above. Thus for large $X$ this is a nonzero integer of polynomial
size. For every fixed $C_1$ the quantity
$$
                  V(k)=\prod_{\ell\mid\Delta(k)}(1+C_1/\ell)
$$
has bounded average. Omit the bounded factors at a fixed set of
small primes including all primes at which the polynomial
vanishes identically. Primes $>X$ cost a bounded factor too.
On expanding over squarefree $d\le X$ the density of $k$ is
$O(6^{\omega(d)}/d)$ by counting roots. This part is bounded
by a convergent Euler product. The omitted terms $d>X$ for each
$k$ are $O(X^{-1}(1+C_1)^{\omega(|\Delta(k)|)})=X^{-1+o(1)}$.

For $f$ apply [Green and Tao, *Restriction theory of the Selberg
sieve*, Theorem 1.1](https://arxiv.org/pdf/math/0405581#page=4)
to the four forms in $u$ on $[1,\lceil4X\rceil]$. The coefficients
including the constant terms have absolute value below $4X$.
The discriminant is nonzero and the local nonvanishing condition
holds at every prime by Section 1. The theorem gives a bound
$O(\mathfrak S_k X^{1-1/p}/(\ln X)^4)$ for the unweighted
exponential sum in $L^p$, where $\mathfrak S_k$ is the singular
series. Its factors away from $\Delta(k)$ are $1+O(1/\ell^2)$.
At the exceptional primes they are at most $(1-1/\ell)^{-4}$.
Thus $\mathfrak S_k^p\ll V(k)$ for suitable fixed $C_1$.
Multiplication by $C(u)$ costs a bounded factor through its fixed
Fourier expansion. Multiplication by $\psi(u/X)$ costs at most
the $L^1$ norm of the Fourier transform of $\psi$ by Fourier
inversion and translation invariance. Restoring $(\ln X)^4$
proves the first part of (6).

For $g$ let $c_j$ be the normalized Fourier coefficients of
its periodic factor on $\mathbb Z/B\mathbb Z$. We have
$\sum_j|c_j|^p\ll V(k)$, enlarging $C_1$ as needed. Indeed this
sum factors over primes by the Chinese remainder theorem. Apart
from the fixed cofactor primes the constant coefficient at $\ell$
is $1+O(1/\ell^2)$ off $\Delta(k)$, at most $1+O(1/\ell)$ on it,
and all nonconstant coefficients are $O(1/\ell)$ by counting
at most four excluded classes. Thus the extra product for those
nonconstant terms converges since $\sum_\ell\ell^{1-p}<\infty$.

The Fourier sum for $g$ is the superposition with coefficients
$c_j$ of the Fourier sums of $\psi(u/X)$ translated by $j/B$.
Each translated sum is bounded by
$O_A(X(1+X\|\xi+j/B\|)^{-A})$ for any fixed $A$ by smoothness,
where $\|\cdot\|$ is distance to the nearest integer. On each
interval of radius $1/(2B)$ around a center all other translates
contribute $O_B(X^{-10})$ for fixed $B$. Integration gives
$O(X^{p-1}\sum_j|c_j|^p)+o_B(1)$ for the $p$th power of the norm.
This proves (6).

### Returning to three summands

By interpolation between (5) and (6) on the product of the
$k$ space and the circle,
$$
 \mathbb E_k\|\widehat f_k-\widehat g_k\|_3^3
            \ll X^2(1/Z+o_Z(1))^{1/3}.
$$
Indeed the integrals of the $5/2$ and fourth powers enter with
exponents $2/3,1/3$. Also
$\mathbb E_k\|\widehat g_k\|_3^3\ll X^2$ by the same interpolation
and the all-$g$ bound in (5), hence likewise for $f$.
By Fourier inversion, factoring the difference of cubes and
applying Hölder on this same product space,
$$
 \mathbb E_k\sup_b |(f_k*f_k*f_k-g_k*g_k*g_k)(b)|
               \ll X^2(1/Z+o_Z(1))^{1/9}.
$$
Using (4) and Markov's inequality and then letting $Z$ tend to
infinity shows that for all but $o(X)$ values of $k$, every $b$
in (2) has $(f_k*f_k*f_k)(b)\gg X^2$. Each ordered triple
contributes at most $(\ln X)^{12}$. Thus we have
$\gg X^2/(\ln X)^{12}$ good triples for each $b$.

## 2. Replacing doubled columns without increasing the count

It suffices to work at the largest allowed power of two $\le
1.01X/2^{20}$, hence $M\asymp X$. All smaller powers follow by
reduction. Fix a successful depth and any $b$ in (2). Exclude
any three physical positions in advance.

Group the eight positions in a copy of $Y(u)$ into four signed
pairs. Suppressing the argument $u$, put
$$
 \begin{aligned}
 B_1&=[n_3]-[n_1],& B_2&=[n_2]-[n_4],\\
 B_3&=[n_1+1]-[n_2+1],& B_4&=[n_4+1]-[n_3+1].
 \end{aligned}
$$
By the four rows of the [cofactor table](cycle.md#1-the-identity)
each pair separately has $F_0=0$. We have
$$
               Y(u)=2B_1(u)+2B_2(u)+B_3(u)+B_4(u).
$$
Thus the label of a pair need only record $W_K\bmod M$. The pool
for each type consists of all good parameters in the interval
of Section 1. Each column index at a fixed position in these
formulas is injective in the parameter.

Call a pair light if its label occurs at most $X^{9/10}$ times
in its own pool, and heavy otherwise. Any heavy pair can be
replaced by a fresh pair of the same type and label after excluding
any bounded number of columns. There are $O(X^{1/10})$ heavy
labels per type. At most $O(X^{4/10})$ parameters have all four
pairs heavy, since by (1) their four labels determine $u\bmod M$,
giving $O(1)$ choices in the interval.

For any two types, possibly identical, consider sums of labels
of light pairs of those types. Require the four physical columns
to be distinct. Call a sum poor if fewer than 100 representations
can be found with pairwise disjoint physical supports. A maximal
disjoint family then has fewer than 400 columns meeting every
representation. Fixing one such column and its role determines
one pair parameter, hence the other pair's label. Lightness
leaves at most $X^{9/10}$ choices for that parameter. Thus across
all sums at most $O(M X^{9/10})=O(X^{19/10})$ ordered pairs of
parameters have a poor sum for any two specified light types.

Keep one of the $\gg X^2/(\ln X)^{12}$ triples from Section 1
with the following properties.

* All 24 original positions are distinct and avoid the three
  exclusions. Violations cost $O(X)$ triples, since the positions
  within each copy are distinct and any two parameters determine
  the third. An equality between positions from different copies
  fixes one parameter given the other.
* Every copy has at least one light type. This costs at most
  $O(X^{1+4/10})$ triples.
* No two light pairs from different copies give a poor sum.
  This costs $O(X^{19/10})$ triples since the two parameters
  determine the third.

It remains to cover at least one occurrence of each doubled light
pair by matches with light pairs from different copies. A matched
occurrence is used only once. For each copy let $d_i\in\{0,1,2\}$
be the number of doubled light types. There are at least
$\max(1,2d_i)$ light occurrences available in that copy, including
the single types. Designate one occurrence of each doubled light
type as required. Here is an explicit matching, after ordering
the counts from largest to smallest. A digit pair $ij$ denotes
one match across copies $i,j$. Use required occurrences first
within each copy.

| $(d_1,d_2,d_3)$ | Matches |
|---|---|
| $(0,0,0)$ | none |
| $(1,0,0),(1,1,0)$ | $12$ |
| $(1,1,1),(2,0,0),(2,1,0),(2,1,1)$ | $12,13$ |
| $(2,2,0)$ | $12,12$ |
| $(2,2,1),(2,2,2)$ | $12,13,23$ |

For each match choose a fresh four-column representation of
the same sum. Avoid the 24 originals, the three exclusions and
all previously chosen replacements. There are fewer than 100
forbidden columns at every step. For each doubled heavy type
replace one occurrence separately, using its multiplicity.
All remaining occurrences are distinct. Every substitution
preserves zero current pairing and the weighted residue, so the
correction uses exactly 36 distinct signed columns.

## 3. The three initial columns

For all large $X$ choose primes $v,w,v+w-3$ with
$.6X<v<.61X$ and $.8X<w<.81X$. These three forms have
nonproportional gradients, and the point $v=w=1$ is a local
witness at every prime. The [same prime estimate](../prime_frames/three.md#1-the-prime-identity-and-the-number-of-shapes)
gives $\gg X^2/(\ln X)^3$ choices. The three distinct positions
of
$$
                   y^0=[2v]+[2w]-[v+w-3]
$$
are legal throughout the depth interval and $F_0(y^0)=1$.
Choose $b$ in (2) with
$$
             -3\cdot11752-7005b\equiv z-W_K(y^0)\pmod M.
$$
Apply Section 2 excluding those three positions, then add $y^0$.
This proves the theorem.
