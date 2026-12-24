# What nonparallel prime forms can supply in a strict return

Write $W(n)=2\varphi(n)+\varphi(n+1)$ and $f(n)=\varphi(n)/n$.
We address the necessary conditions
$$
              W(n)=W(v),\qquad \varphi(n)\ne\varphi(v).          \tag{1}
$$
The inequality is needed for a strict interior drop. We give two
obstructions to getting (1) by varying several prime parameters.
The second permits arbitrary additional prime factors of unbounded
size and multiplicity.

Take integer parameters $\mathbf t\in[-X,X]^d$ and fixed
nonconstant rational affine forms $P_i(\mathbf t)$ with linear
parts $L_i$. Whenever a form is used it must take a prime value
$\asymp X$. Two forms are parallel if their linear parts are proportional.
Except in Section 4, assume pairwise nonparallel forms. The linear parts
need not be linearly independent as a whole. The estimates
apply to the full integer box, so additional sieving or congruence conditions do not change them.
All numbers of forms, fixed coefficients and comparison constants
are independent of $X$.

## 1. Products on one side of each block

In the first block prescribe
$$
          n+e=A U,\qquad n+1-e=k q,\qquad
          U=\prod_i P_i(\mathbf t)^{a_i},                       \tag{2}
$$
where $e\in\{0,1\}$, $A,k$ are fixed positive integers, and
the fixed nonnegative exponents have sum at least one.
Here $q$ is **any prime**, so the other prime requirement may
itself be nonlinear in the parameters. In the second block use
$e',A',k',q',U'$ of the same kind at $v$, with possibly different
exponents on the same list of forms. A form may occur in both
blocks.

Suppose the forms are pairwise nonparallel. Then (1) holds
at only $O(X^{d-1})$ parameters, with one possible exception in the
choice of construction. For this exception, both products must be the same single
prime $P_i$, to the first power. Then the centers
and both remaining prime candidates are affine functions of
that one prime, as in the
[three-form construction](three-prime-return.md). In particular
there is no such exception involving a genuine composite product.

**Proof.** Ignore the $O(X^{d-1})$ parameters at which distinct
forms coincide. In general a fixed nonzero polynomial vanishes
at $O(X^{d-1})$ box points, by induction on the number of variables
and the one-variable root bound. Put
$$
 U^*=\prod_{i:a_i>0} P_i^{a_i-1}(P_i-1).
$$
At the remaining hits, multiplicativity gives
$$
 W(n)=c U^*+b U+c_0,\qquad
 \begin{cases}
 c=(2-e)\varphi(A),\\
 b=(1+e)A f(k),\\
 c_0=(1+e)(1-2e-k)f(k).
 \end{cases}                                                    \tag{3}
$$
Indeed $q=(AU+1-2e)/k$ eventually exceeds $k$. Use primed
symbols on the other side.

It suffices to consider polynomial equality in (3). The leading
homogeneous part is $(c+b)\prod_i L_i^{a_i}$ with $c+b>0$.
Unique factorization implies equality of the exponent vectors
and $c+b=c'+b'$. Thus $U=U'$ and
$$
                         (c-c')(U^*-U)=c_0'-c_0 .
$$
If the common total degree is at least two, $U^*-U$ is
nonconstant. Its part one degree down is
$$
                     -\prod_i L_i^{a_i}\sum_{i:a_i>0}1/L_i,
$$
which is nonzero. Indeed after multiplying the sum by the
product of its distinct denominators, reduce modulo any one
of those linear factors. Therefore $c=c'$, $b=b'$, $c_0=c_0'$.

If $e=e'$ this gives equal totients individually, violating (1).
Otherwise exchange the blocks so $e=0,e'=1$. The three equalities
are precisely
$$
 2\varphi(A)=\varphi(A'),\quad
 A f(k)=2 A' f(k'),\quad
 (k-1)f(k)=2(k'+1)f(k').
$$
By [the elementary cofactor obstruction](return-obstructions.md#1-sharing-an-arbitrary-cofactor)
the last two force $(k,k')=(9,3)$ and $A=2A'$, inconsistent
with the first. This proves the claim.

An attempted extra tracked prime on the other side of (2)
gives a further obstruction. If a form $P_j$ is required to divide $AU+1-2e$, this
costs $O(X^{d-1+o(1)})$ parameters even if one drops the
primality condition on $q$. Indeed $P_j$ does not divide that
polynomial. If $P_j$ occurs in $U$ this follows by reduction
modulo $P_j$. Otherwise set $P_j$ and any form occurring in
$U$ simultaneously to zero, possible over the rationals by
independence of their directions. Apply the following lemma.

## 2. Integer values of a rational function

A fixed rational function $R\in\mathbb Q(\mathbf t)$ that is
not a polynomial takes integer values at $O(X^{d-1+o(1)})$
box points where defined. To see this, write $R=P/Q$ with
coprime polynomials over the rationals scaled to integer
coefficients. Take a coordinate $t$ occurring in $Q$ and write
$\mathbf y$ for the other coordinates. By Gauss's lemma
$P,Q$ are coprime over $\mathbb Q(\mathbf y)[t]$. Clearing
denominators in Bézout's identity gives
$$
                F P+G Q=D(\mathbf y)\ne0
$$
with integer polynomials. Specializations where $D$ or the
leading coefficient of $Q$ in $t$ vanishes cost $O(X^{d-1})$
box points in total. Otherwise $Q(\mathbf y,t)$ divides the
nonzero integer $D(\mathbf y)$, of size $X^{O(1)}$. There are
$X^{o(1)}$ possible signed divisors and boundedly many $t$ per
divisor. This also covers $d=1$ with no exceptional
specializations.

## 3. Arbitrary factors cancelling across the two blocks

Fix a finite set $S$ of primes. Suppose the two cancellations
are
$$
        2\varphi(n)=\varphi(v+1),\qquad
        2\varphi(v)=\varphi(n+1),\qquad n\ne v.                 \tag{4}
$$
For primes outside $S$ and the given affine prime values,
require only
$$
       \mathbf1_{p\mid n}+\mathbf1_{p\mid v}
         =\mathbf1_{p\mid n+1}+\mathbf1_{p\mid v+1}.             \tag{5}
$$
Thus the factors of these primes in the aggregate ratio of
Euler products disappear. The exponents on the four slots
are unrestricted. There is no bound on how many such additional
primes occur. Require at least one of the given affine primes
to divide some slot.

For pairwise nonparallel forms the number of triples
$(\mathbf t,n,v)$ satisfying these conditions is
$$
                              O(X^{d-1+o(1)}).                   \tag{6}
$$
No a priori upper bound on $n,v$ is required. This covers
also the hypothesis that $f(n)f(v)/(f(n+1)f(v+1))$ is a
product of integer powers of $1-1/P_i$ times a fixed rational.
Indeed after cancelling matching factors the largest unmatched
prime persists in the denominator or numerator. It can be no
larger than the largest prime in the fixed rational, taking
this bound as one for the rational one. Enlarge $S$ by the
finitely many primes up to that bound to obtain (5).

**Proof.** By coprimality of neighbors, (5) forces
$\mathbf1_{p\mid n}=\mathbf1_{p\mid v+1}$ and
$\mathbf1_{p\mid v}=\mathbf1_{p\mid n+1}$ separately.
Consequently for fixed divisibility indicators of the tracked
and fixed primes we have
$$
 \frac{v+1}{n}=2\frac{f(n)}{f(v+1)}
    =c\prod_i(1-1/P_i)^{\alpha_i}=A/B,\qquad
 \frac{n+1}{v}=2\frac{f(v)}{f(n+1)}
    =c'\prod_i(1-1/P_i)^{\beta_i}=C/D,                           \tag{7}
$$
where $c,c'$ are fixed positive rationals from the primes
in $S$. The exponents $\alpha_i,\beta_i$ are respectively the
two indicator differences at $P_i$. Thus they belong to
$\{-1,0,1\}$ and cannot have opposite nonzero signs. There
are a bounded number of choices of indicators. If two tracked
values coincide, keep just one representative at that point.
The primes in $S$ are smaller than all tracked values eventually.

Choose the polynomial numerators and denominators in (7) by
writing the factors in full, putting $c,c'$ in the numerators.
Since $(v+1)(n+1)>nv$, at any hit $AC-BD\ne0$ and
$$
        n=\frac{B(C+D)}{AC-BD},\qquad
        v=\frac{D(A+B)}{AC-BD}.                                \tag{8}
$$
This gives at most one pair per point and support pattern.
In particular coincidences of tracked values cost $O(X^{d-1})$
triples. If no exponent in (7) is nonzero the centers are fixed,
impossible for large $X$ because some tracked prime occurs.

Let $m=\sum_i(|\alpha_i|+|\beta_i|)>0$. The two numerators in
(8) have degree $m$ and so does the denominator if $cc'\ne1$.
If $cc'=1$ its degree is exactly $m-1$. Indeed its part of
degree $m-1$ is
$$
          -\prod_i L_i^{|\alpha_i|+|\beta_i|}
                  \sum_i(\alpha_i+\beta_i)/L_i .
$$
Terms with zero coefficients are omitted. This is nonzero by
the same reduction modulo a linear factor as in Section 1.

If either fraction in (8) is not polynomial, Section 2 proves
(6). If both are polynomials and $cc'\ne1$, they are constants,
again impossible. In the remaining case both centers are affine
with proportional linear parts, since (7) gives the ratio $c$
of their leading parts. Any tracked prime occurring on any
slot must then have this same direction, outside
$O(X^{d-1})$ points. Indeed the slot is $O(X)$, its prime
divisor is $\asymp X$, and each of the boundedly many possible
integer quotients gives a linear equation. A nonidentical
equation costs $O(X^{d-1})$. Nonparallelism now permits at most
one tracked prime $P$ on all four slots.

To finish, multiply the two equations in (7). As $cc'=1$,
$$
        \frac{nv}{(n+1)(v+1)}=(1-1/P)^e,\qquad
                          e=-\alpha-\beta\in\{1,2\}
$$
since the left side is less than one. For $e=1$, say
$n+1=kP$. Then $n=(k-1)(v+1)$ by this equation.
Hence $\varphi(v+1)\mid\varphi(n)$, contradicting (4).
For $e=2$, both $n+1$ and $v+1$ are multiples of $P$.
Thus each of $n/(n+1),v/(v+1)$ is at least $1-1/P$.
Equality in the product forces $n=v=P-1$, also impossible.

### Consequence for formal multiplicative constructions

In the four totients write $\varphi(j)=j\prod_{p\mid j}(1-1/p)$.
Keep the Euler factors on $S$ and on the tracked prime values,
and replace each other factor $1-1/p$ by a separate
indeterminate $Y_p$, the same one wherever that prime occurs.
If (1) is obtained by a polynomial identity in these
indeterminates, and at least one of them occurs, the same
bound (6) holds. In fact the corresponding nonconstant
monomial appears at most once in either block by coprimality.
It must cancel across blocks. The other two terms then
cancel as well. Equal weights would give equal entries,
so the cancellations cross and (4)–(5) follow.

If no indeterminate occurs, assume $n,v\le X^K$ for fixed
$K$ and again at least one tracked prime appears. This case
also costs $O(X^{d-1+o(1)})$ triples. There are only
$(\ln X)^{O(1)}$ exponent lists since all factors belong
to the fixed set and the tracked list. In a block containing
a tracked prime the difference of the two slot polynomials
cannot identically equal one. If only one is nonconstant this
is immediate. Otherwise set one factor from each simultaneously
to zero since they are nonparallel. The resulting
nonzero polynomial equation costs $O(X^{d-1})$ points per list.

This comparison concerns proofs by cancellation of the
unassigned Euler factors. An equality which instead needs
arithmetic information about their numerical values is not
covered.

## 4. Some parallel prime pairs are allowed

Here is a variant of Section 1 in which a sieve could try to
obtain **two** prime hits on each of several lines. In each
of $U$ and $U'$ separately take at most one form per direction,
allowing a different parallel form on the other side. Assume
any three distinct directions present are linearly independent.
Then the same $O(X^{d-1})$ bound holds in either case below.

* At least four different directions occur in one product.
* One product has total degree at least three and includes a
  repeated power of a prime form.

Again this allows $q,q'$ in (2) to be arbitrary extra primes.
For the proof we may assume the polynomial identity of (3).
By the leading terms, the same directions occur with the
same exponents $a_i>0$ on both sides. For their forms write
$$
                       Q_i=(P_i+t_i)/s_i
$$
on the second side with fixed rational constants $s_i>0,t_i$.
Negative $s_i$ precludes large positive values of both forms.
Put $m=\sum a_i$ and
$$
        \rho=c/(b+c),\qquad \rho'=c'/(b'+c').
$$
The leading coefficients give
$b+c=(b'+c')/\prod_i s_i^{a_i}$. After division by $b+c$,
the identity, up to a constant, reads
$$
 \mathbb E\prod_i P_i^{a_i-1}(P_i-Z)
   =\mathbb E\prod_i(P_i+t_i)^{a_i-1}(P_i+t_i-s_i Z')
                       +\mathrm{constant},                     \tag{9}
$$
where $Z,Z'$ are Bernoulli variables of means $\rho,\rho'$.
Each product uses its single Bernoulli variable in every factor.

Expand in $x_i=P_i-\rho/a_i$. The terms of degree $m-1$ in
the $x_i$ vanish on the left. On the right the coefficients
at a single missing factor are $\rho+a_i t_i-s_i\rho'$.
Each must vanish by reducing the leading parts modulo individual
$L_i$ as in Section 1. Thus
$$
                       \rho+a_i t_i=s_i\rho'.                   \tag{10}
$$
At degree $m-2$ the coefficients for two missing factors in
distinct directions $i,j$ are respectively
$$
               \rho(1-\rho),\qquad s_i s_j\rho'(1-\rho').
$$
Indeed they are the expectations of $(\rho-Z)^2$ and
$s_i s_j(\rho'-Z')^2$. When $a_i\ge2$ the coefficients for
two missing factors in direction $i$ are respectively
$$
       -\frac{a_i-1}{2a_i}\rho^2,\qquad
       -\frac{a_i-1}{2a_i}(s_i\rho')^2
$$
by the binomial expansion and (10).

All corresponding coefficients agree. To see this even if the
$x_i$ are dependent, take the homogeneous part of degree $m-2$
after the preceding cancellations. Divide by $\prod_i L_i^{a_i}$.
The resulting identity has denominators $L_i^2$ or $L_iL_j$.
Multiply by $L_i^2$ and restrict to $L_i=0$ away from the
other hyperplanes to identify each double pole. After removing
them multiply by $L_i L_j$ and restrict to $L_i=L_j=0$.
No other linear part vanishes identically on this intersection
by the hypothesis on triples. If there are just two directions,
there is only one mixed coefficient to compare.

A repeated power now gives $s_i\rho'=\rho$ and $t_i=0$.
Since both $P_i$ and $P_i/s_i$ are primes tending to infinity,
$s_i=1$ is necessary. Thus $\rho=\rho'$ and the mixed
coefficients force $s_j=1$ in all other directions as well.

In the remaining case all $a_i=1$ and $m\ge4$.
The mixed coefficients force all $s_i$ equal to some $s>0$.
Now (9) in the variables $x_i$ uses shifts $\rho-Z$ and
$s(\rho'-Z')$. Their third moments agree by the homogeneous
part of degree $m-3>0$. Indeed the common polynomial multiplying
the third moments is the sum of the products of $m-3$ distinct
$L_i$, which is nonzero since all $L_i$ are simultaneously
positive at a large hit. Divide by the common second moment
to the power $3/2$. This gives
$$
      \frac{2\rho-1}{\sqrt{\rho(1-\rho)}}
        =\frac{2\rho'-1}{\sqrt{\rho'(1-\rho')}} .
$$
The function is strictly increasing on $(0,1)$, so
$\rho=\rho'$ and $s=1$.

In both cases (10) gives $t_i=0$ everywhere. The products
therefore coincide and Section 1 rules out (1). This argument
leaves open products of two or three distinct directions with
different parallel forms on the two sides.
