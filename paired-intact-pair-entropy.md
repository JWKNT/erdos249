# Entropy of two totients along a row progression

At every physical start of the [disjoint trial](paired-disjoint.md),
take two distinct remote inputs $z,y$ on the same row. Write
$H$ for Shannon entropy in bits under the uniform law on the
original rows. For any nonzero real weights $c_1,c_2$,
$$
 \boxed{\begin{aligned}
    H(c_1\varphi(z)+c_2\varphi(y))&\ge .2820m-o(m),\\
    H(c_1V(z)+c_2V(y))&\ge .2820m-o(m).
 \end{aligned}}                                               \tag{1}
$$
These estimates apply to differences at neighboring integers,
across a step or across a gap. Even after adding an arbitrary
affine function of the row to either variable in (1), the
entropy is at least $.2765m-o(m)$. All these bounds also hold
conditionally on any discrete record of entropy $o(m)$ by
the chain rule. They concern exact values and give no
cancellation estimate at the ordinary first harmonic.

We count how many rows can give one value after supplying
the smaller prime factors of both inputs. Leaving three
prime factors unknown gives a divisor problem. With four
unknown primes, congruences at the primes of the stride give
a further saving. For two very large second primes the
value also puts the row in a short interval. The
[large-factor law](paired-intact-large-factor.md)
gives the marginal distributions needed to average the costs.
We use the Chinese remainder theorem to compare the second
largest primes without assuming independence between inputs.

## 1. Setting and reduction of the weights

Use $m=\lfloor\log_2 X\rfloor+1$, $P=m/10$ and
$\Pi=\prod_{\ell\le P}\ell$ over primes. We allow two affine
inputs $z_1=z,z_2=y$ with
$$
 z_i=z_{i,*}+d_i r\in[X,5X],\qquad
 d_i=4p_{*,i}\Pi D_i,\qquad
          d_1 y-d_2 z=\Delta\ne0 .
$$
Here $p_{*,i}\in[m^3,2m^3]$ are primes, $D_i=X^{o(1)}$ are
positive integers and $r$ runs over an integer interval of
$N=X^{.8+o(1)}$ rows. In the trial the two strides are the
same and $D_i=1$. Each input separately satisfies the hypotheses
(3) and the stride conditions of
[the large-factor proof §2](paired-intact-large-factor.md#2-counting-prescribed-large-factors),
so its conclusions apply. Put
$$
       g_i=(z_{i,*},d_i),\quad W_i=z_i/g_i,\quad
       h_i=\log_X g_i,\quad a_i=1-h_i,\quad h=h_1+h_2 .
$$
In particular $a_i\ge .855$ eventually. All estimates below
are uniform along sequences satisfying these conditions.

We prove the lower bound $.2765m-o(m)$ for the entropy of
$$
      D=\alpha\varphi(z)+\beta\varphi(y)+\gamma z               \tag{2}
$$
with integer coefficients of absolute value $X^{O(1)}$ and
$\alpha\beta\ne0$. We prove the stronger bound when
$$
        \prod_{\substack{\ell\mid\Pi,\ \ell\nmid g_1g_2\\
                          \ell\mid(\alpha,\beta)}}\ell
                         = X^{o(1)} .                          \tag{3}
$$
The exponents in the height bounds are fixed.

To justify the reduction from real weights, consider any list
of integer vectors in dimension two or three with coordinates
$X^{O(1)}$. Differences of vectors giving equal values of a
real linear form span a rational subspace. There is an integer
form of polynomial height vanishing on this subspace, with the
first two coefficients still nonzero if they were nonzero
originally. Indeed solve for a rational basis of its annihilator
by minors of a maximal independent set of differences and clear
denominators. For a basis of size $j$, combine the resulting
integer vectors with weights $1,t,\ldots,t^{j-1}$, avoiding
the roots of two nonzero polynomials with $t$ among
$1,\ldots,2j+1$. The new value is determined by the original
value, so its entropy is a lower bound. For the pair alone
use dimension two and divide the new coefficients by their
gcd. With an affine correction use dimension three, taking
$z$ as the last coordinate and discarding the additive constant.

For the original eligible proper divisors the
[divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
is
$$
     V(z_i)=z_i F_P(g_i)-\varphi(z_i)-\mathbf1_{(g_i,\Pi)=1},
     \qquad F_P(g)=\prod_{\ell\le P,\ \ell\mid g}(1-1/\ell).
$$
After the preceding reduction on the integer values of $V$,
substitute this identity and $y=(d_2 z+\Delta)/d_1$.
The denominators needed in the coefficient of $z$ divide
$g_1g_2p_{*,1}D_1$ since $\Pi$ cancels in $d_2/d_1$.
Clearing these denominators preserves (3) for the uncorrected
pair. This proves the reduction in all cases.

## 2. Recovering three primes

Off $o(1)$ mass require the following conditions. Let $J_0$
be the maximum of $m^4$ and all prime divisors of the two
strides, so $J_0=X^{o(1)}$.

* Each $W_i$ has at least three distinct prime divisors
  above $J_0$. Indeed the mean number in $(J_0,X^{.1}]$
  tends to infinity by reciprocal prime summation. The
  variance is at most the mean plus $o(1)$ by counting
  the classes for one prime and for two primes.
* All prime factors of either input above $J_0$ are simple
  and divide none of $\alpha\beta\Delta$. The square cost
  is $O(J_0^{-1}+\sqrt X/N)$. There are $O(m)$ forbidden
  prime divisors, each hitting with probability
  $\le J_0^{-1}+1/N$.

Write $z=A p$, $y=B q s$ where $p$ is either of the largest
two primes of $z$ and $q,s$ are the largest two primes of
$y$. Given $A,B,D$, only $X^{o(1)}$ rows are possible. Indeed
substituting $p=(d_1 B q s-\Delta)/(d_2 A)$ in (2) gives
$$
 \begin{aligned}
      Lqs+M(q+s)&=K,\\
      L&=d_1(\alpha\varphi(A)+\gamma A)B+d_2\beta A\varphi(B),\\
      M&=-d_2\beta A\varphi(B),\\
      K&=d_2 AD+\alpha\varphi(A)(\Delta+d_2 A)
                         -d_2\beta A\varphi(B)+\gamma A\Delta .
 \end{aligned}
$$
Consequently
$$
                    (Lq+M)(Ls+M)=LK+M^2.                     \tag{4}
$$
The largest prime $\ell$ of $A$ exceeds $J_0$. It occurs in
the reduced denominator of $d_1(\alpha\varphi(A)/A+\gamma)$,
since $\ell\nmid d_1\alpha$ and no prime dividing $A$ is
one modulo $\ell$. Also $\ell\nmid y$ since $\ell\nmid\Delta$.
Thus adding $d_2\beta\varphi(B')/B'$ for $B'=B,Bq,Bs$
cannot give zero. These three sums are $L/(AB)$,
$(Lq+M)/(ABq)$ and $(Ls+M)/(ABs)$, respectively.
Hence $L\ne0$ and the right side of (4) is a nonzero
integer of polynomial height. The divisor bound gives
$X^{o(1)}$ ordered signed factor pairs. Each determines
$q,s$ and then $p$ and the row. The same argument works
with the two inputs interchanged, using the affine relation
and clearing the stride denominator.

## 3. Four unknown primes and a usable modulus

From now on write
$$
       z=A p u,\qquad y=B q v,\qquad A=g_1 a,\quad B=g_2 b ,
$$
where $u,v$ are the largest primes and $p,q$ the second
largest. These are the same as the corresponding primes of
$W_i$. Given $A,B,D$, specifying **any one** of the four
primes leaves at most $X^{o(1)}$ rows by §2.

### Points on one line

Any affine line in the $(p,q)$ plane contains only $X^{o(1)}$
admissible rows with $A,B,D$ fixed. Vertical and horizontal
lines follow from §2. Otherwise we need only treat a line
through two distinct admissible points. Write
$q=\kappa p+\lambda$ with $\kappa\ne0$ rational and both
coefficients of polynomial height. Eliminating $v$ gives
$$
 \begin{aligned}
 u[Lpq-d_1\alpha\varphi(A)Bq-d_2\beta\varphi(B)Ap]
     &=d_1 Bq[D+\alpha\varphi(A)(p-1)+\beta\varphi(B)(q-1)]\\
     &\quad-\beta\varphi(B)(q-1)\Delta ,
 \end{aligned}                                                \tag{5}
$$
where $L$ has the formula in §2 with the new $A,B$.
It is still nonzero by the same denominator argument,
using the third largest prime of $z$.

Substitute the line in (5) and clear denominators to get
$uT(p)=S(p)$ with $T$ quadratic and $\deg S\le2$.
Zeros of $T$ give at most two choices for $p$. A constant
quotient fixes $u$. Otherwise cancel common factors over
the rationals, obtaining coprime integer polynomials
$T_0,S_0$ with $T_0$ nonconstant and both of polynomial
height. At most a linear common factor needs cancellation,
with root of polynomial height by the rational root theorem.
Since $T_0(p)$ divides $S_0(p)$, it divides their nonzero
resultant, an integer of polynomial height by its determinant
formula. The divisor bound and the degree bound give only
$X^{o(1)}$ choices for $p$. Apply §2 in all cases.

### Primes of the stride

Assume (3) for the proof of (6) and (7). Put
$\eta=.1442<.1/\ln2$ and $t=(\eta-h)_+$.
On removing a further $o(1)$ proportion of rows there is a
squarefree divisor $R_0$ of $\Pi$, supported above three, with
$$
   (R_0,AB\varphi(A)\varphi(B)(\alpha,\beta))=1,\qquad
                 R_0\ge X^{t-o(1)} .                          \tag{6}
$$
Indeed the primes of $\Pi$ in $AB$ divide $g_1g_2$. We
verify that the extra cost from the totients is $X^{o(1)}$.

First, $(\Pi,\varphi(\Pi))=X^{o(1)}$. For fixed $C>1$
the primes $\ell\le P/C$ cost at most $\exp((1/C+o(1))P)$.
Each larger $\ell$ in this gcd has $k\ell+1$ prime for
some $1\le k<C$. For each fixed $k$ the count is
$O_k(P/(\ln P)^2)$ by the
[elementary upper sieve](paired-gap-separations.md#6-fourth-moment-for-the-enlarged-auxiliary-primes)
there applied to $x(kx+1)$. For even $k$ it has two roots
at primes not dividing $k$ and one at the remaining primes,
as needed in that proof. Odd $k$ gives no large pairs.
Send $C$ to infinity. Since $g_i\mid\Pi(4p_{*,i}D_i)$,
the remaining factors of $\varphi(g_i)$ beyond
$\varphi((g_i,\Pi))$ have product at most
$4p_{*,i}D_i=X^{o(1)}$.

For $\varphi(A)/\varphi(g_1)$, all primes dividing $a$
are at most $(5X)^{1/3}$. With $J=\lfloor m^{1/3}\rfloor$,
the [prime factor count](paired-intact-chirp.md#a-multiplicity-estimate-for-theorem-1)
gives, off $o(1)$ mass, at most $J/\ln m$ distinct primes
in $W_1$, each with exponent at most $J$, and
$\Omega(p'-1)\le J$ at every such prime $p'\le (5X)^{1/3}$.
Here $\Omega$ counts with multiplicity. The proof uses only
unit progression rounding, with error $O(1/N)$ per modulus,
so applies unchanged. The prime-power formula bounds
$\Omega(\varphi(A)/\varphi(g_1))$ by $2J^2/\ln m$.
The product of this many primes through $P$ is $X^{o(1)}$.
Apply the same argument to $B$. This proves (6) since
$\Pi=X^{.1/\ln2+o(1)}$.

## 4. Counting the possible second primes

For fixed $A,B,D$ and any $R\mid R_0$, the number of
admissible rows with $p\le U$, $q\le W$ is
$$
                \ll X^{o(1)}(1+UW/R+\sqrt R).               \tag{7}
$$
In each field modulo $\ell\mid R$ the inputs $z,y$ are
fixed nonzero residues because $\ell$ divides the strides
and $\ell\nmid AB$. Substitute $u=z/(Ap)$ and $v=y/(Bq)$
in the expression for $D$. If one of $\alpha,\beta$
vanishes in the field, this fixes the other coordinate
to at most two values by a quadratic. Otherwise we get
$$
             c_1p+c_2/p+c_3q+c_4/q=c_5
$$
with $c_1,c_2,c_3,c_4$ nonzero by (6).
Clear $pq$ to obtain a cubic. Every line component
over the algebraic closure is defined over the ground field.
Indeed neither axis is a component, and no constant nonzero
value of one coordinate gives an identity in the other.
On a line of nonzero slope the poles at $p=0$ and $q=0$
must coincide. Hence $q=\lambda p$ and $\lambda=-c_1/c_3$.

At each prime choose one of the lines, including the
one-coordinate possibilities above, or the union of the
remaining nonlinear components with repetitions removed.
This costs at most $4^{\omega(R)}=X^{o(1)}$ choices in all,
where $\omega$ counts distinct prime divisors. Write $M$
for the product of primes with a line chosen and $G=R/M$.
The line conditions give a coset of a lattice of determinant
$M$ in $\mathbb Z^2$, by the Chinese remainder theorem.

If all points of this coset in the rectangle lie on an
affine line, use (5) and its consequence in §3. Otherwise
they lie, in lattice coordinates relative to one such point,
in an integer rectangle with side counts $H_1\ge H_2\ge1$
satisfying
$$
                       H_1H_2\ll UW/M.
$$
To see this, scale the two coordinates by $1/U,1/W$.
Take a shortest nonzero lattice vector, complete it to a
basis and reduce the second vector along the first.
The sine of their angle is at least $\sqrt3/2$ since the
second vector is at least as long as the first. Both lengths
are bounded, since two independent differences have bounded
length and one projects nontrivially perpendicular to the first
basis vector. Each coordinate range is therefore bounded by
a constant times the reciprocal of the corresponding basis
length. Use the scaled determinant $M/(UW)$.

The lattice coordinate map before scaling is invertible
modulo $G$. At every prime of $G$ the remaining curve
has degree at most three and no line component, also after
this affine change. If $H_1\ge G$, fix the second coordinate.
The first lies in at most $3^{\omega(G)}$ classes modulo $G$
by the polynomial root bound. This proves (7) in this case,
using §2 to pass from pairs to rows.

Otherwise complete both coordinate intervals by finite
Fourier inversion modulo $G$. For each $\ell\mid G$, a
nonzero frequency vector gives a complete sum over the
curve of size $O(\sqrt\ell)$ by
[Bombieri's bound as stated in the proof of Lemma 2.1 of von zur Gathen, Karpinski and Shparlinski](https://theory.cs.uni-bonn.de/marek/publications/paper_cc.pdf#page=5).
Indeed put the nonzero linear form in the first coordinate
by an invertible change. The curve is reduced, has degree
less than $\ell$ and has no component in a coordinate fiber.
We may include points on the original axes in this upper
count. The zero frequency costs $O(\ell)$ by the elementary
root bound. By the Chinese remainder theorem the complete
sum at frequencies $(j,k)$ is thus at most
$$
                       X^{o(1)}\sqrt G\,(G,j,k)^{1/2}.
$$
The zero vector contributes $O(X^{o(1)}H_1H_2/G)$ in the
completion. In each interval the normalized Fourier
coefficient at zero is $H_i/G\le1$, and the absolute
sum over **nonzero** multiples of $d\mid G$ costs
$O(\ln(2G)/d)$ by the geometric sum. Bounding the square
root of the gcd by the sum of $\sqrt d$ over its divisors
gives a remaining cost at most
$$
       X^{o(1)}\sqrt G\sum_{d\mid G}\sqrt d\,(1/d+1/d^2)
                                     \le X^{o(1)}\sqrt G.
$$
This proves (7).

### Locating the row in a real interval

The following additional argument works with or without (3).
Put $H_*=\max(|\alpha|d_1,|\beta|d_2)$. Outside $o(1)$
mass we have
$$
   \left|\alpha d_1\frac{\varphi(z)}z+
          \beta d_2\frac{\varphi(y)}y+\gamma d_1\right|
                          \ge H_* X^{-o(1)}.                   \tag{7a}
$$
Suppose the first coefficient attains the maximum. In the
other case interchange the roles of the inputs here.
Fix a positive integer $k$. Take $k$ disjoint prime bands
$(Z,Z^{10}]$ with $Z=J_0^{11^j}$ for $0\le j<k$. Ignore
primes dividing $\Delta$, whose hits cost $o(1)$ by §2.
Call a band successful if just one prime hits $z$ in
$(Z,Z^2]$ and there are no other hits of either input
in the entire band.

The counts in the two parts of each band at the two inputs
jointly tend to independent Poisson laws with respective
means $\ln 2,\ln5$ per input. Indeed every fixed mixed
factorial moment counts ordered distinct primes, since no
prime can hit both inputs after the exclusion. Each tuple
specifies one row class modulo the product. There are
$X^{o(1)}$ tuples at each fixed order. Reciprocal prime
summation gives the product of the means to the respective
powers, with repetitions negligible. These are the factorial
moments of the asserted laws, which are determined by their
moments. Thus each band succeeds with limiting probability
$(\ln2)/100$, independently in the limit.

In one band fix the smaller prime divisors through $Z$ at
both inputs. Let $u_0,v_0$ be the products of their factors
$1-1/\ell$. On success with prime $p$,
$$
     \varphi(z)/z=u_0(1-1/p)+O(mZ^{-10}),\qquad
     \varphi(y)/y=v_0+O(mZ^{-10}).
$$
By Mertens $u_0\gg1/\ln Z$. Thus the signed expression in
(7a) divided by $H_*$ has main terms for distinct $p$ spaced
by $\gg Z^{-4}/\ln Z$. At most one prime per record can
give absolute value below $Z^{-5}$.

For the probability bound, omit deterministic incidences
at primes of the respective strides. Restrict the product
of distinct primes with remaining hits through $Z$ to at most
$\exp(\sqrt{\ln X\ln Z})=X^{o(1)}$. The expected logarithm
of that product is $O(\ln Z)$ by progression rounding and
the weighted prime sum, so this restriction costs $o(1)$.
Each prime of the product has at most three assignments to
the two sites. Thus there are $X^{o(1)}$ records. Each
record and its candidate $p$ impose at most one class
modulo $p$ times the product. Their total probability is
$$
             \le Z^{-1}\prod_{\ell\le Z}(1+3/\ell)
                           +X^{o(1)}/N=o(1)
$$
with the product over primes. This works for each fixed
band. First let $X$ tend to infinity and then let $k$ increase.
Since each threshold $Z^{-5}$ is $X^{-o(1)}$ at fixed $k$,
a diagonal choice proves (7a).

Suppose both second primes have normalized log size at least
$.4$ in the respective bases $X^{a_i}$. Write
$\mu=\min(\log_X p,\log_X q)$. In (7a) we can replace the
two ratios by $\varphi(A)/A,\varphi(B)/B$, respectively,
at cost $O(H_* X^{-\mu})$, since only four primes have
been removed and $\mu\ge .4\cdot.855$. With these ratios
(2) becomes an affine function of $r$ with the new slope
from (7a), up to an error of size
$$
                   O(H_* X^{1-\eta-\mu}).
$$
Indeed $z,y\le5X$ and $d_i\ge X^\eta$. At fixed $D,A,B$
and dyadic sizes of $p,q$ all such rows consequently lie
in an interval of length $X^{1-\eta-\mu+o(1)}$.

Finally $(a,b)=X^{o(1)}$ outside $o(1)$ mass. This gcd
divides $\Delta$. For each fixed $\epsilon>0$ sum over
$d\mid\Delta$, $d>X^\epsilon$, using
$\Pr(d\mid W_1)\le1/d+1/N$ since $W_1$ is in a unit
progression. Use the divisor bound and diagonalize.
Since $a\mid W_1$ and $b\mid W_2$, the two unit progressions
specify one class of $r$ modulo $[a,b]$. Thus the remaining count is at most
$$
                     1+X^{1-\eta-\mu+o(1)}/(ab).              \tag{7b}
$$

## 5. The marginal distributions and the entropy calculation

Write $U_i,V_i$ for the logarithms of the largest and second
largest distinct primes of $W_i$ in base $X^{a_i}$, taking
zero for a missing prime. These are log sizes throughout
the remainder of the proof.

### Two marginal laws

For $u\ge0$ put
$$
 \begin{aligned}
 I_j(u)&=\int_{\substack{x_i>1\\\sum x_i\le u}}
                   \prod_{i=1}^j\frac{dx_i}{x_i},\qquad I_0=1,\\
 A_0(u)&=\sum_{j\ge0}\frac{(-1)^j I_j(u)}{j!},\qquad
 A_1(u)=\sum_{j\ge1}\frac{(-1)^{j-1} I_j(u)}{(j-1)!},
                   \qquad B_0=A_0+A_1 .
 \end{aligned}
$$
By the [factorial moments](paired-intact-large-factor.md#5-the-law-of-the-largest-factor)
and finite inclusion and exclusion, $A_0,A_1$ are the
limiting probabilities of zero and exactly one distinct
prime above log size $1/u$ in either input. Indeed a
count of $n$ primes contributes
$\sum_{j\ge1}(-1)^{j-1}j\binom nj=\mathbf1_{n=1}$
to the second expression. The sums are locally finite.
The limiting distribution functions of $U_i,V_i$ at
$0<x<1$ are $A_0(1/x),B_0(1/x)$. In particular $A_0,B_0$
are nonincreasing in $u$. Since $uI_j'(u)=jI_{j-1}(u-1)$
for $j\ge1$ and $u>1$,
$$
     uA_0'(u)=-A_0(u-1),\qquad uB_0'(u)=-A_1(u-1),            \tag{8}
$$
with $A_0=B_0=1$ on $[0,1]$. The second log size has
limiting density $f(x)=A_1(1/x-1)/x$ in the interior.

Write $\lambda_1,\lambda_2$ for the limiting means of
$U_i,V_i$ respectively. Integration by parts gives
$$
 \begin{aligned}
 \Lambda&=2\lambda_1+\lambda_2
          =\int_0^\infty \frac{A_0(u)+B_0(u)}{(1+u)^2}\,du,\\
 \mathcal R&=1-\lambda_1-\lambda_2
          =1-\int_0^\infty\frac{B_0(u)}{(1+u)^2}\,du .
 \end{aligned}                                                \tag{9}
$$
For example $\lambda_1=\int_1^\infty(1-A_0(u))\,du/u^2$
and (8) turns this into the integral of $A_0(u)/(1+u)^2$.
All these limits are uniform by the uniform factorial
moment estimates and boundedness of the log sizes.

### Counting rows at a fixed value of the observable

Write $x=V_1$, $y'=V_2$, $w=(x+y')/2$ and put
$$
  b_i=1-U_i,\qquad S_i=b_i-V_i,\qquad E=\{x,y'\ge .4\}.
$$
In particular $b_i\ge V_i-O(1/m)$.
Use $t=(\eta-h)_+$ under (3) and $t=0$ otherwise.
Supply the good-row indicator and, on good rows, the
indicator of $E$ and dyadic size indices of $a,b,p,q$ in §3.
These labels have entropy $O(\log m)$. The number of
possibilities for $a,b$ given the labels is at most the product of
the dyadic upper endpoints. Its logarithm in bits
divided by $m$ is at most
$$
                 \sum_i a_i(1-U_i-V_i)+o(1).                 \tag{10}
$$
Indeed $z_i$ has size comparable to $X$, $g_i=X^{h_i}$,
and $\log_2 X=m+O(1)$.

Now fix $D,a,b$ and the labels. By §2 disclosing either
$p$ or $q$ leaves only $X^{o(1)}$ choices of row.
Their dyadic upper endpoints $U,W$ satisfy
$\log_X U\le x+o(1)$ and $\log_X W\le y'+o(1)$.
Under (3), take $R\mid R_0$ in (7) with
$$
              \log_X R=\min\big(\tfrac23\log_X(UW),t\big)+o(1).
$$
This is possible by (6) since each prime divisor costs
$o(1)$ in this logarithm. We may use the same $R_0$ for
all rows with the given $A,B$ by taking every eligible
prime in (6). Hence the log of the remaining number of
rows in units of $m$ bits is at most
$$
        \min\{x,y',\max(2w/3,2w-t)\}+o(1)
              =w-G_t(x,y')+o(1),\qquad
        G_t(x,y')=\max\{|x-y'|/2,\min(w/3,t-w)\}.
$$
Without (3) this holds by §2 alone, as $G_0=|x-y'|/2$.
The indices determine $x,y'$ to $O(1/m)$. They also determine
$S_i$ to $O(1/m)$ since $\log_X a=a_1 S_1+O(1/m)$ and
$\log_X b=a_2 S_2+O(1/m)$.

On $E$ we may further bound the remaining log count in the
same units by $R_{\rm loc}+o(1)$ using (7b), where
$$
 \begin{aligned}
 R_{\rm loc}
   &=[1-\eta-\min(a_1 x,a_2 y')-a_1S_1-a_2 S_2]_+\\
   &\le[1-\eta-\min(x,y')-S_1-S_2]_++ C+O(1/m),\qquad
                        C=\sum_i h_i b_i.
 \end{aligned}
$$
Indeed the minimum decreases by at most $\sum_i h_i V_i$
when replacing $1$ by $a_i$. Put $G^*=G_t$ outside $E$,
and $G^*=\max(G_t,w-R_{\rm loc})$ on $E$.

On bad rows use the trivial bound $\log_2 N$ on the
entropy of the row. As $D$ is determined by $r$,
$H(D)=H(r)-H(r\mid D)$. Bound the latter conditional
entropy by the label cost, (10), and the remaining
log count, averaged on the rows. This gives
$$
         \frac{H(D)}m
          \ge \Lambda-1.2+h\mathcal R+
                           \mathbb E G^*-o(1),                \tag{11}
$$
since $H(r)/m=.8+o(1)$ and the mean of (10) tends to
$(2-h)\mathcal R$ up to $o(1)$.

## 6. Comparing the second largest primes

For $0\le s\le\eta$ put $g_s(x)=\max(0,\min(x/3,s-x))$.
Use the two intervals
$$
               (l,r')=(.1442,.165),\quad (.165,.3999)
$$
and on each define $F(x)=\min(x-l,r'-x)$, taking $F=0$
elsewhere. For $v\in(l,r')$ let
$I_v=((l+v)/2,(r'+v)/2)$. For the large sizes set
$$
    c_*=(1-\eta)/2=.4279,\qquad
    F_+(x,b)=\max(0,\min(x-.4,(x+b)/2-c_*)).
$$
We have the pointwise bound
$$
 \begin{aligned}
 2(G^*+\mathbf1_E C)\ge {}&g_t(x)+g_t(y')+F(x)+F(y')\\
    &+F_+(x,b_1)+F_+(y',b_2)\\
    &-\sum_{(l,r')}\int_l^{r'}\mathbf1_{x,y'\in I_v}\,dv
    -O(1/m).
 \end{aligned}                                                \tag{12}
$$
First suppose both arguments are below $.4$. For both in
$[0,t]$ use concavity of $g_t$ there.
When $x\le t\le y'$, use $g_t(x)\le t-x$ and $F(y')\le y'-t$,
and likewise in reverse. When both arguments exceed $t$
but do not lie in the same interval, the absolute difference
bounds the right side. In the same interval, the set of $v$
with $x\in I_v$ has center $x$ and radius $F(x)$, up to
endpoints. Thus the integral is the overlap length for the
two such intervals. Their radii differ by at most $|x-y'|$,
so subtracting the overlap from the sum of radii leaves
at most $|x-y'|$.

For $x\ge .4>y'$ use $F_+(x,b_1)\le x-.4$ and
$g_t(y')+F(y')\le .4-y'$. The reverse case is identical.
Finally on $E$, putting $d=|x-y'|$, the left side is at
least, up to $O(1/m)$,
$$
 \max\{d,\min(x+y',2(b_1+b_2-2c_*)-d)\}
                  \ge\min(x+y',b_1+b_2-2c_*).
$$
This follows by inserting the estimate on $R_{\rm loc}$.
If both $F_+$ terms are positive, their sum is at most
the last expression up to $O(1/m)$ since $b_i\ge V_i-O(1/m)$.
If only the first is positive, the bound is at least
$\min(x+y',\max(x-y',b_1+y'-2c_*))$ up to the same error.
Averaging the entries of the maximum gives $(x+b_1)/2-c_*$,
which suffices. The other case is symmetric. This proves (12).

On $V_i\ge .4$ the ordered log sizes $(V_i,U_i)=(v,u)$
have limiting measure $dv\,du/(vu)$ on
$\mathcal T=\{.4\le v\le u,\ u+v\le 1\}$. Indeed no third
prime can have log size at least $.4$. Apply the twofold
factorial moment on boxes with the smaller prime first,
discarding the boundary as in
[the large-factor proof §§2–5](paired-intact-large-factor.md#2-counting-prescribed-large-factors).
Write
$$
     P_+=\iint_{\mathcal T}\frac{dv\,du}{vu},\qquad
     I_+=\iint_{\mathcal T}F_+(v,1-u)\frac{dv\,du}{vu}.
$$
Since $b_i\le .6$ on $E$, the cost
$\mathbb E[\mathbf1_E C]\le .6h P_++o(1)$, using just
the marginal distributions.

For $t=(\eta-h)_+$ the derivative of $g_s(x)$ in $s$ is
$\mathbf1_{3s/4<x<s}$ almost everywhere. For $0<s\le\eta$
these $x$ satisfy $1/x-1>5$, so $A_1(1/x-1)\le B_0(5)$.
Therefore
$$
          \int (g_\eta-g_t)f
             \le B_0(5)(\eta-t)\ln(4/3)
             \le h B_0(5)\ln(4/3).
$$
The passage from expectations to integrals is uniform
in $t$ by the Lipschitz dependence on $t$ and a finite
grid. Section 7 verifies that $B_0(5)\ln(4/3)+.6P_+<\mathcal R$,
so $h\mathcal R$ covers both costs. Combining (11) and (12)
gives, under (3),
$$
 \frac{H(D)}m \ge
 \Lambda-1.2+\int g_\eta f+\int F f+I_+
 -\frac12\sum_{(l,r')}\int_l^{r'}\Pr(V_1,V_2\in I_v)\,dv-o(1).
                                                               \tag{13}
$$
Without (3), omit only the $g_\eta$ integral, since $t=0$
throughout in this case.

### Counting pairs and triples of prime divisors

For each $I_v$ let $N_i$ count all distinct prime factors of
$W_i$ with normalized log size in $I_v$, omitting those
dividing $\Delta$. This omission affects the event in (13)
with probability $o(1)$ uniformly. Two distinct primes of
sizes $p,q$ at the two inputs impose one row class modulo
$pq$. They are coprime to the strides at these sizes. Equal
primes cannot occur across inputs after the omission.
Since $pq\le X^{.7998}$, summing the rounding errors
costs $O(X^{.7998+o(1)}/N)=o(1)$. Reciprocal prime summation
then gives
$$
            \mathbb E[N_1N_2]
                  =\ln^2((r'+v)/(l+v))+o(1).
$$
The restriction to different primes and the omission of
primes dividing $\Delta$ cost $o(1)$ also in this reciprocal
sum. The normalization of the log sizes cancels in each
ratio of endpoints.

We improve the probability bound by accounting for extra
prime factors in the same interval. For each ordered triple
of distinct primes counted above, two of log sizes $x,y'$
at one input and one of log size $u$ at the other, assign
weight
$$
                   \frac{(x+y')(1+u)}4.                       \tag{14}
$$
Count both choices of the input providing two primes. If
$s_i$ is the sum of log sizes at input $i$ in this count,
the sum of weights with two primes at the first input is
$(N_1-1)s_1(N_2+s_2)/2$. Both $N_i$ are bounded, and
$s_i\le 1+O(1/m)$. If $N_1N_2>0$, the total weight is at most
$$
 \frac{(N_1-1)(N_2+1)+(N_2-1)(N_1+1)}2+O(1/m)
                     =N_1N_2-1+O(1/m).
$$
Otherwise all weights vanish. Thus from $N_1N_2$ we may
subtract any subset of these weights and still bound
$\mathbf1_{N_1N_2>0}$ above up to $O(1/m)$.

On a fixed subinterval $[c,d]\subset[l,r']$ keep just the
triples with normalized log sizes in
$J=((l+d)/2,(r'+c)/2)$ and with their sum at most $.7999$.
Each such triple is counted for every $v\in[c,d]$.
Its three primes are distinct. Their product is at most
$X^{.7999}$, so the same argument with three congruences
gives the following limiting mean weight sum for **each**
choice of the doubled input,
$$
     I(c,d)=\iiint_{\substack{x,y',u\in J\\x+y'+u\le.7999}}
            \frac{(1/x+1/y')(1+1/u)}4\,dx\,dy'\,du .           \tag{15}
$$
Indeed the total rounding is $X^{.7999+o(1)}/N=o(1)$,
and box approximation and Mertens' theorem give the integral.
Thus in (13) we can subtract the cost
$$
       \frac12\sum_{(l,r')}\int_l^{r'}
                          \ln^2((r'+v)/(l+v))\,dv
$$
and add back $(d-c)I(c,d)$ on each of any fixed finite
collection of disjoint subintervals, ignoring common
endpoints. This uses both orientations of the triples
and the factor $1/2$ in (13).

## 7. Certified numerical bounds

Run the [integer checker](experiments/paired_intact_pair_entropy.py)
from the repository root with
```sh
python3 -B experiments/paired_intact_pair_entropy.py
```
It uses mesh $1/M$ for $M=10000$, scale $10^{14}$ and
$T=60$. All rounding is outward. Here are the inequalities
that certify the computation.

For $u=i/M\ge1$, $u'=(i+1)/M$, (8) puts the decrement
of $A_0$ between $A_0(u'-1)/(i+1)$ and $A_0(u-1)/i$.
For $B_0$ use the same denominators with respective
numerators
$$
        \max(0,B_0(u'-1)-A_0(u-1)),\qquad
                 B_0(u-1)-A_0(u'-1).
$$
Thus the arrays in the checker bound both functions by
induction. For the first integral of (9) use the lower
bounds at right endpoints, integrating the weight
$1/(1+u)^2$ exactly. For the second use the upper bounds
at left endpoints and the upper tail $B_0(T)/(1+T)$.
For a lower tail in the first integral, the finite series
in §5 gives, for $u\ge T$,
$$
       A_1(u)=\int_1^u A_0(u-v)\frac{dv}v
                \ge \frac1u\int_0^{T-1}A_0(v)\,dv.
$$
Hence we may add $\int_0^{T-1}A_0(v)\,dv/(2(T+1)^2)$
to the lower bound. The results are
$$
       \Lambda\ge1.45816849708661,\quad
       \mathcal R\ge .16576393533902,\quad
       B_0(5)\le .46329450597698.
$$
In particular $A_1(u)\le B_0(5)<.5$ for $u\ge5$.

On each $x$ cell use the lower bound on $B_0$ at the
rounded-up maximum of $1/x-1$ and subtract the upper
bound on $A_0$ at its rounded-down minimum. The positive
part bounds $A_1(1/x-1)$ below. Discard cells extending
below $1/(T+1)$. Multiply by the minimum of $g_\eta(x)/x$
or the minimum of $F$ divided by the upper endpoint.
For the subtracted log-square integral use the left
endpoint of each cell. Evaluate $\ln(b/a)$ from above
by the series for $2\operatorname{atanh}((b-a)/(b+a))$
through degree 21 plus the geometric majorant starting
with the degree 23 term.

For the triangle $\mathcal T$ take mesh $1/M'$ with $M'=5000$,
indexing cells by their lower endpoints $(i/M',j/M')$.
Use $2000\le i<2500,\ i\le j\le M'-i$ for the upper mass
bound with $1/(vu)$ evaluated at these endpoints. For
the lower gain bound use only full cells with $j>i$ and
$i+j+2\le M'$. Evaluate the density at the upper endpoints
and $F_+(v,1-u)$ at $v=i/M',u=(j+1)/M'$ for its minimum.
The mass bound and the log series above give
$$
 P_+\le .04680224971789,\qquad
 B_0(5)\ln(4/3)+.6P_+\le .16136287346576<\mathcal R.
$$

Finally in (15) take full subintervals of width $10/M$
in $v$, rounding $J$ inward to the mesh. Use full cells
of width $10/M$ for the first two variables and $1/M$
for the third, testing the sum constraint and evaluating
the decreasing integrand at right endpoints. The checker
uses prefix sums of the corresponding lower bounds on the
integral of $1+1/u$ in the third variable. All omitted cells
have nonnegative contribution. The resulting bounds are

| Quantity | Certified bound |
| --- | ---: |
| $\int g_\eta f$ | $\ge .00553126294659$ |
| $\int F f$ | $\ge .03761335889748$ |
| $I_+$ | $\ge .00121786514019$ |
| Subtracted cost from prime pairs | $\le .02198267576481$ |
| Added correction from triples | $\ge .00149556630317$ |

With $\Lambda-1.2$, these give a lower coefficient
$.27651261166264$ without the small-size integral and
$.28204387460923$ with it. Equations (11)–(15) now give
both bounds stated at the start.
