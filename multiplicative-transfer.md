# An explicit integral Laurent inverse on a linear interval

Let $[n]=\prod_p x_p^{v_p(n)}$, $a(n)=(\varphi(n)/2)[n]$ for
$n\ge3$, and
$$
                 A_{j,l}=a(l+j),\qquad
                 0\le j<d,\quad 3\le l\le C d .
$$
There is an absolute integer $C$ such that $A$ has a constructible
integer Laurent right inverse $U$ satisfying
$$
 U=\sum_{v\mid L} U_v [v]/[D],\qquad
 \ln D\le d^{1+o(1)},\qquad \ln L=O(d^2),\qquad
 \ln\sum_v\|U_v\|_1=O(d^2).                       \tag{1}
$$
Here $\|\cdot\|_1$ is the sum of absolute entries.
All used indices $v$ individually have $\ln v\le d^{1+o(1)}$.
All primes of $D$ are at most $d^{o(1)}$.
The same bounds hold if the first column index $3$ is replaced
by any fixed $B\ge3$, with $C$ depending on $B$. Section 3 gives
an elementary choice of $C$. Section 7 gives a smaller choice
$C=37\,584\,000\,000 B$ with a finite check.

Compared with the [quadratic interval construction](multiplicative-explicit.md),
this reduces the common multiple while increasing the bound on the
coefficient mass. The proof uses products of Hankel minors and polynomial division
to transfer rank information from one interval to a longer one.
Reversing the row order gives the Toeplitz formulation.
We introduce periodic factors so that powers of three retain odd
diagonal entries up to units at every stage of the construction.
This allows us to remove powers of two at the current dimension
and keep the common multiple within the quadratic bound. The bounds
in (1) still exceed the costs required for a contradiction to
rationality.

## 1. A transfer lemma for determinants of a sequence

Fix $B$. A size $s$ minor of a sequence $b$ through $Y$ will mean
$$
    \det(b(B+r_i+c_j))_{i,j=1}^s,\qquad
    r_i,c_j\ge0,\quad \max r_i+\max c_j\le Y-B .
$$
For a set of formal variables indexed by $U$ let
$\Delta_U=\prod_{i<j,\ i,j\in U}(z_j-z_i)$.
For every variable use the linear evaluation $z_j^k\mapsto b(B+k)$,
taking the product of the evaluations on monomials. Thus
$\Delta_U\prod_{j\in U} z_j^{c_j}$ evaluates to a minor with
consecutive row offsets. More generally a minor is the evaluation
of $\det(z_j^{r_i})\prod_j z_j^{c_j}$.

Suppose $1\le s\le T\le M$ and $t s\ge64T$. A product of $t$
size $s$ minors through $B+M$ is an integer combination of
products of sequence entries and minors through $B+8M$. In every
summand, using a total of $ts$ sequence factors counting a size
$r$ minor as $r$ factors, we obtain at least one of the following.

* There is a size $T$ minor.
* There are at least $t/3$ minors of size $s_0$, all through
  $B+T+s$, where $1\le s_0\le\lceil s/2\rceil$ can be prescribed.

In both alternatives the retained minors have consecutive row
offsets $0,\ldots,r-1$ for their respective sizes $r$.
The sum of absolute integer coefficients of this representation
is at most $\exp(10tsM)$.

To prove it, allocate a block $U$ of $s$ variables to each initial
minor. Divide its alternating determinant by $\Delta_U$ and expand
the quotient in monomials. This is integral by divisibility by
each pairwise difference. In each term of the resulting product
of Vandermondes times a monomial, the degree in each variable is
at most $M$ and the total degree is at most $tsM$.

Process one block at a time. Keep a separate set $W$ of processed
variables carrying the factor $\Delta_W$, initially empty. In
the active block let $U$ denote the variables still carrying
$\Delta_U$, including those already declared successful. All the
other factors apart from the designated Vandermondes are kept as
monomials. For each unprocessed $i\in U$ divide its current monomial
power $z_i^e$ by the monic polynomial
$$
                    \prod_{j\in W}(z_i-z_j).
$$
Use separate summands for the quotient times the divisor and
the remainder, expanding the quotient and remainder in monomials.

* For a remainder term, $i$ stays in $U$ and is declared successful.
  Its monomial exponent is now less than $|W|$.
* For a quotient term, move $i$ from $U$ to $W$. The divisor
  combines with $\Delta_W$ to give the enlarged Vandermonde up
  to sign. Expand the factors connecting $i$ to $U\setminus\{i\}$
  in the old $\Delta_U$. This leaves the required smaller
  Vandermonde on $U\setminus\{i\}$.

Before the next step, discard from $W$ any variable whose degree
including its Vandermonde degree has reached $5M$. Expand the
connecting factors as above and retain that variable as a
monomial. Stop immediately if $W$ ever has size $T$, before any
discards. Its Vandermonde then gives the first alternative, on
expanding all factors outside $W$. Otherwise finish the block,
leaving the Vandermonde on its successful variables, and continue
with the next block.

Here are details verifying the degree limits. Unprocessed variables
have degree at most $M$ including their Vandermonde, since expansion
of connecting factors does not increase that degree. A successful
variable immediately has degree at most $T+s$ and this never
increases. An existing member of $W$ gains at most $M$ in monomial
exponent in a division, by homogeneity, and at most one in
Vandermonde degree. The incoming member has degree at most $M$
since its degree in the quotient is reduced by $|W|$. Thus all
degrees stay at most $8M$. A discarded variable retains monomial
exponent at least $5M-T\ge4M$ forever. Total degree is preserved
in each branch, so there are at most $ts/4$ discards. If the
first alternative never occurs there are consequently at least
$3ts/4-T$ successes. At least $t/3$ blocks have $s_0$ or more
successes, since any other block has fewer than $s/2$ when
$s$ is odd and at most $s/2$ in all cases. Keep $\Delta$ on
$s_0$ of the successes in each such block, expanding the other
factors. Evaluation gives the second alternative.

To bound the initial quotient on each block take $|z_j|=1+j/s$
for $1\le j\le s$. On this torus
$$
       |\Delta_U|\ge\prod_{k=1}^{s-1}(k/s)^{s-k}
                \ge (s!/s^s)^s\ge\exp(-s^2).
$$
The numerator has absolute value at most $s!2^{sM}$.
Fourier coefficient extraction bounds every coefficient of the
quotient by $\exp(3sM)$, since the radii are at least one.
There are at most $(M+1)^s$ coefficients, so the initial
cost over all blocks is at most $\exp(4tsM)$.
For each later division the quotient is the
polynomial part in $z_i$ of
$$
 z_i^{e-|W|}\prod_{j\in W}(1-z_j/z_i)^{-1}.
$$
Its coefficient sum is $\binom{e}{|W|}\le2^M$, with the
binomial understood as zero when $e<|W|$. The remainder has
coefficient sum at most $1+2^{2M}$ by subtraction. Including
the connecting factors on the quotient branch, a division costs
at most $1+2^{2M+1}\le2^{4M}$. Each discard costs at most $2^M$.
There are at most $ts$ divisions and $ts$ discards along any
branch. The final expansions cost at most $2^{tsM}$ since at
most $tsM$ difference factors remain. Multiplying the bounds
gives the stated estimate.

## 2. A prime step

Fix a rational prime $\ell$. We construct a right inverse with
coefficients in $\mathbb Z_{(\ell)}$, the ring of rationals whose
denominators are prime to $\ell$, with a bound on a common scalar
denominator. The final step combines finitely many such identities.

For odd $\ell$ take the increasing primes $p_i\ge17$ with
$p_i\not\equiv0,1\pmod\ell$, starting at $i=0$. For $\ell=2$
take all the increasing primes from $17$ onwards. For every prime
$p$ used, adjoin a separate formal variable $z_p$ subject to
$$
                        1+z_p+\cdots+z_p^{p-1}=0.
$$
These variables are independent of the Laurent variables $x_p$
and the temporary variables of Section 1. We have $z_p^p=1$,
and $1-z_p^a$ is a unit for $p\nmid a$. Indeed $p$ is invertible
in $\mathbb Z_{(\ell)}$ and for $w=z_p^a$,
$$
               (1-w)\sum_{b=0}^{p-1}(p-1-b)w^b=p .
$$
The monomials of separate degrees $0,\ldots,p-2$ form a basis over
the original coefficient ring by monic division.

For a tuple $\gamma=(\gamma_q)_{q=p_j,\ j<i}$ of nonzero residues
modulo their respective primes put
$$
        a_i^\gamma(n)=a(n)\prod_{j<i}(1-z_{p_j}^{\gamma_{p_j}n}),
                 \qquad n\ge B .
$$
Thus $a_0=a$. For $p=p_i$, multiplication of the tuple by $p$
is coordinatewise and invertible. The totient formula gives
$$
       a_i^\gamma(pn)=x_p h_p(n)a_i^{p\gamma}(n),\qquad
       h_p(n)=p-1+\mathbf1_{p\mid n}.                           \tag{2}
$$

Write $d'\ge2$ for the current dimension, and set
$$
   s=\lceil8d'/p\rceil,\quad s_0=\lceil s/2\rceil,\quad
   r=\lceil s_0/2\rceil=\lceil2d'/p\rceil,\qquad
   T=4pd',\quad t=\lceil64T/s\rceil.
$$
Take $N\ge4 Bp^3d'$. Fix one tuple $(\gamma,c)$ at level
$i+1$ and put $b=a_{i+1}^{(\gamma,c)}$.
For a positive integer $u$ take a product of $ut$ size $s$ minors
of $b$ through $\lfloor N/8\rfloor$. After multiplication by
$(p-1)^{uts}$, it expands into terms each containing at least
$up$ size $d'$ minors at level $i$, through $N$, **all with one
common tuple within that term**. This tuple can be any one of
$$
                 \gamma,\qquad p^{-1}\gamma,\qquad p^{-2}\gamma.
                                                                  \tag{3}
$$
Apart from the scalar factors and powers of the $z_q$, the only
multipliers introduced are the unselected sequence entries
through $N$ and inverse powers of $x_p$ of order at most $2uts$.

To see this, apply Section 1 with $M=\lfloor N/8\rfloor-B\ge T$
to each of the $u$ batches of $t$ minors. In the first alternative
expand the size $T$ minor along its row classes modulo $p$.
The factors $1-z_p^{cn}$ are constant in each column of a class.
Taking these out and splitting by Laplace gives at least
$T/d'-p=3p$ size $d'$ minors of $a_i^\gamma$.

In the second alternative there are at least $t/3$ size $s_0$
minors through $B+T+s$. Write $f(n)=h_p(n)a_i^\gamma(n)$.
For each of these minors use
$$
                    (p-1)b(n)=(1-z_p^{cn}) f(n),
$$
since at $p\mid n$ both sides vanish. For $n=B+v+w$ the factor
$z_p^{cn}$ separates into a row and a column factor. Expand by
multilinearity in the rows, then by Laplace along the two types.
Each term contains a minor of $f$ of size at least $r$, which we
split further to keep exactly $r$. The factor $(p-1)^{ts}$ per
batch suffices, since at most $ts$ entries are selected.

Collect the resulting size $r$ minors into disjoint sets of $p$.
For each set form one size $pr$ determinant with entries
$$
 \begin{aligned}
  \mathbf1_{p\mid m}a_i^{p^{-1}\gamma}(m)
     &=x_p^{-1}a_i^{p^{-2}\gamma}(pm)-(p-1)a_i^{p^{-1}\gamma}(m),\\
  m&=p(B+v_{\alpha,j}+w_{\beta,k})+\alpha-\beta,
                                  \qquad 0\le\alpha,\beta<p .
 \end{aligned}                                                  \tag{4}
$$
Here $v_{\alpha,j},w_{\alpha,k}$ are the offsets in minor
$\alpha$. Equality follows from (2). The determinant on the left
is block diagonal, equal to $x_p^{pr}$ times the product of
the prescribed minors of $f$, again by (2). Even in off-diagonal
blocks $B\le m$ and $pm\le p^2(B+2T+2s+1)\le N$, since
$s\le d'$ and $8+B/34+3/17\le4B$.

Expand the right side by row types and Laplace along those types.
Each type gives minors for one of the last two tuples in (3),
since $m$ and $pm$ split as sums of row and column offsets with
minimum at least $B$. For $v+w=pr\ge2d'$ the number of complete
size $d'$ minors from this determinant is at least
$$
                \lfloor v/d'\rfloor+\lfloor w/d'\rfloor
                                      \ge pr/(3d').
$$
For $pr<3d'$ this follows from the presence of a complete group,
and for $pr\ge3d'$ use $pr/d'-2$. There are at least
$\lfloor t/(3p)\rfloor\ge t/(4p)$ sets, since $t\ge12p$.
Thus the number of size $d'$ minors in this alternative is at least
$$
                      tr/(12d')\ge ts/(48d')>5p .
$$

Each batch gives at least $3p$ minors among the three choices in
(3). Across all batches, pigeonhole gives $up$ with one common
tuple. The total number of sequence factors remains $uts$, counting
a size $j$ minor as $j$ factors. Division by $x_p^{pr}$ and the
row factors from (4) together cost at most $2pr$ inverse powers
per set. The transfer from Section 1 costs $\exp(O(utsN))$ in
absolute coefficient sum. All other expansions and scalars cost
$\exp(O(uts(\ln N+i+1)))$, including substitution of the unselected
sequence entries. Indeed each such entry has mass at most
$2^{i+1}pN$, taking an unreduced power of any $z_q$ as a single
monomial. The determinant expansions cost at most $(ts)!$ per
batch up to a fixed power, and $ts\le257pd'\le N$.

## 3. Iterating the prime step

Use
$$
   d_0=d,\quad d_{i+1}=\lceil 8d_i/p_i\rceil,\qquad
   N_i=\lfloor Cd/1024^i\rfloor,\qquad
   k_0=1,\quad k_{i+1}=t_i\lceil k_i/p_i\rceil ,
$$
where $t_i$ is the value of $t$ in Section 2 with $d'=d_i$,
$p=p_i$. Stop at the first $m$ with $d_m=1$. Until then the
dimensions strictly decrease. Uniformly in $\ell$ we have
$$
                 p_i\le K(i+1)2^i,\qquad K=2688.                \tag{5}
$$
For odd $\ell$ the [elementary prime bound](odd-interpolation.md#3-an-elementary-uniform-bound-for-the-primes)
gives $6(j+1)2^j$ for the next admissible prime after $j$ such
primes starting at two. At most six primes precede $17$.
Taking $j\le i+6$ gives (5) since $6\cdot7\cdot2^6=2688$.
For $\ell=2$ Bertrand's postulate gives $p_i\le17\cdot2^i$.

Since a ceiling greater than one is at most twice its argument,
$$
              d_i\le16^i d/\prod_{j<i}p_j\le16^i d/i!
                                 \qquad(i<m).
$$
Consequently $m=O(\ln(d+2)/\ln\ln(d+3))$, all $p_i$ used are
$d^{o(1)}$, and one $C$ for fixed $B$ ensures $N_i\ge4Bp_i^3d_i$
at every nonterminal stage. For example take
$$
 C=\left\lceil 4 B K^3\max_{0\le i\le 2^{20}}
               \frac{131072^i(i+1)^3}{i!}\right\rceil .         \tag{6}
$$
The ratio of consecutive terms inside this maximum is at most
$2^{20}/(i+1)$, so the displayed maximum suffices for all $i$.
The bound (6) is very large. It also ensures $N_m\ge3B$, since
for $m>0$ we have $N_m=\lfloor N_{m-1}/1024\rfloor$ and
$N_{m-1}\ge8B\cdot17^3$. From $t_i d_{i+1}\le257p_i d_i$
we have
$$
     k_{i+1} d_{i+1}\le257(k_i+p_i)d_i,\qquad
                k_i d_i=O(257^i d)\le d^{1+o(1)},              \tag{7}
$$
using the uniform bound on $\sum_i p_i/257^i$ from (5).

At level $i$ we represent one as a sum of coefficient multiples
of products of $k_i$ size $d_i$ minors through $N_i$ of
$a_i^\gamma$, with one common tuple per term. At level $m$ use
$k_m$ copies of $a_m^\gamma(Q)$ with any fixed tuple and divide
by their product. For odd $\ell$ take $Q$ to be the least power
of two at least $B$. For $\ell=2$ use the least power of three
at least $B$. In both cases $Q\le3B$, $\varphi(Q)/2$ is prime to
$\ell$, and the twist factors are units by Section 2.

For the step from $i+1$ to $i$, apply Section 2 to each product
with $u=\lceil k_i/p_i\rceil$. This is possible since
$N_{i+1}\le\lfloor N_i/8\rfloor$. Keep $k_i$ minors of the same
tuple and expand the remaining factors. This represents the scalar
$(p_i-1)^{k_{i+1}d_{i+1}}$.
Divide out its part prime to $\ell$ to obtain a representation
$R_i$ of $\ell^{e_i}$ with
$$
                e_i=k_{i+1}d_{i+1}v_\ell(p_i-1).
$$
If $\ell$ is odd this already represents one by the choice of
$p_i$. For $\ell=2$ we now remove this power before passing
to the next dimension.

## 4. Removing powers of two locally

Choose any tuple $\eta$ at level $i$. Let $P_i$ be the least power
of three at least $12d_i+3B$ and form
$$
       H_{uv}=a_i^\eta(P_i+6(u-v)),\qquad 0\le u,v<d_i .
$$
This is a minor matrix through $N_i$ with offsets
$P_i-6(d_i-1)-B+6u$ and $6(d_i-1-v)$. All arguments are odd
multiples of three in $(P_i/3,3P_i)$. At an odd multiple of
three the half-totient is odd exactly at powers of three. Thus
we can write
$$
   H=\alpha_i[P_i](I+2E),\qquad
   \alpha_i=\frac{\varphi(P_i)}2
                \prod_{j<i}(1-z_{p_j}^{\eta_{p_j}P_i})
$$
with $\alpha_i$ a unit of the auxiliary ring over
$\mathbb Z_{(2)}$. The diagonal of $E$ is zero and its other
entries have only odd scalar denominators.

Put $F(t)=\det(I+tE)^{k_i}$. Truncate the formal reciprocal
$1/F(t)$ at degrees below $e_i$ to obtain $G(t)$ and write
$$
                     F(t)G(t)=1+t^{e_i}J(t) .
$$
Then
$$
              1=G(2)(\alpha_i[P_i])^{-k_i d_i}(\det H)^{k_i}
                                             -J(2)R_i .       \tag{8}
$$
The first term contains the required $k_i$ minors with a common
tuple. The second has the same property from $R_i$, and uses the
previous representation only linearly. This completes the descent
to one size $d$ minor per term at level zero.

## 5. A right multiplier and its costs

To replace a size $d$ minor by a right multiplier for that minor
times $I_d$, let $r_i,c_j$ be its offsets and take
$$
   F=\det(y_j^{r_i})\prod_j y_j^{c_j},\qquad
   F_j=F\prod_{k\ne j}(x-y_k)/(y_j-y_k).
$$
These $F_j$ are integral polynomials by alternation, of degree at
most $Cd-B-d+1$ in $y_j$ and $Cd-B$ in each other $y_k$.
By Lagrange interpolation $\sum_j y_j^t F_j=x^t F$ for $0\le t<d$.
With $L_k(y_k^h)=a(B+h)$ apply all $L_k$ to this identity.
The coefficient of $x^v$ in
$\sum_j (\prod_{k\ne j}L_k)[y_j^s]F_j$ is the entry at row
$B+s$ and column $v$ of the required multiplier. The coefficient
mass costs $\exp(O(d\ln(Cd)))$ by synthetic division, since
each linear division costs at most $Cd+1$ in coefficient sum.
This gives a right inverse over the auxiliary coefficient ring.

We record the uniform costs before reducing the powers of the $z_p$.
A term of degree $j$ in $FG$ or $G$ of Section 4 uses $j$ entries
of $E$ before simplification and $j\le e_i+k_i d_i$.
Each entry uses at most one index through $N_i$ and at most one
inverse $[P_i]^{-1}$. From (5) and (7), at stage $i<m$ the count
of additional positive indices through $N_i$, and also of inverse
factors, is at most
$$
    O(k_{i+1}d_{i+1}+k_i d_i+e_i)=O((i+1)257^{i+1}d).
$$
The inverse factors are $[P_i]^{-1}$ and $x_{p_i}^{-1}$, with
$[Q]^{-1}$ also used $k_m$ times at the starting stage. These
counts sum to $d^{1+o(1)}$. All individual numerator indices
therefore have logs at most $d^{1+o(1)}$.
Each prime inverted is at most $d^{o(1)}$, and even the combined
exponent at one prime is at most $d^{1+o(1)}$.

For scalar costs, $\alpha_i^{-1}$ has an expression of denominator
dividing $(\varphi(P_i)/2)\prod_{j<i}p_j$ and numerator coefficient
mass of log $O(\ln(d+2)+(i+1)^2)$ by Section 2. The same bounds
hold for $E$ using evenness of the off-diagonal half-totients,
and for the starting scalar with $Q$ in place of $P_i$.
The degree $j$ coefficient of $F$ from Section 4 expands into
at most $(k_i d_i)^{2j}$ products of $j$ entries of $E$, by
viewing $F$ as a determinant of a block diagonal matrix and
expanding in principal minors. For $G$ and $FG$ an extra factor
$2^{O(j+1)}$ suffices by counting compositions.
At each nonterminal stage a common scalar denominator is obtained
by taking the part of $p_i-1$ prime to $\ell$, multiplied by the
indicated denominator for $\alpha_i^{-1}$ if $\ell=2$, and
raising the product to
$2(k_i d_i+e_i+k_{i+1}d_{i+1})$. Also use the denominator for the
starting scalar to the power $k_m$. Clearing all these denominators
costs $d^{1+o(1)}$ in log denominator and additional log
coefficient mass. The costs of Section 2 summed over the stages
are
$$
  O\left(\sum_{i<m} k_{i+1}d_{i+1}N_i\right)+d^{1+o(1)}
             =O\left(d^2\sum_{i\ge0}(257/1024)^i\right)
                      +d^{1+o(1)}=O(d^2)
$$
in logarithms, by (7).

## 6. Descent to integer coefficients

After clearing scalar denominators the multiplier gives
$q_\ell I_d$ for an integer $q_\ell$ prime to $\ell$ with
$\ln q_\ell\le d^{1+o(1)}$. Project its coefficients onto the
constant basis coordinate in the $z_p$. This commutes with $A$
since $a_0=a$ has no such variables, and fixes $q_\ell$.
The projection sends any monomial in the $z_p$ to $0$ or $\pm1$
by reduction modulo their orders and the defining monic relations.
Thus the coefficient bound survives.

Use the construction first for $\ell=2$, then for each prime
$\ell$ dividing $q_2$. These primes belong to the union of
$\{3\}$, the first construction's $p_i$, and prime divisors of
its $p_i-1$, so there are only $d^{o(1)}$ of them by (5).
The gcd of the resulting integers $q_\ell$ is one. Iterated
integer Bézout combines the multipliers into an integral Laurent
right inverse, increasing the log coefficient mass by at most
$d^{1+o(1)}$ since each two-integer step uses coefficients bounded
by the larger input.

Take $D$ to clear the inverse powers of the Laurent variables
using the maximum exponent required at each prime. Section 5 gives
$\ln D\le d^{1+o(1)}$, and the individual log index bound survives.
Taking the maximum $m$ over all constructions, the numerator indices
after this clearing all divide
$$
           L=D\prod_{i=0}^{m}
          \operatorname{lcm}(1,\ldots,N_i)^{
                  \lceil C_1(i+1)257^{i+1}d\rceil}
$$
for a fixed $C_1$ by the stage counts, including the at most $d$
indices through $N_0$ in the final interpolation. Chebyshev's bound
for the least common multiple gives
$$
       \ln L\le\ln D+O\left(\sum_{i=0}^{m}(i+1)257^{i+1}d\,N_i\right)
                                             =O(d^2).
$$
This proves (1).

## 7. A smaller width constant

The proof above does not require a computation. To reduce the
width constant, keep all its primes and dimensions and set
$$
      h=2^{17},\qquad W_i=8^i128^{\max(i-h,0)},\qquad
      N_i=\lfloor Cd/W_i\rfloor.
$$
Every successive width still falls by a factor of at least eight
up to rounding. Also $W_i\ge1024^i/128^h$, so both cost sums
remain $O(d^2)$ with larger implied constants.

For $b=17/9$ the inequality
$d_{i+1}-b\le(8/p_i)(d_i-b)$ follows from $p_i\ge17$.
When $i<m$ we have $d_i\ge2$ and $d_i\le18(d_i-b)$, giving
$$
                 d_i\le 18\cdot8^i d/\prod_{j<i}p_j .
$$
Consequently $C=4B\cdot18\cdot522\,000\,000$ ensures
$N_i\ge4Bp_i^3d_i$ once we check
$$
   128^{\max(i-h,0)}\frac{64^i p_i^3}{\prod_{j<i}p_j}
                                         \le522\,000\,000 .    \tag{9}
$$
For $i\ge1024$ the left side is bounded by
$$
          128^{\max(i-h,0)}K^3(i+1)^3\frac{256^i}{i!}
$$
using (5) and $p_j\ge2(j+1)$. At $i=1024$ this is less than
one by $i!\ge(i/e)^i$ and $e<3$. It decreases thereafter since
its consecutive ratio is
$256(1+1/(i+1))^3/(i+1)$, with an extra factor $128$ from
$i=h$ onwards.

For $0\le i<1024$ the following finite check of (9) passed.
The list for $\ell=2$ also covers all $\ell>30000$, since no
prime in the tested interval is then zero or one modulo $\ell$.
The calls to `next` verify that the interval suffices in each case.

```python
from math import isqrt

q = [n for n in range(2, 30001)
     if all(n % j for j in range(2, isqrt(n) + 1))]
for ell in q:
    r = 1
    pp = (p for p in q if p >= 17 and (ell == 2 or p % ell > 1))
    for i in range(1024):
        p = next(pp)
        assert p**3 * 64**i <= 522000000 * r
        r *= p
```
