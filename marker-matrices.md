# Deleting one middle totient from the two-sample phase

The [two-sample test](marker-polynomials.md) uses a phase $U(n)$
of two actual blocks. Under rationality it must separate the
samples. Here we delete **one** input from both blocks. Rationality
would force the resulting phase to cancel almost as strongly as
possible on a two-dimensional grid. This tests the highly oscillatory
sum directly, including all the other middle entries.

## 1. The deletion and the bound

Use the parameters of [the test](marker-polynomials.md#1-two-samples-and-the-test)
with $Y=100L$, where $L=\ln X$. In particular
$$
 \begin{aligned}
 m&=\lfloor\log_2(X/(10L))\rfloor,\qquad M=2^m,\qquad
 d=\operatorname{lcm}(1,\ldots,\lfloor(\ln\ln L)/3\rfloor),\\
 a_j&=\varphi(j)/2,\qquad
 R_m(n)=\sum_{v=0}^{m-1}2^v a_{n-v},\qquad
 U(n)=e\left(\frac{R_m(n-d)-R_m(n)}M\right),
 \end{aligned}
$$
where $e(x)=\exp(2\pi i x)$. Put
$$
 D=2^{\lfloor (\log_2 X)/2\rfloor},\quad
 h=m+1+d-\log_2 D,\quad c=1-2^d.
$$
Then $d<h<m$ eventually. Delete the input $a_{n-h}$ wherever
it occurs, leaving
$$
                   V(n)=U(n)e(-c\varphi(n-h)/D).                \tag{1}
$$
Indeed its two weights in the numerator of $U$ were $2^{h-d}$
and $-2^h$. The remaining sum still has a coefficient of order $X$
on the normalized inputs $\varphi(j)/(2X)$.

Take row and column indices in
$$
           I_*=[\sqrt X,\sqrt X+\sqrt X/(5L^3)]\cap\mathbb Z,
                       \qquad n=ab+h .
$$
Thus $X\le n\le X+X/L^3$ for all $a,b\in I_*$. Take arbitrary
subsets $\mathcal A,\mathcal B$ of $I_*$ on which each value
of $\varphi$ occurs at most $X^{o(1)}$ times. For example the
indices may be primes. For $i=1,2$ put
$$
     E_i(a,b)=\mathbf1_{(a,b)=1}\mathbf1_{ab+h\in\mathcal E_i},
              \qquad E_0(a,b)=\mathbf1_{(a,b)=1}.
$$
On $E_i=1$ for $i=1,2$ the same public prime $p$ is absent
throughout the input list and divides $n+i$.

**Necessary condition for rationality.** If
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ is rational, then for every
fixed $0\le\delta<1/4$ and every integer $1\le |v|\le L^\delta$,
$$
   \left\|\big(E_i(a,b)V(ab+h)^v\big)_{a\in\mathcal A,b\in\mathcal B}\right\|_{\rm op}
                \le X^{1/4+\delta+o(1)}\qquad(i=0,1,2).           \tag{2}
$$
The norm is from Euclidean space to Euclidean space. The error
in the exponent can depend on the multiplicity bound. In
particular at $v=1$ one may take $\delta=0$.

**Unconditional version for one large frequency.** The same
bound holds unconditionally on replacing $V(ab+h)^v$ in (2) by
$$
 e\left(\frac{u\varphi(ab)}D\right)
 P\left(\left(\frac{\varphi(ab+j)}{2X}\right)_
                  {1\le j\le\lfloor5L\rfloor}\right)
$$
for any integer $u$ with $\gcd(u,D)=X^{o(1)}$ and any complex
polynomial $P$ bounded by one on the unit cube of total degree
$O(L^{1+\delta})$. The bound also holds with $P$ replaced by
$e(\sum_j \theta_j Z_j)$, where $Z_j=\varphi(ab+j)/(2X)$ and
the real coefficients have $\sum_j|\theta_j|=O(L^{1+\delta})$.
Thus one middle frequency of order $\sqrt X$ on the normalized
totients can be handled even with all these other coordinates
present. In the conditional test it is the remaining entries
after deleting this frequency that would have to cancel.

There are common choices of $\mathcal A,\mathcal B$ giving
$X^{1-o(1)}$ entries in each sample, as proved in Section 2.
The norm at $v=1$ is then at least $X^{1/4-o(1)}$ unconditionally,
by the length of a row. On these large sets (2) would imply
$$
 \left|\frac{\sum_{a,b}E_i(a,b)u_a w_b V(ab+h)}
                   {\sum_{a,b}E_i(a,b)}\right|
                  \le X^{-1/4+o(1)}                              \tag{3}
$$
for arbitrary complex weights $|u_a|,|w_b|\le1$, by Cauchy–Schwarz.
Thus even one choice giving a correlation above $X^{-1/4+\sigma}$
for some fixed $\sigma>0$ at unbounded scales proves irrationality.
We do not know such a lower bound.

The undeleted $U$ on samples $i=1,2$ admits the
[legal depths with odd current pairing](marker-polynomials.md#odd-pairing-and-legal-depths).
The deletion is an auxiliary test on their input, and (1) gives
the exact factor to restore.

## 2. Keeping large product samples

By [the elementary inverse estimate](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient)
we may discard at most
$$
          O(\sqrt X\exp(-L/(\ln L)^2))
$$
indices from $I_*$ and retain multiplicity $\exp(O(L/\ln L))$.
Indeed use a dyadic scale comparable to $\sqrt X$ in that estimate
and $u=L/(\ln L)^2$. Use all remaining indices on both axes.

Write $z=L/(\ln L)^3$, $W=\prod_{q\le z}q$, with $q$ denoting
primes. First require $a\equiv1\pmod{pW}$ and exclude $q\mid a$
for $z<q\le Y$, $q\ne p$. The number of choices before the discard is
at least
$$
       \sqrt X\exp(-O(z+(\ln L)^2)).
$$
Indeed the progression has modulus $pW=\exp(O(z))$, and expanding
the exclusions costs at most $2^{\pi(Y)}=X^{o(1)}$ rounding errors.
The density from the other primes is $\prod(1-1/q)$ over the stated
range. The discard above is negligible.

For each such $a$ take $b\equiv-h\pmod W$ and
$b\equiv-h-i\pmod p$. At each $z<q\le Y$ other than $p$
exclude the $J+d$ distinct classes of $b$ giving
$q\mid ab+h+j$ with $1-d\le j\le J=\lceil8\log_2 L\rceil$.
These are precisely the remaining conditions for $E_i$ apart
from coprimality. Again there are at least
$\sqrt X\exp(-O(z+(\ln L)^2))$ choices before discard.
This follows by the same expansion with
$(1+J+d)^{\pi(Y)}=X^{o(1)}$ rounding errors and product of
$1-(J+d)/q$ over the indicated primes. For each prime $q\mid a$
we have $q>Y$. Inserting $q\mid b$ divides that main term by $q$
with the same rounding bound. The sum of these reciprocals is
$O(L/(Y\ln Y))=o(1)$, by counting prime factors.
Thus imposing coprimality and applying the discard still leave
$X^{1/2-o(1)}$ choices of $b$ per retained $a$, as claimed.

## 3. Entrywise multipliers on the grid

For a matrix $B$ write $\|B\|_{\rm mult}$ for the least $C$
such that $\|B\circ A\|_{\rm op}\le C\|A\|_{\rm op}$ for all
matrices $A$ of the same dimensions, where $\circ$ is entrywise
multiplication. The multiplier norm is submultiplicative for this
product. We record four bounds.

1. A mask $\mathbf1_{ab\equiv u\pmod b_0}$ has multiplier norm
   at most $\tau(b_0)$, the number of divisors. Partition rows by
   $g=(a,b_0)$. If $g\mid u$, each row in this part selects one
   class of columns modulo $b_0/g$, since $a/g$ is a unit modulo
   $b_0/g$. Otherwise it selects none. Grouping equal selections
   gives a direct sum of submatrices with disjoint rows and columns,
   of norm at most $\|A\|_{\rm op}$. Sum over $g$.
2. Coprimality has multiplier norm $X^{o(1)}$. Expand its
   indicator as $\sum_{l\mid a,\ l\mid b}\mu(l)$. Against two
   unit vectors, the absolute bilinear form is at most
   $\|A\|_{\rm op}$ times the sum over $l$ of the products of
   the lengths of their restrictions to multiples of $l$.
   Cauchy–Schwarz bounds this sum by
   $\max_{a\in I_*}\tau(a)=X^{o(1)}$.
   The elementary bound $\tau(t)\ll_\nu t^\nu$ for every
   $\nu>0$ follows from $j+1\le q^{\nu j}$ for all large
   primes $q$, with a fixed factor for each smaller prime.
3. We have $\|E_i\|_{\rm mult}\le X^{o(1)}$. For $i=1,2$ expand
   the conditions on $n$ as in Section 2 in at most
   $(1+J+d)^{\pi(Y)}=X^{o(1)}$ classes of $ab$.
   Each modulus is at most the primorial through $Y$, hence
   $X^{O(1)}$. Apply the first two bounds.
4. A polynomial $G(ab)$ of degree $D_0$ bounded by $B_0$ on
   $[X,X+X/L^3]$ has multiplier norm $O((D_0+1)B_0\log X)$.
   Its variation there is $O((D_0+1)B_0)$ by partitioning at
   zeros of the real and imaginary derivatives. It suffices by
   summation by parts to bound prefix masks $ab\le t$.
   Order the columns increasingly and expand each row's prefix
   in the discrete Fourier basis on the $N$ columns. At frequency
   $j$ the normalized coefficient is uniformly
   $O(1/(1+\min(j,N-j)))$ for $0\le j<N$ by geometric summation.
   Each frequency gives a row factor times a unit column factor,
   so summing the bounds costs $O(\log(2N))$.

## 4. Smooth twists of the entire grid

Let $1\le j\le H_0$ with $H_0\le 5L$, and put
$$
                     Z_j=\varphi(ab+j)/(2X).
$$
For every polynomial $P$ in these variables of total degree
$O(L^{1+\delta})$, bounded by one on $[0,1]^{H_0}$, we claim
$$
               \|(P(Z))_{a,b}\|_{\rm mult}\le X^{\delta+o(1)}.
                                                                  \tag{4}
$$
Constants in the degree bound are fixed. We give the details
of transferring the [stopped divisor expansion](marker-polynomials.md#4-a-bound-for-changing-several-euler-factors)
to this norm.

Partition by $ab\bmod W$, costing $W=X^{o(1)}$ masks of the
first type in Section 3. For each class the initial point
$$
       x_j=\frac{ab+j}{2X}\prod_{q\le z,\ q\mid ab+j}(1-1/q)
$$
with the product fixed is affine in $ab$ and lies in $[0,0.6]$
throughout $[X,X+X/L^3]$ for that variable. For larger primes
$q\le 2X$ each nonempty class of coordinates
$j\equiv-ab\pmod q$ gives one residue condition on $ab$.

Apply equations (6)–(7) of the linked proof with
$\eta=L^{-\delta}/\ln L$. The argument applies unchanged for
$H_0\le5L$, since each class still has size
$O((\ln L)^3)$, and the product of the degree and $\eta$
is $O(L/\ln L)$. For $r\le1+L/\ln z$ distinct selected primes
of product $b_0$, the sum over all choices of their classes of
the uniform bounds on the mixed differences is at most
$$
       \exp(O(L/\ln L))\frac{(C L^{1+\delta}(\ln L)^4)^r}{b_0}.
$$
Stop each expansion branch when $b_0$ first exceeds $X$.
The number of selected primes is then at most $1+L/\ln z$
and $b_0\le2X^2$. Summing these bounds over prime sets, completed
or stopped, costs at most
$$
 \exp(O(L/\ln L))\sum_{0\le r\le1+L/\ln z}
           \frac{(C' L^{1+\delta}(\ln L)^5)^r}{r!}
                  \le X^{\delta+o(1)} ,
$$
using $\sum_{q\le2X}1/q=O(\ln L)$ and the factorial bound.

Each completed term is a polynomial in $ab$ on one residue
class modulo $b_0$. Its multiplier norm costs only an additional
$X^{o(1)}$ times its uniform bound by parts 1 and 4 of Section 3.
For a stopped term the remaining Euler factors can only shrink
the starting vector, so the mixed difference bound still
applies. There is at most one possible product $ab$ in the
specified class on our interval. The equal-product mask is a
partial permutation, of multiplier norm at most one. The value of
the term is the same at all entries with that product. These
bounds also allow the initial mask modulo $W$ and prove (4).

## 5. The Fourier matrix left by deletion

Under rationality the [tail identity](marker-polynomials.md#3-what-rationality-forces)
gives $U(n)=e((s_n-s_{n-d})/M)$ for all sufficiently large $X$,
where $s_l=\sum_{j\ge1}2^{-j}a_{l+j}$. We first deduce
$$
            \|(U(ab+h)^v)_{a,b}\|_{\rm mult}
                            \le X^{\delta+o(1)}.                 \tag{5}
$$
Truncate both tails at $\lceil4L\rceil$ terms. This costs
$O(|v|X2^{-4L}/M)=o(X^{-2})$ pointwise in the phase, and
uses only the coordinates of Section 4 since
$h-d>0$ and $h+\lceil4L\rceil<5L$ eventually. On the unit cube
the resulting linear expression inside $e$ has absolute value
at most $2|v|X/M\le40L^{1+\delta}$. Its exponential is
approximated by the Taylor polynomial through degree
$\lceil10^4 L^{1+\delta}\rceil$ with uniform error $o(X^{-2})$
by the integral remainder and the factorial bound. Apply (4)
to half the polynomial. A matrix of pointwise error $o(X^{-2})$
has negligible multiplier norm by bounding the sum of the norms
of the single-entry multipliers. This proves (5).

For coprime $a,b$ the factor deleted in (1) contributes the
matrix
$$
             F_{ab}=e(-vc\varphi(a)\varphi(b)/D).
$$
The full square matrix with entries $e(-vcxy/D)$ for
$0\le x,y<D$ has operator norm $\sqrt{D\gcd(v,D)}$.
Indeed $c$ is odd and the row inner products are $D$ for rows
congruent modulo $D/\gcd(v,D)$ and zero otherwise.
Each residue modulo $D$ occurs at most $X^{o(1)}$ times
among either list of totients, since their values are
$O(D)$ and the lists have the stated multiplicity bound.
Restricting the rows and columns and repeating them with those
multiplicities therefore gives
$$
                     \|F\|_{\rm op}\le X^{1/4+o(1)} .
$$
Now the matrix in (2) is exactly
$E_i\circ (U(ab+h)^v)_{a,b}\circ F$.
Section 3 and (5) give (2). For the unconditional version use
$u$ in place of $-vc$ in the Fourier matrix and (4) in place of
(5). The same Taylor argument with a sufficiently large degree
constant gives the linear phase version.

In particular, at $v=1$ on the large samples of Section 2
the matrix of the remaining phase must have rank
$X^{1/2-o(1)}$ under rationality, by dividing its squared
Frobenius norm by the upper bound on its squared operator norm.
The cancellation test concerns the actual undeleted entries
of the two blocks. The proof uses rationality to replace their
combined phase before deletion by a smooth forward expression.
No estimate in the reverse direction is established.

## 6. Many harmonics on the large samples

For averages we can go much further in $v$ at the cost of the
power saving in (3). Use the full sets remaining after the
discard in Section 2. There is an absolute constant $\kappa>0$
such that, with $T=\kappa\sqrt L$, rationality implies
$$
 \left|\frac{\sum_{a,b}E_i(a,b)u_a w_b V(ab+h)^v}
                   {\sum_{a,b}E_i(a,b)}\right|
       \le e^{-3T}
       \qquad(1\le|v|\le e^T,\ i=0,1,2) .                      \tag{6}
$$
Again the weights may be arbitrary of modulus at most one.
The argument below works unconditionally if $U(n)$ in (1) is
replaced by $e((s_n-s_{n-d})/M)$. It gives a single large
frequency against twists by the actual forward tails. Under
rationality the unweighted empirical distribution of $V$ on the
circle would have interval discrepancy $O(e^{-T})$ by the
Erdős–Turán inequality.

We sharpen the count in Section 2 first. Put $N_*=|I_*|$,
$M_i=pW$ for $i=1,2$ and $M_0=1$. Then
$$
           \sum_{a,b} E_i(a,b)\ge
                  \frac{N_*^2}{M_i}\exp(-O((\ln L)^2)).         \tag{7}
$$
For $i=1,2$ use all $a$ avoiding divisibility by primes through
$Y$ in place of the extra condition $a\equiv1\pmod{pW}$.
There are at least $N_*\exp(-O((\ln L)^2))$ of these by
the same inclusion-exclusion count. Use the two indicated
classes on $ab$ instead of $b$ and repeat the calculation
there, which gives at least
$(N_*/(pW))\exp(-O((\ln L)^2))$ columns per such remaining row.
For $i=0$ use the same rows and all columns coprime to the row
index, losing only $o(N_*)$ columns to its large primes and the
discard. This proves (7).

Truncate the tails in Section 5 at $\lceil10T\rceil$ terms
and the Euler factors at $Y_*=e^{6T}$. With $|v|\le e^T$ the
error in $U(ab+h)^v$ is
$$
            O(e^T L(2^{-10T}+L/Y_*))=o(e^{-4T})
$$
uniformly under rationality. The arguments are $ab+j$ for a
set $\mathcal J$ of at most $22T$ distinct positive offsets
$j\le 2L$. Fix the product residue $ab$ at all primes through
$z$, at $p$, and at all prime factors of the offsets in
$\mathcal J$. There are only $X^{o(1)}$ classes since the
product of the offsets is $\exp(O(T\ln L))$. At any remaining
prime $q$ through $Y_*$, the record is either blank or one
specified nonzero residue $ab\equiv-j\pmod q$.
Offsets coinciding modulo $q$ constitute a single choice,
carrying all the corresponding Euler factors.

Partition the remaining primes into bands numbered $l\ge0$
with
$$
                  6T/2^{l+1}<\ln q\le6T/2^l .
$$
The reciprocal sum in each band is bounded by an absolute
constant by dyadic summation with the prime counting bound.
In particular, writing $n_q$ for the number of nonblank choices,
$\sum 2n_q/q\le C_1 T$ per band for an absolute $C_1$.

Expand the truncated exponential as a function of the records
in **decreasing** order of the primes. At each prime write
evaluation as evaluation at a blank plus, for each nonblank
choice, its residue indicator times the difference of evaluation
there and at a blank. Along a branch call each prime giving a
difference selected. Stop the branch upon reaching
$m_l=\lceil C_2(l+1)T\rceil$ selected primes in any band $l$,
leaving unprocessed records at their actual values.
Take $C_2$ sufficiently large in terms of $C_1$ and then
$\kappa$ sufficiently small. Every selected product $b_0$
satisfies
$$
              \ln b_0\le\sum_{l\ge0}6T m_l/2^l
                         \le .01L .
$$
Each mixed difference of order $r$ is bounded by $2^r$ since
it is a signed sum of unit phases. For a given selected product
there are at most $\prod_{q\mid b_0} n_q$ lists of record choices.
As $2n_q\le q$, the sum of the bounds $2^r$ over all terms and
choices before the initial product partition is at most
$X^{.02+o(1)}$. Each list determines its expansion branch.

On a completed branch and one initial class the phase inside
each summand of the mixed difference is affine in $ab$ with
slope $O(e^T L/X)$, since the Euler factors are fixed. Thus
each summand has variation $O(e^T L)$, and the proof of
Section 3 part 4 applies. By the residue mask bounds, summing
all completed branches gives a multiplier norm at most
$X^{.02+o(1)}$, including all initial classes. Multiplication
against $E_i\circ F$ from Section 5 therefore gives operator
norm at most $X^{.27+o(1)}$, since $\gcd(v,D)\le e^T$.
By (7) the contribution to (6) is at most $X^{-.23+o(1)}$.

For the stopped branches use the pointwise bounds $2^r$,
which no longer require partitioning by the initial product
residue. For each specified list the count of pairs satisfying
its residue conditions and $E_i=1$ is at most
$$
                O\left(\frac{L N_*^2}{M_i b_0}+N_*\right).
$$
Indeed fix $a$ and retain only the class on $ab$ modulo $M_i$
from the sample conditions. When $i=1,2$, compatibility
requires $\gcd(a,M_i)\mid h$, since $p>h+2$ excludes
$p\mid a$ and $ab\equiv-h\pmod W$. This costs a factor
at most $h\le2L$. For $i=0$ there is no sample congruence.
At every prime of $b_0$ the prescribed residue is nonzero,
so $a$ must be a unit there. This gives at most one progression
of columns with step $b_0 M_i/\gcd(a,M_i)$.

The rounding costs sum to $X^{.52+o(1)}$.
For a stop in band $l$, summing the main weights $2^r/b_0$
over lists costs at most
$$
        \exp(C_1 l T)\frac{(C_1T)^{m_l}}{m_l!}
                      \le \exp(-6(l+1)T).
$$
Here we allowed all subsets of the earlier bands, exactly
$m_l$ primes from the current band and no later primes. The
last inequality holds by the choice of $C_2$. Summing and
using (7) absorbs both the factor $L$ and the loss
$\exp(O((\ln L)^2))$. Together with the completed terms and
the truncation error this proves (6).
