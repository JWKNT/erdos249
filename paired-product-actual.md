# Unconditional even–odd discrepancies of the short lists

The [product estimate](paired-product-discrepancy.md) gives large
alternating sums of the omitted phases and an alternative for the
observed phases. Here we obtain large alternating sums of the **observed
first harmonic** unconditionally. We vary the auxiliary prime while
keeping the original strict pair, its two signs and its odd pairing.

## 1. Statement

Keep $X,m,P,\Pi,G,N,L$ and the interval $I$ of consecutive exponents
$t=3n-3+j$ from the [disjoint lists](paired-disjoint.md#1-the-statistic).
Use any allowed gap, with no further condition on primes dividing
its shifts. Put $B=\ln m$ and
$$
       b=12\prod_{5\le p\le P}p,\qquad
       3\le K\le 3+\lceil m^{10^{-8}}\rceil,\qquad D=m^K ,
$$
where $K$ is an integer. Take $p_*$ uniformly among the primes in
$[D,2D]$ not dividing $G+s$ for any $|s|\le3m$. Set $H=bp_*/3$.

* At $K=3$ these are exactly the auxiliary primes and steps of the
  disjoint construction.
* The larger values of $K$ extend the auxiliary prime range.
  The other parameters, including the sieve cutoff and the length
  of each list, are unchanged. We still have $D=X^{o(1)}$ and
  $H=X^{.1/\ln 2+o(1)}$. The same argument with $p_*$ gives
  disjointness. The prime number theorem gives $\asymp D/\ln D$
  admissible primes, since $\prod_{|s|\le3m}|G+s|$ has logarithm
  $O(m^2)$.

Write $e(x)=\exp(2\pi i x)$ and $A_t(r)=e(D_L(2r;n,j))$ with this
choice of $H$. **At every sufficiently large scale**, for at least
a fraction $D^{-.143}$ of pairs $(t,p_*)$, sampled independently
and uniformly, some even $R\le D^{.0751}$ satisfies
$$
               \left|\sum_{r=N}^{N+R-1}(-1)^r A_t(r)\right|
                       \ge D^{1/240}.                               \tag{1}
$$
In fact three even lengths fixed in advance suffice. At $K=3$ the
lower bound is $m^{1/80}$ and the fraction is at least $m^{-.429}$.
At $K=\lceil m^{10^{-8}}\rceil$ the lower bound grows faster than
every polynomial in $m$. The bounds are still $X^{o(1)}$ and compatible
with rationality. The [smooth-class upper bound](paired-smooth-means.md)
under rationality applies also to these steps, since the expansion
only needs the same list bounds, small-prime divisibility and $NH=o(X)$.

The proof uses a single sequence independent of the auxiliary prime.
Small even–odd sums would constrain correlations of that sequence
with products of functions at three translates. Applying the constraint
three times lets us use one entering slot, where divisibility at a
product of $K$ primes gives an incompatible correlation.

## 2. One sequence for all the steps

Write $V$ for the same proper-divisor function as in the disjoint test.
For an integer $a$ define
$$
 Z(a)=\sum_{l=1}^{L}2^{-l}\big(V(a+G+l)-V(a+l)\big).
$$
Fix an integer $t\in[2.57X,2.58X]$, to be chosen more precisely below.
Take $T=\lfloor X^{.1}\rfloor$ and write $j$ for a new integer index.
Set
$$
 z_j=e(Z(t+bj)),\qquad z'_j=e(Z(t+1+bj)),\qquad a_j=t+bj+L+1.
$$
Only indices near $0\le j<T$ will be needed. Extend the two sequences
arbitrarily with modulus one wherever the formulas are not defined.
Doubling and dropping one integer slot gives
$$
       z'_j\bar z_j^2=w(j):=
           e\left(2^{-L}(V(a_j+G)-V(a_j))\right).               \tag{2}
$$

In this proof $p$ denotes a random admissible auxiliary prime $p_*$,
independent of $j$ uniform in $[0,T)$. For functions bounded in
modulus by one put
$$
 S_R(f,g)(j,p)=\sum_{r=0}^{R-1}(-1)^r f(j+2rp)g(j+(2r+1)p).
$$
For $s=t+b(j-2Np)$ the sum $S_R(z,\bar z)$ is the conjugate of the
sum in (1) at $s$, up to $(-1)^N$. Indeed $3H=bp$ and the two
arguments of $Z$ for the $r$th term are $s+2(N+r)bp$ and
$s+(2(N+r)+1)bp$. Replacing $z$ by $z'$ gives the test at $s+1$.
All these exponents are in $I$ for large scales since
$b(T+4ND)=o(X)$.

## 3. Correlation at the entering slot

We construct, for $\gg X/K$ different $t$ in the indicated interval,
a function $|\psi(j)|\le1$ such that
$$
                  |\mathbb E_j \psi(j)w(j)|\ge D^{-10^{-6}}.    \tag{3}
$$
Put $Y=X2^{-L}=m^{1+o(1)}$, so $Y/m\to\infty$.
The factor $F=F_P(a_j)=\prod_{p\le P,\ p\mid a_j}(1-1/p)$ is fixed
on each class of $t\bmod\Pi$ independently of $j$. A positive
proportion of the classes have $F\ge1/4$, since its mean is
$\prod_{p\le P}(1-1/p^2)\ge1/2$. Fix one such class.

Take primes $q$ in $[5.145FY,5.155FY]$ avoiding $G$.
There are $\gg Y/B$ by the prime number theorem and the bound
$O(m/B)$ for the number excluded, uniformly for $1/4\le F\le1$.
Split this interval into $K$ equal pieces. Use a piece with
$\gg Y/(KB)$ primes and let $\mathcal Q$ be its retained primes.
Take all $t$ in the class for which $2\xi=2tF2^{-L}$ belongs to that
piece. The resulting interval of $t$ has length $\gg X/K$ inside
$[2.57X,2.58X]$, giving the desired count after summing over the
classes since $\Pi=X^{.1/\ln2+o(1)}$. We have
$$
 m<q<m^2,\quad
     1\ge\lambda:=\sum_{q\in\mathcal Q}1/q\gg1/(KB),\qquad
 |e(-\xi/q)-1|\ge 2\cos(.01/K).                                  \tag{4}
$$
Indeed $|2\xi/q-1|\le .01/(5.145K)$.

For each $q\in\mathcal Q$ let $\gamma_q$ be a unit complex number
making $\gamma_q(e(-\xi/q)-1)$ positive real. Define
$$
 \Phi(j)=\sum_{\substack{S\subseteq\mathcal Q\\|S|=K}}
    \prod_{q\in S}\gamma_q(\mathbf1_{q\mid a_j}-1/q),\qquad
 Z_j^*=\sum_{q\in\mathcal Q}\mathbf1_{q\mid a_j}.
$$
Put $J=\lceil KB\rceil$ and $\psi=\Phi\mathbf1_{Z_j^*\le J}/(1+J)^K$.
Then $|\psi|\le1$ since $|\Phi|\le(1+Z_j^*)^K$.
The mean absolute cost of this truncation, even before division,
is $D^{-\omega(1)}$. Indeed the Chinese remainder theorem gives
$$
       \mathbb E_j\binom{Z_j^*}{J}
                \le \lambda^J/J!+m^{2J}/T=D^{-\omega(1)},
$$
and $|\Phi|\le (1+m^2)^K$. Here $KB^2=o(m)$ and $\ln J\to\infty$.

We give the correlation calculation as in the
[entering-slot estimate](paired-spectral-growth.md#6-a-forced-correlation-at-the-entering-slot).
For any set $S_0\subseteq\mathcal Q$ of size at most $K$ write
$d=\prod_{q\in S_0}q\le m^{2K}$. Its divisibility event $d\mid a_j$
has probability $1/d+O(1/T)$ and
$$
       \mathbb E_j[w(j)\mid d\mid a_j]
                          =\prod_{q\in S_0}e(-\xi/q)+o(1)          \tag{5}
$$
uniformly. No selected prime can then divide $a_j+G$.
Every other prime $l>P$ hits either specified argument with
probability at most $1/l+O(d/T)$ on this progression, since
$(l,bd)=1$. Thus further primes up to $20Y$ occur with probability
$O(B^{-1/2}+Yd/T)=o(1)$ by the prime counting upper bound and
$\ln(Y/P)=O(\sqrt B)$. Above $20Y$ the mean of $Y$ times the
total reciprocal contribution is
$O(1/B+YBd/T)=o(1)$ by summing over primes through $4X$.

Now use
$$
 V(a)=aF_P(a)\left(1-\prod_{l>P,\ l\mid a}(1-1/l)\right)
                                    -\mathbf1_{(a,\Pi)=1}
$$
with products over primes. The unit terms cost $O(2^{-L})$ and
discarding the large primes costs $o(1)$ in mean. In the absence
of other smaller primes, linearizing the product on the forced
primes costs $O(K^2/Y)=o(1)$ in the exponent, and replacing
$a_j$ by $t$ in the resulting prefactor costs
$O(K(bT+m)/X)=o(1)$. This proves (5).

For each $S$ of size $K$ expand the product in $\Phi$ over all
subsets $S_0$. Using (5), the contribution to $\mathbb E_j\Phi w$ is
$$
    \frac{\prod_{q\in S}|e(-\xi/q)-1|+o(2^K)}{\prod_{q\in S}q}.
$$
The real part of its numerator is $\gg2^K$ by (4).
Also $\sum_{|S|=K}\prod_{q\in S}q^{-1}\ge(1-o(1))\lambda^K/K!$,
since $K$ independent draws with probabilities $1/(q\lambda)$
have a repetition with probability $O(K^2/(Y\lambda))=o(1)$.
After truncation and normalization, this yields a lower bound
$(c/(K^3 B^2))^K$ for some absolute $c>0$.
As $\ln K/B\le10^{-8}+o(1)$, this proves (3).

## 4. Replacing one factor by three translates

Let $x$ be either $z$ or $z'$ or their conjugates, and suppose
$$
          \left(\mathbb E_{j,p}|S_R(x,\bar x)|^2\right)^{1/2}
                        \le B_0,\qquad B_0=2D^{1/240}.
$$
For $|f|\le1$ on the integers, let $\mathcal C_R(f)$ be the maximum
of
$$
       \left|\mathbb E_{j,p}\bar f(j)
          g_1(j+p)g_2(j+2kp)g_3(j+(2k+1)p)\right|
$$
over integers $0<|k|<R$ and complex functions $|g_i|\le1$.
Only finitely many arguments occur, so the maximum exists.
Uniformly for $2\le R\le D^{.0751}$ we have
$$
 |\mathbb E_j x_j\bar f(j)|
   \le R\mathcal C_R(f)+B_0\sqrt{1/R+\mathcal C_R(f)}
                         +D^{-\omega(1)}.                         \tag{6}
$$

Indeed expand $\mathbb E_{j,p}S_R(x,\bar x)\overline{S_R(f,\bar x)}$.
In the term indexed by $r,s$, translate $j$ by $2sp$ to put
$\bar f$ at $j$. Replacing the translated interval by the original
costs $O(RD/T)$ per term. The diagonal gives $R\mathbb E_j x_j\bar f(j)$
up to these errors. Off the diagonal the other three arguments are
$j+p,j+2kp,j+(2k+1)p$ with $k=r-s$, and the three functions at
these arguments are independent of $p$. Thus each such mean has
modulus at most $\mathcal C_R(f)$ up to the same error.
The identical expansion with $f$ in place of $x$ in the first
factor of $S_R(x,\bar x)$ bounds
$\mathbb E|S_R(f,\bar x)|^2$ by
$R+R^2\mathcal C_R(f)+O(R^3D/T)$.
Apply Cauchy–Schwarz to the mixed mean and divide by $R$ to get (6),
using $D^{O(1)}=X^{o(1)}$.

If the left side of (6) is at least $\epsilon$, where
$D^{-.1}\le\epsilon\le1$, take
$$
           R=2\left\lceil 100 B_0^2/\epsilon^2\right\rceil.
$$
Provided this length is in range and its stated root mean square
bound holds, (6) implies $\mathcal C_R(f)\ge\epsilon/(10R)$.
Indeed a smaller value would make the right side less than
$\epsilon/2$ eventually.

Start with $\epsilon_0=D^{-10^{-6}}$ and define three lengths and
new thresholds by
$$
 R_i=2\left\lceil100 B_0^2/\epsilon_{i-1}^2\right\rceil,\qquad
 \epsilon_i=\epsilon_{i-1}/(10R_i)\qquad (i=1,2,3).
$$
The exponents $e_i=-\ln\epsilon_i/\ln D$ obey
$e_i=3e_{i-1}+2/240+o(1)$. Thus
$$
 \epsilon_3\ge D^{-.109},\qquad R_1R_2R_3\le D^{.109}/8,\qquad
                 R_3\le D^{.0751}.                               \tag{7}
$$
Indeed $e_3=26/240+27\cdot10^{-6}+o(1)$,
$R_1R_2R_3=\epsilon_0/(1000\epsilon_3)$ and
$\ln R_3/\ln D=18/240+18\cdot10^{-6}+o(1)$.

Suppose the root mean square bound holds for both sequences at all
three lengths. In (3) use (2), take $x=z'$ and let
$\bar f=\psi\bar z^2$. Section 4 replaces $z'$ by
$\mathbb E_p\prod_{a=1}^3 g_a(j+l_a p)$, with
$(l_1,l_2,l_3)=(1,2k,2k+1)$, at the cost of reducing the required
correlation to $\epsilon_1$. Repeat for each of the two factors
$\bar z$ with the next length, including all other factors in
$\bar f$. Each new average uses a fresh independent prime.
Extending bounded functions arbitrarily with the same bound outside
the interval, we obtain
$$
 \left|\mathbb E_{j,p_1,p_2,p_3}
   \psi(j)\prod_{i=1}^3\prod_{a=1}^3 g_{ia}(j+l_{ia}p_i)\right|
                   \ge D^{-.109},                                 \tag{8}
$$
where $|g_{ia}|\le1$ and $0<|l_{ia}|\le2R_i$.
We will contradict this inequality.

## 5. Three applications of Cauchy–Schwarz

In (8) we may replace $\psi$ by $\Phi/(1+J)^K$ at error
$D^{-\omega(1)}$ by Section 3. It will suffice to bound the mean
with $\Phi$ in place of $\psi$. Extend $\Phi$ by zero off $[0,T)$.
Put
$$
 H_1=\lfloor D^{.89}\rfloor,\qquad L_a=\prod_{i=1}^3|l_{ia}|,
 \qquad v_a=(L_a,-L_a/l_{1a},-L_a/l_{2a},-L_a/l_{3a}).
$$
The vectors are integral and $H_1 L_a\le D^{.999}$ by (7).
For independent uniform integers $u_{a,0},u_{a,1}\in[0,H_1)$ set
$h_\omega=\sum_{a=1}^3 L_a u_{a,\omega_a}$ for
$\omega\in\{0,1\}^3$. With $\mathfrak c$ denoting conjugation, the
eighth power of the modulus of this new mean is at most
$$
 D^{o(1)}\mathbb E_u
 \left|\frac1T\sum_{j\in\mathbb Z}
         \prod_{\omega\in\{0,1\}^3}
                       \mathfrak c^{|\omega|}\Phi(j+h_\omega)\right|. \tag{9}
$$

To prove this write each prime average as a sum over $\mathbb Z$
divided by $D$, with a weight supported on the admissible primes
and bounded by $O(\ln D)$. Use counting measure on
$(j,p_1,p_2,p_3)\in\mathbb Z^4$ normalized by $TD^3$.
For $a=1,2,3$ in order, translate these four variables together by
$u v_a$ and average over $0\le u<H_1$. This does not change a sum.
Every copy of a factor with second index $a$ is invariant under the
translation, even if its argument already has shifts from earlier
steps. Pull these factors out of the new average and remove them
by Cauchy–Schwarz, squaring the modulus of the remaining average.
The cost is bounded by an absolute constant, since all the terms
are supported in a box of lengths $O(T),O(D),O(D),O(D)$.
The box can always contain every translate, since the shifts are
at most $D^{.999}$ per step. Expanding the square produces two
independent values of $u$, one with conjugation. At subsequent steps
apply Cauchy–Schwarz also over the earlier shift variables with
their probability measures.

In this procedure we retain every translated copy of every prime
weight. Their product is bounded by $O((\ln D)^{24})$, independent
of $j$. After the three steps we can first sum over all $j$ because
the support in $j$ is imposed by the translated copies of $\Phi$.
Taking absolute values at this point and summing over the enlarged
boxes in the other three coordinates proves (9).

## 6. The prime products after differencing

We bound the expectation in (9) without its $D^{o(1)}$ factor.
On expanding the eight factors there are $8K$ prime positions,
distinct within each vertex $\omega$. For fixed shifts the $j$
interval where all factors are supported is an intersection of
eight intervals of length $T$. In each product replace the sum over
this interval divided by $T$ by its complete mean times the relative
length. Indeed each term has period at most $m^{16K}$ and absolute
value at most one. There are at most $m^{16K}$ terms, so the total
rounding cost is $O(m^{32K}/T)=D^{-\omega(1)}$.

In a complete mean the different prime residues are independent.
Any prime occurring just once gives zero by centering.
For the other terms fix the partition of positions by equal primes.
There are at most $(8K)^{8K}$ such partitions, allowing an arbitrary
ordering within each vertex. At a prime $q$ occurring with multiplicity
$r\ge2$, the local mean in absolute value is at most $2^r/q$ by
expanding the centered factors. Moreover if two of its positions
are at vertices $\omega,\omega'$ then the bound improves to
$$
          \frac{2^r}q\left(\frac1q+
                   \mathbf1_{q\mid h_\omega-h_{\omega'}}\right).   \tag{10}
$$
Indeed $q\nmid b$, so if the two shifts disagree modulo $q$ the
term containing all $r$ indicators vanishes. Every other term
costs at most $q^{-2}$ since it either uses at least one centering
constant and one indicator, or consists entirely of constants.

Use (10) for the $K$ distinct primes at vertex $(0,0,0)$, choosing
any second occurrence of each. Call a prime exceptional if it divides
$L_1 L_2 L_3$. There are $O(K)$ such primes above $m$ by (7).
For a fixed subset of $a$ exceptional positions at this vertex,
use only the original bound $2^r/q$ on them. Summing $1/q$ over
exceptional primes costs $O(K/m)$ per position.

For the other $K-a$ primes expand the parentheses in (10).
Suppose a subset $S$ supplies the divisibility indicators.
Their simultaneous probability over the shifts is at most
$$
                 \prod_{q\in S}q^{-1}+O(1/H_1).                   \tag{11}
$$
In fact order the six shift variables and group the congruences
according to their last variable with nonzero coefficient.
Each equation has at least one such variable since its two vertices
are different, and each nonzero coefficient is a unit modulo its
prime. Given all earlier variables, the equations in one group
specify one residue of its last variable modulo the product of
the group's distinct primes. Their conditional probability is at
most the reciprocal product plus $1/H_1$. Successive conditioning
bounds the joint probability by the product of these bounds, which
gives (11) since there are at most six groups.

It follows that the mean of the expanded parentheses for these
$K-a$ positions costs at most $2^K(m^{-(K-a)}+O(1/H_1))$.
For the remaining baseline factors $1/q$ apart from the $a$
exceptional ones already counted, we may now drop distinctness
conditions and use $\lambda\le1$ per prime. Summing also over the
choice of the exceptional positions gives an upper bound on the
expectation in (9) of
$$
 \begin{aligned}
 &(8K)^{8K} C^K
 \sum_{a=0}^K\binom Ka (CK/m)^a
        \left(m^{-(K-a)}+H_1^{-1}\right)+D^{-\omega(1)}\\
 &\hspace{18mm}\le D^{-.89+9\cdot10^{-8}+o(1)} .
 \end{aligned}
$$
Here $(8K)^{8K}C^K\le D^{8\cdot10^{-8}+o(1)}$,
$(1+CK)^K m^{-K}\le D^{-1+10^{-8}+o(1)}$ and
$(1+CK/m)^K=1+o(1)$. Thus the eighth root in (9)
is at most $D^{-.111}$ eventually. This contradicts (8)
even after the negligible truncation error.

## 7. Counting the large discrepancies

For each of the $\gg X/K$ choices of $t$ from Section 3, some
$x=z,z'$ and some $R=R_1,R_2,R_3$ must therefore satisfy
$\mathbb E_{j,p}|S_R(x,\bar x)|^2>B_0^2$.
By $|S_R|\le R\le D^{.0751}$, a proportion at least
$3D^{2/240-2\cdot.0751}$ of the pairs $(j,p)$ satisfy
$|S_R|\ge D^{1/240}$ there. For each fixed $j,p$ the map
$t\mapsto t+b(j-2Np)$ is injective and allowing the extra shift
by one gives at most two preimages. Summing over the chosen $t$
and allowing all $T$ values of $j$ proves a proportion
$\gg D^{2/240-2\cdot.0751}/K$ of successful pairs in $I$ times
the set of admissible primes. Since $K=D^{o(1)}$ this proves (1).

The argument uses no low cosine hypothesis. It requires variation
of the auxiliary prime, and gives neither a specified step nor a
prescribed prefix length. The size of (1) still leaves a gap to a
contradiction with rationality.

## 8. A larger range of auxiliary primes

With the same notation except for
$$
                 K=\lceil m^{.002}\rceil,\qquad D=m^K ,
$$
we get discrepancy at least $D^{.0008}$ for a fraction at least
$D^{-.15}$ of the pairs. The bound $R\le D^{.0751}$ is unchanged.
This gives a larger absolute lower bound than (1) at the cost of
using a different interval of auxiliary primes. We still have
$D=X^{o(1)}$.

In Section 3 split the prime interval into $M=\lceil\sqrt K\rceil$
equal pieces. This gives $\gg X/M$ starts, $\lambda\gg1/(MB)$ and
the cosine bound in (4) with $M$ in place of $K$. The product
$\cos(.01/M)^K$ is bounded below by an absolute positive constant.
Use the stronger normalization
$$
             \psi=K!\Phi\mathbf1_{Z_j^*\le J}/(1+J)^K .
$$
Indeed $K!|\Phi|\le(1+Z_j^*)^K$ by summing ordered products.
The multiplier $K!/(1+J)^K$ is still at most one, so the truncation
and the use of (9) are unchanged. All the estimates for (5)
continue to apply, since $KB^2=o(m)$, $K^2/Y=o(1)$ and
$K^2/(Y\lambda)=o(1)$. The resulting correlation is at least
$$
       (c/(K^{3/2}B^2))^K = D^{-.003+o(1)}
                            \ge\epsilon_0:=D^{-.0031}.
$$

Take $B_0=2D^{.0008}$. The exponents now obey
$e_i=3e_{i-1}+.0016+o(1)$, hence
$$
 e_3=.1045+o(1),\qquad \ln R_3/\ln D=.0702+o(1).
$$
Thus (7) holds, and in (8) we retain the lower bound
$\epsilon_3=D^{-.1045+o(1)}$. In Section 6 the partition count
is at most $D^{8\cdot.002+o(1)}$, and
$(1+CK)^K m^{-K}\le D^{-1+.002+o(1)}$.
This gives an upper bound in (9) of
$D^{-.89+9\cdot.002+o(1)}$. Its eighth root is
$D^{-.109+o(1)}$, still a contradiction.
Finally Section 7 gives a proportion at least
$D^{.0016-2\cdot.0751+o(1)}\ge D^{-.15}$ as claimed.
