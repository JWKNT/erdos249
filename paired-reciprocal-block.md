# Long exact blocks from reciprocal indices

The [reciprocal pairs](paired-reciprocal.md) cancel all but a small fraction of the terms at each offset. Here we cancel every term in a shorter block, with a new choice of indices. We admit several neighboring starts per index. A product-set count supplies many more variables than the number of equations. We can remove every common factor coming from the doubling recurrence and still have a nonzero solution. A progression average gives a large current value immediately before the exact zeros.

## 1. Results

Let $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$. Use any short strict pair as in [Section 1 of the reciprocal construction](paired-reciprocal.md#1-the-family-and-the-estimates), in particular
$$
           m^3<G\le X\exp(-c m/\sqrt{B\ln B})
$$
for some fixed $c>0$. Put
$$
                 C=\left\lfloor\frac{c m}{1000 B^{3/2}\sqrt{\ln B}}\right\rfloor .
$$
There is an integer $M=X^{o(1)}$ and a set $I$ of $X^{o(1)}$ positive divisors of $M$. Use the starts $Mn/i+\ell$ with $i\in I$, $C\le\ell\le 3C$. We give integer weights $y_{i,\ell}$ such that
$$
 \begin{aligned}
     A_j(n)&=\sum_{i,\ell}y_{i,\ell}\varphi(Mn/i+\ell+j),\\
     F_j(n)&=A_j(n+G)-A_j(n)
 \end{aligned}
$$
satisfy the following.

* For some $d\gg C$ we have **$A_j(n)=0$ for every $1\le j\le d$ and every positive integer $n$**. In particular $F_j(n)=0$ throughout this block. The coefficients have absolute value at most $C^2$. A version with $y_{i,\ell}\in\{-1,0,1\}$ has $d\gg C/\ln C$.
* In both versions the vector of binary moments $(\sum_\ell 2^\ell y_{i,\ell})_{i\in I}$ is nonzero. With the whole interval of $n$ used below, the aggregate phase coefficient
$$
               \sum_{i,\ell}y_{i,\ell}
               \big(2^{M(n+G)/i+\ell}-2^{Mn/i+\ell}\big)
$$
is also nonzero.
* There are $X^{1-o(1)}$ distinct $n$ with $|F_0(n)|\ge X^{1-o(1)}$. Each difference in $F_j$ telescopes into translates at the original gap $G$, retaining the two original positions and their odd pairing. All starts of those translates are in $[2.58X,2.60X]$. The intervals for different indices $i$ are disjoint even including the full jumps $(M/i)G$ and $4C$ slots. The neighboring shifts $\ell$ at a given $i$ need not be disjoint.
* At a second end of the same block one can have a large value as well. There is $d'\in[d,d+C]$ such that $A_j$ vanishes identically for $1\le j\le d'$ and $|F_{d'+1}(n)|\ge X^{1-o(1)}$ at $X^{1-o(1)}$ choices of $n$. Both lower bounds hold on the same set of $X^{1-o(1)}$ starts, together with $|A_j(n)|,|A_j(n+G)|\ge X^{1-o(1)}$ at both ends.
* In the polynomial-height version the total absolute weight $\sum_{i,\ell}|y_{i,\ell}|$ is $2^{o(d)}$ before telescoping. On the large-current set we have
$$
             \sum_{j\ge1}2^{-j}|F_j(n)|
                 \le 2^{-d'+o(d)} |F_0(n)|.
$$
This compares the future terms to the actual current value, including the absolute values inside the future sum.

For a direct statement without the prescribed gap, take any fixed $0<\eta<1/4$ and instead set
$$
                       C=\lfloor \eta m/(1000 B)\rfloor .
$$
Then the same assertions about $A_j$ and the vector of binary moments hold with $M\le X^\eta$. At both ends simultaneously $|A_j(n)|\ge X^{1-o(1)}$ on at least $X^{1-\eta-o(1)}$ choices of $n$. The relative tail bound holds for $A$ as well. Thus **$\gg_\eta m/\ln m$ consecutive individual shifts** can be canceled identically with weights bounded by $m^2$, or $\gg_\eta m/(\ln m)^2$ with ternary weights.

**Actual proper divisors.** The same weights and choices of $n$ simultaneously give this entire zero block, both large endpoints and the same relative tail estimate with $\varphi$ replaced throughout by [the actual list entry $V$](paired-disjoint.md#1-the-statistic).

These results concern exact zeros and real size. The constructed current totient total is even after division by two, and the absolute tail bound still grows.

## 2. A small product set

Put $P=5C$, $\beta=1/\ln P$, and
$$
    h_p=\lceil4(\ln P)^2/\ln p\rceil,\qquad
    M=\prod_{p\le P} p^{h_p+\lfloor\ln P/\ln p\rfloor+1}
$$
with $p$ always prime. By the prime number theorem,
$$
                        \ln M=(4+o(1))P\ln P .                 \tag{1}
$$
Indeed the ceiling error and the last two terms cost $O(\pi(P)\ln P)$. In the paired version this gives $MG\le X\exp(-c m/(2\sqrt{B\ln B}))$. In the unpaired version it gives $M\le X^\eta$.

There is an absolute $K$ and a real $1\le U\le e^{20P}$ for which a nonempty set of integers
$$
        I\subset[U,1.0001U),\qquad
        i=\prod_{p\le P} p^{e_p},\qquad 0\le e_p\le h_p
$$
satisfies
$$
        |\mathcal V|\le K |I|,\qquad
        \mathcal V=\{ik:i\in I,\ C\le k\le5C,\ k\in\mathbb Z\}.   \tag{2}
$$
Every $v\in\mathcal V$ divides $M$, with $M/v$ divisible by every prime through $P$.

To prove (2) put weight $a^{-\beta}$ on all positive integers $a$ supported on primes through $P$, normalized to a probability measure. In this finite Euler product the exponents are independent and geometric. The probability of exceeding any of the caps $h_p$ is at most $\pi(P)P^{-4}=o(1)$. Further,
$$
             \mathbb E\ln a=\sum_{p\le P}\frac{\ln p}{p^\beta-1}
                        \le\pi(P)\ln P\le 2P.
$$
Thus at least half of the mass survives the caps and $a\le e^{20P}$. Split that mass into shells $[U,1.0001U)$ with $U=(1.0001)^b$, $b=0,1,\ldots$. The corresponding enlarged shells $[CU,5.001CU]$ have overlap bounded by an absolute constant. At some nonempty original shell the full mass of the enlarged shell is at most an absolute constant times the retained mass in the original shell. Take for $I$ its retained points. Counting the distinct products in the enlarged shell loses at most the additional factor $(5.001C)^\beta=O(1)$ when removing the weights. This proves (2).

We also have
$$
                     |I|\le \exp(O(C/\ln C)).                  \tag{2a}
$$
Indeed the total unnormalized mass is $\prod_{p\le P}(1-p^{-\beta})^{-1}=\exp(O(P/\ln P))$. Each factor for $p>\sqrt P$ is bounded by an absolute constant, and each remaining factor is $O(\ln P)$. The weight of an individual retained point is at least $\exp(-20P/\ln P)$, giving (2a).

## 3. Integer equations for every product

Take initial columns $i\in I$, $2C\le l<3C$. Let $z_{i,l}$ be their weights, extended by zero at other $l$. For $1-C\le j\le2C$ and $v\in\mathcal V$ write
$$
         B_{j,v}(z)=\sum_{i(l+j)=v} z_{i,l}\varphi(l+j).
$$
All $l+j$ are in $[C,5C]$. Since $M/v$ is divisible by every prime of $l+j$, we have exactly
$$
 \sum_{i,l}z_{i,l}\varphi(Mn/i+l+j)
       =\sum_{v\in\mathcal V} B_{j,v}(z)\varphi((M/v)n+1).       \tag{3}
$$
This follows by factoring $l+j$ out of its input. There is no requirement that $i$ and $l+j$ be coprime.

Choose $d=\lfloor C/(10K)\rfloor$ for the polynomial weights. For each vector $z$ with entries in $\{0,\ldots,C^2\}$ record all the $B_{j,v}$ with $1\le j\le d$. Each is in $[0,5C^4]$, since each $l$ gives at most one $i$ at a specified $v$. The number of records is at most
$$
     (1+5C^4)^{Kd|I|}<(1+C^2)^{C|I|}
$$
for all sufficiently large $C$. Subtract two distinct inputs giving the same record to obtain nonzero weights in $[-C^2,C^2]$ satisfying
$$
                     B_{j,v}=0\qquad(1\le j\le d,\ v\in\mathcal V). \tag{4}
$$
For ternary weights use the binary input alphabet and $d=\lfloor C/(10K\ln C)\rfloor$. The same bound on the number of records is less than $2^{C|I|}$.

## 4. Removing exact doubling relations

With ternary weights a nonzero row in $l$ has nonzero binary moment by the contribution of its highest nonzero digit. For the larger weights suppose every row polynomial $Z_i(x)=\sum_l z_{i,l}x^l$ vanishes at $2$. Divide by $2-x$ to obtain integer polynomials $W_i(x)=\sum_l w_{i,l}x^l$. The support remains in $[2C,3C)$, and its maximum index decreases. Moreover $|w_{i,l}|\le C^2$, since
$$
                    w_{i,l}=(z_{i,l}+w_{i,l-1})/2
$$
starting at zero.

Substituting $z_{i,l}=2w_{i,l}-w_{i,l-1}$ into (4) gives the exact recurrence
$$
                 B_{j+1,v}(w)=2 B_{j,v}(w)\quad(1\le j\le d).
$$
For each $v$ the integer $B_{d+1,v}(w)$ is at most $5C^4$ in absolute value and divisible by $2^d>5C^4$ for large $C$. It vanishes, as do all the earlier members through $j=1$. Thus (4) survives division. Iterate until some row has nonzero binary moment. There is no loss of block length or increase of height.

## 5. Finding both ends of the zero block

There cannot be $C$ distinct rows $j$ in $[1-C,2C]$ on which every $B_{j,v}$ is zero. Use formal monomials $[v]=\prod_{p\le P}x_p^{v_p(v)}$ as in the [multiplicative determinant](multiplicative-minors.md#2-multiplicative-monomials-and-a-distinguished-minor). The vector with components $\sum_{i\in I}z_{i,l}[i]$ is nonzero. At each zero row it is annihilated by the row with entries
$$
                          \varphi(l+j)[l+j].
$$
Any $C$ such rows give a nonsingular matrix over the fraction field. Indeed order the $j$ and $l$ increasingly. In its determinant the smallest numerical product of $l+j$ occurs uniquely for the increasing matching. For $a<b$, $s<t$ we have $(a+s)(b+t)<(a+t)(b+s)$, so every inversion strictly increases the product relative to its removal. The corresponding monomial therefore has just one nonzero contribution.

Take the largest $j_0\in[1-C,0]$ and smallest $j_1\in[d+1,d+C]$ with a nonzero coefficient vector $B_{j,v}$. These exist by the preceding argument, and $j_1-j_0\le C$ since the intervening rows all vanish. Put
$$
           \ell=l+j_0,\quad y_{i,\ell}=z_{i,l},\qquad
                   d'=j_1-j_0-1 .
$$
Then $C\le\ell\le3C$, $d\le d'<C$, and the nonzero vector of binary moments is rescaled by $2^{j_0}$. Formula (3) proves the claimed zeros and leaves a nonzero coefficient vector at both endpoints.

## 6. Locations and current values

Take all integers $n$ with $2.588UX\le Mn\le 2.592UX$. Their number $J\asymp UX/M$ is $X^{1-o(1)}$ in the paired case and at least $X^{1-\eta-o(1)}$ otherwise. All starts $Mn/i+\ell$ are in $[2.58X,2.60X]$, including the paired jumps $(M/i)G$ when used. Indeed $U\le i<1.0001U$, while $MG=o(X)$ in that case. Two different indices have base starts $Mn/i$ at distance $\gg X/U=X^{1-o(1)}$. This dominates $4C$ and each paired jump, the latter being at most $MG/U=o(X/U)$. The gap exceeds $4C$, so the subintervals indexed by the two endpoints are also disjoint.

In particular the aggregate phase coefficient in Section 1 is nonzero. Write it as a sum of signed binary moments shifted by the distinct exponents $Mn/i$ and $M(n+G)/i$. All the nonzero moments have absolute values between $1$ and $2^{4C}$ for large $C$. The distances between the exponents exceed $m^3/2$, so the highest occupied exponent dominates the lower ones. The unpaired version follows in the same way.

Put $W=C/\ln C$.

### 6.1. A projection at two primes

For a label $\alpha=(v,\sigma)$, $v\in\mathcal V$ and $\sigma=0,1$,
put
$$
       s_\alpha=M/v,\quad u_\alpha=s_\alpha(n+\sigma G)+1,
       \quad f_\alpha=\varphi(u_\alpha)/u_\alpha .
$$
Use just $\sigma=0$ without the gap. Each endpoint, divided by
$n$, is a sum of $b_\alpha s_\alpha f_\alpha$ up to a negligible
error, where the coefficients are signed integers of size at
most $5C^4$. Let $s_0=\min_\alpha s_\alpha$. All slopes are
between $s_0$ and $5.001s_0$. Their number with labels is
$\exp(O(W))$, and $ns_0\gg X/C$.

For the two endpoint arrays choose a common label with nonzero
coefficients if one exists. Otherwise choose a nonzero label of
each. Take distinct primes $p,q$ in $[e^{K_1 W},2e^{K_1 W}]$ with $K_1$
sufficiently large. For each prime use the corresponding chosen
label, using the same label twice in the common-label case.
The prime can be chosen so one residue forces divisibility of
just its label and another forces divisibility of none. Indeed the
roots modulo the prime are $-\sigma G-v/M$. To isolate one root
exclude prime divisors of its nonzero differences after clearing
$M$. All cleared differences are nonzero because $v\le M$ and
$G>1$ in the paired case. This excludes at most
$O(m|\mathcal V|)=\exp(O(W))$ primes for each choice. The prime
number theorem and a sufficiently large $K_1$ also give more
residues than labels.

Average the product of the two normalized endpoints over the four
classes modulo $pq$ specified by hit or miss at each prime. By
Section 6.2 below the main term for the average of $f_\alpha f_\beta$
is a product of a positive factor common to all four classes
and two local factors. The common factor is bounded below by an
absolute constant. At a prime $p$ the local factor is 1
on the miss class and $(1-1/p)^a$ on the hit class, where $a$ is
the multiplicity of its chosen label in $(\alpha,\beta)$.
Taking the hit-minus-miss difference at both primes kills all
terms except the product of the chosen labels. In the disjoint
case there is only one possible assignment to the two arrays.
In the common-label case both entries must equal that label.
In either case the absolute change at each prime is at least its
reciprocal. The mixed difference of the product averages therefore
has magnitude $\gg s_0^2/(pq)$ after allowing the errors in Section 6.2.

Consequently one class has average of absolute product
$\gg s_0^2/(pq)$. Each normalized endpoint has size at most
$s_0\exp(O(W))$. On at least a fraction $\exp(-O(W))$ of that class
both are at least $s_0\exp(-O(W))$ in magnitude, by discarding
products below half the mean. The class itself occupies a fraction
$\gg1/(pq)$ of the interval. This proves the simultaneous assertion
for the two endpoints.

### 6.2. Uniform product averages

More generally take $1\le t=o((\ln C)^2)$ and a fixed tuple of $t$
labels with repetitions. Let $Q$ be a product of $t$ distinct primes
as above. Thus $\ln Q=O(tW)=o(C\ln C)$, $Q=X^{o(1)}$ and
$J\ge X^{3/4-o(1)}$. On any class $n\bmod Q$ the average of the
product of the $f_\alpha$ in the tuple equals
$$
 \prod_{p\mid Q}\prod_{\alpha\text{ in tuple}}
          (1-\mathbf1_{p\mid u_\alpha}/p)
 \ \prod_{\ell\nmid Q}
    \mathbb E_{x\bmod\ell}
       \prod_{\alpha\text{ in tuple}}
          (1-\mathbf1_{\ell\mid u_\alpha(x)}/\ell)
 \ +O(X^{-.4}) .                                             \tag{5}
$$
The second product is over primes, independent of the class, and
is at least $1-O(t/P)$ since primes through $P=5C$ never divide
the inputs and the loss at any other prime is at most $t/\ell^2$.

To prove (5), first pull out the factors at $p\mid Q$. Expand each
remaining factor $f_\alpha$ by the squarefree divisor formula
through $4X$, with all primes dividing $Q$ omitted. The conditions
$d_a\mid u_{\alpha_a}$ for $1\le a\le t$ are incompatible or
specify one class modulo $[d_1,\ldots,d_t]$, the least common
multiple. Primes dividing a slope cannot divide its input.
Replacing each frequency by its complete-period value costs
$O((1+\ln(4X))^t Q/J)\ll X^{-3/4+o(1)}$.

For absolute convergence and the truncation error allow all
squarefree $d_a$ supported on primes above $P$. Weight the absolute
series with one extra factor $d_1^{1/2}$. Its sum is bounded by
$$
 \sum_{d_1,\ldots,d_t}
       \frac{d_1^{1/2}}{d_1\cdots d_t [d_1,\ldots,d_t]}
 =\prod_{\ell>P}\left(1+
       \frac{(1+\ell^{-1/2})(1+\ell^{-1})^{t-1}-1}{\ell}\right)
 \le \exp(O(P^{-1/2}+t/P)).
$$
The inequality uses $t=o(P)$. Thus the total loss from any
$d_a>4X$ is $O(tX^{-1/2})$. The full series factors by primes,
giving (5), including repeated labels and coincident roots at
unselected primes.

Replacing $u_\alpha/n$ by $s_\alpha$ after normalizing by $s_0$
costs $O(1/n+G/n)$, with $G/n$ omitted in the unpaired case.
In the paired case $G/n\ll\exp(-\Omega(C\ln C))$. In both cases
the total error after expanding $t$ sums with the indicated
coefficients and dividing by $s_0^t$ is smaller than
$\exp(-K tW)$ for every fixed $K$. Indeed the expansion and the
sum of the absolute coefficient products cost $\exp(O(tW))$,
and $tW=o(C\ln C)$.

### 6.3. Arbitrary simultaneous choices

Take $t$ nonzero integer arrays $(b_{a,\alpha})_\alpha$ of height
at most $5C^4$, and put
$$
                  H_a(n)=\sum_\alpha b_{a,\alpha}\varphi(u_\alpha),
                      \qquad 1\le a\le t .
$$
Then at least $J\exp(-O(tW))$ choices of $n$ satisfy
$$
                \min_{1\le a\le t}|H_a(n)|
                              \ge X\exp(-O(tW)).                \tag{5a}
$$
The arrays are fixed before choosing $n$. To handle overlaps, expand
the nonzero homogeneous polynomial
$$
           \prod_{a=1}^t \left(\sum_\alpha b_{a,\alpha}x_\alpha\right)
                 =\sum_{|\nu|=t} c_\nu x^\nu
$$
and choose one nonzero integer coefficient $c_\nu$. Assign
$\nu_\alpha$ distinct isolating primes to each label in its support,
all primes distinct across labels. Their product is $Q$.

For a label with $\nu_\alpha>0$ use $\nu_\alpha+1$ possible
patterns at its primes. Either none hits, or just one specified
prime hits. The resulting values of the factor on that label are
the distinct nodes $1$ and $1-1/p$ for its assigned primes.
Patterns for different labels are freely combined by the Chinese
remainder theorem. In the average of $\prod_a H_a(n)/(ns_0)^t$
on each resulting class, (5) gives the value of a polynomial on
this grid, up to the preceding negligible error. Its term from
$x^\mu$ has coefficient $c_\mu$ times
$\prod_\alpha(s_\alpha/s_0)^{\mu_\alpha}$ times the common
class-independent product in (5) for that tuple. Variables
outside the chosen support are evaluated at 1. In particular
the coefficient belonging to $\nu$ has magnitude at least $1/2$.

In each selected variable sum the evaluations at its nodes $z$
with multipliers $1/\prod_{z'\ne z}(z-z')$. By polynomial
interpolation this annihilates powers below $\nu_\alpha$ and
returns 1 on the power $\nu_\alpha$. Higher powers in one
variable cause no problem, since total degree $t$ forces a
lower power in another selected variable. The product of these
operations therefore extracts just the chosen coefficient.
The node separation is at least $1/(4e^{2K_1W})$, so the sum
of the absolute multipliers over the whole grid is at most
$2^t(4e^{2K_1W})^t=\exp(O(tW))$. The errors stay negligible.
Some class has absolute product average at least $\exp(-O(tW))$.
The pointwise normalized product is bounded by $\exp(O(tW))$.
As in Section 6.1, retaining products above half the lower bound and
using the pointwise upper bounds on all the other factors proves
(5a).

This applies in particular to both sides and their difference at
both endpoints, and to any further prescribed nonzero rows from
the determinant range. With $t=o(\ln C)$ one still has
$tW=o(d)$ for the polynomial-height construction, so the bound
on the relative tail remains $2^{-d'+o(d)}$. The original
divisibility by four and the size of the absolute geometric error
are unchanged. These estimates do not separate the sum from the
integers.

Finally the weight sum is at most $C^3|I|=\exp(O(W))$. The terms at $j>d'$ have total absolute contribution at most $(4X+j)\cdot 2C^3|I|$ at each offset before the geometric factor, by using the two endpoints directly. Summing and using the lower bound just proved gives the relative estimate since $W=o(d)$ for the polynomial-height construction. The same argument applies with only one endpoint in the unpaired case.

### 6.4. The actual proper-divisor sums

Write $P_0=m/10$, which exceeds $5C$ in both versions for all sufficiently large $X$. For each original input in (3) write $k=l+j$, $v=ik$, and $u=(M/v)n+1$. Thus $k\in[C,5C]$ and $(k,u)=1$. In the [affine sieve formula](paired-disjoint.md#2-disjointness-and-exact-cancellation) the indicator term at $ku$ vanishes, so
$$
         V(ku)=\varphi(k)\big(uF_{P_0}(u)-\varphi(u)\big).
$$
This applies also at $n+G$. The same $B_{j,v}$ now multiply the parenthesized expression. In particular all zeros persist separately on both sides.

For the endpoints, in any selection of rows in (5a) replace $\varphi(u_\alpha)$ by $u_\alpha F_{P_0}(u_\alpha)-\varphi(u_\alpha)$ throughout each selected row. In the product expansion (5) remains valid for mixed tuples of $f_\alpha$ and $F_{P_0}(u_\alpha)$, deleting the Euler factors above $P_0$ for each occurrence of the latter. This restriction only removes summands in the absolute bounds of Section 6.2. The isolating primes all exceed $P_0$, so any term using even one $F_{P_0}$ has degree less than $t$ on the grid. It vanishes under the interpolation in Section 6.3. The degree-$t$ part changes only by an overall sign. This proves (5a) for the combined collection, in particular for both versions of all endpoint rows at once.

Finally $0\le V(x)\le x$ gives the same relative estimate on summing the tail. This proof retains the actual sieve cutoff and all multiplicities in each comparison.

## 7. Sharp order of the common multiple in this method

The cost $O(C\ln C)$ in (1) is necessary for a bounded expansion as in (2). For any fixed $K>1$ and any nonempty finite set $I$ of positive integers satisfying (2), we have
$$
                \ln\operatorname{lcm}(I)
                     \ge (4/\ln K-o(1))C\ln C .                 \tag{6}
$$
No restriction on the location or smoothness of $I$ is required.

Indeed, write $S$ for the primes in $[C,5C]$ and $JS=\{js:j\in J,s\in S\}$. Choose a nonempty $J\subseteq I$ minimizing $\alpha=|JS|/|J|$, so $\alpha\le K$. For every finite set $T$ of positive integers,
$$
                            |JTS|\le \alpha |JT|.
$$
To see this, adjoin the elements $t$ of $T$ one at a time. If $T_0$ contains the earlier ones, let $J_0=\{j\in J:jt\in JT_0\}$. At most $|JS|-|J_0S|\le\alpha(|J|-|J_0|)$ new products occur on the left because $tJ_0S\subset JT_0S$. The size on the right before multiplication by $\alpha$ increases by exactly $|J|-|J_0|$. Iteration with $T=S^{h-1}$ gives $|JS^h|\le K^h |J|$ for the products of $h$ primes from $S$, allowing repetitions.

For every prime $p\in S$ with $v_p(\operatorname{lcm}(I))<h$ the set $p^h J$ lies in $JS^h$. These sets are disjoint, since at the prime $p$ all members of $p^hJ$ have valuation at least $h$ and all members of $q^hJ$ for $q\ne p$ have smaller valuation. Thus at most $K^h$ primes in $S$ have this low valuation. Take
$$
             h=\left\lfloor\frac{\ln |S|-\ln\ln |S|}{\ln K}
                  \right\rfloor .
$$
The discarded primes have total logarithm $o(C)$, while the prime number theorem gives $\sum_{p\in S}\ln p=(4+o(1))C$. This proves (6). It concerns the bounded product-set expansion and does not rule out longer exact blocks by other constructions.

## 8. What remains

The equations cancel individual slots for every $n$ on a fixed multiplicative grid. At the paired gap, telescoping uses the same physical comparison at $Mn/i+\ell+aG$, $0\le a<M/i$. The odd pairing belongs to that comparison at its original depth. In fact (3) forces $4\mid A_0(n)$ and $4\mid F_0(n)$ throughout the constructed range, since each term before grouping contains the even factors $\varphi(l+j_0)$ and $\varphi((M/v)n+1)$, and likewise at $n+G$. Also $d'=o(m)$, so the absolute geometric tail bound still grows. The block alone does not prove irrationality.
