# Two whole addresses on one side of a strict gap

At one slot of the [disjoint trial](paired-disjoint.md) the two
columns on the same side have opposite signs. We bound the first
harmonic of their difference away from one. The bound survives
including **both** signs of that slot across the gap, or even the
entire opposite side. All averages use the original uniform row.

The proof constructs a positive measure on turns at every row.
On a positive proportion of rows it contains the true two-site
turn with a specified weight. Its nonconstant Fourier coefficients
have small exponential sums against every linear twist of the row.
A fourth moment bound lets us apply the strict-gap estimate to
these coefficients. Positivity then gives a bound for the actual
turns. Section 8 gives a separate result at a fixed start on how
many bits can be obtained jointly from two inputs after revealing
their cofactors.

## 1. The trial and the bounds

Use the [strict row notation](paired-intact-strict-rows.md#1-the-trial-and-the-conclusions).
At integer scale $X$ write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\qquad
 \Pi=\prod_{p\le P}p,\qquad
 h=2p_*\Pi,\quad d_0=2h,\quad N=\lfloor X^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor,
 \qquad e(v)=\exp(2\pi i v).
 \end{gathered}
$$
Products over $p$ are over primes. Take the strict center pairs with
multiplicities of [the gap majorant §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps).
There are at least $Xm^{-O(1)}$ such pairs at every sufficiently
large scale. For each gap $G$ use any step prime
$p_*\in[m^3,2m^3]$ dividing none of $G+j$ for $|j|\le3m$.
As in the disjoint trial,
$d_0=X^{.1/\ln 2+o(1)}$, $v_2(d_0)=3$ and $d_0N=o(X)$.
The physical starts are the consecutive integers $t=3a-3+j$
with $4\mid a$, $.852X\le a\le.878X$ and $0\le j\le11$.
Take $r$ uniform on $N\le r<2N$, and $x=t+d_0r$.

For $y>1$ write
$$
 \begin{aligned}
  F_P(y)&=\prod_{p\mid y,\ p\le P}(1-1/p),\qquad
  \chi(y)=\mathbf1_{(y,\Pi)=1},\\
  V(y)&=\sum_{\substack{d\mid y,\ 1<d<y\\(y/d,\Pi)=1}}\varphi(d)
       =yF_P(y)-\chi(y)-\varphi(y),\\
  Y_k(y)&=\sum_{j=1}^k 2^{-j}V(y+j),\qquad
  D_k(y)=\Delta_h\Delta_GY_k(y),\qquad
  \Delta_a f(y)=f(y+a)-f(y).
 \end{aligned}
$$
The formula for $V$ follows by summing over the divisors of
the part of $y$ prime to $\Pi$ and removing the two endpoints.
For either reference $i=0,1$ the actual and omitted turns are
$$
 A_i=D_L(x)-D_m(t+ih),\qquad
 U_i=A_i-D_\infty(x)+D_\infty(t+ih).
$$
Define the two-site turn and the whole contribution of slot $n$
on the four remote columns by
$$
       T_n(x)=2^{-n}\big(V(x+n)-V(x+h+n)\big),\qquad
       B_n=T_n(x)-T_n(x+G).                                   \tag{1}
$$

Choose $C(\ln m)^2\le n_0\le c_* m$ with $C$ sufficiently large
and $c_*>0$ sufficiently small. Write $Q_0=2^{n_0}$,
$J=\lfloor c\sqrt{n_0}\rfloor$, $D=2^J$. For each fixed $C_0$
take $c>0$ sufficiently small depending on $C_0$, then $C$
large enough that $J\ge100\ln m$. Give the following record
$\mathcal R$.

* Give $r\bmod 2^{J+1}$.
* At each prime $p\le D$ give the valuations of up to $C_0J$
  prescribed integer affine forms in $r$, capped at
  $1+\lfloor\log_p D\rfloor$. A zero gets the cap.

The forms may be chosen after the pair, step and start are known.

| Range | Slots | $p_0$ | $M_0$ | $\delta$ |
|---|---|---:|---:|---:|
| I | $n_0\le n\le .0003m$ | $.065$ | $9.9$ | $4.6\cdot10^{-6}$ |
| II | $n_0\le n\le .04m$ | $.0389$ | $12.2$ | $6.4\cdot10^{-7}$ |

### The strict-gap estimate

For either sign take
$$
                         Z=\pm T_n(x)+B(x+G)
$$
where $B$ is any prescribed real function of the opposite base
alone. One can prescribe polynomially many choices in $m$,
separately for each scale, step, slot, sign and reference, before
choosing the pair and start. Dependence on $G,t,r$ is allowed
only through the displayed arguments. In particular one can take
$$
                 Z=B_n\quad\text{or}\quad
                 Z=T_n(x)+\Delta_hY_L(x+G).
$$
For all but a proportion $O(Q_0^{-c_{\rm ex}})$ of the strict pairs,
and thereafter all but $O(XQ_0^{-c_{\rm ex}})$ starts, we have
$$
   \boxed{\displaystyle
     \sup_{|f|\le1}\left|\mathbb E_r f(\mathcal R)e(Z)\right|
                            \le1-\delta .}                    \tag{2}
$$
Here $c_{\rm ex}>0$ is absolute. The conclusion is simultaneous for
all legal steps, references, slots in the table, prescribed
functions and allowed records. It holds also with the sides
reversed. The exceptional sets may depend on the prescribed
families.

There is a row event $\mathcal A$ of probability $>p_0$ on
which the first $s=\lfloor .0001 n_0\rfloor$ fractional bits
of $Z$ have conditional Shannon entropy $s-O(1)$ given
$\mathcal R$. In fact §7 gives a conditional list bound.

### The fixed-start estimate

Without the opposite term, the bound (2) and the word conclusion
hold at **every** step and start satisfying
$$
       v_2(\varphi((t+uh+n,d_0)))\le n-n_0/2
                         \qquad (u=0,1).                      \tag{3}
$$
Here $(a,b)$ denotes the gcd. More generally take any two distinct
remote inputs $z_i=z_{*,i}+d_0r$ in $[X,5X]$, $i=1,2$, and two
depths $n_i$ in the indicated range with
$v_2(\varphi((z_{*,i},d_0)))\le n_i-n_0/2$. Then one can take
$$
       Z=\epsilon_1 2^{-n_1}F_1(z_1)+
         \epsilon_2 2^{-n_2}F_2(z_2)+\alpha r                 \tag{4}
$$
for arbitrary signs $\epsilon_i$, $F_i\in\{V,\varphi\}$ and
any fixed real $\alpha$. This includes adjacent slots in the
same column and requires no restriction on the prime factors
of the difference of the two inputs.

At any fixed positive linear depth in the table, (3) holds
uniformly at every start for $n_0$ sufficiently small relative
to that depth. Indeed $v_2(\varphi(g))=o(m)$ for $g\mid d_0$
by [the joint word estimate §1](paired-intact-joint-word.md#1-statement).
For early slots the qualification matters. Take
$n=n_0=\lceil C(\ln m)^2\rceil$ and $t+n\equiv0\bmod\Pi$,
possible since $\Pi=o(X)$. The odd primes through $P$ alone
give $2^n\mid\varphi(x+n),\varphi(x+h+n)$. The difference
of the two affine parts is constant, so the harmonic of
$T_n$ has modulus one.

### Including the reference, low divisors and omissions

The estimate (2) allows addition of the full reference, subtraction
of the true $U_i$, and restoration of every eligible divisor
$d\le D$ at the other remote addresses, counting each term once.
For the last assertion take the opposite turn to be either the
whole side or its prescribed slot contribution. One can also
restore the whole slots $j\le2\ln m-(\ln m)^{4/5}$ and
$j\ge L-J/4$ through the cutoff. These statements concern
the actual signs. Section 7 explains the word bound with the
reference, low divisors and omission.

## 2. A common event on the physical rows

We work first with the two inputs of (4). Put
$$
 g_i=(z_{*,i},d_0),\quad H_i=d_0/g_i,\quad W_i=z_i/g_i,
 \quad a_i=1-\log_X g_i,\qquad
 p_i=P^+(W_i),\quad b_i=W_i/p_i .
$$
Here $P^+$ is the largest prime factor. The integer $W_i$
runs over a unit class modulo $H_i$, $.855\le a_i\le1$ for
large scales and $v_2(H_i)\le3$. Use the following parameters.

| Range | $A$ | $E$ | $\zeta$ |
|---|---:|---:|---:|
| I | $.391$ | $.799$ | $.0005$ |
| II | $.375$ | $.759$ | $.0405$ |

Require both $p_i>X^{a_i-A}$. Each is then unique above
that threshold and simple, since $a_i-A>a_i/2$ with fixed
slack. We have $b_i\le5X^A$. Put
$$
              u_i=\log_X b_i,\qquad w=(a_1-u_1)(a_2-u_2).
$$
On the cofactor box $1\le b_i\le5X^A$ this weight is
between $.21$ and one for large $X$.

### Weighted coverage

The weighted probability of the two prime inequalities is at least
$$
                    -.72+2.4A-A^2-o(1).                      \tag{5}
$$
To see this put $c_i=a_i-A$, $s_p=\log_X p$ and
$R_i=\sum_{p\mid W_i,\ p\le X^{c_i}}s_p$.
The sum over all distinct prime factors is $a_i+O(1/m)$
up to repeated powers whose mean log weight is $o(1)$.
Indeed for $p\nmid H_i$ each $p^j\mid W_i$ has probability
$1/p^j+O(1/N)$, and primes dividing $H_i$ do not occur.
Sum over $j\ge2$ with $p^j\le5X$, using the convergent
reciprocal power sum with weights $\ln p$ and
$O(\sqrt X\ln X)$ rounding units. Thus the required
weighted probability equals
$\mathbb E(a_1-R_1)(a_2-R_2)+o(1)$.

By Mertens' estimate $\mathbb E R_i=c_i+o(1)$, since
$c_i<.8$ with fixed slack and primes of $H_i$ cost
$O(\ln m/\ln X)$. For $\mathbb E R_1R_2$ retain only
distinct primes $p,q$ with $s_p+s_q\le.8-\eta$ for
fixed $\eta>0$. Outside the stride primes the simultaneous
probability is $1/(pq)+O(1/N)$ by CRT. There are
$O(X^{.8-\eta}\ln X)$ candidate pairs. The diagonal in
the reciprocal model costs $o(1)$. Mertens' estimate
on rectangles, then approximation of the triangle and
$\eta\downarrow0$, bound the mean below by
$$
          c_1c_2-\tfrac12(c_1+c_2-.8)^2-o(1).
$$
Here $c_1+c_2>.8$. The assertion is uniform by passing
to convergent subsequences of $a_i$ in these comparisons.
Combining the three estimates leaves
$A^2-(a_1+a_2-2A-.8)^2/2-o(1)$, smallest at $a_1=a_2=1$.
This proves (5).

### Cofactor restrictions

We may require
$$
  v_2(b_i)\le C'\ln m,\qquad
  v_2(\varphi(g_i b_i))-v_2(\varphi(g_i))\le C'\ln m          \tag{6}
$$
for a sufficiently large fixed $C'$, at cost $o(1)$.
Here are details. The first condition follows by spacing
in the reduced progression, since $b_i\mid W_i$.
For the second, the extra valuation is bounded by
$v_2(W_i)+\sum_{p\mid W_i,\ p>2}v_2(p-1)$.
For $j=1,2$ we have
$$
         \sum_{2<p\le X^{.3}} v_2(p-1)^j/p\ll\ln m .
$$
Indeed for $Y\le p<2Y$ and $2^b\le\sqrt Y$ the count in
$1\bmod 2^b$ is $O(Y/(2^b\ln Y))$ by
[the elementary progression sieve](paired-intact-gram.md#2-a-bound-for-all-separations-between-cutoffs)
with level $Y^{.01}$. For $2^b>\sqrt Y$ use $O(Y/2^b+1)$
up to $2^b\le2Y$. Sum with weights $O(b^{j-1}/Y)$ and
then over dyadic $Y$. The weighted prime hits through
$X^{.3}$ therefore have mean and variance $O(\ln m)$
by CRT, including $O(m^2X^{.6}/N)$ total rounding in the
moments. Apply Chebyshev. For larger primes use
$W_i=ap$ with $a\le5X^{.7}$. For each $a$ the prime
occupies a class modulo $H_i$ in an interval of length
$O(H_iN/a)$. Since $v_2(H_i)\le3$, the proportion having
such a prime $1\bmod 2^{\lfloor4\log_2 m\rfloor}$ is
$O(m^{-3}+X^{.7}/N)$. At most four large primes occur,
which proves (6).

At each $b_i$ also require a simple prime $l$ in the band
$$
                      X^{.00000002}<l\le X^{.0001}            \tag{7}
$$
not dividing the other cofactor. The reciprocal mass of
this band tends to $\ln 5000$. The even inclusion-exclusion
upper bound through order 60 for no hit in $W_i$ is at most
$$
           1/5000+(\ln 5000)^{61}/61!+o(1)<.00021 .
$$
Indeed CRT rounding costs $O(X^{.006}/N)$ and the sums
over fixed numbers of distinct primes have the usual
factorial limits by expansion of the reciprocal sum.
Repeated primes in the band cost $o(1)$ by the square
count. Shared primes divide the fixed nonzero difference
$z_{*,1}-z_{*,2}=O(X)$, so their reciprocal mass is
$O(mX^{-.00000002})=o(1)$. On the required prime event
all hits of the band divide the cofactor.

Let $\mathcal A$ impose both large-prime inequalities,
(6) and (7). Before these last exclusions the lower bound
in (5) is $.065519-o(1)$ or $.039375-o(1)$. Thus
$$
                         \mathbb E w\mathbf1_{\mathcal A}>p_0.   \tag{8}
$$
For the unweighted probability one even has
$\Pr(\mathcal A)\ge-\tfrac12\ln(1-2p_0)-o(1)$.
Indeed for $q=\Pr(\mathcal A)\le.1$ each
$\log_X p_i$ has second moment with indicator of this
event at most $\int_0^q e^{-2t}\,dt+o(1)$.
By [the largest-factor law §1](paired-intact-large-factor.md#1-statement)
its upper quantile at tail probability $0<t\le.1$ is
$a_i e^{-t}+o(1)$, since $e^{-t}>1/2$. Integrate the
largest $q$ fraction using bounded convergence along
subsequences. Cauchy and (8) give the result, automatic
for $q>.1$. We keep the weight in the harmonic argument.

## 3. A positive measure on turns

Fix any pair of candidate cofactors in $1\le b_i\le5X^A$
satisfying (6) and (7). The conditions $b_i\mid W_i$
are either incompatible or prescribe a single class
$$
                    r=r_0+Mj,\qquad M=[b_1,b_2],
$$
where brackets denote the lcm. Indeed compatibility requires
$(b_i,H_i)=1$. On this progression $f_i(j)=W_i/b_i$ are
integer affine forms. Use sieve level
$$
         L_0=X^\lambda,\qquad \lambda=(E-u_1-u_2)/2 .
$$
Here $.0044\le\lambda<.4$ for large scales and the required
primes $p_i$ exceed $L_0$.

For each prime $q\le L_0$ let $\nu_q$ count the residues of
$j$ on which $q\mid f_1(j)f_2(j)$. Omit cofactor pairs with
$\nu_q=q$ anywhere, since they give no such prime values.
Use the squarefree indices $d\le L_0$ supported on primes
with $\nu_q>0$. On this support put
$$
  g(q)=\nu_q/q,\qquad h_1(q)=\nu_q/(q-\nu_q),\qquad
  \mathcal G=\sum_d h_1(d),
$$
extending both functions multiplicatively to all squarefree
products of the support primes. Let $\mu$ denote
the Möbius function. Define real weights by inversion on
these indices,
$$
   \sum_{d:a\mid d}\lambda_d g(d)=\mu(a)h_1(a)/\mathcal G .
$$
Then $\lambda_1=1$, and
$|\lambda_d|\le h_1(d)/g(d)\le m^{O(1)}$ by inversion,
since $\nu_q\le2$ and the reciprocal prime sum grows
logarithmically in $m$. Set $\lambda_d=0$ off the indicated
indices. The square
$$
                S(j)=\left(\sum_{d\mid f_1(j)f_2(j)}
                                         \lambda_d\right)^2
$$
equals one on the required prime values. Its complete mean
is $1/\mathcal G$, by expanding the square and using
$$
              g([d,e])=g(d)g(e)\sum_{a\mid(d,e)}1/h_1(a).
$$
On any interval of $K$ consecutive indices its sum is
$K/\mathcal G+O(L_0^2 X^{o(1)})$. For each square term
the condition modulo $[d,e]$ uses at most
$2^{\omega([d,e])}=X^{o(1)}$ classes, where $\omega$ counts
distinct prime factors.

On the entire cofactor progression replace $\varphi(z_i)$
by $\varphi(g_i b_i)(f_i(j)-1)$. This is exact on
$\mathcal A$ with the true cofactors, since $p_i$ is
simple and exceeds every prime of $g_i$. For $V$ use
the same replacement with the true affine term
$z_i F_P(g_i)-\chi(g_i)$, which is valid since
$\Pi\mid d_0$. Use the two extensions in (4) to get a
turn $v_{b_1,b_2}(r)$, affine in $j$.

At row $r$ let $\mu_r$ be the positive measure on the circle
which, for every such cofactor pair whose progression contains
$r$, places weight $w S(j)$ at $v_{b_1,b_2}(r)$. There is no
further prime test on $f_i$. Thus on $\mathcal A$ this
measure has weight at least $w$ from the true cofactors
at the genuine turn. For $k\in\mathbb Z$ put
$$
                     \mathcal F_k(r)=\int e(kv)\,d\mu_r(v).
$$
When the turn comes from the signed pair $T_n$ in (1), these
functions are intrinsic to the remote base $x$. On a fixed
class of $x\bmod d_0$, moving the initial row shifts the
congruence for $r$ and translates the indices $j$. This
leaves every local count $\nu_q$ and hence the sieve weights
unchanged. In particular the same functions can be used
on overlapping intervals of rows.

## 4. Total mass and moments

We claim, with fixed slack in the first bound,
$$
                  \mathbb E \mathcal F_0\le M_0,\qquad
                  \mathbb E \mathcal F_0^4\le m^{O(1)}.                \tag{9}
$$
For the first estimate the rounding errors in §3 contribute
$o(1)$ after division by $N$, since
$L_0^2=X^E/(b_1b_2)$ and $E<.8$. It remains to bound
$\sum w/(M\mathcal G)$ over compatible pairs.

### A lower bound on the sieve denominator

Write $F=\prod_{q\le m}(1-1/q)$ and call integers with no
prime factor through $m$ rough. Uniformly for $0\le v\le2$,
$$
        \sum_{c\le X^v,\ c\ {\rm rough}}1/c
                        =(v+o(1)) F\ln X .                   \tag{10}
$$
Above $Y=\exp(m/\sqrt{\ln m})$ use inclusion and exclusion
with rounding $O(2^{\pi(m)})=o(Y)$ on initial intervals,
then partial summation. Below $Y$ the Euler product over
$m<q\le Y$ gives $O(\ln Y/\ln m)=o(F\ln X)$ by Mertens'
estimates. This proves (10).

For $q>m$ the two forms have two distinct forbidden classes
apart from primes dividing the nonzero integer
$d_0 b_1 b_2(z_{*,1}-z_{*,2})$ of size $X^{O(1)}$.
In particular the two slopes are units at all other such
primes. We have uniformly
$$
       \mathcal G\ge (1-o(1))\prod_{q\le m}(1-\nu_q/q)^{-1}
                          \frac{(\lambda F\ln X)^2}{2}.       \tag{11}
$$
Indeed the part of the product through $m$ is the normalization
for independently including each such prime with probability
$\nu_q/q$. The expected log of the selected product is
$O(\ln m)$, so products up to $\exp(\sqrt m)$ retain
$1-o(1)$ of the mass. For the remaining primes take squarefree
rough products $c\le L_0\exp(-\sqrt m)$ avoiding the exceptional
primes, and use the lower weight $2^{\omega(c)}/c$. This
counts ordered factorizations into two rough integers with
reciprocal weights. Without the square and prime restrictions
the sum is $(1+o(1))(\lambda F\ln X)^2/2$ by (10), integrating
over the exponent triangle. Removing multiples of an
exceptional prime or products divisible by a square costs
$o((F\ln X)^2)$ by dividing the corresponding factors by
$q$ or $q^2$ and bounding the remaining unrestricted box
by (10). Indeed the exceptional primes above $m$ have
reciprocal sum $O(1/\ln m)$ by the size of their product,
and $\sum_{q>m}q^{-2}=o(1)$. This proves (11).

### Summing over cofactors

For each $q\le m$ and exponents $e_i=v_q(b_i)$ put
$k=\max(e_1,e_2)$. There is a local identity
$$
  q^{-k}(1-\nu_q/q)
     =\Pr_{r\bmod q^{k+1}}
         \big(v_q(W_1)=e_1,\ v_q(W_2)=e_2\big).              \tag{12}
$$
Interpret the left side as zero for incompatible local
conditions. In fact the requirements $q^{e_i}\mid W_i$
specify one class modulo $q^k$ when compatible. On the
$q$ refinements of that class, the quotient forms remove
exactly $\nu_q$ cases, since $M/q^k$ is a unit modulo $q$.
This proves the identity even when one form cannot hit.

Write $b_i=d_i c_i$, with $d_i$ supported on primes through
$m$ and $c_i$ rough. The small-prime factor
$[d_1,d_2]^{-1}\prod_{q\le m}(1-\nu_q/q)$ is a probability
weight on the $d_i$ by (12). The mean of $\ln d_i$ is at most
$\sum_{q\le m}\ln q/(q-1)=O(\ln m)$ by the reduced progression.
Thus it suffices to take $d_i\le\exp(\sqrt m)$ up to
$o(1)$ of this probability.

For the rough part, the reciprocal lcm can be replaced by
$1/(c_1c_2)$ at a cost $o((F\ln X)^2)$ in the weighted box
sum. Indeed every common prime divides $z_{*,1}-z_{*,2}$.
The sum of $1/d$ over $d>1$ supported on such primes above
$m$ is $o(1)$ by the reciprocal sum estimate just used.
Group by the gcd $d$ of the rough parts, then use (10)
on the two remaining factors. This also bounds the full
rough mass by $O((F\ln X)^2)$, justifying the preceding
small-prime truncation. All these estimates allow any
uniformly bounded weight.

Majorize $w$ by $(1-u_1)(1-u_2)$. In (11), $\lambda$
is bounded away from zero, and the small-prime parts
just retained shift the log coordinates by $o(1)$.
Using (10) and (12), dropping remaining compatibility
restrictions for an upper bound, the limsup of the first
mean in (9) is at most
$$
          8\int_0^A\int_0^A
               \frac{(1-u)(1-v)}{(E-u-v)^2}\,du\,dv .
$$
Put $b=1-E/2$ and $z=E-u-v$. The numerator is at most
$(b+z/2)^2$. The resulting upper bound is
$$
 8\left(b^2\ln\frac{(E-A)^2}{E(E-2A)}
       +b\{E\ln E-2(E-A)\ln(E-A)+(E-2A)\ln(E-2A)\}
       +A^2/4\right).
$$
It is below $9.86$ in I and $12.15$ in II. For instance,
one may evaluate all logarithms by the first 1000 terms of
$\ln y=2\sum_{j\ge0}((y-1)/(y+1))^{2j+1}/(2j+1)$ with
a geometric tail bound.

### Moments, also with absolute sieve coefficients

Let $\tau_0$ be the divisor count. Even after replacing
every coefficient in the expansion of the sieve squares
by its absolute value, the total mass at any row is at most
$$
                m^{O(1)}\tau_0(W_1)^3\tau_0(W_2)^3 .          \tag{13}
$$
Each $b_i$ divides $W_i$, and both sieve indices divide
$f_1f_2\mid W_1W_2$.

Every fixed moment of $\tau_0(W_i)$ has mean $m^{O(1)}$.
If a prime factor exceeds $\sqrt{W_i}$ strip it, paying
a factor two. Otherwise group the prime factors with
multiplicity greedily into products through $\sqrt{W_i}$,
starting a new product at each failure to fit. Four groups
would yield two disjoint successive pairs of product
greater than $\sqrt{W_i}$. Thus for fixed $j$,
$$
       \tau_0(W_i)^j\ll_j
            \sum_{d\mid W_i,\ d\le\sqrt{W_i}}\tau_0(d)^{3j}.
$$
Each possible $d\le\sqrt{5X}$ costs $O(1/d)$ by the unit
class and $N\gg\sqrt X$. The reciprocal sum of the fixed
power of the divisor count is $m^{O(1)}$ by its Euler
product. Cauchy now proves the second part of (9).

## 5. Small Fourier coefficients on every block

On any progression of $N$ consecutive rows with inputs in
$[X,5X]$ under the effective-depth conditions of (4), we claim
$$
       \sup_{\xi\in\mathbb R}
       |\mathbb E_r\mathcal F_k(r)e(\xi r)|\le Q_0^{-1/4},
                     \qquad 0<|k|\le Q_0^{.01}.               \tag{14}
$$
Expand the two-form sieve square at indices $d,e$ and
put $D'=[d,e]$, which is squarefree. At fixed cofactors
the frequency in $j$ of the exponential including the
twist has the form
$$
             L'=\alpha' M+
              \sum_{i=1}^2\frac{k_i'}{2^{n_i}}H_i
                               (M/b_i)\varphi(g_i b_i),       \tag{15}
$$
where $k_i'=\pm k$. Here $\alpha'$ includes the real
twist and all affine slopes in the row variable. It is
independent of the cofactors, since $F_P(z_i)=F_P(g_i)$.

When $\|D'L'\|>X^{-\zeta}$, with $\|\cdot\|$ distance
to the nearest integer, the geometric sum on each class
modulo $D'$ costs $O(X^\zeta)$. Since $MD'\le X^E$ this
saves $X^{-.0005}$ relative to $N/(MD')$ in either range.
The summations apart from these normalized lengths cost
only powers of $m$. Indeed
$$
       \sum_{b_1,b_2\le5X^A}1/[b_1,b_2]\ll m^{O(1)},\qquad
       \sum_{d,e\le X}^{*}2^{\omega([d,e])}/[d,e]\ll m^{O(1)}.
                                                               \tag{16}
$$
For the first bound extract the gcd and sum three harmonic
series. For the second, the star restricts to squarefree
indices and the local upper factor is $1+6/q$ at each
prime $q$. The numerator bounds the number of sieve classes.

For the exceptional frequencies write $b_1=b'l$ with a
prime from (7). Fix $b',b_2,d,e$, so $M=lM'$ for
$M'=[b',b_2]$. Now $D'L'$ is affine in $l$, with intercept
$$
                  B'=-D' k_1'H_1 (M'/b')\varphi(g_1 b')/2^{n_1}.
                                                               \tag{17}
$$
In fact $l\nmid b'b_2g_1$, giving
$\varphi(g_1 b_1)=\varphi(g_1 b')(l-1)$.
The reduced denominator $Q$ of
$B'$ is a power of two at least $Q_0^{.49}/m^{O(1)}$
by the effective depth, (6), $v_2(D')\le1$, $v_2(H_1)\le3$
and $M'/b'\mid b_2$.

If two primes $l,l'$ give exceptional frequencies,
multiply the two approximate integer relations by the
other prime and subtract. This gives
$$
                  \|(l'-l)B'\|\le2X^{.0001-\zeta}<2^{-n_1}.
$$
The final inequality uses the explicit slot ceilings in the
table. Thus $l'\equiv l\bmod Q$. By integer spacing on dyadic
intervals the possible primes have total reciprocal mass
$O(m/Q+X^{-.00000002})$. Consequently at fixed $d,e$ the
sum of $1/M$ over exceptional pairs is at most
$$
                  m^{O(1)}(Q_0^{-.49}+X^{-.00000002}),
$$
using the first bound of (16) on $M'$. One can sum over
all candidate factorizations $b_1=b'l$, so the choice of
prime need not be unique. The cofactor-dependent sieve
coefficients were bounded by their common polynomial
envelope before this estimate. Use the trivial lengths
$O(N/(MD'))$ on the exceptional terms and the second
bound of (16) to sum over $d,e$. This proves (14) for
sufficiently small $c_*$, for example with $c_*\le10^{-8}$
and the further restriction of §6.

## 6. Transferring the positive measure across strict gaps

Use the original two signs in $T_n$ on the marked side.
In (14) now view $\mathcal F_k$ as a function of the
remote base $x$ as explained at the end of §3. Work in
the cyclic group of order $M_*=16X$. On each class modulo
$d_0$ tile the part in $[2X,4X]$ by blocks of length $N$,
extending the last block as needed. Put $\mathcal F_k=0$
outside these blocks and on whole classes failing (3).
The remaining blocks obey (9) and (14) and their inputs
are in $[X,5X]$. The functions so defined are independent
of the gap and the physical start.

Let $\lambda_{\rm gap}$ be the positive measure of
[the strict-gap majorant (3)](paired-gap-correlation.md#3-a-majorant-for-strict-gaps).
Its mass is $m^{O(1)}$, with at least $1/X$ per strict
occurrence in the selected family. At frequencies $a/M_*$
its Fourier sums are bounded by $m^{O(1)}T_*^{-1/2}$
except at $O(T_*^2)$ frequencies, for
$\exp((\ln m)^2)\le T_*\le X^{\delta_*}$ with a fixed
$\delta_*>0$.

For any $|b|,|w_0|\le1$ depending on the opposite base
and row alone, respectively, we have
$$
 \sum_G\lambda_{\rm gap}(G)\mathbb E_{t\bmod M_*}
 \left|\mathbb E_r\mathcal F_k(t+d_0r)b(t+d_0r+G)w_0(r)\right|^2
                      \le Q_0^{-.02},\qquad
                  0<|k|\le Q_0^{.01}.                         \tag{18}
$$
The [sparse transfer proof](paired-intact-strict-rows.md#6-a-strict-gap-transfer-for-sparse-row-progressions)
uses bounded functions. Here is the adaptation using (9).

Expand the square and translate $t$. Each shift $|j|<N$
has a scalar coefficient of modulus at most $1/N$, since
$w_0$ depends on the row alone. For
$\partial_j f(x)=f(x+d_0j)\overline{f(x)}$ the correlations
to be averaged over $G$ are
$$
     \mathbb E_{x\bmod M_*}
                \partial_j\mathcal F_k(x)\partial_j b(x+G).
$$
Use Fourier coefficients normalized by $1/M_*$. The ordinary
frequencies together cost $m^{O(1)}T_*^{-1/2}$ by Parseval
and Cauchy, since $|\mathcal F_k|\le\mathcal F_0$ and
the fourth moment bound gives
$\|\partial_j\mathcal F_k\|_2\le m^{O(1)}$.

For each exceptional frequency $a/M_*$,
$$
      N^{-1}\sum_{|j|<N}
           |\widehat{\partial_j\mathcal F_k}(a)|^2
                                      \ll m^{O(1)}Q_0^{-1/2}.
$$
Indeed there is no wrap in a nonzero term since $d_0N=o(X)$.
Each block interacts with itself and at most two neighboring
blocks. For a block pair the unnormalized sequence in $j$
is part of the cross correlation of two length-$N$ sequences
extended by zero, one carrying the additive twist $e(-ax/M_*)$.
Its $\ell^2$ norm is at most $m^{O(1)}N^{3/2}Q_0^{-1/4}$
by Plancherel on the circle, using (14) on one block and
the second moment on the other. Sum these norms over $O(X/N)$
pairs and divide by $M_*$. This proves the displayed bound.
Cauchy in $j$ and the total gap mass now bound the whole
left side of (18) by
$$
             m^{O(1)}(T_*^{-1/2}+T_*^2Q_0^{-1/4}).
$$
Take $T_*=Q_0^{1/16}$, allowed for $C$ sufficiently large
and $c_*$ sufficiently small. This proves (18). The proof
also applies to $-G$.

Take $b=e(kB)$ and $w_0=e(\alpha r)$ for all
$0<|k|\le Q_0^{.001}$ and rational $\alpha$ modulo one
of denominator at most $Q_0^{.001}$. There are at most
$Q_0^{.003+o(1)}$ choices including the steps, slots, signs,
orientations and prescribed functions. By (18), Markov,
the lower bound on the mass per strict occurrence and
the supply of pairs in §1, outside a proportion
$O(Q_0^{-.008})$ of pair-start combinations all these
absolute row means are at most $Q_0^{-.004}$.
A second Markov gives the two successive exceptional
sets in §1 for a sufficiently small $c_{\rm ex}>0$.
In the reverse orientation one translates the base $t$
by $G$ for each fixed gap.

Classes failing (3) cost $O(Q_0^{-c_{\rm ex}})$ in
proportion of starts simultaneously for all parameters.
Indeed for each offset $a$ the mean over scan starts of
$2^{v_2(\varphi((t+a,d_0)))/2}$ is $\exp(O(\ln m))$
by [the divisor expansion in the strict row proof §7](paired-intact-strict-rows.md#7-selection-conditioning-and-the-genuine-two-site-law).
This is uniform in $a$, so also applies after translation
by $G$. Markov with threshold $2^{n_0/4}$ absorbs the
polynomial number of choices. Thus on the retained starts
the measures used throughout the original row interval
are the measures from §§2–4 without any zeroing.

## 7. Arcs, entropy and the original signs

For an arc $I(\mathcal R)$ of prescribed length $\rho$
with arbitrary center depending on the record we claim
$$
      \mathbb E_r w\mathbf1_{\mathcal A}
                 \mathbf1_{Z\in I(\mathcal R)\bmod1}
                        \le M_0\rho+O(e^{-\Omega(J)}).         \tag{19}
$$
Use the angle $v+B(x+G)$ inside $\mu_r$, taking the desired
sign when defining the measure. For (4) use $v$ alone.
By positivity it suffices to integrate any nonnegative
majorant of the arc indicator against this measure.

Enlarge the arc at each endpoint by $Q_0^{-.00025}$, convolve
with the normalized Fejér kernel of degree
$\lfloor Q_0^{.0005}\rfloor$, and divide by
$1-O(Q_0^{-.00025})$. This majorizes the original indicator
by the geometric sum estimate for the kernel tail. The
polynomial is bounded by two and its constant coefficient
is at most $\rho+O(Q_0^{-.00025})$. Apply (9) to that term.

For the centered polynomial use
[the odd-prime expansion of the slot proof §6](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes),
keeping the angle and the dyadic row disclosure as formal
parameters. We recall the bounds used here. The expansion
has a common positive error majorant $\mathcal E(r)$
independent of the formal parameters and coefficient
counting norm and denominators at most $\exp(O(J^2))$.
The second moment of $\mathcal E$ on the physical rows is
at most $e^{-\Omega(J)}+\exp(O(J^2))/N$. This follows
from the independent-residue second moment there, rounding
each term of the expanded square. Increasing the constant
in the truncation depth gives an arbitrarily large fixed
exponent in $e^{-\Omega(J)}$. Include $r\bmod 2^{J+1}$
by Fourier expansion of its classes. Taking $c$ small enough
makes the resulting coefficient norm and denominators at most
$Q_0^{.001}$ and the counting norm of the expanded error
square at most $Q_0^{.01}$.

Use this approximation **once** on the whole bounded
centered polynomial. Its integrated error is bounded by
a constant times $\mathbb E_r\mathcal F_0(r)\mathcal E(r)$.
By (9) and Cauchy this is $e^{-\Omega(J)}$ since
$J\ge100\ln m$ and the truncation exponent can be chosen
before $c$. The expansion preserves the zero constant
coefficient, and each angular Fourier coefficient inherits
the row expansion bounds by integration in the formal
angle. The nonconstant terms now cost at most
$O(Q_0^{.0005+.001-.004})$ by the simultaneous estimates
of §6. For the fixed-start version (14) suffices directly.
This proves (19).

The same argument works for a union of $K$ out of $2^s$
bins depending on the record. Enlarge the union at all
its endpoints before smoothing. The excess in the constant
coefficient is $O((2^s+1)Q_0^{-.00025})$. Thus, for
$s=\lfloor.0001n_0\rfloor$,
$$
     \Pr(\mathcal A,\ [Z]_s\in\operatorname{list}(\mathcal R))
                    \le \frac{M_0}{.21} K2^{-s}+O(e^{-\Omega(J)}),
        \qquad [y]_s=\lfloor2^s\{y\}\rfloor .                 \tag{20}
$$
Here the list has size at most $K$, and we used
$w\ge.21$ on $\mathcal A$. Conditional on the event and
the record, let $p_j$ be the probabilities of the words.
For $0\le u\le s$, words with $p_j>2^{u-s}$ form a
list of size at most $2^{s-u}$. Apply (20) and divide
by $\Pr(\mathcal A)>p_0$. Integration in $u$ bounds the
mean positive part of $\log_2(2^s p_{[Z]_s})$ by $O(1)$
since $s=O(J^2)$. This proves the entropy assertion.

For (2) it suffices by conditional expectation to use
unit multipliers. For any center depending on the record,
the weighted mass on $\mathcal A$ at circular distance
greater than $y$ is at least $p_0-2M_0y-o(1)$ by
(8) and (19). Integrate against $2\pi\sin(2\pi y)$ up
to $p_0/(2M_0)$. Because $0\le w\le1$ on the event this
gives on the original unweighted rows a loss of at least
$$
                  p_0-\frac{M_0}\pi\sin(\pi p_0/M_0)-o(1).
$$
The constants before the vanishing error exceed
$4.609\cdot10^{-6}$ in I and $6.50\cdot10^{-7}$ in II,
by $x-\sin x\ge x^3/6-x^5/120$ at $x=\pi p_0/M_0$.
Choosing the center to align the product with its mean
proves (2).

### The other retained terms

The full reference is fixed by the start. Include in the
record the marked addresses, the first $20J$ remote slots,
the last $1+\lfloor J/4\rfloor$ through the cutoff and
the next $20J$ in each column, increasing the form allowance
by a fixed multiple of $J$ at the outset. These data determine
each selected $V_{\le D}$ exactly. Here the subscript
restricts the proper divisor $d\le D$. The extra valuation
level tests the complementary coprimality at $p\le P$.
Subtract these low terms once at fully restored addresses.
All unrecorded low terms together cost $O(D^2 2^{-20J})$.

By [the end estimates in the strict row proof](paired-intact-strict-rows.md#restoring-the-ends-and-the-whole-opposite-side)
the indicated terminal blocks and $U_i$ are determined
to $o(2^{-J/2})$ by the same data. Indeed the Euler product
for $\varphi(y)/y$ truncated at $D$ has error $O(m/D)$.
Freezing $y$ at the initial row in the linear prefactor
costs $O(d_0N)$ per term, and $X2^{-L}=m^{1+o(1)}$.
The first-block restoration there uses the fourth moment
estimate for the valuation score, which makes
$2^j\mid\varphi(y)$ simultaneously for $j\le2\ln m-(\ln m)^{4/5}$
outside $o(1)$ of the rows. Its affine part is determined
modulo $2^j$ by the dyadic row record.

Thus the claimed changes add known rotations up to $o(1)$
in mean, absorbed by the strict numerical slack in (2).
With just the reference, low list and true omission the error
is uniformly $o(2^{-J/2})$. A predicted bin of length
$2^{-\lfloor J/4\rfloor}$ for the changed turn then allows
only a bounded number of bins for the original one, after
the known rotation. Use (20) at this shorter length.

In particular (2) bounds the entire four-column factor
$e(B_n)$ removed at a common slot. If the complete reading
$A_i-U_i$ is integral, $e(A_i-B_n)=e(U_i-B_n)$, so the
same bound applies to the actual remaining turn after
this deletion. Without such an assumption the estimate
leaves the recombination with the remaining terms open.

## 8. Two words at a fixed start with the cofactors disclosed

We give a separate strengthening in the early range. It
uses the same event and sieve as range I. It does not use
the gap selection.

Take any two distinct positions as in (4), allowing
$n_i=o(m)$ and
$$
       d_i=n_i-v_2(\varphi(g_i)),\qquad
       s_i=d_i-v_2(R),\qquad \min_i s_i/\ln m\longrightarrow\infty
$$
for a prescribed positive integer $R=X^{o(1)}$. The condition on
$n_0$ is unnecessary here. Use
$$
                    T_i=\epsilon_i 2^{-n_i} F_i(z_i)+\alpha_i r
$$
with arbitrary fixed real slopes. Disclose the following
data jointly as $\mathcal D$.

* Give $b_1,b_2$ and the indicator of $\mathcal A$.
* Give $r\bmod R$ and the interval containing $r$ in
  any partition into $X^{o(1)}$ intervals.
* Give the valuation records at $O(J)$ affine labels
  through primes $2^J$ with the same caps as in §1,
  where $J\to\infty$ and $J^2=o(m)$. At 2 this gives the
  capped valuations, with any separate row residue through
  $R$ as above.

The slopes, partition, labels and $R$ are fixed before
seeing the cofactors. At a sufficiently large absolute
$C_2$ suppose nonnegative integers $k_1,k_2$ satisfy
$$
       k_i\le s_i-C_2\ln m,\qquad
       k=k_1+k_2\le\max_i s_i-C_2\ln m.                        \tag{21}
$$
For any rotations $\theta_i(\mathcal D)$ put
$Z_i=[T_i+\theta_i(\mathcal D)]_{k_i}$, using $[y]_a$
as in (20). For every list
of at most $K$ possible word pairs one has
$$
     \Pr(\mathcal A,\ (Z_1,Z_2)\in\operatorname{list}(\mathcal D))
                 \le\frac{9.9}{.21}K2^{-k}+o(m^{-100}).       \tag{22}
$$
The conditional entropy of the two words given $\mathcal D$
on $\mathcal A$ is $k-O(1)$ as in §7. For the pure totients
with no added linear slopes the budget (21) is sharp up to
$O(\ln m)$. Indeed on $\mathcal A$,
$\varphi(z_i)=\varphi(g_i b_i)(W_i/b_i-1)$. Given $b_i$,
the turn modulo one is determined by the row through
$d_i+v_2(b_i)$ bits, since division by the odd part of
$b_i$ is invertible modulo powers of two. By (6) the
available entropies beyond
the disclosed data are at most $s_i+O(\ln m)$ separately
and $\max_i s_i+O(\ln m)$ jointly.

Also, for any fixed integers $c_1,c_2$ not both zero,
$$
      \sup_{|f|\le1}\left|\mathbb E_r
          f(\mathcal D)e(c_1T_1+c_2T_2)\right|
                                      \le1-4.6\cdot10^{-6}.  \tag{23}
$$

### A common exceptional set before expanding the record

At 2 first truncate each label at $\lceil300\ln m\rceil$
levels beyond the valuation common to both coefficients.
A nonconstant label needs a hit of one residue modulo
$2^{\lceil300\ln m\rceil}$ to change its record, so this
costs $o(m^{-100})$ in total on the actual rows.
For the proof replace $R$ by its lcm $R'$ with that
power of two. This costs $O(\ln m)$ bits, covered by
polynomial factors below. For the odd records alone
increase $J$ to at least $\lceil(\ln m)^2\rceil$.

For each coordinate majorize a bin by enlarging each end
by $2^{-k_i}/m$, convolving with the Fejér kernel of
degree $\lfloor m^2 2^{k_i}\rfloor$ and dividing by
$1-O(1/m)$. Use one for a zero-bit coordinate. Pad the
list to exactly $K\le2^k$ distinct pairs and sum the
products of the majorants. The resulting polynomial has
constant coefficient $(1+O(1/m))K2^{-k}$ independent of
the data. It is bounded by an absolute constant since
the enlarged bins have bounded overlap, even when the
entire list of bins is used. Regard the two angles before
the data-dependent rotations as formal variables.

As in §3 integrate against the positive measure using
the two extended angles separately and the candidate
cofactors in the predictor. Set the event flag to one
in the enlargement. Extend the prediction and rotations
arbitrarily to formal data of probability zero, with the
same list size. Separate the constant coefficient,
using (9) for it. Expand the sieve square alone. Each
remaining term has indices $b_1,b_2,d,e$ with
$D'=[d,e]$. For a nonzero Fourier vector $(h_1,h_2)$
with $|h_i|\le m^2 2^{k_i}$, the frequency $L'$ in
the index $j$ has the form (15) with $k_i'=\pm h_i$.
All affine contributions to $\alpha'$ are independent
of the cofactors.

Call a term exceptional for this vector if, for some
rational $\beta$ of odd denominator at most
$T=\exp(O(J^2))=X^{o(1)}$, one has
$$
                  \|D'R'(L'+M\beta)\|\le X^{-.0005}.        \tag{24}
$$
Choose the constant in $T$ large enough for the odd
record expansion below. At fixed $d,e$ and for either
$i$ with $h_i\ne0$, the exceptional pairs satisfy
$$
                \sum 1/M\le m^{O(1)}2^{-s_i+v_2(h_i)} .       \tag{25}
$$
Indeed take $i=1$ and vary the prime $l$ of (7) as in
§5. The intercept $B'$ in (17) is now multiplied by
$R'$, so its denominator $Q$ is between
$2^{s_1-v_2(h_1)}/m^{O(1)}$ and $2^{n_1}$. If two
exceptional primes correspond to shifts $\beta_l$ and
$\beta_{l'}$, cross multiplication gives
$$
   \|(l'-l)R'B'+D'R'll'M'(\beta_l-\beta_{l'})\|
                              \le 2X^{-.0004}.
$$
Any nonzero distance is at least $2^{-n_1}T^{-2}=X^{-o(1)}$.
Since the second term has odd denominator we again obtain
$l'\equiv l\bmod Q$. The dyadic intervals covering (7)
are much longer than $Q$, so the reciprocal mass is
$O(m/Q)$ by spacing. This proves (25) by (16), without
any union cost over $\beta$.

Remove **entire terms** $b_1,b_2,d,e$ exceptional for
any nonzero vector used by the polynomial, using its
uniform bound after subtracting the constant coefficient.
For each vector the normalized mass with absolute sieve
coefficients is at most the bound in (25) up to polynomial
factors. Indeed $N/(MD')\gg X^{.001}$ absorbs rounding,
and the second estimate in (16) sums the sieve indices.
Group vectors by the nonempty set $I$ of their nonzero
coordinates, taking $i\in I$ with maximal $s_i$.
The union bound for this support costs at most
$$
                  m^{O(1)} 2^{\sum_{j\in I} k_j-s_i},
$$
since $\sum_{1\le |h|\le U}2^{v_2(h)}\ll U\ln(2U)$.
By (21) this is $o(m^{-100})$ on choosing $C_2$ large.
The powers of $m$ used here are absolute. The cost of
expanding the odd records has not entered this bound.

### The remaining terms

Apply the odd-record expansion from §7 once to the
bounded centered polynomial, keeping the cofactors,
interval, $r\bmod R'$ and the two angles as parameters.
Its common positive error majorant has second moment
$e^{-\Omega(J)}+X^{o(1)}/N$. The total error with absolute
sieve coefficients is $o(m^{-100})$ by (13) and Cauchy,
using the enlarged $J$. The zero constant coefficient
is preserved. All other angular coefficients have row
expansions using odd denominators and counting norm
bounded by $T$.

In each sieve class modulo $D'$ split the progression
index further into $R'$ classes, even when this is more
than needed. On each location interval the geometric
sum has frequency $D'R'(L'+M\beta)$, so it costs
$O(X^{.0005})$ by the exclusion (24). Since
$MD'R'\le X^{.799+o(1)}$ this saves $X^{-.0005+o(1)}$
relative to $N/(MD'R')$ after all modes, record terms
and intervals. Sum by (16). Combining this with the
constant coefficient and $w\ge.21$ on the event proves
(22), using the slack in (9).

For (23) majorize a single arc in the scalar turn
$c_1T_1+c_2T_2$ with arbitrary data-dependent center
and prescribed length $\rho$. Take degree $m$ and
enlargement $m^{-1/2}$. Now $h_i=c_i h$ has valuation
$O(\ln m)$ when nonzero, so (25) and a union bound over
$O(m)$ modes cost $o(1)$. The same proof gives the weighted
bound $9.9\rho+o(1)$ as in (19). Integration as in §7
gives (23).
