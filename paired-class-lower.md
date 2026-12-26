# A growing discrepancy on smooth classes of the actual lists

Use the [disjoint proper-divisor lists](paired-disjoint.md#1-the-statistic)
with the original two positions, signs and odd pairing. Write
$$
 B=\ln m,\quad b=\ln2,\quad e(x)=\exp(2\pi i x),\qquad
 t=3n-3+j,\qquad A_t(r)=e(D_L(2r;n,j)).
$$
The allowed $t$ run through a consecutive integer interval $[U,V]$.
The first harmonic $A_t$ uses the actual short lists. It has no
reference term and contains no omitted slots.

## 1. Result

For every sufficiently large scale and every allowed gap and step,
there are $t\in[U,V]$, a $P$-smooth modulus $q=X^{.7+o(1)}\le X^{.7}$
and two **neighboring** residue classes $a,a+1$ with
$$
 \left|\sum_{\substack{r\in I\\r\equiv a\bmod q}} A_t(r)
       -\sum_{\substack{r\in I\\r\equiv a+1\bmod q}} A_t(r)\right|
                      \gg \frac{\sqrt m}{(\ln m)^{1/4}}.             \tag{1}
$$
Here $I=[N,N+N')$ is fixed in advance, independently of the gap
and step. We have $0\le N-N'\le X^{.72}$ and $q\mid N'$. At
unbounded integer scales we may take the **full** interval $N'=N$.
For the full interval at **every** sufficiently large scale, we
obtain (1) with the smaller lower bound $(\ln m)^{1/4}$, still
with two equal class sizes but allowing $q\nmid N$.

This is unconditional. The [smooth-class bound](paired-smooth-means.md)
under rationality for the same difference of unnormalized sums is
$X^{o(1)}$. Our lower bound grows, but is still within that range.
For the class means the lower bound has order $X^{-.1+o(1)}$
on the scale of powers of $X$. No contradiction to rationality follows.

## 2. A change at one entering slot

Keep $t$ in the first half of $[U,V]$ and set
$$
 W_t(r)=2^{-L}\sum_{u,v\in\{0,1\}}(-1)^{u+v}
          V_P(t+6Hr+3uH+vG+L+1),
$$
where $V_P$ denotes the function called $V$ in the disjoint-list
definition. We extend $A_t$ to the needed arguments by the same
formula. Translation by $6Ha$ in $t$ adds $a$ to $r$ because
$4\mid H$. Dropping the first integer slot after doubling gives
$$
                A_{t+1}(r)=A_t(r)^2 e(W_t(r)).                     \tag{2}
$$

Consider the four indices $r,r+1,r+N',r+N'+1$ for any $N'\sim N$.
Let $r$ vary uniformly through any interval of consecutive integers
in $[N,2N)$ of length $M\ge X^{.5}$. With probability $\gg1/\sqrt B$,
the multiplier in (2) at $r$ is at distance at least $1/2$ from one,
while those at the other three indices are within any prescribed
small fixed tolerance of one. We now prove this, uniformly in $t$
and the other parameters.

There are sixteen entering arguments. Their nonzero pairwise
differences have the form
$$
        (6w+3u)H+vG,\qquad u,v\in\{-1,0,1\},
$$
where $w$ is a difference of two of $0,1,N',N'+1$.
For $v\ne0$ nonvanishing follows from $p_*\mid H$, $p_*\nmid G$.
For $v=0$ equality of arguments would require $w=u=0$, so only
identical labels coincide. All arguments lie between $X$ and $4X$
since $NH=o(X)$.

Put $Y=X2^{-L}$ and designate the argument $a=t+6Hr+L+1$.
Its factor $F_P(a)$ from the [sieve identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
is independent of $r$. Put $z=2^{-L}t F_P(a)$, so that
$Y/B\ll z\le 4Y$ by Mertens' theorem and
$\ln(z/m)=\sqrt B/4+O(\ln B)$.
Use primes
$$
        mB^2<p\le z,\qquad |e(z/p)-1|\ge1,
$$
excluding any divisor of a difference of distinct entering arguments.
The remaining primes have reciprocal sum $\gg 1/\sqrt B$.
Indeed before either exclusion the sum of $1/p$ is
$(1/4+o(1))/\sqrt B$ by partial summation. The sum of
$e(z/p)/p$ is $O(1/B)$ by the [oscillatory prime estimate](paired-poisson.md#4-the-poisson-exponent-and-cancellation).
In detail, the same prime number theorem error with exponent $.55$
permits replacing the sum by the integral of
$e(z/x)/(x\ln x)$ with error $o(1/B)$ since $z/m\ll\exp(\sqrt B/4)$.
After substituting $w=z/x$ the integral starts at one and has
decreasing weight $1/(w\ln(z/w))\ll1/B$. Thus the reciprocal-weighted
mean of $|e(z/p)-1|^2$ tends to two, and the square is bounded by
four. The excluded divisors of differences have total reciprocal
weight $O(B^{-3})$ by the $O(m)$ logarithmic size of their product.

For each selected $p$ impose $p\mid a$. The probability is
$1/p+O(1/M)$ since $p\nmid6H$, and all other arguments avoid $p$.
Conditional on this class, for every prime $l>P$ except $p,p_*$,
divisibility of any one argument has probability at most
$1/l+O(p/M)$. Thus the probability of any further such prime
through $20Y$ is $O(B^{-1/2}+Yp/M)=o(1)$. The conditional mean of
$Y$ times the sum of reciprocals of prime divisors above $20Y$
over all sixteen arguments is
$$
                \ll 1/B+Y Bp/M+Y/p_*=o(1).
$$
Here we used $\sum_{l>20Y}1/l^2\ll1/(Y\ln Y)$ over primes
and Mertens' bound through $4X$. Consequently, except for a
conditional fraction $o(1)$, all the terms of $W_t$ at these
indices are $o(1)$ apart from the selected term, which is
$z/p+o(1)$. This follows from
$V_P(a)=aF_P(a)(1-\prod_{l\mid a,\ l>P}(1-1/l))-\mathbf1_{(a,\Pi)=1}$
and $2^{-L}|a-t|=o(1)$. The events with no further prime in
$(P,20Y]$ are disjoint for different selected primes. Summing
their probabilities proves the claim.

## 3. Variation between the two ends

Write
$$
 X_r(t)=A_t(r)-A_t(r+1)-A_t(r+N')+A_t(r+N'+1).
$$
For unit complex numbers $x_1,x_2,x_3,x_4$ with
$x_1+x_2=x_3+x_4$, either the two unordered pairs agree or
both pairs are antipodal. Indeed a nonzero midpoint determines
a unique chord of the unit circle. In the first case
$$
 |w x_1^2+x_2^2-x_3^2-x_4^2|=|w-1|,
$$
and in the second it is at least $2-|1+w|$. For $|w|=1$ and
$|w-1|\ge1/2$ both lower bounds are positive uniformly. By
compactness there are absolute $c,\eta>0$ such that if
$|x_1+x_2-x_3-x_4|<c$, then the second sum still has modulus
at least $c$ even after multiplying the last three squares by
unit numbers within $\eta$ of one.

Apply this to (2), with $x_1=A_t(r)$ and the other entries
ordered according to their signs. The event from Section 2
gives $\max(|X_r(t)|,|X_r(t+1)|)\ge c$. Therefore, on each of
the intervals of $r$ just considered,
$$
             \mathbb E_r (|X_r(t)|^2+|X_r(t+1)|^2)\gg B^{-1/2}.       \tag{3}
$$
This is an estimate on the observed phases with no assumption
on $S$.

## 4. A progression of large sum

We use the elementary Fourier argument for arithmetic progression
discrepancy. Let $D\ge 4$, $n_0=D^2$, and let $z_i$ be complex
numbers for $0\le i<n_0$, extended by zero elsewhere. Some
progression $a+dk$ in this interval, $1\le d\le D$ and
$0\le k<\ell\le D/2$, has
$$
 \left|\sum_{k=0}^{\ell-1}z_{a+dk}\right|^2
                  \gg \frac{D}{n_0}\sum_i|z_i|^2.                 \tag{4}
$$
Indeed put $l=\lfloor D/2\rfloor$ and sum the squared moduli
of all length-$l$ sums over integer starting indices and
$1\le d\le D$. By Parseval this is
$$
 \int_0^1\left|\sum_i z_i e(i\alpha)\right|^2
            \sum_{d=1}^D\left|\sum_{k=0}^{l-1}e(kd\alpha)\right|^2
                              \,d\alpha .
$$
At each $\alpha$, among $0,\alpha,\ldots,D\alpha$ modulo one
there are two at circular distance at most $1/(D+1)$, giving a
$d$ for which the inner geometric sum has modulus $\gg D$.
The integral is therefore $\gg D^2\sum_i|z_i|^2$. At most
$O(Dn_0)$ sums meet the support. Intersect a maximizing progression
with the support interval to prove (4).

## 5. Translating the progression into class sums

Take
$$
 D=\lfloor m/100\rfloor,\qquad
 q_0=2^{\lfloor\log_2(X^{.7}/D)\rfloor},\qquad
 R=q_0\operatorname{lcm}(1,\ldots,D),\qquad
 N'=R\lfloor N/R\rfloor.
$$
By the prime number theorem $R\le X^{.7+.01/b+o(1)}<X^{.72}$,
so $N'\sim N$. Fix any $t$ in the first half of the scan of
exponents. Apply (3) for $r=N+c+iq_0$ with $i$ fixed and
$0\le c\le q_0-2$. Each such interval fits since $D^2q_0=o(N)$.
Averaging over $0\le i<D^2$ gives a choice of $c$ and
$t'\in\{t,t+1\}$ with
$$
          \sum_{i<D^2}|X_{N+c+iq_0}(t')|^2\gg D^2/\sqrt B.
$$
Use (4) with these values. Put $q=q_0d$, which is $P$-smooth,
at most $X^{.7}$ and at least $q_0=X^{.7+o(1)}$.
Let $F(t'')$ be the difference in (1) at time $t''$ with
$a$ there replaced by $N+c$. For the progression starting at $a$
in (4), sliding both sums by $q\ell$ gives
$$
 \sum_{k=0}^{\ell-1}X_{N+c+(a+dk)q_0}(t')
           =F(t'+6Hq_0a)-F(t'+6H(q_0a+q\ell)).
$$
Indeed $q\mid N'$ and both classes start within the first $q$
indices of $I$. All the shifted times lie in $[U,V]$ since
$HD^2q_0=o(X)$. One of the two differences is at least half the
progression lower bound in modulus. This proves (1).

For the full-interval assertion, let $X$ vary over the integers
from $X_0=2^j$ through $3X_0/2$. Use $q_0$ computed at $X_0$
throughout this range. The bit length $m$ is constant so $D,R$
are fixed, and the bounds on $q$ and $R$ remain valid. As
$N=\lfloor X^{.8}\rfloor$ advances by at most one at each step
and covers an interval of length $\gg X_0^{.8}$, for some $X$
in this range $N$ is a multiple of $R$. This gives $N'=N$ at
unbounded scales.

## 6. The full interval at every scale

For this version put
$$
 D=\lfloor B/2\rfloor,\qquad L_0=\operatorname{lcm}(1,\ldots,D).
$$
Take a multiple $R$ of $\operatorname{lcm}(1,\ldots,\lfloor P\rfloor)$
in $(X^{.7}/(2D),X^{.7}/D]$ by multiplying by a power of two.
This is possible since the latter least common multiple is
$X^{.1/b+o(1)}$ by the prime number theorem. By the same pigeonhole
argument as in Section 4 there is $1\le u\le P$ with
$$
         \left\|\frac{uN}{R L_0}\right\|\le1/P .
$$
Here $\|\cdot\|$ is distance to an integer. Set $q_0=R/u$, a
$P$-smooth integer of size $X^{.7+o(1)}$. There exists a multiple
$M_0$ of $L_0$ with
$$
                |N/q_0-M_0|\le L_0/P=o(1),
$$
since $L_0=m^{1/2+o(1)}$.

Use $N'=q_0 M_0\sim N$ for the endpoint separation in (3), even
when it exceeds $N$. This time take $q_0/3\le c\le 2q_0/3$.
For **every** $1\le d\le D$ the classes of $N+c,N+c+1$ modulo
$q=q_0d$ in $[N,2N)$ have exactly $M_0/d$ members each.
Indeed, moving the right endpoint from $N+N'$ to $2N$ costs
$o(q_0)$ indices and neither class meets the changed part.
Thus the telescoping formula of Section 5 still holds with the
full interval in the definition of $F$. Applying (3) on this
range of $c$ and then (4) gives
$\gg\sqrt D/B^{1/4}\gg (\ln m)^{1/4}$ as asserted.

## 7. The full interval on a set of density one

On a set of integer scales $X$ of natural density one, the left side
of (1) with $I=[N,2N)$ is
$$
                        \gg \frac{\sqrt m}{(\ln m)^{3/4}}
$$
for some two neighboring classes of equal size and some $t$ as in
Section 1. The modulus is still $P$-smooth, $X^{.7+o(1)}\le X^{.7}$,
and need not divide $N$. The set of scales works simultaneously
for every allowed gap and step.

Work on a dyadic block $X_0\le X<2X_0$, $X_0=2^{m-1}$. Fix
$$
 D=\lfloor 10^{-5}m/B\rfloor,\qquad k=30D,\qquad
 L_0=\operatorname{lcm}(1,\ldots,D),\qquad
 Q=2^{\lfloor\log_2(X_0^{.7}/(D m^k))\rfloor}.
$$
We have $\ln L_0=(1+o(1))D$. By the prime number theorem there
are $(.05+o(1))m/B$ primes in $(P/2,P]$. Take $2k$ of them and
form $k$ pairs. Each binary word of length $k$ specifies a product
$u$ by choosing one prime from each pair. Retain a family
$\mathcal U$ of at least $\exp(3D)$ such products whose distinct
words differ in at least $k/4$ positions. Indeed a greedy choice
discards at most
$$
              \sum_{j\le k/4}\binom kj
                      \le 3^{k/4}(4/3)^k
$$
words per choice, and $2^k$ divided by this bound exceeds
$\exp(3D)$. For every retained product the candidate $q_0=Qu$
is $P$-smooth and
$$
        \frac{X_0^{.7}}{2D\,20^k}\le q_0\le \frac{X_0^{.7}}D .
$$
In particular $q_0=X^{.7+o(1)}$ uniformly, since $k=o(m)$.

Let $w=\lfloor N/Q\rfloor$. First sample $w$ uniformly over the
interval of integers between its two extreme values on the block.
Its length $T$ satisfies $T\asymp X_0^{.8}/Q\gg X_0^{.1}$.
For $u\in\mathcal U$ consider
$$
                   \mathcal E_u=\{w\bmod (L_0u)<u/4\},
$$
using least nonnegative residues. Uniformly over the products and
distinct pairs of products,
$$
 \Pr(\mathcal E_u)=\frac{1+o(1)}{4L_0},\qquad
 \Pr(\mathcal E_u\cap\mathcal E_v)=\frac{1+o(1)}{16L_0^2}.
$$
For the joint estimate use the common period
$L_0uv/(u,v)\le L_0 m^{2k}=X_0^{.0006/b+o(1)}=o(T)$.
Two residues in the respective windows give one class in this period
exactly when they agree modulo $g=L_0(u,v)$ by the Chinese remainder
theorem. In each window the counts per residue modulo $g$ have
relative error $o(1)$, since
$$
             \frac{g}{\min(u,v)}\le L_0(20/m)^{k/4}=o(1).
$$
Thus the number of compatible pairs is $(1+o(1))uv/(16g)$.
Dividing by the common period proves the joint estimate on a full
period, and a final incomplete period changes it by a relative
$O(L_0 m^{2k}/T)$. The single estimate follows by the same counting.

In fact the relative errors in both probability estimates are
$O(e^{-2D})$ by the bounds for $g/\min(u,v)$ and the period divided
by $T$. For $Z=\sum_{u\in\mathcal U}\mathbf1_{\mathcal E_u}$ this gives
$$
 \mathbb E Z\gg |\mathcal U|/L_0\ge e^{(2+o(1))D},\qquad
 \operatorname{Var}(Z)\le \mathbb E Z+O(e^{-2D}(\mathbb E Z)^2).
$$
Hence at most $O(Te^{-D})$ integers $w$ satisfy no event by
Chebyshev's inequality. Each $w$ arises from at most $O(QX_0^{.2})$
integer scales by the mean value theorem applied to $X^{.8}$.
It follows that all but $O(X_0e^{-D})$ scales in the block satisfy
some event, giving natural density one by summing the blocks.

For such a scale choose the corresponding $u$ and $q_0=Qu$. There
is a multiple $M_0$ of $L_0$ with
$$
          0\le N/q_0-M_0<1/4+1/u<1/3.
$$
Use $N'=q_0M_0$ in (3). The extra indices in
$[N+N',2N)$ miss both classes $N+c,N+c+1$ modulo every
$q=q_0d$, $1\le d\le D$, when $q_0/3\le c\le 2q_0/3$.
Indeed $q\mid N'$ and the extra interval has length less than
$q_0/3$. As in Section 6, (3) and (4) now give the lower bound
$\gg\sqrt D/B^{1/4}$ for the full interval, as required.
