# How small can two nearly equal tails be?

Take $S=\sum_{i\ge1}\varphi(i)2^{-i}$ and write
$$
 a_i=\varphi(i)/2,\quad s_n=\sum_{j\ge1}2^{-j}a_{n+j},\quad
 V_n=2s_n/n,\quad A_m(n)=\sum_{j=0}^{m-1}2^j a_{n-j}\pmod{2^m}.
$$
We use the smallest possible nonzero integer weights $+1,-1$.
We ask for the minimum common size of the two **positive** tails,
subject to near cancellation. We also obtain both strict signs
of the error and the exact midpoint with odd current pairing.

Use natural logarithms and put
$$
 L=\ln X,\quad B=\ln L,\quad W=\ln B,\quad b=\ln 2,\qquad
 \lambda_r=\ln\frac r{r-1},\quad C=\sum_{r\ \mathrm{prime}}\frac{\lambda_r}{r},
 \qquad A=\sqrt{W/b}\exp(-\sqrt{2bW}-C).
$$

## 1. The answer

For $n,n+d\in[2.4X,2.7X]$ one always has $V_n\ge(1-o(1))A$.
If $V_n\sim V_{n+d}$ then the following are sharp lower bounds
for **each** normalized tail, up to a factor $1+o(1)$.

| Gap $d$ | Minimum common size |
|---|---|
| Fixed positive integer | $2^d A$ |
| $\sqrt{W/b}\le d\le L^a$, for any fixed $a>0$ | $\sqrt{W/(2b)}\exp(-\sqrt{bW}-C)$ |
| $d=\prod_{r\le L^{4/5}}r$ over primes | $A$ |

The last gap is $X^{o(1)}$. The same conclusion holds for any
multiple of it up to $X^{1-\xi}$ for fixed $0<\xi<1$. This
includes the largest primorial below $X^{1/3}$ used in the
[unit-pair scan](experiments/adjacent/tail_pairs.md), since the
[prime number theorem](https://dlmf.nist.gov/27.12.E5) gives
$\sum_{r\le L^{4/5}}\ln r\sim L^{4/5}$ over primes.
For all the gaps here, matching
the normalized tails in ratio is equivalent to $s_n\sim s_{n+d}$.

Here is the interpolating formula for **every** $1\le d\le L^a$.
Set $c_d=1-2^{-d}$ and
$$
 R=\begin{cases}
 \sqrt{2bW+2(bd)^2}-bd & d<\sqrt{W/b},\\
 \sqrt{bW} & d\ge\sqrt{W/b},
 \end{cases}
 \qquad J=\lfloor R/b\rfloor,\quad u=\min(d,J),\quad N=J+u.
$$
The sharp common size is
$$
             F_d=e^{-R-b/2-C}\left[J^J(u/c_d)^u\right]^{1/N}.       \tag{1}
$$
For fixed $d$ use $R=\sqrt{2bW}-bd+o(1)$. For the primorial gap
write $F_d=A$ instead.

**Attainment.** Fix any $\eta>0$. There is a $c>0$ such that for
every sufficiently large $X$, every indicated gap, every prescribed
bit $1\le m\le c\sqrt L$ and either sign, there are at least
$X^{1-\eta}$ primes $p\in[2.47X,2.50X]$ satisfying
$$
 \begin{gathered}
 V_p\sim V_{p+d}\sim F_d,\qquad
 0<\pm(s_p-s_{p+d})\le X\exp(-c\sqrt L),\\
       A_m(p)-A_m(p+d)=2^{m-1}\pmod{2^m}.
 \end{gathered}                                                    \tag{2}
$$
For $m=o(\sqrt L)$ the count is $X^{1-o(1)}$. Each pair works
at $\gg X/\ln X$ depths $K\in[X,1.05X]$ with
$a_{p-K}-a_{p+d-K}$ odd. Indeed both current indices are in
$[K+3,2K+2]$. Use a prime $p-K=3\bmod4$ and exclude the
exceptional odd partners by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
The midpoint only depends on the last $m$ entries and $m<K$.

The minimum concerns the tails themselves. The bound on their
**difference** is much larger than $2^m$, so (2) does not prove
irrationality. We do not claim this difference bound is optimal.

## 2. A bound on the available Euler factors

Write $f(i)=\varphi(i)/i$. Uniformly in our interval,
$$
              V_n=\sum_{j\ge1}2^{-j}f(n+j)+O(1/X).                 \tag{3}
$$
For $d\le L^a$ use two lists of distinct offsets from $n$,
$$
                  1,\ldots,u\qquad\text{and}\qquad d+1,\ldots,d+J.
$$
For a single tail use $R=\sqrt{2bW}$, $J=\lfloor R/b\rfloor$,
$u=0$, $N=J$, and the one list $1,\ldots,J$. In both cases
$$
             \sum_h\ln(1/f(n+h))\le CN+W+O_a(\ln J).               \tag{4}
$$

Indeed each prime $r\le 2J+2$ hits $N/r+O(1)$ arguments.
By [Mertens' estimates](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)
their contribution is $CN+O(\ln\ln J+1)$, using
$N\sum_{r>2J+2}\lambda_r/r=O(1)$. Count each larger prime
that occurs at least once first with multiplicity one. Those
through $NL$ cost at most $\ln\ln(NL)+O(1)=W+O(1)$. The product
of the arguments is at most $(4X)^N$, so the rest cost $O(1)$.

A repeated larger prime hits at most once in each list, and
divides a nonzero difference $d+i-j$. We will also need to
exclude primes dividing an offset when $n$ is prime. Let
$D$ be the product of the distinct positive offsets and all
distinct absolute nonzero differences between lists, taking
each distinct integer only once. Then $\ln D=O_a(JB)$ and
$$
          \sum_{r\mid D}\lambda_r=O_a(1+\ln\ln(JB))=O_a(\ln J).
$$
Split at $JB$ and count factors above it by the product.
This proves (4). The last estimate explains the restriction
on $d$ in this two-list bound.

Suppose $V_n\sim V_{n+d}\sim T_0$. By (3) and the geometric
weights, the two sums of the terms
$$
 x_j=2^{-j} f(n+j),\qquad y_j=2^{-j} f(n+d+j)
$$
on their respective lists are at most $(c_d+o(1))T_0$ and
$(1+o(1))T_0$. For the first, subtract the part beyond $d$,
which is $2^{-d}(V_{n+d}+O(1/X))$. The additive errors are
negligible since even $f(n+1)\gg 1/B$ by the same product
bound split at $L$. Apply AM–GM separately to the two lists.
Taking logarithms and using (4) gives
$$
 N\ln T_0\ge J\ln J+u\ln(u/c_d)
     -\tfrac b2[J(J+1)+u(u+1)]-CN-W-o(J).
$$
For one list omit the $u$ term and take $T_0=V_n$. By construction
$$
                  W=NR-b(J^2+u^2)/2+O(1).                         \tag{5}
$$
Indeed the identity is exact with $R/b$ in place of $J$,
and rounding only changes terms at a stationary point of
$vR-bv^2/2$. This proves (1) as a lower bound, and the single
list gives $A$. In particular $F_d\asymp J e^{-R}$ for the
two lists, since $(u/J)\ln(u/J)$ is bounded.

## 3. A prime in a class with many further exclusions

Put
$$
 T=\gamma\sqrt L,\quad H=\lceil 8T\rceil,\quad
 Y=e^{5T},\quad z=L^{4/5},
$$
with $\gamma>0$ sufficiently small. Use a reduced class $v\bmod M$,
where $M\le X^\delta$ for a small fixed $\delta>0$. At each prime
$z<r\le Y$ not dividing $M$ we may forbid any set of at most
$2H$ unit residues for $p$. We require one qualification on the
class to handle an exceptional real character.

There is at most one primitive real character $\chi_*$ of
conductor $E\le X^\delta$ with a real zero
$\beta\ge1-1/(100\delta L)$. This follows by inducing two
candidates to their least common multiple, at most $X^{2\delta}$,
and applying the [zero-free region at the start of Thorner and Zaman](https://arxiv.org/pdf/2108.10878v2#page=1).
If this character exists and $E\mid M$, require
$\chi_*(v)=-1$. Then the number of surviving primes in
$[2.47X,2.50X]$ is at least
$$
                   \frac{X^{1-o(1)}}{\varphi(M)}.                \tag{6}
$$

Use the smooth prime average $\mathcal P_X$ of
[the primitive twist estimate](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
with a nonnegative smooth weight supported inside our interval
after scaling, equal to one on $[2.48,2.49]$. Set
$I=\varphi(M)\mathbf1_{p=v\bmod M}$. Then
$$
                          \mathcal P_X I\gg1.                    \tag{7}
$$
Indeed use [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
on the inner interval. Its factor $\lambda$ is at least $1/2$.
A secondary real zero above our threshold has the favorable sign
by our requirement, and a more distant one costs at most
$\exp(-1/(100\delta))$ there. Thus
$\lambda h/\varphi(M)\gg X^{1-\delta}$ for interval length
$h=0.01X$, exceeding the required $x^{32/37+\epsilon}$ with
$\epsilon=1/100$. Take $\delta$ small enough to make the
relative error less than $1/2$. For $M=1$ use the prime number
theorem.

Here are the details of the relative error in the sieve. Use
independent uniform units modulo $M$ and at the sieving primes,
with expectation $\mathbb E$. Write $G$ for the indicator of
surviving the exclusions and $\pi=\mathbb E G$. By Mertens,
$\pi\ge\exp(-O(H\ln\ln Y))=X^{-o(1)}$. Split the sieving primes
into bands $(Y^{2^{-i-1}},Y^{2^{-i}}]$. If $N_i$ counts hits
of forbidden residues in a band and $\pi_i=\Pr(N_i=0)$, then
$\mathbb E N_i=O(H)$ and $\pi_i\ge e^{-O(H)}$ uniformly.
For an even integer $k_0$ just above $C_1 H$, set
$$
 U_i=\sum_{j=0}^{k_0}(-1)^j\binom{N_i}j,\qquad D_i=\binom{N_i}{k_0+1}.
$$
Bonferroni gives $0\le U_i-\mathbf1_{N_i=0}\le D_i$.
For a sufficiently large fixed $C_1$, independence gives
$\mathbb E D_i\le (O(H))^{k_0+1}/(k_0+1)!\le e^{-H}\pi_i$.
Thus
$$
           P=\prod_i U_i-\sum_i D_i\prod_{j\ne i}U_j\le G,
           \qquad \mathbb E(G-P)=o(\pi)
$$
by telescoping and independence over $O(\ln L)$ bands.

Every multiplicative character in $IP$ has conductor at most
$M\exp(2(k_0+1)\ln Y)\le X^{1/100}$ by expanding the products,
on taking $\delta,\gamma$ sufficiently small. The Fourier
coefficients of $IP$ differ from those of $IG$ by $o(\pi)$
uniformly, since $\mathbb E I=1$. For any character nontrivial
at a sieving prime $r$, summing over the allowed residues
there by complement gives a coefficient of $IG$ of magnitude
at most
$$
                  \pi\,\frac{2H}{r-1-2H}=o(\pi).
$$
The sum of the absolute prime averages of all primitive
characters through $X^{1/100}$ is bounded by
[the twist estimate (1)](prime-transfer.md#1-a-summable-estimate-for-primitive-twists),
which uses [Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17).
Each character in the common modulus has a unique primitive
representative and they agree on our sampled primes. Hence
these terms together cost $o(\pi)$. The terms on $M$ alone
give $(\mathbb E P)\mathcal P_X I$ by independence. It follows
that $\mathcal P_X(IG)\ge\mathcal P_X(IP)\gg\pi$ by (7).
Removing the weights proves (6).

### Arranging the exceptional sign

All moduli below contain a power of two and every odd prime
through $z$ once. If $E$ has an odd prime factor greater than
$z$, keep one such factor out of all later choices for $M$.
It can be sieved as usual. Otherwise, if $E$ divides the part
already specified by these prime powers, reserve its largest
odd prime $r_*$. Indeed $E>L^2$ for large $X$ by
[Siegel's bound (1.2)](https://arxiv.org/pdf/2108.10878v2#page=2)
with exponent $1/4$. A primitive real conductor has 2-part
at most eight and squarefree odd part, so $r_*\gg B$ by the
prime number theorem.

We prescribe residues in increasing **ranges** of primes. In
the range containing $r_*$, leave its unit residue until last.
All other factors of the character have then been fixed.
Either character sign is available on $(r_*-1)/2$ units, so we
may also avoid any $o(r_*)$ specified hits. We detail the
number of such hits in each range below. If $E$ has excessive
2-part it cannot divide our final modulus and no adjustment
is needed.

## 4. The label conditions

Take $1\le m\le c_0 T$ for a sufficiently small absolute
$c_0>0$ and impose $p=1+2^m\bmod 2^{m+1}$. For each distinct
**nonzero** shift $h$ in
$$
              \{0,-1,\ldots,1-m\}\ \cup\ \{d,d-1,\ldots,d-m+1\}
$$
choose a different prime $q_h\in(e^{3T},2e^{3T}]$ congruent
to one modulo $2^{m+1}$ and not dividing $h$. Force
$p=-h\bmod q_h$. There are enough choices by
[Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1).
For a power of two the real primitive conductors divide eight,
so there is no secondary zero tending to one. The log modulus
is at most $(c_0 T+1)b$. Taking $c_0$ small makes the
interval main term exceed the required power and the relative
error less than $1/2$. The supply grows exponentially in $T$,
while each $h$ excludes at most $O(L)$ primes. We also omit the
one possible excluded factor of $E$.

Thus $2^m\mid a_{p+h}$ at these shifts by multiplicativity,
and $a_p=(p-1)/2$ has valuation exactly $m-1$. The earlier
label is $2^{m-1}$ modulo $2^m$. The later label is zero,
even if it includes the earlier center, since then the
coefficient of $a_p$ is $2^d$. The contribution of all
$q_h$ to the log modulus is $O(mT)$. In a sum of forward
Euler products with total absolute weights at most two,
including them changes the sum by $O(m e^{-3T})$. Thus in
choosing the other primes we may initially omit their effects.

## 5. Spending the prime factors on the two lists

Suppose first that $1\le d\le L^a$. In the following calculations
the factor at a shift $h$ is the product of $1-1/r$ over
assigned primes for which $p=-h\bmod r$. Use these products
instead of $f(p+h)$ in $x_j,y_j$ until we pass to actual primes.
We omit the primes of Section 4 except for two.

Set
$$
 z_0=\exp(B/J^{10}),\qquad z_1=L^{2/3},\qquad
 \epsilon=J^{-1/3},\qquad F=F_d .
$$
First assign the primes through $z_0$. Give any unit residue
to each odd prime through $2J+2$ and each prime dividing $D$
of Section 2 in this range, except a possible reserved $r_*$.
The sum of the initial negative log products is
$CN+O_a(\ln J)$ by the small-prime count of Section 2 and the
bound on divisors of $D$. Each individual loss is $O_a(\ln J)$.
Here $r_*\gg B\gg J$ if present.

At every other prime in the range, we can hit **any one**
of the marked offsets and no other, or avoid all of them.
This is why we excluded the prime divisors of $D$. The total
available $\lambda_r$, excluding any reserved prime, is at least
$W-O_a(\ln J)$ since $\ln\ln z_0=W-10\ln J$.

For each term, successively add prime factors until it is at
most its target, leaving it unchanged if it starts below.
The targets are
$$
       y_j:\ \frac{F e^{3\epsilon}}{J},\qquad
       x_j:\ \frac{c_d F e^{2\epsilon}}{u}\quad (2\le j\le u),
       \qquad x_1:\ 2F .                                         \tag{8}
$$
In particular the first term has room to decrease later.

We check the supply. First give $x_1$ the same formal target as
the other $x_j$. The sum of the logs of the initial terms divided
by their targets, allowing negative summands, is
$$
                   W-(3J+2u)\epsilon+O_a(\ln J)
$$
by (1) and (5). Increasing the target for $x_1$ only lowers
this demand. Every log ratio is $R-bj+O_a(\ln J)$, so replacing
negative demands by zero costs $O_a((\ln J)^2)$, from only the
last $O_a(\ln J)$ indices near $J$ in each list. Each overshoot
costs at most $O(1/J)$ in logarithm. Since $J\epsilon=J^{2/3}$,
there is enough supply. Assign every leftover prime in the
available pool a unit residue avoiding the lists, including the
reserved prime of this range with the required sign. It need
only avoid $N=o(r_*)$ hits.

The lost mass from terms initially below target is at most
$O_a(F\ln J/J)$ per list, as such terms in the first list
can occur only for $u\asymp J$. Also $2^{-J}=O(F/J)$. Thus
after extending the first list to $d$ terms and the second
to infinity, the current products give
$$
 \begin{aligned}
 x_1&=2F(1+O(1/J)),\\
 \sum_{2\le j\le d}x_j
    &= (1-1/u)c_d F e^{2\epsilon}+O_a(F\ln J/J),\\
 \sum_{j\ge1}y_j&=F e^{3\epsilon}+O_a(F\ln J/J).
 \end{aligned}                                                    \tag{9}
$$
The extension estimate uses only that all new factors are at
most one, so it remains valid under arbitrary further changes
to the unmarked terms.

## 6. Adjusting the difference at one shift

Ignoring $O((1+d)/X)$ from (3) and scaling, the difference
$2(s_p-s_{p+d})/p$ is
$$
             \mathcal D=\sum_{1\le j\le d}x_j
                             -c_d\sum_{j\ge1} y_j.                \tag{10}
$$
In the next two steps truncate both sums at the indicated
length $h_0$, retaining the upper limit $d$ when smaller.
The cost is at most $2^{1-h_0}$. The two lists in (10) have
disjoint offsets. For primes larger than $2h_0+2$, avoiding
all these hits is possible. To hit just offset one, we only
need to exclude primes dividing some $d+j-1$, $1\le j\le h_0$,
from the pool for this operation. Their number above $Z$
is $O_a(h_0 B/\ln Z)$ for $h_0\le H$.

### First adjustment

Use $h_0=\lceil 20B\rceil$ and primes $z_0<r\le z_1$.
To make the truncated difference $F/z_0$, the required
new first term, by (9), is
$$
   c_d F\left[e^{3\epsilon}-(1-1/u)e^{2\epsilon}\right]
            +O_a(F\ln J/J+F/z_0)
             \ \asymp\ F(\epsilon+1/u).
$$
It lies strictly between zero and the current $x_1$.
The required negative log change is at most
$\tfrac13\ln J+O_a(1)$. The available sum of $\lambda_r$ is
$10\ln J+O(1)$ by Mertens, even after the exclusions above
and any reserved prime, since $z_0$ exceeds every fixed
power of $B$ for large $X$. Hit offset one with consecutive
available primes until the next step would overshoot. Stop
with a remaining log demand at most $2/z_0$. Assign all
other primes in this range to avoid the truncated lists.
The possible reserved prime has $r_*>z_0$ and can avoid
$2h_0$ hits while fixing the character sign. The resulting
truncated difference is between $F/z_0$ and $O(F/z_0)$.

### Second adjustment

Extend both truncations to $h_0=H$. The change is
$O(2^{-20B})=o(F/z_0)$, including any new hits from primes
already assigned. Our target is now $\sigma e^{-T}$ for
$\sigma\in\{-1,1\}$. It still requires decreasing $x_1$,
by a logarithmic amount $O_a(1/(\epsilon z_0))=o(1)$.
The sum available from $z_1<r\le z/2$ tends to
$\ln(6/5)>0$ even after omitting $O_a(H)$ primes and a
possible reserved one. Proceed as before to remaining demand
at most $2/z_1$. In $(z/2,z]$ the available sum is
$\gg1/\ln z$ by the prime number theorem, so repeat to
remaining demand $v\le 3/z$. Give the unused primes unit
residues avoiding both lists, with the character sign when
needed since $2H=o(z_1)$.

### Final adjustment

While $v>e^{-2T}$, put $w=8/v$. Use eight fresh primes in
$$
          \left[w+\frac{w}{\ln w},\,w+\frac{2w}{\ln w}\right]
$$
each hitting just offset one. The
[prime number theorem with logarithmic saving](https://kskedlaya.org/ant/chapter-11.html)
gives $\gg w/(\ln w)^2$ choices before exclusions. Here
$w\ge 8z/3$, so this exceeds the $O_a(H)$ possible conflicts
with other shifts, the one possible omitted exceptional factor,
and the $O(T)$ earlier choices of this step. These primes are
below $e^{3T}$. Their log contributions sum to at most $v$
with remainder $v'\ll v/\ln w$, since each
$\lambda_r=1/r+O(1/r^2)$.

In particular $v'\le v/2$ for large $X$, justifying the $O(T)$
bound on earlier choices. More precisely, at every iteration
$\ln(1/v)$ increases by at least $\tfrac12\ln B$ since
$\ln w\gg B$. Thus the added log modulus is
$O(T^2/\ln B)=o(L)$. This leaves the difference in (10)
through $H$ equal to $\sigma e^{-T}+O(e^{-2T})$.

## 7. A gap sharing the small primes

For $d$ divisible by $\prod_{r\le z}r$, the forward products at each
common local index $j$ agree exactly through $z$, since
$p+j$ and $p+d+j$ are congruent at every such prime. Apply
the one-list construction with $R=\sqrt{2bW}$, $F=A$
and $J=\lfloor R/b\rfloor$. Specifically use the first
$J$ shifts of $p$ and give each term target
$A e^{3\epsilon}/J$. Assign the primes through $2J+2$ as
before and use all remaining primes through $z$ except any
reserved one. Each of them can hit any one shift with a
unit class. As in Section 5 the demand is at most
$W-3J\epsilon+O((\ln J)^2)$ including overshoots, below
the available $W-O(\ln J)$. Here (1) for a single list gives
$Je^{-R-b/2-C}=A(1+O(1/J))$, changing the demand by $O(1)$.
A reserved prime avoids the $J$ shifts while setting the
sign. By the same truncation estimate both sums are
$(1+o(1))A$, and their first terms are $\sim A/J$.

Take one extra prime $r\in(e^T,2e^T]$ avoiding the possible
exceptional factor, the offsets $1,d+1$ and their nonzero
differences from any other offset of the two length-$H$
lists. Only $O(H L)$ primes are excluded by these integer
divisibilities, so such a prime exists. To get a positive
difference make it divide $p+d+1$, and for a negative
difference make it divide $p+1$. This class is reduced and
affects just the desired term. Through $H$, the product
sums now differ with the prescribed sign and magnitude
$(1+o(1))A/(Jr)$.

## 8. Passing to actual primes

Combine all the imposed classes by the Chinese remainder theorem. The modulus satisfies
$$
                   \ln M=O(mT)+o(L)
$$
since the primes through $z$ cost $O(z)$. Take $\gamma$
small enough for Section 3 and for $M\le X^{\min(\eta/2,\delta)}$.
At all remaining primes through $Y$ avoid both forward lists
of length $H$ starting just after $p$ and $p+d$. In the
polylogarithmic case their union contains all terms used
in the final truncation of (10). The omitted first-list
terms with index greater than $H$ always have total tail cost
at most $2^{-H}$, independently of any coincidences.
Section 3 supplies (6). For $m=o(\sqrt L)$ the log modulus
is $o(L)$ with the **same fixed** $\gamma$.

Primes above $Y$ cost $O(L/Y)$ per product by counting prime
factors. Thus after reinstating the label primes, the total
error in the computed signed difference $2(s_p-s_{p+d})/p$
is at most
$$
       O\!\left(2^{-H}+L/Y+m e^{-3T}+(1+d)/X\right)=o(e^{-2T}).
$$
The primorial difference has magnitude $\asymp A e^{-T}/J$,
which dominates this error. The polylogarithmic difference is
$\sigma e^{-T}+O(e^{-2T})$. The later normalized tail still
has its stated asymptotic in either case, and hence so does
the earlier one. Taking $c$ smaller than both $\gamma/2$ and
$c_0\gamma$ proves (2).


## 9. What is necessary to attain the single-tail minimum twice?

Let $J_0=\lfloor\sqrt{2W/b}\rfloor$. If $V_n\sim V_{n+d}\sim A$
for positive gaps, necessarily $d\ge J_0$ eventually.
Indeed smaller gaps are covered by (1). Fixed ones cost a
factor at least two, and along any growing sequence of such
gaps $\sqrt{2bW}-R\gg\min(d,\sqrt W)$ tends to infinity.

For larger gaps, consider primes $r>2J_0+2$ hitting **both**
blocks of length $J_0$ just after the two endpoints. Then
$$
                \sum_{r\ \mathrm{hitting\ both}}\lambda_r
                           \ \ge\ W-o(\sqrt W).                   \tag{11}
$$
Indeed the one-list AM–GM inequality of Section 2, read in
reverse as a requirement on the loss, forces total log loss
at least $CJ_0+W-o(J_0)$ in each block. Subtract the small
primes as in (4). Each block must use $W-o(J_0)$ of the
larger-prime sum, while their union has at most $W+O(1)$
by the product bound on all $2J_0$ arguments. This proves (11).

Every prime counted in (11) divides
$\prod_{|i|<J_0}(d+i)$. Splitting its prime divisors at
$2J_0\ln(2d)$ gives the necessary growth condition
$$
                  \ln\ln\ln d\ \ge\ W-o(\sqrt W).
$$
Indeed the upper bound is $\ln\ln(2J_0\ln(2d))+O(1)$, and
(11) then forces $\ln\ln d\gg\ln J_0$ with ratio tending to
infinity. This condition alone says nothing about which primes
are shared. The primorial in Section 7 ensures that they hit
at identical local indices.

## 10. Several partners at the same depth

In the primorial case we can prescribe **any strict order**
of $s_p,s_{p+d},\ldots,s_{p+kd}$ for fixed $k\ge1$. All
normalized tails are asymptotic to $A$. Every pair
$(p,p+id)$, $1\le i\le k$, satisfies the error bound and
midpoint in (2), with the same $m$ and the same
$\gg_k X/\ln X$ choices of depth for odd current pairing.
The constant $c$ may now also depend on $k$.

To see this, include every later endpoint in Section 4, forcing
its whole label to zero. In Section 7 the first $H$ terms
agree in all product sums through $z$. Rank the desired tails
from smallest to largest, numbering from zero. At the endpoint
of rank $j$, assign a prime in
$$
                ((2j+1)e^T,(2j+2)e^T]
$$
hitting only its first forward shift. As in Section 7 exclude
divisors of that offset and of its nonzero differences from
all other offsets, as well as the possible exceptional factor.
The lists are disjoint since $d>H$. Thus the smallest desired
tail takes the largest decrease. Consecutive decreases differ
by $\gg_k A e^{-T}/J$, which dominates all errors including
the change from normalizing by $p+id$ to normalizing by $p$.

In Section 3 replace $2H$ by $(k+1)H$ and increase the
Bonferroni order by a constant factor depending on $k$.
The log modulus cost from the labels is $O_k(mT)$ and the
extra primes cost $O_k(T)$. Smaller fixed $\gamma$ suffices.
Finally take the union of the $k$ exceptional sets of depths
with an odd partner in the two-position sieve. They still
cost $o_k(X/\ln X)$. Thus the prescribed order gives, in
particular, independent choices of sign for all $k$ differences
from the same prime endpoint.

## 11. A finite check at one depth per bit

These searches fix an entire depth before selecting the prime for
each ordering. We used $d=210$, the largest primorial through
$X^{1/3}$ at both scales. An eligible prime has all the label
and current parity conditions of Section 10, with $p-K$ also
prime and $3\bmod4$. We use the stronger requirements
$p=1+2^m\bmod 2^{m+1}$, $A_m(p)=2^{m-1}$ and all the other
labels zero.

| $X$ | Bit $m$ | Depth $K$ | Tails | Eligible primes | Strict orders found |
|---|---|---|---|---|---|
| $2^{24}$ | 1 | 16,816,800 | 5 | 1,532 | 120 of 120 |
| $2^{24}$ | 2 | 16,786,770 | 4 | 639 | 24 of 24 |
| $2^{25}$ | 3 | 33,603,570 | 4 | 128 | 24 of 24 |

The [certificate table](experiments/adjacent/unit_orders.tsv)
lists indices in order of increasing tail, with index $i$
meaning $p+id$. For example $01234$ at bit one gives
$p=41{,}857{,}303$ and four negative differences from the
prime endpoint. Each row certifies a lower bound
$\texttt{margin97}/2^{97}$ on the smallest consecutive increase
and an upper bound $\texttt{upper97}/2^{97}$ on the largest
absolute difference from the first endpoint. For each order
we retained the smallest such upper bound in the search.
The table tests order and parity. It does not measure the
asymptotic minimum of Section 1.

Run $\texttt{python3}$ on
[the search script](experiments/adjacent/unit_orders.py)
to reproduce the table. The exact integer used for each tail
is $b_n=\sum_{j=1}^{96}2^{96-j}a_{n+j}$. The omitted part
satisfies $0\le 2^{96}s_n-b_n\le(n+98)/2$ by summing the
geometric series with $\varphi(n+j)\le n+j$. Thus the order
checks include the whole infinite tail.
