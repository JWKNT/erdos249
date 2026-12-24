# A depth within six million steps of almost every starting point

Put $a_i=\varphi(i)/2$ for $i\ge3$,
$$
 s_i=\sum_{h\ge1}2^{-h}a_{i+h},\qquad
 P_i=\sum_{t=3}^i2^{i-t}a_t,\qquad A_m(i)=P_i\bmod 2^m .
$$
For $i<j$, let $g=j-i$ and let $Q(i,j)$ be the positive reduced
denominator of $(P_j-2^gP_i)/(2^g-1)$. Use the same definition in
reverse order. We combine the [54-form construction](experiments/adjacent/tuple.md)
with the [matching argument](disjoint-midpoints.md).
The extra point is to keep **all** candidate pairs of prime forms
until after testing the proposed exceptional sets of depths
at all their scales.

## 1. Result

For every sufficiently large integer $X$ one can choose
$$
             Y\in\{\lfloor53X/j\rfloor:1\le j\le53\}
$$
such that, for all but $o(Y)$ integers $K\in[Y,1.05Y]$, some integer
$K'\in[K,K+6\,000\,000]\cap[Y,1.05Y]$ has the following property.

There are $\gg\log_2Y$ distinct levels
$(\log_2 Y)/50\,000\,000<m\le\lceil\log_2Y\rceil$.
At **each** level there are at least $Y/(\ln Y)^{933}$
pairs $i,j\in[2.4Y,2.7Y]$ with
$$
 \begin{gathered}
   i-K'\text{ prime }3\bmod4,\quad a_{j-K'}\text{ even},
   \quad A_m(i)-A_m(j)\equiv2^{m-1}\pmod{2^m},\\
   |s_i-s_j|\le Y^{1/2-1/4\,000\,000},\qquad g=|i-j|\ge Y^{10^{-8}},\\
   Q(i,j)>2^{(1/2-Y^{-5\cdot10^{-9}})g},\qquad
   \operatorname{ord}_{Q(i,j)}(2)=g .
 \end{gathered}                                                \tag{1}
$$
All chosen pairs can have disjoint endpoints even **across** levels.
The original two positions $i-K',j-K'$ belong to $[K'+3,2K'+2]$.
Their weighted columns $\sum_{v=1}^{K'}2^{K'-v}a_{n+v}$ reduce
to the endpoint labels since $m\le K'$, so (1) gives the midpoint
and odd current pairing with weights $+1,-1$.

The scale can differ from the one for the
[short-block result](disjoint-midpoints.md). The theorem leaves
open success at the exact starting depth for almost every $K$.
The bound for $|s_i-s_j|/2^m$ still grows with $Y$.

## 2. A balanced supply of centers

Use the exact notation $h_i,d_i,S,F,C_{\rm t}$ of the
[tuple construction](experiments/adjacent/tuple.md#1-the-tuple),
where $C_{\rm t}$ denotes its CRT constant. Put
$$
 f_i(t)=(Ft+C_{\rm t}+h_i)/d_i,\qquad
 x=(5/2)53SX/F,\qquad x\le t\le1.01x .
$$
Use $k=54$ and all $R=\binom{54}2$ pairs $r=(i,j)$ with $i<j$.
For each such pair write
$$
  Y_r=\lfloor53X/(j-i)\rfloor,\qquad
  n_r(t)=(Ft+C_{\rm t}+h_i)/(h_j-h_i)=u_r t+\beta_r .
$$
These are integral forms of fixed positive slope, with
$n_r(t)-1,n_r(t),n_r(t)+1$ inside $[2.4Y_r,2.7Y_r]$.
When both $f_i(t), f_j(t)$ are prime, the two consecutive
half-totients at $n_r(t),n_r(t)+1$ are affine in $t$.
By the [affine entropy estimate](affine-entropy.md),
for **every subset** of these hits for a fixed $r$,
$$
         \#\{t\text{ in the subset}\}\ll N^{1/\theta},\qquad
         \theta=1/2+\frac1{3\,300\,000},                            \tag{2}
$$
where $N$ is the number of distinct labels $A_{\lceil\log_2Y_r\rceil}$
on the three slots of those centers.

Put $L=\ln X$, $B=\ln L$, $w=B/\ln B$, and
$W=2\prod_{p\le w}p$ over primes. Take the fixed set $\mathcal P_0$ of all primes
$\le3000$ and all prime divisors of $F$. Put
$$
           W_0=2\prod_{p\in\mathcal P_0}p,\qquad C=6\,000\,000.
$$
For sufficiently large $X$ we have $W_0\mid W$. Fix one class
$t_0\bmod W_0$ on which every $f_i$ is coprime to $W_0$, possible
by admissibility. Use every class modulo $W$ above $t_0$ on which
all forms are coprime to $W$.

**Balanced sample.** There is a set $\mathcal T$ of integers in
the indicated interval, each giving at least two prime hits,
with the same positive number in every class just specified
and no others, of size
$$
                   M=|\mathcal T|\gg X/L^{925}.              \tag{3}
$$
Consequently for $t$ uniform on $\mathcal T$ the residues at
$p\le w$, $p\notin\mathcal P_0$ are independent, uniform on sets of size at
least $p-k$. It is important to take $w=B^{1-o(1)}$ in the
argument below.

Here are the changes to the [proof of the quantitative tuple count](experiments/adjacent/tuple.md#2-quantitative-prime-count).
Use the displayed $W$ above in the square weights, separately on
each allowed class. The argument there gives $\gg X/L^{924}$ two-hit
values per class, uniformly. Indeed $W=L^{o(1)}$, and the modulus
in Bombieri–Vinogradov, even after multiplication by a fixed slope,
is below $x^{1/2-\epsilon}$ with the same choice of cutoff
$x^{1/4-\epsilon}$. The residue is always reduced, and changing
the class has no cost because the error already takes a maximum.
The extra factor two in $W$ only refines the progression modulo
four. In the divisor sums all variables are still coprime to
$W$, and $\varphi(a_i W d)=a_i\varphi(Wd)$ for each fixed form
slope $a_i$.

More explicitly, in [Maynard, Sections 5–6](https://arxiv.org/pdf/1311.4600#page=9)
the discarded common prime factors in (5.12), (5.25), (6.5)
and (6.17) now exceed $w$, costing $O(1/w)$ relatively up to powers of $\ln w$.
The error parameters from (6.8) and (6.12) are $O(\ln w)$
and $O(\ln\ln x)$ respectively, still $o(\ln x/w)$.
Logarithmic savings of arbitrary fixed order in the progression
errors absorb powers of $W$. Thus the same strict margin from
$M_{54}>4$ gives $S_2-S_1\gg x(\ln x)^{k-1}$, since the main
scale is $x(\ln x)^k\varphi(W)^k/W^{k+1}$ up to fixed factors.
The fourth moment bound in the linked tuple proof discards the
progression and is unchanged. Cauchy–Schwarz gives the exponent
$17k+6=924$. Retain $\lfloor X/L^{925}\rfloor$ choices per
allowed class to get (3).

## 3. The matched endpoints and the shift

For each $t\in\mathcal T$ choose any pair $r$ giving both prime hits.
For each fixed $r$ construct the [three lists of matchings](disjoint-midpoints.md#2-counting-unmatched-labels)
on just these assigned centers, with $Y=Y_r$.
The estimate for infrequent labels there holds for any sample.
By (2), for some fixed $\epsilon>0$, at most $O(X^{1-\epsilon})$
centers for each $r$ can be infrequent in all three slots.
Thus all but $o(M)$ values of $t$ have a slot
$i=n_r(t)+s$, $s\in\{-1,0,1\}$, matched at
$d_r=\lfloor5\cdot10^{-10}\lceil\log_2 Y_r\rceil\rfloor$ or more
levels in the stated range. Fix one such slot per successful $t$
and one partner $j$ at each of $d_r$ of those levels. Within
a fixed $r,s$ and level, these edges belong to a matching.
An edge may have been selected in both orientations.

For any integer $A$ one can choose $1\le h\le C-1$ with
$$
          A-h\equiv3\bmod4,\qquad (A-h,W_0)=1.
$$
Indeed take the first $n=1\,499\,999$ positive choices meeting
the congruence modulo four. Each odd prime in $\mathcal P_0$
forbids one residue in the index of this progression. Here are
details of the [integer certificate](experiments/adjacent/depth_window.py).

For the first $i$ odd primes let $l_i(n),u_i(n)$ bound below
and above the survivors in any interval of $n$ integers, with
one arbitrary residue removed per prime. Start with $l_0(n)=u_0(n)=n$.
For the new prime $p$ take
$$
 \begin{aligned}
 l_i(n)&=\max(0,l_{i-1}(n)-u_{i-1}(\lceil n/p\rceil)),\\
 u_i(n)&=u_{i-1}(n)-l_{i-1}(\lfloor n/p\rfloor).
 \end{aligned}
$$
The removed progression has length between the two rounded values,
and the old exclusions still remove one residue each on that
progression. One can extend or shorten it at the end to apply
the quoted bounds. Through 3000 this gives at least 94,097 survivors.

For $3000<p\le2^{21}$, the primes dividing $F$ are exactly those
where two offsets $h_i$ coincide modulo $p$, by the construction
of $d_i$. There are 845 such primes. Summing the preceding upper
bound with the primes through 3000 and argument $\lceil n/p\rceil$
over them loses at most 31,344 survivors. Finally $F<2^{1\,100\,000}$
since $F$ divides the product of all gaps times the primorial through
54. Thus at most 52,380 larger prime factors remain, each excluding
at most one index. This leaves at least 10,373 choices. The largest
candidate is at most $4n<C$.

## 4. Prime sums against arbitrary subsets of this sample

Fix $r$ and any $E\subseteq\mathcal T$. Let $G$ be any
nonnegative function supported on $O(X)$ consecutive integers,
bounded by $2W_0$, with all differences $n_r(t)-v$ in
$[1,N]$ for $t\in E$ and $G(v)>0$, where $N=\lceil200X\rceil$.
Write $\vartheta(n)=(\ln n)\mathbf1_{n\text{ prime}}$,
$P>\max\mathcal P_0$ fixed, $D_P=\prod_{p\le P}p$, and
$$
                  V_P(n)=\frac{D_P}{\varphi(D_P)}
                              \mathbf1_{(n,D_P)=1}.
$$
Uniformly in $E,G$ one has
$$
 \left|\sum_{t\in E}\sum_v G(v)
       (\vartheta-V_P)(n_r(t)-v)\right|
                   \ll MX\big(P^{-1/2}+o_X(1)\big).            \tag{4}
$$
The implied constant may depend on the fixed tuple and $W_0$,
and the $o_X(1)$ is for fixed $P$.

### A finite Fourier approximation

Write $e(z)=\exp(2\pi i z)$,
$c_q(n)=\sum_{a\bmod q}^{*}e(an/q)$ over reduced classes,
and $Q=\lfloor L^{3000}\rfloor$. Put
$$
               V(n)=\sum_{q\le Q}\frac{\mu(q)}{\varphi(q)}c_q(n).
$$
Then
$$
          \sup_\alpha\left|\sum_{n=1}^N
                (\vartheta(n)-V(n))e(\alpha n)\right|
                               \ll X L^{-1000}.                \tag{5}
$$
Indeed within $2Q/N$ of a reduced $a/q$ with $q\le Q$ the
prime sum equals
$\mu(q)\sum_{n=1}^N e((\alpha-a/q)n)/\varphi(q)$ with error
$O(XL^{-1000})$ by
[Siegel–Walfisz and partial summation, Lemma 2.2](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=7).
The same main term occurs in $V$ from the fraction $-a/q$.
All other fractions contribute $O(Q^4)$ by separation $1/Q^2$
and the geometric sum bound. Outside these arcs, Dirichlet
approximation through $\lfloor N/Q\rfloor$ gives a reduced
denominator $Q<q\le N/Q$ with error at most $1/q^2$.
[Vaughan's bound, Lemma 3.1](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=11)
is $O((N/\sqrt Q+N^{4/5})(\ln N)^4)$ here.
The nearest fraction in the sum for $V$ costs $O(N/Q)$ and
all others together $O(Q^4)$. This proves (5).
Using von Mangoldt weights instead of logarithmic prime weights
in either estimate costs only $O(\sqrt N(\ln N)^2)$ from prime
powers. Orthogonality, Cauchy–Schwarz and injectivity of $n_r$ bound
the resulting error in (4) by
$O(XL^{-1000}\sqrt{MX})=o(MX)$.

### Removing the unneeded denominators

For sufficiently large $X$, $D_P\le Q$. By multiplication over
primes, $V_P$ is exactly the subsum of $V$ with $q\mid D_P$.
For the rest use Cauchy–Schwarz on the reduced fractions.
For $\widehat G(\alpha)=\sum_vG(v)e(v\alpha)$ we have
$$
          \sum_{q\le Q}\sum_a^*|\widehat G(a/q)|^2\ll X^2 .
$$
For example take disjoint intervals of length $1/X$ centered
at the fractions on the circle. The value of $|\widehat G|^2$
at each center is at most $X$ times its integral on the interval
plus the integral of its absolute derivative there. Translate
the support into $[0,O(X)]$ without changing the squares, then
use Parseval and Cauchy–Schwarz on the derivative.

It remains to show
$$
 \sum_{\substack{q\le Q,\ q\nmid D_P}}
   \frac{\mu^2(q)}{\varphi(q)^2}\sum_a^*
      \left|\sum_{t\in E}e(a n_r(t)/q)\right|^2
                  \ll M^2\big(P^{-1}+o_X(1)\big).             \tag{6}
$$
Expand the squares using Ramanujan sums, and bound those sums
in absolute value. The diagonal contributes
$\le M\sum_{q\le Q}1/\varphi(q)=o(M^2)$.
For distinct $t,t'$ put $d=n_r(t)-n_r(t')$ and
$$
 b_p(d)=\frac{|c_p(d)|}{(p-1)^2}
    =\begin{cases}
       1/(p-1)&p\mid d,\\
       1/(p-1)^2&p\nmid d.
      \end{cases}
$$
We may restore all pairs of $\mathcal T$ for this upper bound.
Take independent uniform $t,t'$ in $\mathcal T$. For $p\le w$,
the factors $1+b_p$ are independent across primes. Those
for $p\in\mathcal P_0$ are bounded in product by a fixed constant. For
$p\le w$, $p\notin\mathcal P_0$, $p\nmid u_r$ and $\Pr(p\mid d)\le1/(p-k)$,
so $\mathbb E b_p=O(1/p^2)$. Consequently
$$
      Z=\prod_{p\le w}(1+b_p(d)),\qquad
      \mathbb E Z^2\ll1,\qquad
      \mathbb E\left(Z-\prod_{p\le P}(1+b_p(d))\right)\ll1/P .\tag{7}
$$
These estimates include the diagonal with its actual finite
factors.

For $t\ne t'$ put $U=\prod_{p>w}(1+b_p(d))$ and use $U=1$ on
the diagonal. We claim $\mathbb E(U-1)^2=o(1)$. The factors from
$p\nmid d$ cost $1+o(1)$ uniformly. Put $z=B(\ln B)^2$.
The whole product from $w<p\le z$ is $1+o(1)$ even if all
divide $d$, by the [prime number theorem with remainder](https://dlmf.nist.gov/27.12.E5)
which gives $\sum_{w<p\le z}1/p=\ln(\ln z/\ln w)+O(1/\ln w)$
from partial summation. For
$U_1(d)=\prod_{p>z,\ p\mid d}(1+1/(p-1))$ take
$l=\lfloor z\rfloor$. For $p>z$ one has
$(1+1/(p-1))^l-1\ll l/p$. Expanding the product over squarefree
divisors and counting multiples gives
$$
     \sum_{1\le d\le N}U_1(d)^l
                \le N\prod_{p>z}(1+O(l/p^2))\ll N .
$$
Each nonzero difference occurs at most $M$ times. Thus
$\mathbb E U_1^l\ll X/M+1$ with value one on the diagonal.
It follows that $\mathbb E U_1^2\le (O(X/M+1))^{2/l}=1+o(1)$
by (3), since $l/B\to\infty$. This proves the claim.
The required off-diagonal sum in (6), divided by $M^2$, is
bounded by the expectation of the product difference in (7) plus
$\mathbb E[Z(U-1)]=o(1)$ by Cauchy–Schwarz, using multiplicativity
of $c_q$ on squarefree $q$. This proves (6), hence (4).

## 5. Finding a scale and a depth

Call a depth $K'$ in the permitted range for a scale $Y$
rich if for some fixed $r,s$ at this scale at least
$Y/(\ln Y)^{930}$ assigned endpoints $i=n_r(t)+s$
have $i-K'$ prime $3\bmod4$ and at least half of their
$d_r$ partners from Section 3 have $a_{j-K'}$ even.

Suppose, to the contrary, that along an unbounded sequence of
$X$ there is a fixed $\rho>0$ such that for **every** scale
$Y_r$ there are at least $\rho X$ integers $K$ with no rich
depth in $[K,K+C]$. Discard any $K$ within $C$ of the right
boundary. Give each pair $r$ its own list $\mathcal B_r$
of these remaining depths, of size at least $\rho X/2$.
Even for pairs at the same scale draw independently from the lists.

For $K\in\mathcal B_r$ use Section 3 with $A=n_r(t_0)-K$
to choose $1\le h_r(K)\le C-1$ and put $v_r(K)=K+h_r(K)$.
Then $n_r(t)-v_r(K)$ is always $3\bmod4$ and prime to $W_0$.
For any fixed list of drawn $K_r$, at each $p\le P,\,p\notin\mathcal P_0$ at
most $R$ further residues of $t$ are excluded if we insist
that all $n_r(t)-v_r(K_r)$ be prime to $p$. By balance, the
proportion satisfying all these conditions is at least
$$
          \prod_{p\le P,\,p\notin\mathcal P_0}\left(1-\frac R{p-k}\right)
                    \gg (\ln P)^{-C_1}                        \tag{8}
$$
for some fixed $C_1$. From now on $P>\max\mathcal P_0$ is a sufficiently
large constant, fixed before letting $X$ grow.

Let $b_r(t)$ be the proportion of $K\in\mathcal B_r$ with
$(n_r(t)-v_r(K),D_P)=1$. Averaging (8) gives
$\mathbb E_{t\in\mathcal T}\prod_r b_r(t)\ge \alpha$
with $\alpha=c_1(\ln P)^{-C_1}>0$. At least an $\alpha/2$
fraction of $t$ have **all** $b_r(t)\ge\alpha/2$.
After discarding the $o(M)$ unassigned points, pigeonhole
their chosen pair $r$ and slot $s$. This gives a set
$E\subset\mathcal T$ of size $\gg\alpha M$ with both fixed.

Use (4) with $G$ the multiplicity function of $v_r(K)$ for
$K\in\mathcal B_r$. It is bounded by $C<W_0$, since $h_r$
takes fewer than $C$ possible values. The local main term is
$\gg\rho\alpha^2 MX$ by construction. Choose $P$ so large
that the $O(P^{-1/2})$ term in (4) costs less than half this
lower bound after division by $MX$. We conclude that
$$
          \sum_{t\in E}\sum_{K\in\mathcal B_r}
                   \vartheta(n_r(t)-v_r(K))\gg_\rho MX.        \tag{9}
$$
Thus there are $\gg_\rho MX/L$ prime incidences. For every
one, the translated depth $K'=v_r(K)+s$ lies in $[K,K+C]$,
and $i-K'=n_r(t)-v_r(K)$ is the required prime.

Only $o(MX/L)$ incidences can lose more than half their
partners to odd entries. Indeed at a fixed endpoint and partner, the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
bounds the number of translated depths with $i-K'$ prime
$3\bmod4$ and $a_{j-K'}$ odd by $o(X/L)$ uniformly. The
translation has multiplicity at most $W_0$. Sum over partners
and divide by $d_r/2$. Since $i=n_r(t)+s$
is injective on $E$, some translated depth in one of the
proposed empty windows has $\gg_\rho M/L$ distinct qualifying
centers. This exceeds $Y_r/(\ln Y_r)^{930}$ by (3), since $M/L\gg X/L^{926}$. This contradicts the choice of the lists. Thus the minimum exceptional proportion over
the finite list of scales tends to zero.

Finally at any rich depth, double count the qualifying endpoints
and their partners with even current entry. Write $H$ for the
number of qualifying endpoints in the chosen $r,s$. Since each
contributes at least $d_r/2$ incidences and a level gets at most
$H$, at $\gg\log Y$ levels there are $\gg H$ such incidences.
Each is an edge of the original matching at its level. The two
orientations cannot both survive since just one endpoint has
odd current entry. Select $\lceil Y/(\ln Y)^{933}\rceil$ edges
per retained level successively. Each earlier edge forbids at
most two choices in a new matching, and the total number of
edges selected is $o(H)$. This proves (1).
