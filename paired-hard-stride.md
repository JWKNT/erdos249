# Large alternating sums at a variable prime stride

We obtain a lower bound of order $(\ln\ln m)/\ln m$ on the **actual**
alternating sums at every sufficiently large scale and for every
[disjoint progression](paired-disjoint.md#1-the-statistic). We keep the
strict pair, both signs, the odd pairing, the gap and the auxiliary
prime fixed. We may vary the stride within the progression. The length
can be prescribed in large ranges. The size of the integer labels
throughout this note is normalized by their modulus $2^m$.

The idea is to weight the starting positions so as to favor many primes
simultaneously. Their product is far too large for a direct count by
the Chinese remainder theorem. A prime stride moves their Fourier
frequencies. An exceptional stride has to divide a specific integer
for one of a short list of frequency combinations.

## 1. Result

Write $B=\ln m$, $N=\lfloor X^{.8}\rfloor$, $h=3H=2\Pi p_*$,
$U=\Pi p_*$, and let $I$ be the consecutive interval of
$t=3n-3+j$ in [the alternating test](paired-alternating.md#1-statement).
For an even length $M$ and a positive integer $q$ put
$$
 A_{M,q}(t)=\sum_{l=0}^{M-1}(-1)^l
       \operatorname{ctr}\big(D_m(2(N+ql))-D_m(i)\big),\qquad
             i=0,1 .
$$
Here $\operatorname{ctr}$ is the representative in $[-1/2,1/2)$ and
$\|\cdot\|$ denotes distance to the nearest integer. Define $E_{M,q}$
by replacing the centered label by $D_m(2(N+ql))-D_\infty(2(N+ql))$.
We allow $1\le M\le2N$ and $q=X^{o(1)}$, so the total displacement
is still $O(qNH)=o(X)$, and the original disjointness proof applies.

**Theorem.** Put
$$
 Q=\exp\left(\frac{m}{\sqrt{\ln B}}\right),\qquad
 \kappa=\frac{\ln B}{B}.
$$
Fix $A\ge1$ and $0<\epsilon<.439$. Take any even $M$ with
$$
               m/B^A\le M\le\exp(B^A).                            \tag{1}
$$
For all but a proportion $o(1)$ of primes $q$ in $[Q,2Q]$ we have
simultaneously for every center $y$ on the circle and either reference
$$
 \#\left\{t\in I:\ \|A_{M,q}(t)-y\|\ge
                \left(.878\frac{X}{2^m}-\epsilon\right)\kappa\right\}
              \ \ge\ X\exp\left(-O_{A,\epsilon}(m/\ln B)\right).  \tag{2}
$$
The same holds for all but a proportion $o(1)$ of even $M\in[N,2N]$,
again for all but a proportion $o(1)$ of the primes. The exceptional
primes may depend on the length. For these typical long lengths,
[Section 7](#7-the-coefficient-for-most-long-lengths) raises the threshold
to $((25/24)\cdot 2.634 X/2^m-\epsilon)\kappa$. The bounds hold also with $E_{M,q}$
in place of $A_{M,q}$ and are compatible with rationality.

The [box method](paired-hard-max.md) gives a different proof for
selected shorter lengths and parameters. Section 6 gives its counting
order at a smaller threshold by shortening the prime band. Here the choices in (1)
include $M$ near $m$, and the statement for long lengths does not
require finding rare congruences of $M$.

## 2. The entering slot

Put $v=t+m+1+2hN$, $v_l=v+2hql$, and $\Delta_sV(z)=V(z+s)-V(z)$.
The [entering identity](paired-universal-large.md#2-forcing-one-contribution-at-each-of-k-primes)
gives
$$
 W(t)=2^{-m}\sum_{l=0}^{M-1}(-1)^l\Delta_G\Delta_h V(v_l)
   =E_{M,q}(t+1)-2E_{M,q}(t)
   \equiv A_{M,q}(t+1)-2A_{M,q}(t)\pmod1 .                        \tag{3}
$$
We will find many starts with $W$ of each sign and
$$
        (2.634 X/2^m-3\epsilon)\kappa\le |W|\ll\kappa .           \tag{4}
$$

Partition the last $\epsilon X/10$ positions of $I$ except its last
point into blocks of $\lfloor X/m^3\rfloor$ consecutive integers,
ignoring any incomplete block. Write $t_0$ for a block's first point
and work within one class modulo $U$. Write
$$
 F_U(z)=\prod_{p\mid U,\ p\mid z}(1-1/p),\qquad
 a=2^{-m}t_0 F_U(v),\qquad b=2^{-m}(t_0+G)F_U(v+G),
$$
using prime indices. These factors are constant on the class. We
restrict to classes with
$$
                       a\ge 2.634 X/2^m-\epsilon .               \tag{5}
$$
A positive proportion depending only on $\epsilon$ qualify. Indeed
exclude primes through a sufficiently large fixed cutoff from $v$.
At the other primes of $U$ the mean of the sum of reciprocals of
prime divisors of $v$ is bounded by the tail of $\sum_p p^{-2}$,
so Markov's inequality suffices.

For $(d,U)=1$ put
$$
 L_d(z)=\sum_{l=0}^{M-1}(-1)^l\mathbf1_{d\mid z+2hql},\qquad
 f_d(z)=b\Delta_h L_d(z+G)-a\Delta_h L_d(z).
$$
The selected indices, when present, constitute one class of odd
step, so $|L_d|\le1$ and $|f_d|\ll1$. With
$$
              D=\exp\left(\frac{m}{(\ln B)^{3/4}}\right)
$$
we use
$$
 W_D(t)=-\sum_{\substack{1<d\le D\\(d,U)=1}}\frac{\mu(d)}d f_d(v).
$$
More precisely, over the class in our block, $W-W_D$ is the sum
of a function of supremum $O(m^{-2})$ and one of root mean square
$$
                   \ll (DB)^{-1/2}+m\sqrt{M/J},
       \qquad J=X/(m^3 U)=X^{1-.1/\ln 2+o(1)}.                  \tag{6}
$$
This is [the estimate on prescribed classes, equations (6)–(8)](paired-universal-large.md#3-keeping-the-other-prime-terms)
with empty prescribed prime set. In detail, in the divisor expansion
the terms affine along the progression cancel. Freezing the linear
prefactors costs $O(m^{-3})$ per divisor before its reciprocal
weight, by partial summation on a progression of odd step. The
additional displacement $O(hqM/X)=X^{-.055\ldots+o(1)}$ is negligible
here. Summing $1/d$ through $4X$ gives $O(m^{-2})$. The remaining
divisor tail is bounded by the cited large sieve estimate, which
allows an arbitrary stride. It uses only $M$ in the length bound
and therefore still applies when $qM>2N$.

## 3. A favorable arc at almost every selected prime

Take the primes
$$
 \mathcal P=\{p:m<p\le mB/(\ln B)^2,\ p\nmid hG(G-h)(G+h)\},
 \qquad \eta=B^{-A-4}.
$$
The excluded product is nonzero, since $p_*\mid h$ and $p_*\nmid G$,
and has logarithmic size $O(m)$. The prime number theorem and partial
summation therefore give
$$
          |\mathcal P|\ll m/(\ln B)^2,\qquad
                    \sum_{p\in\mathcal P}1/p=(1+o(1))\kappa .     \tag{7}
$$
Indeed the reciprocal sum before exclusions is asymptotic to
$\ln(B/(\ln B)^2)/B$, while exclusions cost $O(1/B)$.

For $p\in\mathcal P$ put $\alpha_p=\overline{4hq}\bmod p$, with a bar
denoting an inverse. In the cyclic coordinate $n=\alpha_p z\bmod p$,
$L_p(z)$ is the difference of the indicator of $1-l_p,\ldots,0$ and
its translate by $-\overline2$, where $l_p$ is the residue of $M/2$
in $[0,p)$. Indeed the even and odd indices give exactly these two
intervals after removing whole periods. Thus $f_p$ can change only
just after one of these sixteen positions in $n$,
$$
       -\alpha_p\delta-i\overline2-j M/2\bmod p,\qquad
       \delta\in\{0,h,G,G+h\},\qquad i,j\in\{0,1\}.               \tag{8}
$$
Call $p$ good if the circular distances between all these positions
are at least $\eta p$.

We show that the bad primes have total reciprocal weight $o(\kappa)$
for the choices in the theorem. First compare positions with identical
$\delta$. When $j$ agrees the distance is $(p-1)/2$. Otherwise a
failure implies $p\mid M+e$ for some $|e|\le2\eta p+1$. In (1)
all these integers are nonzero and have $O_A(B^{A-1})$ prime factors
above $m$. Since $p\le m B$, their union costs
$O_A((1+\eta mB)B^{A-1}/m)=o(\kappa)$ in reciprocal weight.
For uniform even $M\in[N,2N]$ the failure probability per prime is
$O(\eta+1/p)$ by counting residues, so the same conclusion holds
for all but a vanishing proportion of these lengths by Markov's
inequality.

When $\delta$ differs, $\alpha_p$ times the difference runs through
the nonzero residues as $q$ runs through these residues. Hence a failure
excludes $O(\eta p+1)$ classes of $q$ per prime, uniformly in $M$.
Each class contains $O(Q/(p\ln Q))$ primes $q\in[Q,2Q]$. One can use
the [elementary upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
on this progression of length $\asymp Q/p$ with cutoff $(Q/p)^{1/6}$,
omitting $p$ from its sieve primes. All least common multiples in the
sieve are then coprime to the step, and removing multiples of $p$
from the sum of $\mu^2(l)/\varphi(l)$ loses at most a fraction
$1/(p-1)$ of that sum. By the prime number theorem the failure
probability at $p$ is $O(\eta+1/p)$. Applying Markov's inequality
as before proves the assertion. Write $\mathcal S$ for the good
primes, so $\sum_{p\in\mathcal S}1/p=(1+o(1))\kappa$.

For every good prime and either sign $s=\pm1$, there is an interval
of at least $\eta p$ consecutive residues in $n$ where $s f_p(z)\ge a$.
Indeed $p\nmid M$ by (8), so $L_p$ is nonzero with mean zero.
Then $\Delta_h L_p$ is also nonzero with mean zero, since $p\nmid h$.
As $z$ advances by $G$ around the cycle, there is a negative value
followed by a nonnegative one and a positive value followed by a
nonpositive one. These give the two desired signs since $a,b\ge0$.
The spacing of the cuts in (8) gives the interval.

## 4. A product of trigonometric weights

Set $K=\lceil B^{2A+10}\rceil$ and
$$
 \Phi(x)=K^{-1}\left|\sum_{j=0}^{K-1}e(jx)\right|^2,\qquad
 e(x)=\exp(2\pi i x).
$$
Fix the desired sign $s$ and, for each $p\in\mathcal S$, let $c_p$
be a central residue in the favorable interval from Section 3.
Our weight on the class of starts is
$$
            R(v)=\prod_{p\in\mathcal S}
                         \Phi((\alpha_p v-c_p)/p).
$$
It is nonnegative, and both its supremum and the sum of the absolute
Fourier coefficients in this expansion are bounded by
$K^{|\mathcal S|}=\exp(O_A(m/\ln B))$. In the independent model of
uniform residues at distinct primes, $\mathbb E R=1$ since $K<p$
and each constant Fourier coefficient equals one. Under the measure
of density $R$, the residues remain independent and
$$
              \mathbb E[R\,s f_p(v)]\ge a-O(B^{-2})
                             \qquad(p\in\mathcal S).             \tag{9}
$$
Indeed outside the favorable interval the argument has distance
at least $\eta/3$ from an integer. There $\Phi\ll1/(K\eta^2)$ by
the geometric sum, and $|f_p|\ll1$.

We now justify the use of the independent model. Write
$L=\prod_{p\in\mathcal P}p$. For every choice of integers
$|j_p|<K$, $p\in\mathcal P$, set
$$
                   C=\sum_{p\in\mathcal P}
                                j_p\overline{4h}\,(L/p),
$$
where each inverse is modulo $p$. All frequencies in $R$ are
$C\bar q/L\bmod1$, where $\bar q$ is the inverse modulo $L$.
The use of **all** $\mathcal P$ here keeps the list of possible $C$
independent of the choice of $q$.

For all but $o(Q/\ln Q)$ candidate primes $q$ we have simultaneously
for all these $C$ and $1\le d\le D^2$
$$
          L\nmid dUC\quad\Longrightarrow\quad
                      \|dUC\bar q/L\|\ge X^{-.4}.                \tag{10}
$$
If this fails, let $z$ be the centered representative of
$dUC\bar q\bmod L$. Then $0<|qz|<2QLX^{-.4}<L/2$, so $q$ divides the
fixed nonzero centered representative of $dUC\bmod L$. For each $C,d$
there are $O(\ln L)=O(mB)$ such primes. The total number of exceptions
is at most
$$
      O\left(mB\,D^2(2K+1)^{|\mathcal P|}\right)=o(Q/\ln Q)
$$
by the exponents defining $D,Q$ and (7).

For any squarefree $d\le D^2$ coprime to $U$, and any bounded
function $F$ of $v\bmod d$ of supremum at most one, (10) gives
$$
 \left|\mathbb E_*[R(v)F(v)]-\mathbb E[R(v)F(v)]\right|
                               \ll X^{-.4},                       \tag{11}
$$
where $\mathbb E_*$ is the actual average on the class in the block,
and the second expectation is independent over primes. Indeed in
the Fourier expansion a frequency is $C\bar q/L+j/d$.
The step $U$ is coprime to both denominators, so integral frequencies
give exactly the independent mean. For a nonintegral frequency the
distance after multiplying by $U$ is at least $X^{-.4}/d$ by (10)
if $L\nmid dUC$, and at least $1/d$ otherwise. Its average on
$J+O(1)$ terms costs $O(d X^{.4}/J)$ by the geometric series.
The sum of absolute coefficients is at most
$d K^{|\mathcal S|}=X^{o(1)}$, so (6) gives (11).
In particular $\mathbb E_* R=1+O(X^{-.4})$.

## 5. The remaining divisors

First use the independent model and write $\mathbb E_R$ for
expectation under density $R$. The selected prime terms of $W_D$
give $Z=\sum_{p\in\mathcal S} f_p(v)/p$. By (9) and independence
$$
 \mathbb E_R[sZ]\ge (a-o(1))\kappa,\quad
 |Z|\ll\kappa,\quad
 \operatorname{Var}_R(Z)\ll\sum_{p>P}p^{-2}\ll1/(mB).
$$
The terms supported entirely on selected primes but involving at
least two of them cost $O(\kappa^2)$ in supremum by expanding
$\prod_{p\in\mathcal S}(1+1/p)$.

For the other divisors write $d=eg$ with $e$ supported on selected
primes and $g>1$ having none. For a pair of such divisors put
$l=(g_1,g_2)$. Condition on the selected residues and those at
primes of $l$. The conditional mean of $f_{e_i g_i}$ is
$(l/g_i)f_{e_i l}$, by averaging each divisibility test separately.
The remaining residues for the two divisors are disjoint, so
$$
        |\mathbb E_R[f_{e_1g_1}f_{e_2g_2}]|
                           \ll l^2/(g_1g_2).
$$
In the second moment the sums of $1/e_i$ cost bounded factors.
For the two $g_i$ it remains to bound
$$
            \sum_{g_1,g_2>1}\frac{(g_1,g_2)^2}{g_1^2g_2^2}
                                     \ll \frac1{mB},
$$
where both $g_i$ are coprime to $U$. Indeed the contribution with
$l>1$ costs at most $\zeta(2)^2\sum_{l>1,(l,U)=1}l^{-2}$,
which is $O(1/(mB))$ by summing over a prime factor above $P$.
When $l=1$ the bound is $O(1/(mB)^2)$.

Consequently $\mathbb E_R|W_D-\mathbb E_R Z|^2=o(\kappa^2)$.
Estimate (11) transfers this to the actual weighted average by
expanding the square, since every product of two divisor tests has
period dividing the product of their squarefree moduli, hence has
squarefree period at most $D^2$ by taking the least common multiple.
The total rounding loss is $O(X^{-.4}(1+\ln D)^2)$.
In (6) the first error is pointwise $o(\kappa)$, and the squared
norm of the other error, even multiplied by $\sup R$, is
$o(\kappa^2)$ since $m/\ln B=o(\ln D)$. This proves
$$
          \mathbb E_*[R\,|W-\mathbb E_R Z|^2]=o(\kappa^2).
$$
By (5) and $\mathbb E_*R=1+o(1)$, a weighted mass of at least
$1/2$ satisfies (4) with the designated sign. The fraction of starts
is thus at least $\exp(-O_A(m/\ln B))$ on each chosen class.
Summing over those classes and blocks gives the count in (2) up
to a constant factor, for each sign separately.

Finally take the sign of $\operatorname{ctr}(y)$, either sign at
zero. Since $|W|=o(1)$, we have $\|W+y\|\ge |W|$ for these starts.
By (3) this norm is at most
$\|A_{M,q}(t+1)-y\|+2\|A_{M,q}(t)-y\|$. At most two starts can
give the same output time, proving (2). The same argument applies
to $E_{M,q}$. No averaging over the unknown phase of $S$ is needed.

## 6. Trading size for a larger count

For any fixed $0<\theta<1$, the same conclusion holds with the threshold
in (2) multiplied by $\theta$ and the count increased to
$$
             X\exp\left(-O_{A,\epsilon,\theta}
                         (m\ln B/B^{1-\theta})\right).
$$
Indeed use the band $m<p\le m B^\theta$ in Section 3. Then
$|\mathcal P|\ll m/B^{1-\theta}$ and the reciprocal sum is
$(\theta+o(1))\kappa$. The loss in reciprocal weight from the
discarded cuts is still $o(\kappa)$. The bounds (10), (11) and
the error estimates in Section 5 are unchanged, while $\sup R$
is now at most $\exp(O_A(m\ln B/B^{1-\theta}))$. This gives the
claimed count from the same positive weighted mass.

## 7. The coefficient for most long lengths

For all but a proportion $o(1)$ of even lengths $M\in[N,2N]$, and
all but a proportion $o(1)$ of the primes $q\in[Q,2Q]$ for each
such length, we can **increase the threshold in (2)** to
$$
              \left(\frac{25}{24}\cdot 2.634\,\frac X{2^m}
                                 -\epsilon\right)\kappa .         \tag{12}
$$
The same improvement applies to the threshold before multiplying by
$\theta$ in Section 6. The two gains are an average local maximum
of $25/12$ and a transfer factor approaching $1/2$ in place of $1/3$.

### Four coordinates at a prime

For $p\in\mathcal P$ put, modulo one,
$$
 (z,d,g,w)_p
       =(\alpha_p/p,\ h\alpha_p/p,\ G\alpha_p/p,\ M/(2p)).
$$
For typical choices of $M,q$ as above the empirical measures on
these points with weights $1/p$, divided by their total weight, tend
to uniform measure on the four-dimensional torus. More precisely
the integral of any fixed bounded Riemann integrable function converges
in probability to its uniform average.

To verify this, first choose $q$ among **integers** of $[Q,2Q]$ and
$M/2$ among integers of $[N/2,N]$ independently. Use $\alpha_p=0$
when $p\mid q$, giving a permutation of all residues as $q\bmod p$
varies. For any fixed nonconstant Fourier character with indices
$(a_1,a_2,a_3,a_4)$, the complete mean at $p$ vanishes unless
$$
              p\mid a_4,\qquad p\mid a_1+a_2h+a_3G.
$$
These exceptions have total weight $o(\kappa)$. Indeed if $a_4=0$,
the latter integer is nonzero for large scales. A nonzero $a_1$
is impossible in an exact relation since $(h,G)\to\infty$ by the
prescriptions on $G$. With $a_1=0$, reduction modulo $p_*$ forces
$a_3=0$ since $p_*\mid h$ and $p_*\nmid G$, and then $a_2=0$.
The nonzero integer has log size $O(m)$, giving weight $O(1/B)$
for the exceptional primes.

Center each character by its complete mean. In the fourth moment
of their weighted sum, each product average can be replaced by its
complete mean at cost $O((mB)^4(1/Q+1/N))$ by counting the two
variables over periods. Thus up to a negligible error, distinct
primes can be treated as independent. Singleton factors vanish, so
the fourth moment is $O((\sum_{p\in\mathcal P}p^{-2})^2)
=O((mB)^{-2})$. Restricting to prime $q$ costs at most $O(\ln Q)$
in this bound by the prime number theorem. The result is $o(\kappa^4)$.
This proves the assertion for each fixed character, then by
trigonometric approximation for continuous functions, and by upper
and lower approximation for the stated functions. We may discard
the bad primes of Section 3, whose weight is $o(\kappa)$ in
probability. The argument works for either prime band.

### Computing the average maximum

On the circle let
$$
 L_w(x)=\mathbf1_{(-w,0]}(x)-\mathbf1_{(1/2-w,1/2]}(x),\qquad
 B_d(x)=L_w(x)-L_w(x+d),\qquad 0\le w<1 ,
$$
where the intervals are read modulo one. Define
$$
                m_*(d,g,w)=\max_x (B_d(x)-B_d(x+g)).
$$
The minimum is the negative of this maximum by translation by $1/2$.
Apart from coincidences between cuts, the functions are constant on
the intervals between the sixteen cuts
$-\delta-i/2-jw$ for $\delta=0,d,g,d+g$ and $i,j=0,1$.
The maximum depends only on the ordering of those cuts, so it is
Riemann integrable. Its uniform average is
$$
                       \int_{[0,1]^3}m_*(d,g,w)=25/12 .           \tag{13}
$$

For a direct calculation let $A_0(x)$ be $1$ on $(0,1/2]$ and $-1$
on $(1/2,1]$. Then $L_w=\Delta_w A_0/2$, so the function being
maximized is $\Delta_d\Delta_g\Delta_w A_0/2$. The maximum is invariant
under permuting the three shifts or negating any of them, since
negation only translates and changes the sign. Fold each uniform
shift into the form $x_i+b_i/2$ by negation, where $0<x_i<1/4$
are independent uniform and the $b_i$ are independent fair bits.
Sort the $x_i$ in increasing order, carrying their bits along.
Ignoring boundaries, the only possible changes of cut order within this
region occur at $x_3=x_1+x_2$ and $x_1+x_2+x_3=1/2$. Indeed an
equality of two cuts requires a signed sum with coefficients
$0,\pm1$ to be an integer multiple of $1/2$. The three regions
below have probabilities $1/2,1/3,1/6$. For the first, any one
specified coordinate exceeds the sum of the other two with probability
$1/6$ before sorting, by the volume of a simplex. The third has
probability $1/6$ by reflecting all three about $1/8$.

| Region | $100(x_1,x_2,x_3)$ used | Maxima in order $b_1+2b_2+4b_3=0,\ldots,7$ | Sum |
|---|---|---|---:|
| $x_3>x_1+x_2$ | $(3,8,18)$ | $1,2,1,4,1,2,1,4$ | 16 |
| $x_3<x_1+x_2$, sum below $1/2$ | $(9,13,15)$ | $2,2,1,3,1,2,2,4$ | 17 |
| Sum above $1/2$ | $(15,18,20)$ | $2,2,2,3,2,2,2,3$ | 18 |

For each entry take $d,g,w$ equal in order to $x_i+b_i/2$ and
evaluate $B_d(x)-B_d(x+g)$ at $x=j/100$, $0\le j<100$. These suffice
because all cuts are on this grid and values at the right endpoint
equal the interval values. The weighted sum of the last column
divided by eight gives (13).

### Choosing the arcs and treating later slots

At a good prime the cuts (8) in normalized coordinates differ from
the continuous cuts by at most $1/(2p)$, since $\overline2/p$ differs
from $1/2$ by that amount. Their circular ordering is unchanged.
On corresponding intervals the two integer-valued terms in
$f_p(v)=a(-\Delta_h L_p(v))+b\Delta_h L_p(v+G)$ have the values
$B_d(x)$ and $-B_d(x+g)$, respectively, for the coordinates at $p$.

Choose a sign $s$. Select an interval where the sum of these two
terms after multiplication by $s$ equals $m_*$ and both terms have
that sign or are zero. When $m_*\ge2$ the sign condition holds
automatically since each term has magnitude at most two. Otherwise
the cycle argument of Section 3 gives such an interval and
$m_*=1$. Choose the first qualifying continuous interval going
forwards from zero and let $x_*=x_*(d,g,w)$ be its midpoint.
For parameters outside these cases use zero if no interval qualifies.
This defines a piecewise affine choice off finitely many planes.
Use $c_p/p$ nearest to this midpoint in Section 4. The distance from
the discrete cuts is still at least $\eta/3$.

In (5) require the same lower bound also for $b$. This keeps a fixed
positive proportion of classes by the same proof, avoiding both
$v$ and $v+G$ at the small primes. The prime two poses no problem
since $G$ is even. By (9) with the chosen intervals, the weighted mean
of $sW(t)$ is therefore at least
$$
              \left((2.634 X/2^m-\epsilon)\frac{25}{12}
                                            -o(1)\right)\kappa .  \tag{14}
$$
Here we used (13), and all the second moment bounds of Section 5
still apply.

For every fixed positive integer $j$, the weighted mean of $W(t+j)$
is $o(\kappa)$. To see this, replace $v$ by $v+j$ in Section 2 and
use the corresponding two bounded frozen factors. Keep the very
same weight $R(v)$. The argument of Section 5 applies unchanged.
For its selected prime terms the two integer factors at $p$ now
have weighted averages approximated by
$$
             B_d(x_*+jz),\qquad -B_d(x_*+jz+g).                  \tag{15}
$$
The error is $o(1)$ after averaging over primes with the normalized
reciprocal weights. Indeed remove the parameters for which $x_*+jz$
is within a fixed radius $\lambda>0$ of one of the sixteen cuts.
Their limiting measure is $O(\lambda)$ by integration in $z$,
and their boundaries have measure zero by the piecewise affine
choice. Elsewhere the discrete shifts and rounding of the midpoint
cost $O(1/p)$ in position, and the Fejér weight leaves the
correct interval with probability $O(1/(K\lambda^2))$. Let
$\lambda$ decrease to zero after taking the limit. Both functions
in (15) are Riemann integrable and have integral zero by integration
in $z$ for $j\ge1$. This proves the asserted mean bound, uniformly
also in the two bounded factors since neither depends on $p$.

Fix any integer $l\ge2$, omitting the last $l$ positions of $I$ when
choosing the initial blocks. For both signs separately, (14) and the
concentration estimates of Section 5 now give a weighted mass
at least $1/2$ on which
$$
 Y_l(t)=\sum_{j=0}^{l-1}2^{l-1-j}W(t+j),\qquad
 sY_l(t)\ge 2^{l-1}\left((2.634 X/2^m-\epsilon)\frac{25}{12}
                                           -o(1)\right)\kappa ,
 \qquad |Y_l(t)|\ll_l\kappa .
$$
One may take a common error tending to zero for the finitely many
concentration bounds by Chebyshev's inequality. The typical-parameter
conclusions used here hold simultaneously for both signs and this
fixed $l$, in probability over the pair $(M,q)$. Markov's inequality
on conditional failure probabilities gives the claimed order of
quantifiers over lengths and strides.

Iterating (3) gives $A_{M,q}(t+l)-2^l A_{M,q}(t)\equiv Y_l(t)\pmod1$.
Taking $s$ to be the sign of $\operatorname{ctr}((2^l-1)y)$ shows
that one of these two observations has distance at least
$|Y_l(t)|/(2^l+1)$ from $y$. The transfer for $E_{M,q}$ is identical.
The ratio $2^{l-1}/(2^l+1)$ tends to $1/2$. Using a sufficiently
small fixed tolerance in (5) and (14) in place of $\epsilon$,
and then a sufficiently large fixed $l$, proves (12) with the
stated count. For Section 6 each occurrence of $\kappa$ in the
size estimates of this argument is replaced by $\theta\kappa$.
