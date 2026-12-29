# Individual terms of the actual list and the scale of a small deletion

At every legal trial, each remote column contains order
$m/\ln m$ individual proper-divisor terms in any fixed positive
interval of real sizes on almost every row. We count **all** terms
in the interval over specified ranges of slots. In the full scan
the resulting asymptotic also holds over the whole list. The
interval width may shrink to any function growing relative to
$(\ln m)/m$.

This gives a sharp order for the largest individual changes
needed to affect the first harmonic under arbitrary deletions.

* Removing any selection of remote terms, each of size
  $o((\ln m)/m)$, changes the harmonic by $o(1)$.
* With size limit $.28(\ln m)/m$ one can realize either signed
  quarter turn on almost every row, by using two columns of the
  same sign. A single rule at the scale gives a vanishing
  **modified** harmonic at every gap, step and start, even with
  a linear row frequency and a true omission twist. Section 7
  proves both bounds.

Section 8 compares the individual angles at frequency one.
The sum of $1-\cos(2\pi u)$ over the individual actual terms
$u$ of one remote column is $\gg m^2/\ln m$ on almost every row.
Over the terms of the true omitted list its expectation is bounded.
These estimates allow exact compensation when the turns are
added. Strict separation for the intact means remains open.

## 1. Setting and the real interval count

Use the [disjoint trial](paired-disjoint.md#1-the-statistic)
at integer scale $x$. Write
$$
 \begin{gathered}
 m=\lfloor\log_2 x\rfloor+1,\qquad B=\ln m,\qquad
 P=m/10,\qquad \Pi=\prod_{q\le P}q,\qquad h=2p\Pi,\\
 N=\lfloor x^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{x}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Here and below $q$ denotes a prime. Take any legal strict gap
$F$ and step prime $m^3\le p\le2m^3$ with $p\nmid F+j$ for
$|j|\le3m$. Use the consecutive physical starts $t$ of the
scan and the original uniform rows $N\le r<2N$. With
$\Delta_a f(z)=f(z+a)-f(z)$, put
$$
 \begin{aligned}
 V(n)&=\sum_{1<d<n,\ d\mid n,\ (n/d,\Pi)=1}\varphi(d),&
 T_k(z)&=\sum_{j=1}^k2^{-j}V(z+j),\qquad k=L,m,\infty,\\
 D_k(z)&=\Delta_h\Delta_F T_k(z),&
 A_i&=D_L(t+2rh)-D_m(t+ih),\\
 U_i&=A_i-D_\infty(t+2rh)+D_\infty(t+ih),&
 e(z)&=\exp(2\pi\mathrm i z).
 \end{aligned}
$$
The actual reading is $A_i$ and the true omission is $U_i$, for
the two references $i=0,1$ of the original odd pairing. Each
remote column has base $y=t+2rh+s$ with $s\in\{0,h,F,F+h\}$
and respective sign $+,-,-,+$. In $U_i$ cancel the common slots
first. This leaves the remote tails beyond $L$ with the opposite
signs, and the reference tails beyond $m$ with the indicated
four signs. The basic sizes used below are
$x\le y+j\le4x$ for $1\le j\le 2m$ and
$Nh=x^{.8+.1/\ln 2+o(1)}=o(x^{.95})$.

Fix $0<\alpha<\beta<.4$ or $.6<\alpha<\beta<1$.
For $a,a+\delta$ in any fixed compact subinterval of $(0,\infty)$,
allow $\delta>0$ to depend on $x$, with $m\delta/B\to\infty$.

Count **all** pairs of slot and actual proper divisor
$$
 \begin{gathered}
      \alpha m\le j\le\beta m,\qquad
      n=y+j,\quad 1<d<n,\quad d\mid n,\quad (n/d,\Pi)=1,\\
                          a<2^{-j}\varphi(d)\le a+\delta .
 \end{gathered}                                                \tag{1}
$$
Then outside $o(N)$ rows their number is
$$
   \boxed{\displaystyle
            (1+o(1))\,(\beta-\alpha)e^{-\gamma_E}
                   \frac{m}{B}\ln(1+\delta/a),}               \tag{2}
$$
where $\gamma_E$ is Euler's constant. The convergence is uniform
over the trials and target intervals subject to the stated limits,
with exceptional rows allowed to depend on them. In particular
the typical list at a trial has $\asymp m/B$ individual terms in
any fixed real interval inside $(0,\infty)$, already in one
column and the indicated fraction of the slots. The column's
sign in the actual reading is unchanged.

It suffices to prove (2) on a slot interval of length $<P$ by
partitioning the range into a fixed number of such subintervals.
We use a fixed subinterval of positive fractional length in
what follows. Sections 2–4 treat $\beta<.4$ and §5 treats
$\alpha>.6$.

## 2. Fixing the small parts

At each slot let $g=\prod_{q\le P}q^{v_q(y+j)}$ denote the full
part supported
on primes through $P$, and $g_0=(y+j,\Pi)$ its fixed squarefree
part. Call an integer rough if it has no prime factor through $P$.
The original divisors are $d=gD$ with $D$ rough and $D\mid n$,
subject to $1<d<n$. For rough $D\le 4x$,
$$
            0\le 1-\varphi(D)/D\le \sum_{q\mid D}1/q\ll 1/B
                                                               \tag{3}
$$
by the bound on the number of prime factors. In particular
a divisor in (1) has
$$
             D\asymp R_j,\qquad R_j=2^j/\varphi(g).
$$

Uniformly over all slots we may assume
$$
                        g/g_0\le e^{\sqrt m} .                \tag{4}
$$
The probability of a violation at any slot is $o(1)$. Indeed a
larger $g/g_0$ has a divisor $d'$ between $e^{\sqrt m}$ and
$P e^{\sqrt m}$ supported on primes through $P$, by multiplying
one prime at a time. The probability $d'\mid g/g_0$ is
$\le 8/d'+1/N$ by counting in the linear progression, since
$2h$ has $2$-part eight. The reciprocal sum on these $d'$
is at most
$$
    e^{-\sqrt m/B}\prod_{q\le P}(1-q^{-1+1/B})^{-1}
                       \ll B^{O(1)} e^{-\sqrt m/B}
$$
by Mertens, bounding $q^{1/B}$ by an absolute constant.
This beats every inverse power of $m$, even after summing over
the slots.
In estimates at a slot count zero on failure of (4) there.

Choose $\kappa>0$ fixed with
$\kappa<\min(\alpha/4,(.8-2\beta)/4)$.
Only $O_\kappa(1)$ slots have $g_0>x^\kappa$. To see this,
take small fixed $c_\kappa>0$ with
$\sum_{q\le c_\kappa m}\ln q<\kappa\ln(x)/2$ by the prime
number theorem. Each remaining prime through $P$ hits at
most $O_\kappa(1)$ slots since they are consecutive. Their
aggregate log contribution is $O_\kappa(m)$, proving the count.
Also set aside the at most one slot hit by $p$, which divides
the step. All other slots will be called regular.

At any one or two slots partition the rows satisfying (4)
there into classes specifying $g$ exactly by $n\bmod \Pi g$.
These partitions are disjoint over the possible $g$, since
the residues see one power beyond the exact prime exponents.
For two slots the step in the row index divides the product
of their two small parts, since $\Pi\mid 2h$. It has no prime
factor above $P$. On regular slots
(4) gives $g\le x^{\kappa+o(1)}$, so each joint class
contains at least $x^{.8-2\kappa-o(1)}$ rows.

## 3. Reciprocal sums on a regular slot

Write $R=R_j$, and in this section assume
$x^{\alpha/2}\le R\ll x^\beta$. Define
$$
       \mathcal D_R=\{D\ \mathrm{rough}:aR<D\le(a+\delta)R\}.
$$
In particular $1<gD<n$ for $D$ in this set when $R=R_j$.
For the upper bound use $g/\varphi(g)\ll B$ by Mertens and
$2^j\ll x^\beta$.
By ordinary inclusion-exclusion,
$$
      \sum_{D\in\mathcal D_R}\frac1D
       =\prod_{q\le P}(1-1/q)\ln(1+\delta/a)+O(x^{-\alpha/3})
       =(1+o(1))\frac{e^{-\gamma_E}}{B}\ln(1+\delta/a).
                                                               \tag{5}
$$
Indeed each divisor of $\Pi$ costs $O(1/R)$ in harmonic
rounding, with $2^{\pi(P)}=x^{o(1)}$ divisors.

The reciprocal mass of the symmetric difference between
$\mathcal D_R$ and the true test $aR<\varphi(D)\le(a+\delta)R$
on rough $D\le4x$ is $O(1/(mB))$. To check this, the discrepancy
is contained in the union of the two events
$D>cR\ge\varphi(D)$ with $c=a,a+\delta$. By (3),
$D\asymp R$. For $0<D-cR\le R/m$ use (5) with the interval
width $1/m$ in the first equality. In the dyadic ranges
$uR<D-cR\le2uR$ with $1/m\le u\ll1$, a discrepancy requires
$\sum_{q\mid D}1/q\gg u$. We have
$$
  \sum_{uR<D-cR\le2uR,\ D\ \mathrm{rough}}
       \frac1D\left(\sum_{q\mid D}\frac1q\right)^2
      \ll u\left[\left(\sum_{q>P}q^{-2}\right)^2+
                               \sum_{q>P}q^{-3}\right]+B^2/R
      \ll u/(m^2B)+B^2/R .
$$
Indeed expand the square, bound the harmonic mass on multiples
of the least common multiple $[q,q']$ by
$O(u/[q,q']+1/R)$, and use primes only through $O(R)$ in
the rounding term. The final bound follows by the prime
counting estimate. Divide by $u^2$ and sum geometrically.
This proves the claimed discrepancy bound, uniformly also
for the moving endpoints.

For the variance we need
$$
   \sum_{D,E\in\mathcal D_R}\frac1{[D,E]}
             \ll \delta/B+\delta^2 m/B^3 .                    \tag{6}
$$
The diagonal costs $O(\delta/B)$ by (5). For different
$D,E$ put $v=(D,E)$, so $D=v d_1$, $E=v d_2$.
They contribute $1/(v d_1d_2)$. Drop coprimality for an
upper estimate. For $R/v\ge e^{\sqrt m}$, the sum of
$1/d_i$ over rough $d_i$ in
$(a R/v,(a+\delta)R/v]$ is $O(\delta/B)$ by inclusion-exclusion
over just the primes through $m^{1/3}$. Indeed the rounding
cost is $\exp(O(m^{1/3})-\sqrt m)$ and
$\ln(m^{1/3})=B/3$. Also
$$
             \sum_{v\le C R,\ v\ \mathrm{rough}}\frac1v
               \le\prod_{P<q\le C R}(1-1/q)^{-1}\ll m/B .
$$
This gives the second term of (6). For $R/v< e^{\sqrt m}$
a pair of distinct rough integers $d_1,d_2$ must include
one $>P$, so $R/v\gg m$. Each inner harmonic sum is
$O(\delta+v/R)=O(\delta)$ even without roughness.
The remaining sum of $1/v$ is $O(\sqrt m)$ by the indicated
range. Since $\sqrt m\ll m/B^3$, (6) follows.

## 4. Variance over slots

At each retained regular slot count $C_j$ by the test
$D\in\mathcal D_R,\ D\mid n$. Given the exact small parts of
one or two such slots as in §2, every rough $D$ without $p$
has hit probability $1/D+O(1/K)$, with $K\ge x^{.8-2\kappa-o(1)}$ the
class length. These hits force $1<gD<n$ as above. Multiples
of $p$ cannot hit, and excluding them costs
$O(\delta/p+1/R)=o(\delta/B)$ in (5) by dropping roughness.
For two different slots a common prime factor of $D,E$
would have to divide the nonzero slot difference of absolute
value $<P$. Thus the joint probability is zero in that case
and $1/(DE)+O(1/K)$ for coprime $D,E$ both prime to $p$.
At one slot it is at most $1/[D,E]+O(1/K)$ in every case.
The sum of absolute rounding errors in any of these computations
is $O(x^{2\beta-.8+2\kappa+o(1)})$ since $D,E\ll x^\beta$.

Let $L_0=e^{-\gamma_E}\ln(1+\delta/a)/B$. Using the actual
weights of the classes and the negligible cost of (4) gives
$$
     \mathbb E C_j=(1+o(1))L_0,\qquad
     \mathbb E C_j C_k\le(1+o(1))L_0^2\quad(j\ne k),
     \qquad
     \mathbb E C_j^2\ll L_0+\delta^2m/B^3 .
$$
Thus the sum over the retained regular slots has variance
$o((mL_0)^2)$, since $m L_0\to\infty$. By Chebyshev it has
the asymptotic (2) on the chosen slot subinterval in probability.
The expected number of changes when replacing each
$\mathcal D_R$ by the actual totient test is $O(1/B)+o(1)$
by §3, using the same one-slot CRT bound and summing over slots.

At any of the $O_\kappa(1)$ discarded slots satisfying
(4) the progression class has at least
$x^{.8-.1/\ln2-o(1)}$ terms since
$g\le\Pi e^{\sqrt m}=x^{.1/\ln2+o(1)}$. This is enough for
one-slot rounding throughout, even for all the discarded
slots. Use the trivial bound $O(1)$ on the harmonic
sum over $D\asymp R$. Even when $p\mid n$, the probability
is at most $p/D+O(1/K)$ for multiples of $p$, whose harmonic
sum is $O(1/p)$ by the same comparable interval estimate
after removing the factor $p$. Thus these exceptional slots
contribute $O_\kappa(1)$ in expectation. Together these errors
are $o(mL_0)$, proving (2) by Markov and restoring the event
(4) for every slot.

## 5. The late slots by counting complementary divisors

We now prove (2) with $.6<\alpha<\beta<1$. In this case
count $b=n/d$ instead of $D=d/g$. It is rough, and
$$
          2^{-j}\varphi(d)
            =\frac{2^{-j} n F_P(n)}b\frac{\varphi(D)}D,
              \qquad F_P(n)=\varphi(g)/g .                    \tag{7}
$$
Here $F_P(n)$ is fixed over the row sample at this slot, and $n$ in the numerator
can be frozen to its first value $n_*$ with relative error
$O(x^{-.05})$. Put $R=2^{-j}n_* F_P(n)$, which satisfies
$x^{(1-\beta)/2}\le R\ll x^{1-\alpha}$ by Mertens. Test $b$
by the rough interval
$$
                     R/(a+\delta)\le b<R/a.                   \tag{8}
$$
The endpoints are comparable to $R$ and have ratio
$1+\delta/a$ and difference $O(\delta R)$. Every
success gives $1<d<n$ without further exclusions. Thus
(5)–(6) and the probability argument of §4 apply with
$b$ replacing $D$ and no small-part split. Omit the $O(1)$
slots hit by $p$, of expected cost $O(1)$ as before.
For the other slots restore the exact (7) as follows.

Errors within $O(R/m)$ of the endpoints cost $O(1/(mB))$
per slot by inclusion-exclusion. At a greater distance
$\asymp uR$, $1/m\ll u\ll 1$, a discrepancy requires
$\sum_{q>P,\ q\mid D}1/q\gg u$ by (3). Primes $q>m^3$
contribute $O(m^{-2})$ deterministically by counting prime
factors. At two primes $P<q,q'\le m^3$ this requires
$b[q,q']\mid n$ for the term with $q,q'\mid D$ in the
expanded square, including the case that they also divide
$b$. Conversely this divisibility forces those two hits
when $b\mid n$. On the retained slots the probability is
at most $1/(b[q,q'])+1/N$, since $p$ cannot hit at all.
The sum of $1/b$ over the relevant window is $O(u)$ even
over all integers. The resulting second moment at this
window is
$$
                 O\left(\frac{u}{m^2 B}
                       +\frac{x^{1-\alpha}B^2}{N}\right).
$$
Divide by $u^2$ and sum dyadically to recover the same
$O(1/(mB))$ expected discrepancies per slot. This proves
the late assertion.

## 6. All slots in the full scan

For $y$ uniform on any interval of $\gg x$ consecutive
physical integers in the usual range, the count of (1)
over **all** $1\le j\le L$ is, outside $o(x)$ inputs,
$$
                 (1+o(1))e^{-\gamma_E}
                          \frac mB\ln(1+\delta/a).             \tag{9}
$$
The same holds through depth $m$. Consequently at each fixed
legal trial gap and step, for all but $o(x)$ physical starts
in the scan, all four original reference columns of either
reference have (9) and all four remote columns have (9) outside
$o(N)$ rows. This follows by translation and Markov, with errors
uniform over the input intervals. In particular the true remote
and reference lists are both covered by (9).

### Changing the sampling interval

Divide the physical interval into blocks of lengths comparable
to $x/m^5$, freezing $y$ in the numerator of (7) on each block
to relative error $O(m^{-5})$. Now use $g\le e^{\sqrt m}$
throughout. This fails somewhere with probability smaller
than any power of $m$ by the divisor bound in §2, here applied
to $g$ itself over consecutive physical inputs.

For one or two slots, specify these exact $g$ values by the
identity
$$
        \mathbf1_{n_{\le P}=g}
                =\sum_{s\mid\Pi}\mu(s)\,\mathbf1_{gs\mid n}
$$
for $g$ supported on the small primes. The total number of
terms over all allowed one-slot or two-slot specifications is
$x^{o(1)}$. Further conditions of divisibility by rough moduli
have CRT main terms independent of the small-prime conditions.
Precisely, if the additional congruences are compatible and
impose one class of modulus $d$ over all the rough primes,
their joint probability with a particular small-part pattern
is its true probability times $1/d$, up to a rounding cost
$O(2^{2\pi(P)}m^5/x)$. Indeed this is true on every term
of the expansion by coprimality and ordinary interval counting.
For incompatible rough conditions use zero. Thus all computations
with actual small-part weights remain valid with total
rounding error $x^{-1+o(1)}$ per one or two further rough
moduli, summing over the small-part data.

Fix $0<\epsilon<.1$. For
$\epsilon m\le j\le(.5-\epsilon)m$ the proof in §§3–4 now
applies with every slot regular, since $g\le e^{\sqrt m}$,
and $D,E\le x^{.5-\epsilon+o(1)}$ in the pair calculation.
For $(.5+\epsilon)m\le j\le(1-\epsilon)m$ use the proof in
§5 after the same small-part specifications. Formula (8)
uses $F_P(n)$ obtained from $g$, and the relevant complementary
divisors have the same size bound. As before split each of
these ranges into a fixed number of intervals shorter than $P$.
This proves (9) over the indicated ranges with the corresponding
fraction of $m$ in place of $m$.

### Missing slots

The central window $|j-m/2|\le\epsilon m$ requires only a
first moment upper bound. The early calculation (5), including
the totient correction, gives $O(\delta/B)$ per slot since
$D\ll x^{.5+\epsilon}$ suffices here.

For the two ends of the list use their respective tests from
§§3,5. In either calculation, at $R\ge e^{\sqrt m}$ we have
the upper bound $O(\delta/B)$ per slot by the same estimates
with the inclusion-exclusion upper bound through $m^{1/3}$
when needed. For the smaller $R$ the following details allow
even $\delta m/B$ increasing arbitrarily slowly. We may sum
the upper bounds for each fixed $g$ over the slots before
averaging over $g$. Indeed, after the small-part expansion the law
of $g$ is the same at each slot up to $x^{-1+o(1)}$ total
rounding, since the density for a fixed $g$ is
$\prod_{q\le P}(1-1/q)/g$.

At the early end, $R=2^j/\varphi(g)$ doubles each slot.
When $R$ is below a sufficiently small fixed multiple of $m$,
only $D=1$ is possible by (3), at $O(1)$ slots for each $g$
since the real target interval is contained in a fixed compact
subset of $(0,\infty)$. For $m\ll R\le e^{\sqrt m}$ the error
in replacing $\varphi(D)/D$ by one is $O(1/(\sqrt m B))$,
since $D\ll e^{\sqrt m}$ and each prime factor exceeds $P$.
Thus the harmonic cost per slot is
$O(\delta+1/(\sqrt m B)+1/R)$, bounding by all integers.
Only $O(\sqrt m)$ such slots occur.

At the late end $b>1$ is required, so $b>P$. Thus $R\gg m$
is necessary. For $m\ll R\le e^{\sqrt m}$ use the trivial
harmonic estimate $O(\delta+1/\sqrt m)$ on (8) with its
endpoints enlarged by $O(R/\sqrt m)$. A further discrepancy
requires $\sum_{q\mid D}1/q\gg1/\sqrt m$ over rough primes.
As in §5, for $q\le m^3$ use $bq\mid n$ and sum over
$b\asymp R$ and $q$ with weight $1/q$. This gives first
moment $O(1/(mB))$ and negligible rounding. Larger primes
cost $O(m^{-2})$ deterministically. Thus the additional
expected cost is $O(1/(\sqrt m B))$ per slot. Here the frozen
$R=2^{-j}n_*F_P(n)$ at fixed $g$ decreases geometrically up
to the negligible relative change in $n_*$, giving again
$O(\sqrt m)$ slots.

Together all the small ranges cost $O(1+\sqrt m\delta)$
in expectation, which is $o(m\delta/B)$. All other missing
slots cost $O(\epsilon m\delta/B)$ with absolute implied
constant for the fixed target compact set. Markov, followed
by $\epsilon\downarrow0$, proves (9).

## 7. Sharp size threshold for changes confined to tiny terms

Let $m^{-2}\le v\le1$, possibly varying with the scale, and
in one full remote column put
$$
   S_v(y)=\sum_{1\le j\le L}
       \sum_{\substack{1<d<y+j,\ d\mid y+j,\ ((y+j)/d,\Pi)=1\\
                        2^{-j}\varphi(d)\le v}}
                         2^{-j}\varphi(d).
$$
Then at every legal trial,
$$
 \begin{aligned}
   \mathbb E_r S_v(y)&=(e^{-\gamma_E}+o(1))mv/B,\\
   S_v(y)&\ge(.8e^{-\gamma_E}-o(1))mv/B
                                &&\text{outside }o(N)\text{ rows}.
 \end{aligned}                                                  \tag{10}
$$
For all but $o(x)$ physical starts at a given gap and step,
$S_v(y)=(e^{-\gamma_E}+o(1))mv/B$ outside $o(N)$ rows.
The assertions hold simultaneously for all four remote
columns, for a given $v$.

### Mean on the original rows

We may still assume (4) even for this expectation. Here is a
moment bound justifying the deletion. For $R'=n/g$ the number
of summands at one slot is at most $\tau(R')$, where $\tau$
counts divisors. Uniformly $\mathbb E\tau(R')^2\ll m^C$ for some
absolute $C$. Indeed remove prime factors of $R'$ above
$x^{.1}$, of which there are at most eleven with multiplicity.
Group the rest successively into products at most $x^{.2}$,
starting a new group when adjoining the next prime would
exceed that bound. Each completed group except possibly the
last exceeds $x^{.1}$, so there are at most twelve groups.
By submultiplicativity,
$$
      \tau(R')^2\ll\sum_{d\mid R',\ d\le x^{.2}}\tau(d)^{24}.
$$
For rough $d\le x^{.2}$ use $\Pr(d\mid n)\le (p,d)/d+1/N$.
The reciprocal divisor moment is polynomial in $m$ by
$\prod_{q\le x^{.2}}\sum_{l\ge0}(l+1)^{24}/q^l\ll m^C$
from Mertens. The extra factor $p\le 2m^3$ is harmless.
Cauchy and §2 therefore allow the removal of all exceptional
power patterns at cost $o(v)$ even after summing over slots.

For $j\le m/2$ use $d=gD$ and $R=v2^j/\varphi(g)$.
On each of the small-part classes of §2,
$$
           2^{-j}\varphi(d)=v\,\varphi(D)/R.
$$
The relevant $D$ lie below $(1+O(1/B))R$, and all rough
$D\le R$ qualify apart from the endpoint $d=1$.
The endpoint $d=n$ cannot arise since $gD\ll 2^j B\ll x$.
By one-slot counting the expected contribution on this class
is bounded above by
$$
      \frac{v}{R}\sum_{\substack{D\le(1+C/B)R\\D\ \mathrm{rough}}}
             \frac{\varphi(D)}D+O(vx^{-.1})                   \tag{11}
$$
at a slot not hit by $p$, using the class length bound of §4.
For a lower bound use $D\le R$, dropping multiples of $p$ and
$D=1$. In (11) this costs at most $O(v/p+v/R)$ from those
deletions. The sum of $\varphi(D)/D$ differs relatively from
the rough integer count by $O(1/B)$ by (3). When
$R\ge e^{m/\sqrt B}$ the rough count through $R$ is
$(e^{-\gamma_E}+o(1))R/B$ by inclusion-exclusion through $P$,
since $2^{\pi(P)}=e^{O(m/B)}$. Thus these slots contribute
$(e^{-\gamma_E}+o(1))v/B$ each. When
$e^{\sqrt m}\le R<e^{m/\sqrt B}$ the upper bound is
$O(v/B)$ by inclusion-exclusion through $m^{1/3}$.
For the rest use $O(v)$. Even on a slot hit by $p$, replacing
the summands of (11) by $(p,D)\varphi(D)/D$ gives $O(v)$.

There are $O(1)$ slots hit by $p$. There are
$O(\sqrt m B)=o(m/B)$ slots with $\ln g_0>\sqrt m$ since
$\sum_j\ln g_0\ll mB$. On the other slots $\ln g\le2\sqrt m$
by (4), so $R<e^{\sqrt m}$ requires $j=O(\sqrt m)$ and
$R<e^{m/\sqrt B}$ requires $j=O(m/\sqrt B)$.
These estimates and the true weights of the classes give
the claimed mean on the first half.

For $j>m/2$ use (7) with $R=2^{-j}n_*F_P(n)/v$.
Now each term has size $(1+O(1/B))vR/b$, with $b>1$ rough.
The accepted $b$ must exceed $(1-C/B)R$, and those above
$(1+C/B)R$ qualify whenever $b\mid n$ and $b<n$.
We have $R\ll\sqrt x\,m^2$. For $R\ge e^{m/\sqrt B}$,
$$
         R\sum_{b\ge (1\pm C/B)R,\ b\ \mathrm{rough}}\frac1{b^2}
                   =(e^{-\gamma_E}+o(1))/B
$$
by the same inclusion-exclusion and partial summation.
One can truncate the lower bound at $mR<n$, losing $O(1/m)$,
and remove multiples of $p$ at cost $O(1/p)$.
As usual the rounding cost before the factor $v$ is
$O(Rm/N)=o(1/B)$. Thus except at a slot hit by $p$ the same
leading term follows. For $R\ge e^{\sqrt m}$ but below
$e^{m/\sqrt B}$ we have the upper bound $O(v/B)$ by the
smaller sieve. In all other cases use $O(v)$, valid also
with an additional factor $(p,b)$ since
$R\sum_{b\gg R}(p,b)/b^2\ll1$. By $F_P(n)\gg1/B$ the
latter crude bound is needed at only $O(\sqrt m)$ slots,
while the main asymptotic holds at all but $O(m/\sqrt B)$
slots of this half. This proves the expectation in (10).

### Lower bounds on the real mass

For fixed $0<a_0<b_0\le1$, on the regular slots the counts in
$(a_0v,b_0v]$ have the same asymptotics as (2) with logarithm
$\ln(b_0/a_0)$ on each early or late interval in §§1,5.
Indeed insert $v$ in the early $R$ and divide the late $R$
by $v$ as just done. All exponential size bounds there have
the same slack, since $v^{-1}$ is polynomial in $m$.
The relative totient comparison (3) now suffices simply by
enlarging and shrinking the intervals by a factor $1+O(1/B)$.
For the lower estimates only we may drop exceptional slots.

Use a fixed finite subdivision of $0<u\le1$ away from zero
and apply these estimates to $u=(2^{-j}\varphi(d))/v$.
Multiply each count by its lower endpoint times $v$.
The limiting integral $\int_0^1 u\,du/u$ is one. The early
and late proportional slot ranges exhaust a fraction $.8$
in the limit, proving the second line of (10). For ordinary
physical starts, §6 gives the corresponding lower estimate
on all but an arbitrarily small fraction of the slots by
the same rescaling and omitting the central and endpoint
windows. The expectation on the actual rows already proved
matches this full lower estimate. Thus after averaging over
starts the normalized mass tends in probability to
$e^{-\gamma_E}$.
Its negative deviation is bounded and tends
to zero in probability, so the matching expectation forces
the positive deviation to have mean tending to zero.
Markov gives the claimed result for typical starts.

### Consequences for deletion at frequency one

* Any alteration consisting only of deleting remote individual
  terms of size $o(B/m)$ changes the original first harmonic
  by $o(1)$ in row mean, uniformly over the trials and arbitrary
  choices of these terms, even after any unit-modulus twist.
  Indeed use $|e(a)-e(b)|\le 2\pi|a-b|$ and the first line of
  (10) summed over the four columns, replacing any smaller
  cutoff by at least $m^{-2}$.
* Conversely, terms of individual size at most $.28 B/m$
  suffice to realize either signed quarter turn within $o(1)$
  on almost every row of every trial. Each of the two positive
  columns supplies the lower bound in (10), and
  $2\cdot.8 e^{-\gamma_E}\cdot.28>1/4$. The negative columns
  give the same. Take terms successively in any fixed order
  until their mass first reaches $1/4$. The overshoot is at
  most $.28B/m$. If the mass is insufficient use no deletion.
  All weights, slots and signs of the remaining terms are
  original.
* In particular one common rule can realize a vanishing
  modified harmonic after any row frequency and true omission
  twist $|\ell|\le x$, at every trial simultaneously. Use an
  independent fair bit at each $y=t+2rh$ to choose the sign for
  the preceding greedy deletion. The rule uses the four column
  bases and the sizes of their actual terms.
  Its expected multiplier on a row with both signs available
  is $O(B/m)$ by the opposite quarter turns. Rows failing the
  condition cost $o(1)$ by (10). For each trial the bits are
  independent across rows, so concentration at tolerance $1/m$
  costs $4\exp(-cN/m^2)$ for a complex mean. Take a union over
  the polynomially many integer trials and meshes of spacing
  $x^{-4}$ in the frequency modulo one and in $\ell$. For the
  modified reading $\widetilde A_i$ we use the mean of
  $e(\widetilde A_i-\ell U_i+\lambda r)$.
  The stated concentration follows from the bounded independent
  exponential moment estimate on its real and imaginary parts,
  since $r\mapsto y$ is injective. The mesh error is
  $O(x^{-4}(N+x))$ by $|U_i|\ll x$, and the failure probability
  beats every inverse polynomial in $x$. Thus a single bit array
  gives
  $$
        \sup_{|\ell|\le x,\ \lambda\in\mathbb R}
               |\mathbb E_r e(\widetilde A_i-\ell U_i+\lambda r)|
                                                   =o(1)
  $$
  simultaneously for all these experiments. The true omissions
  and both reference lists remain unchanged.

## 8. The individual first harmonics

At each slot put $n=y+j$ as in §1. The actual list in one
remote column contains all terms
$$
             v_{j,d}=2^{-j}\varphi(d),\quad
   1\le j\le L,\quad d\mid n,\quad 1<d<n,\quad n/d\ \text{rough}.
$$
Its common sign may be applied throughout. Consider just the terms
$$
    .01m\le j\le .02m,\qquad
    d=gUq,\qquad 1\le U\le x^{.003}\ \text{rough},\qquad
                          x^{.25}<q\le x^{.32}\ \text{prime}. \tag{12}
$$
Take only slots with $(n,\Pi)\le x^{.001}$ and $p\nmid n$,
and inputs with $g/(n,\Pi)\le e^{\sqrt m}$.
Then for every fixed circular arc $I$,
$$
      \#\{(j,d)\text{ in (12)}:v_{j,d}\bmod1\in I\}
            =\left(c_0|I|+o(1)\right)m^2/B                     \tag{13}
$$
outside $o(N)$ rows, uniformly over trials, where
$$
                 c_0=.01\cdot.003(\ln2)e^{-\gamma_E}
                                         \ln(.32/.25)>0 .
$$
Here $|I|$ denotes length in turns. In fact this holds uniformly over arcs by finite subdivision.
The corresponding counts for all four bases hold simultaneously.

Write $\mathcal L(\mathcal D)=\sum_{v\in\mathcal D}(1-\cos(2\pi v))$
for a signed list of turns, before summing its turns together.
Then uniformly on the original rows,
$$
 \begin{aligned}
   \mathcal L(\text{one actual remote column})
             &\ge (c_0-o(1))m^2/B
                             &&\text{outside }o(N)\text{ rows},\\
   \mathbb E_r\#\{\text{terms of one actual remote column}\}
             &\ll m^2/B,\\
   \mathbb E_r\mathcal L(\text{full true omitted list in }U_i)
             &\ll 1 &&(i=0,1).                              \tag{14}
 \end{aligned}
$$
The first follows from (13) by integrating the continuous
nonnegative function $1-\cos(2\pi u)$, of Haar mean one.

### Prime averaging

The slot conditions in (12) exclude $O(1)$ slots independently
of $r$, and the remaining condition on $g$ fails anywhere
with probability smaller than every inverse power of $m$ by §2.
On one or two eligible slots fix $g$ by the partition there.
Each nonempty class has at least $x^{.797}$ rows. Its step
in the row variable $r$ has no prime above $P$, so the only
prime above $P$ in the physical step is $p$. For any $U$ in (12) with
$p\nmid U$, the numbers $gUq$ are all proper divisors as
soon as $Uq\mid n$, and
$$
           \varphi(gUq)=\varphi(gU)(q-1).
$$
The representation is unique because $q>U$. The condition $p\nmid U$
is necessary as $p\nmid n$. For any fixed nonzero integer $k$
the reduced denominator $Q$ of $k\varphi(gU)/2^j$ satisfies
$$
                 x^{.005}< Q\le 2x^{.02}.
$$
Indeed $gU\le x^{.004+o(1)}$. This gives uniformly
$$
       \sum_{x^{.25}<q\le x^{.32}}\frac1q
                       e(k\varphi(gU)(q-1)/2^j)
                               =O_k(x^{-\eta})                \tag{15}
$$
for some $\eta>0$. Indeed the
[Vaughan estimate used in Centers](centers.md#small-denominators-after-removing-the-odd-prime-factors)
at a reduced numerator $c$ gives, for $x^{.25}\le V\le x^{.32}$,
$$
   \left|\sum_{q\le V}(\ln q)e(cq/Q)\right|
    \ll (VQ^{-1/2}+V^{4/5}+\sqrt{VQ})(\ln V)^4
    \ll V x^{-.002}.
$$
Partial summation against $1/(V\ln V)$ proves the estimate.
This also works uniformly in $1\le |k|\le x^{.0005}$.
The total prime reciprocal mass
is $\ln(.32/.25)+o(1)$ by Mertens. Thus by trigonometric
approximation the total reciprocal mass of primes giving
$v_{j,d}\bmod1\in I$ is
$|I|\ln(.32/.25)+o(1)$, uniformly in $g,U,j$.

The reciprocal mass of eligible $U$ is
$$
    \sum_{\substack{U\le x^{.003}\ \mathrm{rough}\\p\nmid U}}\frac1U
       \sim .003(\ln2)e^{-\gamma_E}m/B .
$$
Sum the harmonic inclusion-exclusion of §3 on dyadic intervals
above $\exp(m/\sqrt B)$. Each rounding error is
$\ll 2^{\pi(P)}\exp(-m/\sqrt B)$, negligible since
$\pi(P)=O(m/B)$. Below this cutoff the whole rough reciprocal
sum is $O(m/B^{3/2})$ by the Euler product over primes in
$(P,\exp(m/\sqrt B)]$. Excluding multiples of $p$ costs
$O(m/p)$.

### Concentration

Given the small parts at a pair of slots, candidates in (12)
with $p\nmid U$ have hit probabilities $1/D+O(x^{-.797})$
with $D=Uq\le x^{.323}$. The joint probability for two
different slots is $\le1/(DE)+O(x^{-.797})$, where $E$
is the second such rough divisor. Indeed a common prime of
$D,E$ could not divide the slot difference as it is $<P$.
At the same slot use $1/[D,E]+O(x^{-.797})$ as upper bound.
There are $O(x^{.646})$ pairs per class by uniqueness.
Hence the errors are negligible, using the true class
weights. On the same slot
$$
    \sum_{D,E\le x^{.323}\ \mathrm{rough}}\frac1{[D,E]}
     \le\left(\sum_{d\le x^{.323}\ \mathrm{rough}}\frac1d\right)^3
                      \ll (m/B)^3,                            \tag{16}
$$
by extracting the greatest common divisor, then dropping
coprimality and using the rough Euler product.
For the count in (13) the preceding prime average and
reciprocal mass give the mean claimed there.
The distinct-slot joint moments have the corresponding
product upper bound up to $o((m/B)^2)$ per pair. By (16)
the other second moments total $O(m^4/B^3)=o((m^2/B)^2)$.
This gives (13) by Chebyshev, including zero-length arcs by
approximation.

For the second bound of (14), every term in the full column uses
two complementary rough factors $D=d/g$ and $n/d$. At least
one is $\le\sqrt n$, and each value in this range can occur
at most twice. For each slot the expected count is therefore
$$
       \le 2\sum_{d\le 2\sqrt x\ \mathrm{rough}}
                        ((d,p)/d+1/N)\ll m/B,
$$
again by the Euler product, also after removing a factor $p$
from multiples of the step prime. This proves the bound.

### The genuine omitted terms

For each remote column after $L$ first consider $j\le2m$.
Put $T_j=4x2^{-j}$ and index terms by complementary divisor
$b=n/d>P$. A term has size at most $T_j/b$ and probability
of occurrence at most $(p,b)/b+1/N$. Its expected contribution
to $\mathcal L$ is at most a constant times this probability
times $\min(1,T_j^2/b^2)$. Since
$T_{L+1}\ll m\exp(\sqrt B/4)$, the combined rounding terms
are $O(T_{L+1}^2/(PN))=o(1)$ on summing over $j$.
The extra cost on multiples of $p$ is
$O(T_{L+1}^2/p^2)=o(1)$, and the ordinary cost on
$b>P^2$ is $O(T_{L+1}^2/P^4)=o(1)$ by summing all integers.

For $P<b\le P^2$ only primes can occur. When $T_j\ge P$,
the reciprocal sum up to $T_j$ is
$O((1+\ln(T_j/P))/B)$ by the dyadic prime count, and
$\sum_{b>T_j,\ b\ \mathrm{prime}} T_j^2/b^3\ll 1/B$.
There are $O(\sqrt B)$ such slots. When $T_j<P$ use
$O((T_j/P)^2/B)$ and sum geometrically. This gives $O(1)$.
The slots $j>2m$ have negligible total absolute mass by
$\sum_{d\mid n}\varphi(d)=n$ and geometric decay. For the
two reference positions and their four-column lists $j>m$,
the entire absolute mass is $O(1)$ by the same identity.
This proves (14).

In fact outside $O(N/\sqrt B)$ rows there is **no individual
omitted term of fixed positive real size bounded away from zero
and infinity**. For a fixed compact interval $[a,b_1]$ inside
the positive reals the reference terms are all $o(1)$ by
the complementary prime cutoff, and only $O(\sqrt B)$ remote
slots can contribute. There $b\le T_j/a\ll m e^{\sqrt B/4}$
is prime and the exact term is
$$
     2^{-j}\varphi(n/b)=2^{-j}(n/b)\,F_P(n)(1+O(1/B))
$$
by the bound on rough primes in §2, as $b>P$. The small-prime factor is
fixed throughout the row progression. Hence $b$ lies in a
fixed-ratio interval above $P$, possibly clipped, since
$x\le n\le4x$. This costs $O(1/B)$ per slot by the prime
count and CRT, proving the assertion. Larger omitted terms
can still have highly variable angles. The contrast in (14)
concerns a sum of losses over individual terms. It allows
the products of their complex exponentials to agree exactly
in the intact comparison.
