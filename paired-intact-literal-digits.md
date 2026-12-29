# Binary digits of one and two literal divisor terms

In a narrow interval below $\sqrt X$, the individual terms
$\varphi(d)/2^j$ that occur in the actual proper-divisor lists
have limiting Haar law. Two distinct occurrences counted with
multiplicity have product Haar law. Both statements use averages
over the ordinary scan and the depths at **each** fixed original
row. They permit the depth and column labels and a common record
of $o(m)$ bits. No assertion is made here for three hits or for
the distribution conditional on seeing no other hits.

## 1. The marked expectations

Use [Disjoint](paired-disjoint.md) with any legal gap $G$, step
$h=3H=2p_*\Pi$, row $N\le r<2N$ and reference $i\in\{0,1\}$.
Take $t$ uniform on the ordinary consecutive starting scan
$3n-3+j_0$, $4\mid n$, $.852X\le n\le .878X$, $0\le j_0\le11$.
The four remote column offsets are
$$
             b=2hr+\alpha h+\beta G,\qquad
                          \alpha,\beta\in\{0,1\}.
$$
One can also include the four reference offsets with $ih$
in place of $2hr$. A hit consists of a column $b$, depth $j$
and divisor $d$ satisfying
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad M=\lfloor m/2\rfloor,
       \qquad 1\le j\le M,\\
 t+b+j=dq,\qquad (q,\Pi)=1,\qquad
 u(d)=\frac mB\left(\frac dD-1\right)\in U,\qquad
             D=\sqrt X\exp(-B^4).
 \end{gathered}
$$
Here $U$ is any fixed bounded finite union of intervals.
The mark is $Z=\varphi(d)/2^j\bmod 1$.


Write $\sum_1$ for the sum over all hits and $\sum_2^*$ for
the sum over ordered pairs of distinct hits. Allow a second
set $U'$ satisfying the same assumptions on the second hit.
Let $R$ be any record of at most $\exp(o(m))$ possible values
which is a function of
$$
 \begin{cases}
     (b,d,q),&\text{one hit},\\
     (b,b',j'-j,d,d',q,q'),&\text{two hits}.
 \end{cases}
$$
Let $W$, $|W|\le1$, be any function of the record and the
column and depth labels. With $e(x)=\exp(2\pi\mathrm i x)$,
for each fixed nonzero integer $k$ and each fixed nonzero
integer vector $(l,l')$,
$$
 \boxed{\displaystyle
  \mathbb E_t\sum_1 W e(kZ)=o(1),\qquad
  \mathbb E_t\sum_2^* W e(lZ+l'Z')=o(1).}                       \tag{1}
$$
All bounds are uniform in the legal parameters and in
the tests at a given record budget. One may select columns,
restore their original signs, restrict the depths, reveal the
residues of all the indicated factors modulo
$\prod_{p\le m^{.2}}p$, and rotate the marks using the labels
and record. More generally, (1) holds with any fixed
continuous test of integral zero against the respective
Haar measure, or with the centered indicator of a box.
The conclusions also hold with any fixed central taper on
the scan of bounded unnormalized variation and mass $\asymp X$.

By [Literal Incidence §1](paired-intact-literal-incidence.md)
the expected number of hits at one column and depth is
$O(1/m)$, and at two distinct inputs the expected product
is $O(1/m^2)$. Distinct hits on the **same** physical input
cost $O(1/(mB))$ per label, using $U\cup U'$, so they can
be discarded in (1). Thus both expected total counts are
bounded.


## 2. Fixing the difference of the two depths

Fix the column or columns. For two hits fix also the lag
$s=j'-j$, $|s|<M$, so
$\Delta=b'-b+s\ne0$ is the difference of the two inputs.
Write $a=1$ or $2$ for the number of hits being tested.
Change variables from $t$ to $y=t+j$. The incidences to
be counted now have the form
$$
             y+b=dq,\qquad y+b+\Delta=d'q'
$$
with the second equation present only for $a=2$. The
record is determined by these data. Replace the shifted scan
for $y$ by the original scan, with the original weights.
This costs $X^{-1+o(1)}$ per set of labels in the
expectations, since shifting changes the unnormalized weights
by $O(m)$ in total and each input has $X^{o(1)}$ divisors.
For instance the divisor bound follows by using
$e+1\le p^{\epsilon e}$ for all sufficiently large primes,
and $e+1\ll_{p,\epsilon}p^{\epsilon e}$ at the finitely
many others.

We thus have one measure on the representations, independent
of $j$ as $j$ varies over its allowed range at this lag.
Its mass is $O(m^{-a})$, by the estimates of §1 applied at
any one allowed set of depths. A given $d$ costs $O(1/D)$
for one hit by counting multiples. For $a=2$, put $g=(d,d')$.
Then $g\mid\Delta$ and any fixed pair costs at most
$$
    O\left(\frac{g}{dd'}+\frac1X\right)=O(g/D^2)
$$
by counting a single residue class of $y$ modulo $dd'/g$.
For $a=1$ put $g=1$.


## 3. Preimages of the totient

At $a=2$ discard $g>T=\exp(B^3)$. This costs
$O_A(m^{-A})$ for any fixed $A$. Indeed there are $O(D/g)$
choices per divisor at fixed $g$, and
$$
  \sum_{\substack{g\mid\Delta\\g>T}}\frac1g
    \le T^{-1/B}\prod_{p\mid\Delta}(1-p^{-1+1/B})^{-1}
    \ll \exp(-B^2+O(\ln B)).
$$
For $p\le m$ use $p^{1/B}\le\exp(1)$ and Mertens, and
for $p>m$ use that there are $O(m/B)$ such primes in
$\Delta$.

Write $v=d/g$. Except on mass $O(m^{-10})$ we may assume
for every coordinate, with $\Omega$ counting prime factors
with multiplicity,
$$
            \Omega(v)\le100B,\qquad
            \Omega(p-1)\le100B\quad(p\mid v\ \text{prime}).
$$
Indeed for $Y=2D/g$ the average on $v\le Y$ of
$$
            (3/2)^{\Omega(v)}+
                       \sum_{p\mid v}(3/2)^{\Omega(p-1)}
$$
is at most a constant times
$\sum_{n\le Y}(3/2)^{\Omega(n)}/n\ll m^{3/2}$ by the
Euler product and Mertens. Thus there are
$O((D/g)m^{-30})$ exceptional choices. Use §2's weight
bounds, costing at most $O(m^{-30}/g)$ per $g$ and
coordinate, and sum using $\sum_{g\le T}1/g=O(B^3)$.


For each fixed value of $\varphi(v)$, the retained $v$ have
multiplicity at most $\exp(O(B^2\ln B))$. Indeed there are
at most $100B$ prime powers in $v$, and
$\Omega(\varphi(v))\ll B^2$ by the two restrictions.
Choose the number of prime powers and their exponents, then
assign each prime factor of $\varphi(v)$ to one of the
corresponding prime-power totients. Given the exponent $e$
and the product assigned to that slot, its prime is unique
by strict increase of $p^{e-1}(p-1)$ in $p$. This proves
the bound. Now
$$
       \varphi(gv)=\varphi(v)\,
                          g\prod_{p\mid g,\ p\nmid v}(1-1/p).
$$
The multiplier of $\varphi(v)$ is an integer at most $T$.
Allowing both this multiplier and $g$ to vary proves a bound
$\exp(O(B^3))$ on the retained multiplicity of each
$\varphi(d)$.

## 4. Revealing the digits

If the retained measure has mass below $m^{-a-1}$, its
total contribution to (1) can be ignored after summing
over the $O(m^a)$ possible label choices. Otherwise normalize
it to a probability law. All totients under consideration
fit in $M$ bits. For their vector $V$ of $aM$ bits each
atom has probability at most
$$
             m^{a+1}\exp(O(B^3))D^{-a}
                          \le 2^{-aM}\exp(O(B^4))
$$
by §§2–3. Hence in nats
$$
        H(V\mid R)\ge aM\ln 2-E,\qquad
        E=O(B^4)+\ln|\operatorname{range}R|=o(m).
$$


Fix a digit length $w\ge1$ and discard depths below $w$
in either coordinate at total cost $O(w/m)$ by §1.
For each remaining allowed $j$ let $V_j$ contain the first
$w$ fractional bits of $Z$, and of $Z'$ when $a=2$.
These are blocks of the integer bits ending at positions
$j$ and $j+s$, counting the least significant bit as
position one. For a fixed residue class of $j$ modulo $w$
the blocks are disjoint, also in the second coordinate
since $s$ is fixed. Subadditivity of conditional entropy
and a charge of $\ln 2$ per unused bit give
$$
        \sum_j\big(aw\ln 2-H(V_j\mid R)\big)\le wE.
$$
The deficits are the expected relative entropies against
the uniform law on $aw$ bits. Thus by Pinsker and Cauchy,
$$
 \sum_j\mathbb E\,\operatorname{TV}
       \left(\operatorname{Law}(V_j\mid R),
                      \mathrm{Unif}_{aw}\right)
                 \le \sqrt{M wE/2}=o(m).
$$
The record can be used differently at every pair of depths.
Multiplying by the retained mass $O(m^{-a})$ and summing
over the $O(m^{a-1})$ possible lags and column choices now
gives total error $o(1)$ for any bounded test of these
digits after centering against the uniform law.
Approximate the fixed continuous tests by such functions
and then let $w$ increase. For a box use the inner and
outer dyadic approximations, since the boundary has
Haar measure zero. This proves (1).
