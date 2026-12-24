# A distance test at the fixed ratio nine to eight

Use only the two sites $9N,8N$, with $N=6nw$ and $w$ prime.
There is an equivalence with irrationality using a **one-sided
distance to an integer**, without comparing decoded answers or
choosing a partner from a prefix. Unlike the
[varying-partner scan](chen-exterior-dynamics.md), the lower site
is determined by the upper one throughout.

There are two costs in the first result. We vary $n$ along a
progression, with a slowly growing prime $w$, and use a short
correction based on small-prime divisibility. No multiple of $n$
is used in the measurement. For most comparisons one can instead
omit nearly $2\ln\ln N$ initial terms and dispense with the
correction. This construction does not require an entering drop
at $9N,8N$.

[Section 4](#4-a-mesh-of-genuine-exterior-drops) keeps the
original exponentially large prime multipliers and visible
drops. It uses one prime per short interval and longer windows.

## 1. A progression with missing initial terms

Write $\log$ for the base two logarithm and $\ln$ for the natural
logarithm. Use
$$
 a_m=\varphi(m)/2,\qquad T_m=\sum_{i\ge0}2^{-1-i}a_{m+i},\qquad
 \theta=S-3/4,\qquad S=\sum_{m\ge1}2^{-m}\varphi(m).
$$
In particular $T_m\equiv2^{m-2}\theta\bmod1$ for $m\ge3$.

At each large dyadic $X$ put
$$
 B=\ln\ln X,\qquad J=\log B,\qquad
 t=\lfloor c\sqrt{\log J}\rfloor,\qquad
 Q=\text{odd part of }\lfloor\log J\rfloor! ,
$$
where $c>0$ is a sufficiently small absolute constant.
Take any prime $w\equiv3\bmod4$ in $(J^{1/5},2J^{1/5}]$.
Such primes exist eventually by the prime number theorem in
fixed progressions. We can take one arithmetic progression
of $N=6nw$ with step $R\le\sqrt J$ such that
$$
 \gcd(n,6w)=1,\qquad
      2^t\mid a_{eN+j}\quad(e=8,9,\quad1\le j\le t).           \tag{1}
$$
Use **every** member in $[X,3X]$.

Indeed choose $2t$ distinct primes $\ell\equiv1\bmod2^{t+1}$
of size $2^{O(t)}$. For instance apply
[Linnik's theorem](https://arxiv.org/pdf/0906.2749#page=4)
to the classes $1+2^{t+1}v\bmod 2^{2t+2}$ for $1\le v\le2t$.
These primes are above $9t$ and below $w$ eventually.
Use one per condition to impose $6enw+j\equiv0\bmod\ell$,
and also impose $n\equiv1\bmod 6w$. The Chinese remainder
theorem gives step
$$
                   R=36w^2\prod\ell
                     \le J^{2/5+O(c^2)+o(1)}\le\sqrt J
$$
in $N$. Each $\ell$ contributes $\ell-1$ to the totient,
giving (1). As in the exterior prediction,
$a_{9N}-a_{8N}=a_N=2(w-1)a_n$ since $(n,6w)=1$.
We do not need to supply any of these three values.

## 2. The measurement and criterion

Put
$$
         F=\lceil\log(QX)\rceil+30R-\lfloor J\rfloor,\qquad
         H=\lceil 2J\rceil .
$$
For $e=8,9$ use $a_{eN+j}$ at $t<j\le F$, and only
$$
 \widetilde a_m=\frac m2
       \prod_{\substack{p\le\ln X\\ p\ \mathrm{prime},\ p\mid m}}(1-1/p)
$$
at $F<j\le F+H$, with $m=eN+j$. Form
$$
 E(N)= Q\sum_{j=t+1}^F 2^{-j}(a_{9N+j}-a_{8N+j})
      +Q\sum_{j=F+1}^{F+H}2^{-j}
                         (\widetilde a_{9N+j}-\widetilde a_{8N+j}).
$$
The entire initial block $0\le j\le t$ is absent. All offsets
are less than $n$ eventually. Each exact window has length
$$
                   F-t=\log X-(1-o(1))J
$$
since $\log Q=O(\log J\log\log J)=o(J)$.
There are $O(X/R)=o(X)$ comparisons per scale. A hit is
$$
                           \|E(N)\|>2^{-26R},                  \tag{2}
$$
where $\|\cdot\|$ denotes distance to an integer.

**Criterion.** If $S$ is rational, there are no late hits.
If $S$ is irrational, at unbounded dyadic scales **every**
permitted choice of $w$ and progression has a hit. Thus even
one prescribed choice per scale suffices. The test is an
equivalence, not a proof of infinitely many hits.

Here is the proof. Uniformly on the correction windows,
$|\widetilde a_m-a_m|\ll X/B$ by counting at most
$\ln(28X)/B$ distinct prime factors above $\ln X$.
Since $T_m\le(m+1)/2$, the error in replacing $E(N)$ by
$$
 Q(T_{9N+1}-T_{8N+1})-
           Q\sum_{j=1}^t2^{-j}(a_{9N+j}-a_{8N+j})
$$
is $O(QX2^{-F}(B^{-1}+2^{-H}))=O(2^{-30R})$.
The subtracted sum is integral by (1). Thus $E(N)$ agrees
modulo one with
$$
                    f(N)=Q(2^{9N-1}-2^{8N-1})\theta            \tag{3}
$$
to error $O(2^{-30R})$. Rationality makes (3) integral eventually
since $Q$ absorbs every fixed odd denominator and $R$ tends
to infinity. This proves the first direction.

If there are no hits, then $\|f(N)\|\le2^{1-26R}$. At each
member $N$ except the first, eliminate the upper site by
$$
       f(N)-2^{9R}f(N-R)=Q(2^R-1)2^{8N-1}\theta .
$$
The right side has norm at most $2^{-16R}$ eventually. Its
centered representatives therefore grow by exactly $2^{8R}$
at consecutive members, since after multiplication they are
still inside $(-1/2,1/2)$. If $N_0$ is the **second** member,
the last member exceeds $N_0+2X-3R$ and we obtain
$$
          \|m_X2^{a_X}\theta\|\le2^{-15X},\qquad
          m_X=Q(2^R-1),\qquad a_X=8N_0-1=8X+O(R).              \tag{4}
$$
Suppose at every sufficiently late dyadic scale some list fails.
Take one such list and the approximant in (4) obtained by
rounding, with denominator $m_X2^{a_X}$. Between $X$ and $2X$
the exponent increases by $8X+o(X)$, and $\log m_X=o(X)$.
The sum of the two errors times $m_Xm_{2X}2^{a_{2X}}$ is at
most $2^{-7X+o(X)}+2^{-30X+o(X)}=o(1)$. Distinct rationals
would be separated by at least the reciprocal of this multiplier.
Thus the approximants agree eventually, forcing rationality.

One can retain a fixed threshold $1/8$ in (2) by testing
$\|3^jE(N)\|$ for $0\le j\le\lceil26R/\log 3\rceil$.
The error under rationality remains $O(2^{-4R})$. If none
hits, the centered values triple without wrapping since
$3/8<1/2$. This gives (2)'s bound with room to spare.
The odd multipliers need no extra entries.

## 3. Almost all windows can start later

One can use additional divisibility information to choose the
start. For each $N$ let $u$ be the largest integer at most
$\lfloor2B\rfloor$ such that $2^j$ divides $a_{eN+j}$ for
both $e=8,9$ and every $1\le j\le u$. We have $u\ge t$.
If $u\ge\sqrt B$ use just
$$
     Q\sum_{j=u+1}^{F'}2^{-j}(a_{9N+j}-a_{8N+j}),\qquad
                F'=\lceil\log(QX)\rceil+30R .
$$
Otherwise use Section 2 unchanged. The ordinary truncation
now costs $O(2^{-30R})$ and the omitted terms contribute
integers. Thus the same criterion holds.

For every fixed $0<\delta<1$ all but a proportion $O_\delta(1/B)$
of members of the progression have $u\ge(2-\delta)B$ eventually.
Thus almost all exact window lengths in this version are
$\log X-(2+o(1))B$ in the sense of convergence in proportion.
Fix $k$ so that $2^{1-k}<\delta/4$. At an individual $e,j$
count the odd primes $p\le X^{1/10}$ with $p\nmid eR$ dividing
$eN+j$, with weights $\min(v_2(p-1),k)$. Call the result $Z$.
The valuation of $a_{eN+j}$ is at least $Z-1$.

In the independent model with probabilities $1/p$ the mean
is $(2-2^{1-k}+o(1))B$ by summing $1/p$ over the classes
$1\bmod 2^i$, $1\le i\le k$, using the prime number theorem
in fixed progressions and partial summation. Removing prime
divisors of $eR$ costs $O_k(\log(2R))=o(B)$. The fourth
moment about the mean is $O_k(B^2)$ because only a single
prime or two pairs contribute in the centered expansion.
This transfers with additive error $o(1)$ to the progression.
Each product of up to four distinct indicators has the model
mean up to $O(R/X)$ by counting one class in the progression
parameter. There are $O_k(X^{4/10})$ terms in the centered
expansion. Thus failure at an individual
$j\le\lceil(2-\delta)B\rceil$ costs $O_\delta(B^{-2})$ by
Markov's inequality. Summing over both endpoints and the
$O(B)$ shifts proves the assertion.

## 4. A mesh of genuine exterior drops

We give a second tradeoff using **exponentially large prime
multipliers**, retaining the visible drops in the
[one-sided exterior construction](chen-exterior-drop.md).
The price here is substantially higher precision. This does
not give the equivalence at the original logarithmic length
for those primes.

Fix $7/12<\gamma<1$. For each large integer $n$ put
$$
 X=2^{\lfloor n/16\rfloor},\qquad
 h=\lfloor c_\gamma\sqrt n\rfloor,\quad t=3h,\quad
 Q=\text{odd part of }\lfloor\sqrt{\log n}\rfloor!,\quad
 H=\lceil X^\gamma\rceil .
$$
Partition $(X,2X]$ into $\lfloor X/H\rfloor$ intervals of
equal length between $H$ and $2H$. Section 5 shows that we
can select one prime $w\equiv3\bmod4$ in each interval with
all the [visible drop conditions (1)](chen-exterior-drop.md#1-parameters-and-claims)
for $N=6nw$, including odd pairing at the relevant depths.
We can take the same congruence class for all the intervals.
In particular $2^{4h}$ divides $a_{eN+j}$ for $e=8,9$
and $1\le j\le t$.

Write $G=24nH$. At each selected prime use the hit condition
$$
 \left\|Q\sum_{j=t+1}^{40G}2^{-j}(a_{9N+j}-a_{8N+j})\right\|
                              > 2^{-30G}.                    \tag{5}
$$
This only extends the right endpoint of the one-sided sum.
There are $O(X^{1-\gamma})$ comparisons per scale, each of
length $O(nX^\gamma)$. The extended windows now include
multiples of $n$. If desired every such term can be evaluated
from a smaller argument free of a fixed prime $p\mid n$ by
removing the full $p$-power and multiplying by its totient,
using $\varphi(1)=\varphi(2)=1$ in the small cases. This
substitution is not a cancellation.

**Mesh criterion.** Rationality precludes late hits. Under
irrationality, for unbounded $n$ every choice of one such
prime in each interval has a hit.

Indeed the true phase is again (3) modulo one. The truncation
error is $O(QnX2^{-40G})<2^{-31G}$, and rationality gives
integrality as before. Suppose there are no hits. At each
member $N$ except the first, write $g$ for its distance
from its predecessor, so $1\le g\le G$. The same elimination
as in Section 2 gives
$$
 \|m_N 2^{8N-1}\theta\|\le 2^{-20G},
                  \qquad m_N=Q(2^g-1)\le 2^{2G}.
$$
The changing step now changes the denominator. Nevertheless,
consecutive approximants coincide. Their exponents differ
by at most $8G$, so after multiplying the sum of their errors
by the product of the two $m$'s and the larger power of two,
the bound is at most $2^{1+2G+8G-20G}<1$.

Consequently the approximant with the denominator from the
second member has error bounded by that from the **last**
member. The two exponents are respectively $48nX+O(G)$
and $96nX+O(G)$. This alone leaves a gap at a jump in $X$.

Use the **same observations a second time**. Eliminating the
lower site gives
$$
     f(N)-2^{8g}f(N-g)=m_N2^{9N-1-g}\theta .
$$
This again has norm at most $2^{-20G}$. The exponents
$9N-1-g$ increase by $8g'+g\le9G$ on the next step $g'$.
Thus the same separation argument gives a common approximant
with initial and final exponents $54nX+O(G)$ and $108nX+O(G)$.
The two approximants coincide, since the larger initial exponent
is below the smaller final exponent by $42nX+O(G)$ and the
two small factors cost at most $4G$ bits.

In particular we have the **denominator from the lower start**
and the **accuracy from the upper end**. At $n+1$ the lower
start is at most $96(n+1)X+O(G')$, where $G'$ is the next
step bound. This is less than $108nX+O(G)$ by at least
$11nX$ eventually, since $G,G'=o(nX)$. Multiplying the
sum of the errors by the two small denominator factors and
the larger initial power of two again gives $o(1)$. If some
list fails on every sufficiently late scale, all the resulting
approximants agree eventually, proving rationality.

## 5. A single progression hitting every mesh interval

Use the [congruences of the exterior drop](chen-exterior-drop.md#3-choosing-multipliers-by-congruences).
Choose $i_0\in(h,2h)$ prime not dividing $6n$. For
$e=8,9$ and $-4h\le j\le3h$, $j\ne0$, with just
$(9,-i_0)$ excepted, assign a different prime
$\ell\equiv1\bmod2^{4h+1}$ and impose
$$
                 6enw+j\equiv0\bmod\ell .
$$
The resulting class together with $w\equiv3\bmod4$
is reduced. As there, it keeps $54nw-i_0$ nonzero
modulo each assigned prime. A clash would give
$9j+ei_0=0$, impossible. We can use any fixed number of
disjoint lists by Linnik's theorem applied to different
lifts modulo $2^{8h+2}$. Each assigned prime exceeds $1000n$
eventually and has logarithm $O(h)$.

Each list gives a modulus $R=4\prod\ell$ satisfying
$$
             X^{c_1}\le R\le X^\nu ,
$$
where $\nu>0$ is sufficiently small depending on $\gamma$,
by taking $c_\gamma$ sufficiently small. The lower bound
holds for some $c_1>0$ since there are $\gg h$ primes of
size at least $2^{4h}$. Both bounds can be fixed before
choosing the number of lists, since the available distinct
lifts grow exponentially in $h$.

At least one list can be made free of an exceptional character
in [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1).
Indeed any exception would induce from a primitive conductor
$\le X^\nu$ with a real zero $\beta\ge1-1/(c_1\ln X)$.
The [log-free density estimate of Klurman, Mangerel and
Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
at height one bounds the number of such conductors by
$O((X^{2\nu})^{O(1)/(c_1\ln X)})=O_{\gamma,c_\gamma}(1)$.
A conductor dividing four cannot occur eventually, since
the characters are fixed. Each remaining conductor can
divide at most one modulus. Use more lists than this bound.

For this nonexceptional modulus the exponent in Theorem 1.1
is $7/12$ and its main term factor is one. Taking
$\nu<(\gamma-7/12)/2$, the interval length divided by
$\varphi(R)$ is at least $X^{\gamma-\nu}$, which satisfies
the size condition with a fixed margin. In the error exponent
the denominator is $\le \nu\ln X+o(\ln X)$, so choosing $\nu$
small enough makes the relative error below $1/2$. This
gives $\gg H/(R\ln X)$ primes in the prescribed class in
**each** interval.

Finally use the [exceptional predecessor estimate](chen-exterior-drop.md#4-just-one-untreated-predecessor)
in each interval separately. The progression length
$T\gg X^{\gamma-\nu}$ still exceeds $\sqrt{110nX}$ by a
fixed power (take $\nu$ smaller if needed). These are the
only length requirements in that argument. In detail,
$54nw-i_0$ is a primitive odd linear form in the progression
parameter with slope of valuation $O(\log n)$. For
$s=\lfloor(\log n)^2\rfloor$ and $b=\lfloor s/2\rfloor$,
the proportion with at least $s$ distinct prime factors is
$\le 2(O(\ln\ln(110nX)))^b/b!$ by counting the products
of the smallest $b$. The proportion with a prime divisor
$1\bmod2^s$ is $O(2^{O(\log n)-s}\ln(110nX)+\sqrt{110nX}/T)$
by splitting at the square root as there. Both are
$o(1/\ln X)$. We can therefore keep a prime in each interval
with $v_2(\varphi(54nw-i_0))\le(\log n)^4$.

The unique untreated term gives entering level
$i_0+v_2(a_{54nw-i_0})\in[h,2h+o(h)]$. The increment
$a_{9N}-a_{8N}=a_N$ has valuation $O(\log n)$ since
$w\equiv3\bmod4$, and each of the next $3h$ increments
is divisible by $2^{4h}$. Thus the actual visible drop and
rise apply. The same [two physical positions](chen-exterior.md#3-the-inputs-and-odd-pairing)
remain legal throughout the observations since even the
longest windows are $o(N)$.
