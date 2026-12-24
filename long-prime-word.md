# Prescribing a whole word at a prime and keeping the same two positions

The idea is to give only **the partner** extra prime divisors at its
neighboring arguments. They can be large enough to have very little
effect on the real tails. Their predecessors are divisible by high
powers of two, so they remove those neighbors from the congruences.
We can then choose the residue of the partner prime to control a whole
word, including bits beyond the usual valuations of the first prime's
neighbors.

## 1. Result

Write $a_i=\varphi(i)/2$ for $i\ge3$,
$P_i=\sum_{n=3}^i2^{i-n}a_n$, $V_i=1+v_2(P_i)$ and
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. Take
$$
 I=[2.41X,2.69X],\quad L=\ln X,\quad B=\ln L,\qquad
 k=\lfloor 2B-20\sqrt{2B\ln B}\rfloor-1 .
$$
Fix $7/12<\gamma<1$ and $0<\epsilon<\gamma$. There is a
$c=c(\gamma,\epsilon)>0$ such that for
$$
       h=\lfloor c\sqrt L\rfloor,\qquad b=\lceil\log_2(h+2)\rceil
$$
the following holds on an **unbounded sequence of integer scales** $X$.
For $31/46<\gamma<1$ it holds at **every sufficiently large scale**
by [Section 5](#5-every-word-at-every-large-scale-for-a-wider-gap).

Take any prime $p\in I$ outside an exceptional set of size $o(X/L)$.
Then $k<V_{p-1}=(2+o(1))B$. Choose any depth
$X+1\le K\le1.05X$ for which $a_{p-K}$ is odd, and
**any word** $w\bmod 2^h$. There are at least $X^{\gamma-\epsilon}$
primes $q\in I$ satisfying
$$
 \begin{gathered}
  0<|q-p|\le\lceil X^\gamma\rceil,\qquad a_{q-K}\ \text{even},\\
                   P_p-P_q\equiv w\pmod{2^h}.                  \tag{1}
 \end{gathered}
$$
Each such pair in the construction has the following additional
properties. For every $-1\le j\le h$ there is a precision $m_j$ with
$$
 \begin{aligned}
   P_{p+j}-P_{q+j}&\equiv2^{m_j-1}\pmod{2^{m_j}},\\
   |s_{p+j}-s_{q+j}|&\le X\exp(-h/2),\\
   m_{-1}&=V_{p-1},\qquad
   1\le m_j\le j+h+b\quad(0\le j\le h).
 \end{aligned}                                                   \tag{2}
$$
More precisely, the word determines the following residues for the
rest of the run, even if some are zero.
$$
 P_{p+j}-P_{q+j}\equiv
      2^jw+\sum_{i=1}^j 2^{j-i}a_{p+i}\pmod{2^{h+j}}
                                    \qquad(0\le j\le h).        \tag{3}
$$
In particular $w=2^{d-1}$ gives $m_0=d$ for **any**
$1\le d\le h$. When $d\le k$ we also have $m_j=d+j$
through $j=k-d$. Later levels need not increase by one.

**Smaller gaps.** Even for $7/12<\gamma\le31/46$, at every
sufficiently large $X$ the same result
holds for all $w\equiv0\bmod4$, and at least one of the levels
$d=1,2$ is also available. The full rule is that for a single real
character $\xi_X$ modulo eight, possibly principal, we may take every
$w$ satisfying
$$
                         \xi_X(p-2w)=\xi_X(p).                 \tag{4}
$$
This permits every $d\ge3$. If the character factors through four
we may take $w=2$. Otherwise one of $w=1,3$ works, since the
arguments differ by four. The unbounded sequence above has no
restriction (4).

The positions $u=p-K,v=q-K$ are fixed through the whole run.
They lie in $[D+3,2D+2]$ for all $D=K+j$ in (2).
The coefficients $+1,-1$ give odd pairing $a_u-a_v$ and
the exact midpoints in $W_D(u)-W_D(v)$, where
$W_D(n)=\sum_{i=1}^D2^{D-i}a_{n+i}$, since $m_j\le D$.
There are $\gg X/L$ eligible depths for each retained $p$ by
taking $p-K$ prime $3\bmod4$. The prime $q$ can depend on the
depth. We allow reuse of partners across first primes, unlike
[the shorter disjoint assignment](across-prime.md).

The error in (2) remains much larger than $2^{m_j}$. If
$S=\sum_{n\ge1}2^{-n}\varphi(n)$ were rational with odd denominator
part $Q_0$, then $P_i+s_i=2^{i-1}S-3\cdot2^{i-3}$ would force
$|s_{p+j}-s_{q+j}|/2^{m_j}\ge1/(2Q_0)$. We have no upper bound
tending to zero for this ratio.

## 2. A sample with independently chosen neighboring divisors

Partition $I$ into intervals of $H=\lceil X^\gamma\rceil$ integers,
dropping the final incomplete one. Fix one full interval starting
at $x$. Put $J=10h$, $Y=\exp(2h)$, $Q=2^{3h+1}$.
For a prime $p$ keep its **odd prime record** $\omega$ as follows.

* Keep its residue at every odd prime $\ell\le4J+4$.
* At each remaining prime $\ell\le Y$ keep which of
  $p+1,\ldots,p+J$ it divides, or that it divides none.

Primes with the same record have the same Euler factors through
$Y$ in all $J$ terms, since the prime two is automatic. Thus for
$1\le i\le J$,
$$
                 |a_{p+i}-a_{q+i}|\ll H+XL/Y .
$$
Indeed each argument has $O(L)$ prime factors. At $i=0$ the difference
is $(p-q)/2$. Cutting the tails after $p+J,q+J$ costs $O(X2^{-9h})$
at worst, so these comparisons give the real assertion of (2).

Use a fixed smooth nonnegative function $\psi$ supported inside
$(0,1)$, integral one, and the prime average
$$
      \mathcal P(G)=H^{-1}\sum_{p\ \mathrm{prime}}(\ln p)
                             \psi((p-x)/H)\,G(p).
$$
By the [short-interval twist estimate](short-prime-groups.md#2-short-interval-prime-averages)
there is $\eta>0$ depending only on $\gamma$ with
$$
             \sum_{f\le X^\eta}\sum_{\chi\bmod f}^{*}
                               |\mathcal P(\chi)|\ll_\psi1 .    \tag{5}
$$
The star denotes primitive characters. For a prime $r$ let $B_r$
be the part with $r\mid f$. Then $\sum_r B_r\ll_\psi L$.
Choose $4h+\lceil L\rceil$ distinct auxiliary primes satisfying
$$
    2^{40h}<r\le2^{40h+1},\qquad r\equiv1\bmod 2^{3h+1},
                     \qquad B_r\le e^{-h}.                     \tag{6}
$$
Indeed [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
at $z=2^{40h}$ with length $z$ applies since
$z/\varphi(2^{3h+1})=2^{37h}>z^{17/30+1/10}$.
Higher prime powers have weight $O(h^2 2^{20h})$.
There are $\gg 2^{37h}/h$ candidates before removing
$O_\psi(Le^h)$ for the twist bound.

Use one different $r_i$ for each $-3h\le i\le h$, $i\ne0$,
and leave $\lceil L\rceil$ in reserve. On the partner prime impose
$$
       q\equiv-i\bmod r_i,\qquad q\equiv K\bmod r_*             \tag{7}
$$
for any one reserve prime $r_*\nmid K$. Such a choice always exists
since the product of the reserves exceeds $1.05X$. These are unit
classes. Write $R$ for the product of the $4h+1$ primes in (7)
and $v$ for the prescribed unit class modulo $R$. In addition
we will prescribe an arbitrary odd class $u\bmod Q$ subject to
the character condition below. The bound on $c$ will ensure
$$
             QR\exp(C J\ln Y)\le X^{\min(\eta,\epsilon/4)}      \tag{8}
$$
for a sufficiently large absolute constant $C$.

By multiplicativity, (6) and (7) give
$$
       2^{3h}\mid a_{q+i}\quad(-3h\le i\le h,\ i\ne0),
                  \qquad 2^{3h}\mid a_{q-K}.                  \tag{9}
$$
In particular $P_{q-1}\equiv0\bmod 2^{3h}$ and
$P_{q+j}\equiv2^j(q-1)/2\bmod2^{3h}$ for $0\le j\le h$.

## 3. Comparing the records for all requested residues at once

Let $F_0=\exp(L^{2/3})$. Among primitive real characters of
conductor at most $F_0$ there is at most one with a real zero
$\beta>1-L^{-3/4}$, by the
[Landau–Page theorem, Lemma 7.1](https://arxiv.org/pdf/1412.5029#page=32).
If it exists, take $\xi_X$ to be its component at two, lifted to
modulus eight. Otherwise take the principal character. This choice
depends only on $X$. Every real character on a power of two factors
through eight.

There are unbounded integer $X$ for which no such character exists.
Otherwise the characters at $X$ and $X+1$ would eventually coincide,
by applying the same uniqueness theorem at the larger cutoff to
both zeros, since $L^{-3/4}=o(1/\ln F_0)$. This would give one
fixed Dirichlet $L$-function with zeros arbitrarily close to one,
which is impossible by analyticity and nonvanishing there for a
nonprincipal character, or the pole for the principal one.

For the primitive twists in (5) of conductor at most $F_0$, after
omitting the principal and the possible exceptional character,
we have
$$
                  \sum |\mathcal P(\chi)|=o(1).              \tag{10}
$$
Indeed in the [proof of (5)](short-prime-groups.md#2-short-interval-prime-averages)
the contributions from zeros in
$i\le(1-\Re\rho)L<i+1$ are bounded in sum by
$O_\psi(e^{-(1-\alpha)i})$ for a fixed $\alpha<1$, up to power
saving errors after truncating at height $X^{1-\gamma+\eta}$.
By [Thorner and Zaman (2.4)](https://arxiv.org/pdf/2108.10878v2#page=5)
we have $(1-\Re\rho)L\gg (L/\ln L)^{1/3}$ there apart from
possible real exceptional zeros. For those left in the sum we
have $(1-\Re\rho)L\ge L^{1/4}$. This proves (10).

For odd $u\bmod Q$ and any choices $R,v$ in (7) put
$$
       \mathcal P_{u,R,v}(G)=
         \varphi(Q)\varphi(R)\mathcal P(
             \mathbf1_{p\equiv u\bmod Q,\ p\equiv v\bmod R}G).
$$
Allow $R=1$ too, denoting that measure by $\mathcal P_u$.
Let $\mathbb E$ use independent uniform unit residues at odd primes
through $Y$. Write $\chi$ for characters on this product,
$\xi$ for characters modulo $Q$ and $\zeta$ for characters modulo
$R$. Define a signed measure on the product by
$$
   \mathcal L_{u,R,v}(G)=
   \sum_{\operatorname{cond}(\chi\xi\zeta)\le X^\eta}
          \overline{\xi(u)\zeta(v)}\,
          \mathcal P(\chi\xi\zeta)\,\mathbb E(G\overline\chi).
                                                                  \tag{11}
$$
For fixed $R$ each primitive character occurs at most once,
by coprimality. All primes in the interval exceed the prime
divisors of the moduli. By (5) the absolute density of (11)
relative to the model is $O_\psi(1)$. Orthogonality gives
$\mathcal P_{u,R,v}(G)=\mathcal L_{u,R,v}(G)$ whenever $G$
has Fourier support on conductors at most $X^\eta/(QR)$.

### From signed measures to counts

Retain a set $\mathcal T$ of records of model mass $1-o(1)$ as in
[the record approximation](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient),
applied just at odd primes with parameters $J,Y$. For precision,
partition the primes above $4J+4$ through $Y$ in bands
$Y^{2^{-l-1}}<\ell\le Y^{2^{-l}}$, $l\ge0$. Require at most
$b_l$ hits in each band, with $b_l$ an even integer of size
$C_1(J+l+1)+O(1)$ for a sufficiently large absolute $C_1$.
For each retained pattern $\omega$ there are polynomials
$T_\omega,D_\omega$ on the unit groups satisfying
$$
   0\le T_\omega-\mathbf1_\omega\le D_\omega,\qquad
   \sum_{\omega\in\mathcal T}\mathbb E D_\omega\ll e^{-J}.
$$
Indeed impose the hits and small residues directly. For the
remaining primes in each band use the upper Bonferroni sum through
order $b_l$ for no hits, bounding its excess by the next binomial
moment. The product error is bounded by summing over the band
where that moment replaces the upper sum. The linked factorial
moment estimate gives the displayed bound and charges the
unretained patterns to the same band moments. Every term uses
at most $2b_l+1$ primes per band besides the small primes, so the
conductors are at most $\exp(O(J\ln Y))$.

By (8) the polynomials transfer exactly in (11). Positivity of
the prime weights and the absolute density bound now give
$$
  \sum_{\omega\in\mathcal T}\max_{u,R,v}
       |\mathcal P_{u,R,v}(\mathbf1_\omega)
          -\mathcal L_{u,R,v}(\mathbf1_\omega)|\ll_\psi e^{-J}. \tag{12}
$$
Indeed each term is bounded by $O_\psi(\mathbb E D_\omega)$
uniformly before maximizing. For any one of the prime measures the
mass outside $\mathcal T$ is $o(1)$ uniformly, by subtracting
the sum over retained patterns from the exactly transferred total
and using the density bound. Also $|\mathcal T|\le\exp(O(J\ln Y))$.
The product of all primes hit above $4J+4$ is at most
$\exp(O(J\ln Y))$ by the band limits. Given the product, there
are at most that many assignments of its prime factors to shifts,
since each factor exceeds $J$. The small residues cost only
$\exp(O(J\ln(2J)))$ possibilities.

### Comparing the signed measures

Fix $a$ odd modulo eight, and let $\mathcal P^{(8)}_a$ denote
$4\mathcal P(\mathbf1_{p\equiv a\bmod8}\,\cdot)$. We claim
$$
 \sum_{\omega\in\mathcal T}
 \max_{\substack{u,R,v\\\xi_X(u)=\xi_X(a)}}
 |\mathcal P_{u,R,v}(\mathbf1_\omega)
                -\mathcal P^{(8)}_a(\mathbf1_\omega)|=o(1).    \tag{13}
$$
By (12) compare (11) to the average of (11) with $R=1$ over the
lifts modulo $Q$ of $a$. In any term the sum over all records
of $|\mathbb E(\mathbf1_\omega\overline\chi)|$ is at most one.

Terms with nonprincipal $\zeta$ cost at most the sum of $B_r$
over the entire pool (6), which is $o(1)$. Indeed a primitive
character occurring for several choices of $R$ has the same
component $\chi$ in each. Take absolute values before maximizing
and count that primitive character only once, using the union of
the possible supports. When $\zeta$ is principal, the principal
product character cancels. So does the possible exceptional
character, since its component at two agrees on the two classes.
The other terms of conductor at most $F_0$ cost $o(1)$ by (10).

For larger conductors with $\zeta$ principal, the odd conductor
$f$ has $\ln f\ge L^{2/3}-\ln Q$. The records satisfy
$$
  \sum_{\omega}|\mathbb E(\mathbf1_\omega\overline\chi)|
       \le\prod_{\substack{\ell\mid f\\\ell>4J+4}}
                      \min(1,2J/(\ell-1)).
$$
At each such prime a nontrivial character sums to zero on units,
so the sum on the blank class is bounded by the number of hit
classes. Independence gives the product. Primes through $J^{6/5}$
contribute only $O(J^{6/5}\ln J)=o(L^{2/3})$ to $\ln f$ since
$f$ is squarefree. On larger primes the factors are at most
$\ell^{-1/8}$ for large $X$. Thus the product is
$\exp(-\Omega(L^{2/3}))$. Summing with (5) proves (13), with
the maximum inside the sum. No factor of $Q$ is lost.

## 4. Choosing the partner after the depth and word

For each $a$ discard records outside $\mathcal T$, and those with
$\mathcal P^{(8)}_a$ mass below $X^{-\epsilon/4}$. These cost
$o(1)$ in that measure, since by reducing $c$ we can require
$|\mathcal T|\le X^{\epsilon/8}$. Also discard every record
where one of the measures in (13) has less than half the
$\mathcal P^{(8)}_a$ mass. This costs $o(1)$ by (13). Thus every
remaining prime $p\equiv a\bmod8$ admits, for **every** allowed
choice $u,R,v$, at least
$$
   \gg_\psi \frac{H X^{-\epsilon/4}}{\varphi(Q)\varphi(R)L}
                     \gg_\psi X^{\gamma-\epsilon/2}/L
$$
prime partners in its record, by the upper bound on one prime
weight and (8). This still gives at least $X^{\gamma-\epsilon}$
after excluding $p$ itself.

These assertions hold for all but $o(H/L)$ primes of the interval
in ordinary counts. To see this, choose a smooth weight positive
on $[\delta,1-\delta]$ for any fixed $0<\delta<1/2$. On this
portion the discarded mass bound suffices. The two boundary strips
contain $O(\delta H/L)$ primes by the short-interval prime count
from the proof of (5), applied with fixed relative lengths.
The property asserted of the partner primes does not mention the
choice of weight or auxiliaries, only the record, residue, (9)
and count. Send $\delta$ to zero after the limit in $X$. All
estimates for fixed weight were uniform in the interval. Summing
over intervals and dropping the final one loses $o(X/L)$ primes.

On the full interval $I$ discard also the $o(X/L)$ first primes
failing either of
$$
       k<V_{p-1}=(2+o(1))B,\qquad
       2^k\mid a_{p+i}\quad(1\le i\le k).
$$
These follow from [the law before a prime](prime-backward-law.md#1-what-can-be-conditioned-on)
and [the common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block).
In particular $1+2P_p=p+4P_{p-1}\equiv p\bmod8$.

Now choose $K,w$ as in Section 1 and impose (7). To obtain (1)
prescribe
$$
                     u\equiv 1+2(P_p-w)\pmod{2^{h+1}}.         \tag{14}
$$
This is admissible by (4). All lifts of (14) modulo $Q$ are still
available. For each $0\le j\le h$ avoid
$$
             2^j(u-1)/2\equiv P_{p+j}\pmod{2^{j+h+b}} .       \tag{15}
$$
Since $j+h+b\le3h$, (9) shows this is exactly the equality that
would prevent the split through that precision. If $2^j$ does
not divide $P_{p+j}$, equality is impossible. Otherwise division
by $2^j$ fixes a single class of $u\bmod 2^{h+b+1}$. Among
the $2^b$ such classes lifting (14), at most $h+1<2^b$ are
forbidden by all the offsets together. Choose a remaining class
and lift it arbitrarily to $Q$. Every partner supplied above
for this choice satisfies (1) and (2), using $P_{q-1}\equiv0$
through $3h$ bits at the first offset. Expansion of the recurrence
using (9) gives (3). At $w=2^{d-1}$ and $d+j\le k$ all terms
of the sum in (3) vanish modulo $2^{d+j}$, proving the claimed
initial sequence of levels.

### How many words need the extra bits?

For each allowed $w$ let $t_w$ be the least $0\le t\le b$ for
which a lift avoids all of (15) with $t$ in place of $b$. Then
$$
        \sum_{w:\,t_w>0} 2^{t_w-1}\le h+1,\qquad
        \sum_w t_w\le h+1 .
$$
Indeed an offset $j$ can forbid a lift only when $2^j\mid P_{p+j}$,
and then it affects only the word
$w\equiv P_p-P_{p+j}/2^j\bmod 2^h$. If $t_w>0$, all
$2^{t_w-1}$ lifts at the preceding precision are forbidden, each
requiring a distinct offset. Summing and using $t\le2^{t-1}$ for
positive integers proves both bounds. Thus for all but at most
$h+1$ words we may take $m_j\le h+j$ throughout $0\le j\le h$.

For a general integer recurrence the maximum $b$ is sharp. A
synthetic prefix $P_{p+j}=2^j(1+j2^h)$ gives successive inputs
$a_{p+j}=2^{h+j}$ for $j\ge1$. At word zero the $h+1$ consecutive
forbidden lifts cover every class through $b-1$ extra bits.
This example does not require these inputs to be totients.

The [finite check](experiments/adjacent/word_lifts.py) uses true
prefixes at all 563 odd primes through 4,096 and the partner
formula (9). For $h=10$ just 1,808 of 576,512 prime and word
choices required an extra bit, and none required two. The synthetic
example required four. This checks the lifting argument only.
It does not sample primes under the large auxiliary congruences.

### Choosing a later level instead

On the same unbounded sequence we may choose any $0\le t\le k-2$
and any $1\le d\le h$ and prescribe $m_t=t+d$ in place of
prescribing $w$. Indeed
$$
                      U_t=\sum_{i=1}^t 2^{-i}a_{p+i}
$$
is an integer divisible by four. Take $w\equiv 2^{d-1}-U_t\bmod 2^h$
in (3). This works at every sufficiently large scale for $d\ge3$.
The same positions still give a split at each of the other depths.

## 5. Every word at every large scale for a wider gap

If $31/46<\gamma<1$, **every word** is available at every
sufficiently large $X$. This removes (4) from Section 1 and from
the choice of a later level. The final count $X^{\gamma-\epsilon}$
is unchanged.

Put $\lambda=1-\gamma$. Choose small fixed $\nu,\eta>0$ and $A$
so that
$$
 \begin{aligned}
      \alpha&=(12/5+\nu)(\lambda+3\eta),\\
      A&>(4/3+\nu)\eta+(2/3+\nu)(\lambda+\eta),\qquad
                      \alpha+A<1 .
 \end{aligned}                                                  \tag{16}
$$
This is possible since $(12/5+2/3)\lambda<1$. Take $\eta$
small enough for (5) as well and reduce $c$ in (8) accordingly.

If there is no exceptional character in Section 3 we are done.
If its conductor $f_*$ exceeds $\exp(300h)$, first remove twists
involving auxiliary primes by (6). The exceptional character's
coefficient summed in absolute value over the records is then
$o(1)$. Indeed the two-part divides eight and the product of primes
through $8J+8$ has logarithm $(80+o(1))h$. Above $8J+8$ the factors
$2J/(\ell-1)$ in the product estimate of Section 3 are at most
$1/4$. If their number exceeds $\sqrt h$ this suffices. Otherwise
one prime exceeds $\exp(100\sqrt h)$ and gives the same conclusion.
Thus (13) holds without its restriction in this case.

Suppose $f_*\le\exp(300h)$. Write $\beta_*$ for the exceptional
zero and put $z=(1-\beta_*)L$ and $\Delta=1-e^{-z}$. By
[Siegel's theorem, Theorem 11.3](https://kskedlaya.org/ant/chapter-11.html)
we have $\Delta\ge\exp(-o(h))$. In the smooth explicit formula
the pole contributes exactly one. The absolute contribution of
$\beta_*$ is
$$
      \int_0^1\psi(t)(x+Ht)^{\beta_*-1}\,dt\le e^{-z}
$$
since $x\ge X$. Consequently the pole and this one zero together
give a density between $\Delta$ and two in (11), pointwise
relative to the independent unit model. This includes the case
where the character does not occur. The character is real, so
its factor in the density is a sign.

Writing $\mu(\omega)=\mathbb E\mathbf1_\omega$ and $t_+=\max(t,0)$,
we claim
$$
   \sum_{\omega\in\mathcal T}\max_{u,R,v}
       \left(\Delta\mu(\omega)
           -\mathcal P_{u,R,v}(\mathbf1_\omega)\right)_+
                         =o(\Delta).                           \tag{17}
$$
It suffices to argue along subsequences where $z$ stays bounded
below by a positive constant or tends to zero. In the first case
the errors of Section 3 after keeping the exceptional zero are
$o(1)$ in this sum. Indeed (10) applies also to the remaining
zeros of the exceptional character and the zeros of the principal
character, by the same zero-free region and geometric sum.
The exceptional zero is simple and unique near one as in
[Benli, Goel, Twiss and Zaman (1.2)](https://arxiv.org/pdf/2410.06082#page=1).
The auxiliary terms, large-conductor product bound and (12)
are unchanged.

### A relative estimate when the exceptional zero is very close

Suppose $z\to0$. Use the explicit formula of (5) with height
$T=X^{\lambda+\eta}$. For each primitive character of conductor
$f\le X^\eta$ apply
[Benli, Goel, Twiss and Zaman, Corollary 1.2](https://arxiv.org/pdf/2410.06082#page=2)
to the product of all Dirichlet $L$-functions modulo
$M=\operatorname{lcm}(f,f_*)$. Inducing the two characters
to this modulus preserves all zeros of positive real part.
Here $f_*\to\infty$, $\ln M\le(\eta+o(1))L$, and
$\beta_*>1-1/(10\ln M)$ eventually. Thus the size and
exceptional-zero hypotheses hold. With
$$
          D_M=(4/3+\nu)\ln M+(2/3+\nu)\ln T\le A L
$$
every other zero $\rho$ with $\Re\rho>1/2$ and $|\Im\rho|\le T$
satisfies
$$
       (1-\Re\rho)L\ \ge\
          \frac{L}{D_M}\ln\frac{1}{24(1-\beta_*)D_M}
           \ \ge\ \frac{\ln(1/z)-O(1)}{A}.
$$
The same final inequality holds on $\Re\rho=1/2$ by
$\ln(1/z)=o(h)$.

Count the zeros of the original primitive characters with
multiplicity, without adding any induced copies.
By [Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
the total in strip $i$ of (10) is $O(\exp(\alpha(i+1)))$.
Summing the normalized contributions $O_\psi(e^{-i})$ from the
new lower limit therefore costs
$$
             O_\psi(z^{(1-\alpha)/A})=o(z)=o(\Delta).
$$
All truncation errors in (5) save a fixed power of $X$ and
are also $o(\Delta)$. This is an absolute sum over all primitive
twists, so it bounds the sum with the maxima in (17) by taking
the union of the supports as before. The transfer error in (12)
is $o(\Delta)$ as well. This proves (17).

### Returning to counts

Discard patterns in $\mathcal T$ where one requested prime
measure is below $\Delta\mu(\omega)/2$. By (17) their total
model mass is $o(1)$. The same holds on discarding patterns
with $\mu(\omega)<X^{-\epsilon/4}$ by the bound on
$|\mathcal T|$. The lost mass for the first prime is $o(1)$
by the absolute density bound in (11) and (12), with $R=1$
and averaging over all odd classes at two. On every remaining
record the partner count of Section 4 now has the extra factor
$\Delta\ge\exp(-o(h))$, which still leaves at least
$X^{\gamma-\epsilon}$ partners per requested word and depth.
No character restriction is used in the word construction.
