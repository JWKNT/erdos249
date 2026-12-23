# Adjacent unit pairs with a prescribed label and a shrinking real window

Write $a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$A_m(n)=\sum_{j=0}^{m-1}2^j a_{n-j}\bmod 2^m$. Put
$$
 L=\ln X,\qquad B=\ln L,\qquad k=\lfloor2B\rfloor,\qquad
 \kappa=-\sqrt6\int_0^\infty\ln\Phi(t)\,dt,
$$
where $\Phi$ is the standard normal distribution function.

**Theorem.** There are absolute $c,C>0$ such that the following
holds for every sufficiently large $X$. Choose an integer
$1\le w\le\sqrt B$, put $m=k+w$, and prescribe a residue
$0\le z<2^w$. Write $a=\min(w,v_2(z))$, with $a=w$ if $z=0$.
Take $\exp(-c\sqrt L)\le\Delta=o(1)$ and either sign. The
number of distinct multiples $n$ of six in $[2.45X,2.65X]$
satisfying
$$
      A_m(n-1)=0,\qquad A_m(n)=2^kz,\qquad
                0<\pm(s_n-s_{n-1})\le X\Delta                    \tag{1}
$$
is at least a constant times
$$
 X\Delta\,e^{-\kappa\sqrt B} B^{-4200}
       2^{-2w+a}\exp\left(-C\frac{w^2+w\ln B}{\sqrt B}\right).    \tag{2}
$$

For any fixed $7/12<\theta<1$, the same assertion holds in
**every** interval of length $H\ge X^\theta$ inside
$[2.4X,2.7X]$, replacing the initial factor $X\Delta$ in (2)
by $H\Delta$. Here $c$ and implied constants may depend on
$\theta$. Section 7 gives the changes.

For $z=2^{w-1}$ these are **exact midpoints with coefficients
$+1,-1$ at a prescribed precision**. The pairs are disjoint.
For each pair there are $\gg X/\ln X$ legal depths
$K\in[X,1.05X]$ with $n-K$ prime $11\bmod20$. Then $n-K-1$
is divisible by five, so the current pairing is odd, and the
last $m$ terms give the two labels. Averaging gives one depth
with at least a constant times (2) divided by $\ln X$ such pairs.

For $w=o(\sqrt B)$ the factor after $X\Delta$ in (2) is
$\exp(-(\kappa+o(1))\sqrt B)$, matching the leading exponential
cost of the sufficient pattern in [the rare endpoint estimate](rare-pairs.md).
This does not assert optimality among all ways of prescribing
the label. The upper bound on the absolute error is still much
larger than $2^m$.

Write $n=l p$ with a large prime $p$. First choose $l$ with
a suitable valuation. The odd part of $\varphi(l)$ is then known
and can be corrected by choosing $p$ in one reduced class.
The backward divisibility conditions and the forward real
window use overlapping prime ranges. We treat them together.

## 1. Choosing the cofactor

Put $K_0=k+a$ and $r_0=\lceil6000\ln B\rceil$. There is a set
$\mathcal L$ of integers $l=6u\in[X^{1/5},X^{3/10}]$ with
$$
 \begin{gathered}
 q\mid u\ \Longrightarrow\ q>B^4\quad(q\text{ prime}),\qquad
 K_0-r_0\le v=v_2(\varphi(l))\le K_0,\\
                       \sum_{l\in\mathcal L}\frac1l\gg L/\sqrt B .
 \end{gathered}                                                   \tag{3}
$$
In particular $\omega(u)\le v\le3B$, and uniformly
$\varphi(l)/l=1/3+O(B^{-3})$.

In each of $\gg L$ disjoint dyadic intervals $[D_0,2D_0)$ for
$u$ in the indicated range, use the central record of
[the fixed valuation estimate](fixed-odd.md#2-independent-records-and-the-cost-of-the-neighborhood)
with scale $D_0$ and $B_0=\ln\ln D_0=B+O(1)$. Explicitly, put
$$
 T_0(u)=\sum_{\substack{e^{B_0^2}<q\le D_0^{1/B_0^4}\\ q\mid u}}
               \min(v_2(q-1),\lfloor\log_2 B_0\rfloor)
$$
over primes $q$. Impose
$$
                K_0-r_0\le T_0(u)\le K_0-r_0/2-2.
$$
The Poisson model has mean $2B_0-12\ln B_0+O(1)$, variance
$6B_0+O(\ln B_0)$ and normal approximation error $O(B_0^{-1/2})$
by [the moment and normal estimates](rare-pairs.md#12-the-product-of-the-tail-probabilities).
The displayed interval stays within a bounded number of standard
deviations of the mean and has length $\asymp\ln B$, so its
probability is $\gg(\ln B)/\sqrt B$.

The condition that no prime through $B^4$ divide $u$ costs a
factor $\asymp1/\ln B$ by Mertens' theorem. To see the joint
bound, restrict to each unit class modulo the product of those
primes, which is $D_0^{o(1)}$. The parameter interval has
length $D_0^{1-o(1)}$ and every recorded prime is coprime to
the modulus. Thus the [whole-record comparison](rare-pairs.md#11-comparing-all-the-small-prime-records)
applies with the same rounding bound up to a factor $D_0^{o(1)}$.
The joint proportion is $\gg B^{-1/2}$.

Finally $v_2(\varphi(u))-T_0(u)>r_0/2$ costs $o(B^{-1/2})$
even among all integers of this dyadic interval. This is
[the omitted-weight bound (7)](fixed-odd.md#3-bounding-the-unrecorded-part-at-the-center)
with the neighboring event empty, of probability one, and
interval length $D_0$. In this specialization the divisibility
bound (8) there is just $O(1/g)$, the exponential moment sum
(9) there is unchanged at scale $D_0$, and the count for
a prime $q>D_0^{1/10}$ with $2^{\lfloor r_0/88\rfloor}\mid q-1$
uses only the roughness sieve for $q$, giving proportion
$O(B_0^4 2^{-\lfloor r_0/88\rfloor})$. The small-prime term
is $O(B_0^5 2^{-r_0/384})$ and the power of two costs
$O(2^{-r_0/8})$. Since $(u,6)=1$ we have
$v_2(\varphi(l))=1+v_2(\varphi(u))$. Summing the reciprocal
contributions of the dyadic intervals proves (3).

Fix one such $l$ from now on. Put $x=X/l$ and let $p$ be prime
in $(2.45x,2.65x)$, so $p>l$. With $g=\varphi(l)/2^v$ odd,
impose the reduced class
$$
 D=2^{m-v+1},\qquad
 p\equiv 1+2\,(2^k z/2^v)\,g^{-1}\pmod D.                       \tag{4}
$$
The quotient is an integer, also for $z=0$. Thus
$a_{lp}=2^{v-1}g(p-1)\equiv2^k z\bmod 2^m$. Moreover
$\varphi(D)\le 2^{w-a+r_0}$.

## 2. A polynomial below the backward event

Use the [smooth prime average](prime-transfer.md)
$\mathcal P_x$ at scale $x$ with a fixed nonnegative nonzero
smooth weight $\psi$ supported in $(2.45,2.65)$. Put
$I_D=\varphi(D)1_{\text{class (4)}}$. The independent model
uses uniform unit residues of $p$ at odd primes and a uniform
unit class modulo $D$, independently. Write $\mathbb E_*$ for
this model. Set
$$
 Z=e^{B^2},\quad W=X^{1/B^4},\quad b=\lfloor\log_2 B\rfloor.
$$
At each prime $Z<q\le W$ with $q\nmid l$, record which of
$q\mid lp-j$ for $1\le j\le m$ holds, or record a blank.
The classes are distinct and reduced. At primes of this band
dividing $l$ none can hold. Let $\mathcal E$ be the event
$$
 \sum_{\substack{Z<q\le W\\q\mid lp-j}}\min(v_2(q-1),b)
                           \ge m+2-j\qquad(1\le j\le m).         \tag{5}
$$
Then $2^{m+1-j}\mid a_{lp-j}$ for these $j$, so
$A_m(lp-1)=0$ and (4) gives both labels in (1).

Write $P=\Pr_*(\mathcal E)$. The independent Poisson replacement
at the $m$ coordinates with intensity $1/q$ per prime per
coordinate costs $O(B^2/Z)$ in total variation. Indeed sum the
multiple-hit errors $O(m^2/q^2)$, the changes from $1/(q-1)$ to
$1/q$, and the cost $O(m\omega(l)/Z)$ for the missing primes.
The product probability for the $k$ thresholds $2,\ldots,k+1$
is $\exp(-\kappa\sqrt B)B^{-12\ln2+o(1)}$ by
[the product calculation (4)](rare-pairs.md#12-the-product-of-the-tail-probabilities).
At each additional threshold $k+1+j$, $1\le j\le w$, the normal
approximation gives a probability bounded below by an absolute
positive constant and differing from $1/2$ by
$O((j+\ln B)/\sqrt B)$. Taking logs and absorbing the negligible
total variation error gives
$$
 P\gg e^{-\kappa\sqrt B} B^{-9}2^{-w}
              \exp\left(-C\frac{w^2+w\ln B}{\sqrt B}\right).    \tag{6}
$$

Let $N$ count all hits of the backward record and
$d_0=\lceil200 B^2\rceil$. For each subset $F$ of fewer than
$d_0$ specified hits at distinct primes, let $I_F$ be their
joint indicator. Form
$$
 U=\sum_{\substack{|F|<d_0\\ F\ \text{alone satisfies (5)}}}
     I_F\sum_{j=0}^{d_0-1-|F|}(-1)^j\binom{N-|F|}j,\qquad
 E=(3^{d_0}+1)\binom N{d_0}.
$$
Terms with $I_F=0$ are zero. For $N<d_0$, inclusion-exclusion
gives $U=1_{\mathcal E}$. Otherwise
$|U|\le\sum_{i<d_0}2^i\binom Ni\le3^{d_0}\binom N{d_0}$
by counting the union of the prescribed and added hits.
Consequently
$$
 P_-=U-E\le1_{\mathcal E},\qquad P_+=U+3E\ge |P_-|,\qquad
 \mathbb E_*|P_\pm-1_{\mathcal E}|\ll e^{-B^2}.                 \tag{7}
$$
For the last estimate use independence and
$\mathbb E_*N\le4B^2$, giving
$\mathbb E_*\binom N{d_0}\le(4B^2)^{d_0}/d_0!$.
Each polynomial has Fourier support on conductors dividing
products of at most $d_0$ distinct primes from the backward
band. In particular all these products are $\le W^{d_0}=X^{o(1)}$.

Whenever a polynomial in the unit residues has all conductors
at most $x^{1/100}$, and the sampled primes exceed the primes
in its modulus, [the summability bound (1)](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
bounds its prime average in magnitude by a constant times the
largest absolute model Fourier coefficient. In particular a
nonnegative such polynomial costs at most a constant times
its model mean. Applied to $I_D P_+$ this gives
$\mathcal P_x(I_D P_+)\ll P$.

## 3. The real variable and fixed frequencies

Put $V_p=2s_{lp}/(lp)$, $e(t)=\exp(2\pi i t)$, and define
$$
 \mathcal F_X(t)=P^{-1}\mathcal P_x(I_D P_- e(t V_p)).
$$
This is a signed average, with total variation $O(1)$ by (7).
We will prove uniformly in the allowed $l,w,z$ that
$$
 \begin{aligned}
 \mathcal F_X(t)&\longrightarrow
       \left(\int\psi\right)\mathbb E e(tV)
                                      &&\text{for every fixed }t,\\
 |\mathcal F_X(t)|&\ll(1+|t|)^{-4}
                                      &&(|t|\le e^{2c\sqrt L}),
 \end{aligned}                                                   \tag{8}
$$
where
$$
 V=\sum_{j\ge1}2^{-j}F_j,\qquad
 F_j=\prod_{q:\ U_q=-j\bmod q}(1-1/q).
$$
Here $U_2=U_3=0$, and the other $U_q$ are independent uniform
nonzero residues. At a fixed set of odd primes eventually
only three can divide $l$, by (3).

For any bounded observable of those fixed residues the first
limit holds with the exponentials replaced by the corresponding
observables of $lp,U$. To see this expand the observable times
$I_D P_-$ into characters. A character nontrivial at a backward
prime $q>Z$ has coefficient $O(m/Z+e^{-B^2})$ for observables
bounded by one. Indeed replace $P_-$ by $1_{\mathcal E}$ in
the model using (7), then average first at $q$. Except on at
most $m$ classes the event is constant there. These coefficients
together contribute $o(P)$ by the summability bound. The rest
use only $D$ times a fixed modulus, with $D\le(\ln x)^2$ for
large $X$. The [Siegel–Walfisz estimate](https://kskedlaya.org/ant/chapter-11.html)
and partial summation leave just the principal term up to
$o(P)$, since one may use any fixed power of logarithmic
saving. The principal coefficient factors by independence of
the fixed odd residues, the class and the backward record.
Multiplication by $l$ permutes each nonzero residue group
at fixed primes not dividing $l$. This proves the assertion.

For truncation at $J$ shifts and primes through $Y>\max(J,3)$,
$J=O(\sqrt L)$, define
$$
 V_{J,Y}=\sum_{j=1}^J2^{-j}
                \prod_{q\le Y:\ q\mid lp+j}(1-1/q).
$$
Then
$$
 \mathcal P_x(I_D P_+ |V_p-V_{J,Y}|)
       \ll P\left(2^{-J}+1/Y+L X^{-1/1000}\right).               \tag{9}
$$
Indeed changing linear numerators costs $O(1/X)$ after weighting.
For $Y<q\le X^{1/1000}$ a prime dividing $l$ cannot hit a
future shift since $j<q$. At any other such $q$ condition in
the model on the backward record. A specified future hit has
probability $O(1/q)$, since in the overlapping band a backward
hit precludes a future one and a blank excludes only $m$
classes. We use $Z>m+J$ throughout. Thus
$I_D P_+1_{q\mid lp+j}$ has model mean $O(P/q)$ and its
conductors are at most $DW^{d_0}X^{1/1000}\le x^{1/100}$.
The prime bound for nonnegative polynomials applies. Sum with
weight $1/q$ and bound the number of larger prime factors by
$O(L)$ pointwise. This proves (9). The limiting model has
the analogous estimate $O(2^{-J}+1/Y)$.
Fixed truncation followed by passage to the limit proves the
first assertion of (8).

## 4. Transferring oscillation with the backward weight present

For the second assertion of (8) take $t$ sufficiently large
and positive, $J=\lceil12\log_2 t\rceil$, $Y=t^{12}$.
The error from replacing $e(tV_p)$ by $F=e(tV_{J,Y})$
in $\mathcal F_X(t)$ is $O(t^{-9})$ by (9). We explain why
the signed polynomial from Section 2 works even when the
new primes overlap the backward band.

Apply the [polynomial construction (3)](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
to $F$, using only odd primes since $lp$ is even. It gives
polynomials $U_F,B_F$ on the unit residues with
$$
 |F-U_F|\le B_F,\qquad
 \operatorname{cond}\le Q_0=\exp(C_0 J\ln Y).
$$
Here the conductor bound means that every character in either
support has conductor at most $Q_0$. We may take the constants
in the construction so that
$$
           \mathbb E_*(B_F\mid\text{backward record})\ll e^{-2J} \tag{10}
$$
for **every** backward record of positive model probability.
Indeed the conditional residues are still independent. At primes
above $4J+4$ the local probability of any future hit is at most
$J/(q-1)$ outside the overlap and is either zero or at most
$J/(q-1-m)$ in it. These are $<1/2$ and $O(J/q)$ uniformly,
as $Z>2m+4J+4$. This suffices for the same proof. In each block
$(Y^{2^{-i-1}},Y^{2^{-i}}]$ the mean hit count is $O(J)$ and
the probability of no hit, also after removing any prescribed
primes, is at least $\exp(-O(J))$. The binomial moment at
order $d_i+1$ for the next even $d_i\ge C_1(J+i+1)$ is at most
$(C_2J)^{d_i+1}/(d_i+1)!$, smaller than this no-hit probability
times $e^{-5(J+i+1)}$ for large $C_1$. Summing the relative
errors over patterns and blocks as in that construction gives
(10), including any small residues fixed by the conditioning.

Choose $c$ small enough that $DW^{d_0}Q_0\le x^{1/100}$.
By (10) and (7), $\mathbb E_* I_D P_+ B_F\ll P e^{-2J}$.
This nonnegative polynomial has prime average of the same order
as an upper bound. Thus the prime replacement of $F$ by $U_F$
costs $O(P e^{-2J})$ before division by $P$, and all model
Fourier coefficients of $I_D P_- U_F$ differ from those of
$I_D P_- F$ by at most this much. By the summability estimate
it remains to prove
$$
            |\mathbb E_* I_D P_- F\overline\chi|\ll P t^{-4}    \tag{11}
$$
for characters in the support of $I_D P_- U_F$. The odd primes
in the conductor of such a character lie in the union of
at most $d_0$ primes above $Z$ and the prime divisors of an
integer at most $Q_0$. This follows by expanding the product
before collecting its characters. The latter observation is
important when $\ln t$ is small compared to $B^2$.

### Restoring marked primes

Use the [marked prime argument](gap-two.md#2-fourier-decay)
in the band $t^\alpha<q\le t^{1/2}$, for sufficiently small
fixed $\alpha>0$. Condition on the entire backward record.
First discard records with $N>Z^{1/4}$. Their contribution
to (11) is $O(\exp(-c_2 Z^{1/4}))$ for some absolute $c_2>0$.
Indeed $\mathbb E_* 2^N P_+\le\exp(O(B^2))$ by (7), its
pointwise error polynomial and $\mathbb E_*4^N\le\exp(12B^2)$.
Also $I_D$ is independent of the backward record. This cost
is $o(Pt^{-4})$ uniformly since $\ln t=O(\sqrt L)$.

For every remaining record delete the following primes from
the band.

* Those dividing $l$. The cost in reciprocal sum is
  $O(B/\max(B^4,t^\alpha))\ll t^{-\alpha/2}$ by (3), for
  sufficiently large $t$.
* Those dividing the conductor. Their cost is
  $O(d_0/\max(Z,t^\alpha)+(\ln t)^2 t^{-\alpha})\ll t^{-\alpha/2}$.
* Primes with backward hits. Their cost is at most
  $Z^{1/4}/\max(Z,t^\alpha)\le t^{-3\alpha/4}$.

The remaining reciprocal sum exceeds $60$ by Mertens' theorem
on choosing $\alpha$ sufficiently small. Fix all residues
outside this remaining band. The character, $I_D$ and $P_-$
are now fixed. At each remaining prime we have $J$ distinct
reduced classes for forward hits, all still available, since
$q>2J+2$ and in the overlap $q>Z>m+J$. Each has conditional
probability $1/(q-1-m_q)$, with $m_q=m$ in the overlap and
zero otherwise. The weight relative to a blank is
$$
                       w_q=1/(q-1-m_q-J).
$$
If the band meets the overlap then $\ln t\ge2B^2$, so in
all cases $m_q=O(\ln t)$ on this band.

Set $J_1=\lfloor(\log_2 t)/4\rfloor$. For any fixed positive
integer $l_0$, the chance of fewer than $l_0$ occupied positions
among the first $J_1$ is at most
$O_{l_0}(J_1^{l_0})\exp(-60(J_1-l_0))\ll t^{-10}$.
The total number of hits in the band is $O_\alpha(\ln t)$
outside probability $O(t^{-10})$, by the factorial moment
bound for independent indicators with mean $O_\alpha(\ln t)$.

Mark one prime uniformly at each of the first $l_0$ occupied
early positions, temporarily changing these primes to blanks.
For each fixed list of positions and residual record, restoring
one label at $j$ contributes
$$
          w_q e(-v_j/q),\qquad
          v_j=t2^{-j}\prod_{\substack{r\le Y\\r\mid lp+j}}^{\rm rest}
                            (1-1/r).
$$
The product is before restoration and independent of all
restored labels. The marking probabilities depend only on
the counts and are at most one. Mertens' product estimate
gives $t^{3/4}/(C_3\ln t)\le v_j\le t$. For some
$0<\beta<\alpha/2$ each sum over available labels is
$O(t^{-\beta})$ by [the reciprocal prime estimate](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation on dyadic pieces. Indeed at scale $R$
in the band, $v_j/R\gg t^{1/4}/\ln t$ and $v_j/R\le R^{O_\alpha(1)}$.
The deletions cost $O(t^{-\alpha/2})$ as shown above, and
removing occupied labels and changing $1/q$ to $w_q$ cost
$O_\alpha((\ln t)t^{-\alpha})$. Inclusion-exclusion for
distinct restored primes gives the same product saving
$O_{l_0}(t^{-\beta l_0})$, since a block of $j\ge2$ equal
labels costs $\sum w_q^j\ll_j t^{-\alpha(j-1)}$.

For each list the remaining record probabilities sum to at
most one, and there are $O_{l_0}(J_1^{l_0})$ lists. Choose
$\beta l_0>8$. The conditional oscillatory sum is then
$O(t^{-4})$ before multiplying by the fixed weights.
Averaging and using $\mathbb E_* I_D |P_-|\ll P$ proves (11)
and completes (8).

## 5. Positive density at one third

In the model from Section 3 let
$$
               V(b')=b' F_1/2+\sum_{j\ge2}2^{-j}F_j
                      \qquad(0\le b'\le1).
$$
All its laws have continuous densities $g_{b'}$ with a common
uniform bound. The same holds if we fix $U_q=-1$ throughout
one interval of primes above three with reciprocal sum bounded
by any fixed constant. Indeed use the calculation of Section 4
in the independent model at all large $t$, with no backward
conditions and no character. Retain the conditioned primes
even beyond $Y$ in the truncated products. They remove at
most one interval from the band, so the prime sum estimate
on intervals still applies, and the product lower bound loses
only a fixed factor. Take $\alpha$ small enough to leave
reciprocal sum above $60$ and mark at shifts $2,\ldots,J_1$
so that even $b'=0$ is allowed. The expected phase truncation
error is $O(t(2^{-J}+1/Y))$. This gives the same integrable
decay uniformly and hence the density statement by inversion.

Always
$$
       V(0)\le \tfrac18+\tfrac1{12}+\tfrac1{32}
                       +\sum_{j\ge5}2^{-j}<\tfrac13
$$
by the factors at two and three. With positive probability
$F_1>2/3$, since we may avoid the first shift at every prime
through a fixed large bound and the expected loss beyond it
tends to zero. Thus $\Pr(V(0)<1/3<V(1))>0$. Average
$\Pr(|V(b')-1/3|<y)/(2y)$ over $b'\in[0,1]$ and let $y$
decrease to zero. The common density bound permits dominated
convergence. On the crossing event the corresponding integral
for each outcome tends to $2/F_1$, so Fatou's lemma gives a
strictly positive average of $g_{b'}(1/3)$. Choose an interior
$b_*$ with positive density there.

As in [the single-shift tuning argument](gap-two.md#3-strict-positivity-at-zero),
condition $V(1)$ on $U_q=-1$ for consecutive primes starting
just above $R$ until their product of $1-1/q$ first falls below
$b_*$. The product tends to $b_*$ as $R\to\infty$ and their
reciprocal sum stays bounded. The conditional laws converge
to that of $V(b_*)$, since these primes eventually avoid every
other fixed shift, the old factors removed have expected loss
$O(1/R)$ per shift, and late shifts have geometrically small
total weight. Uniform Fourier decay gives convergence of the
densities at $1/3$. Some fixed conditioning event therefore
has positive conditional density there. As this event has
positive probability, the unconditional continuous density
$g_1$ satisfies $g_1(1/3)>0$.

## 6. A prescribed side and the count

Let $\rho_l=\varphi(l)/l$ and choose a nonzero smooth
$0\le f\le1$ supported in $(1/8,1/4)$ or $(-1/4,-1/8)$
according to the sign. With
$\widehat f(t)=\int f(y)e(-ty)\,dy$, Fourier inversion gives
$$
 \begin{aligned}
 \frac{\mathcal P_x(I_D P_- f((V_p-\rho_l)/\Delta))}
      {P\Delta}
    &=\int_{\mathbb R} \widehat f(\Delta t)e(-t\rho_l)
                                          \mathcal F_X(t)\,dt\\
    &\longrightarrow
         \left(\int\psi\right)\left(\int f\right)g_1(1/3)>0.
 \end{aligned}
$$
Indeed $\rho_l\to1/3$ uniformly by (3), and (8) gives dominated
convergence through $T=e^{2c\sqrt L}$. The rest costs
$O(\Delta^{-1}(\Delta T)^{-3})=o(1)$ by the total variation
bound and $\Delta\ge T^{-1/2}$. The use of a **lower**
polynomial in (7) is essential in this argument. Although its
model error can be larger than $\Delta$, multiplying the
pointwise inequality by the nonnegative test gives the same
lower bound with $1_{\mathcal E}$ in place of $P_-$.

The exact recurrence gives
$$
              s_{lp}-s_{lp-1}
                  =\frac{lp}{4}\big(V_p-\rho_l+\rho_l/p\big).
$$
On the support of the test the correction is $o(\Delta)$, so
the sign and bound in (1) follow. The prime weights before
multiplying by $I_D$ are $O(\ln x/x)$. Hence each $l$ supplies
$\gg xP\Delta/(\varphi(D)\ln x)$ centers. Each $n$ has at
most one prime factor in the range of $p$ since $p>\sqrt n$,
so the counts can be added. Now (3), (4) and (6) give (2),
using $2^{r_0}\ll B^{6000\ln2}$ and
$6000\ln2+9+1/2<4200$.

## 7. Shorter intervals of centers

Fix $7/12<\theta<1$. Write the interval of centers as
$[Xv_0,X(v_0+\tau)]\subset[2.4X,2.7X]$ with
$\tau=H/X\ge X^{\theta-1}$. Choose $\eta>0$ small enough that
$$
      \eta<1/100,\qquad
      \lambda=(1-\theta)/(1-2\eta),\qquad
      \lambda+3\eta<5/12.
$$
Take $X^\eta\le l\le X^{2\eta}$ instead in Section 1. This still
gives $\gg_\eta L$ dyadic intervals, with $B_0=B+O_\eta(1)$, so
(3) holds with the new range. Now $x=X/l\ge X^{1-2\eta}$ and
$\tau\ge x^{-\lambda}$. Take a fixed nonnegative smooth function
$\psi_0$ of integral one supported inside $(0,1)$, and use
$$
         \psi(v)=\tau^{-1}\psi_0((v-v_0)/\tau)
$$
in the prime average. We justify the summability estimate of
Section 2 with conductor cutoff $Q=x^\eta$, and the fixed-residue
limit of Section 3, for this varying weight.

Let $W_\psi$ be the Mellin transform of $\psi$. On any fixed
vertical strip,
$$
       |W_\psi(\sigma+it)|\ll_j (1+\tau|t|)^{-j}
$$
for every fixed positive integer $j$, by integration by parts.
In [the explicit formula argument](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
the prime power error summed over all primitive characters
through $Q$ is $O(Q^2 x^{-1/2}\tau^{-1}\ln^2 x)$. The new
vertical line at real part $-1/2$ costs
$O(Q^2 x^{-3/2}\tau^{-1}\ln x)$ by this Mellin bound and the
logarithmic derivative bound there. Residues at zero cost
$O(Q^2/x)$. Nontrivial zeros with real part below $1/2$
cost $O(Q^2 x^{-1/2}\tau^{-1}\ln x)$ by the local zero count
and the Mellin bound. All these quantities decay as a fixed
negative power of $x$. For heights exceeding
$T_0=x^{\lambda+\eta}$ sum over dyadic height intervals
using the same local zero count. This costs
$O_j(Q^2 T_0\ln x\,(\tau T_0)^{-j})$, also a power saving
by choosing $j$ large enough.

For the remaining zeros group by
$i\le(1-\Re\rho)\ln x<i+1$. By
[Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17),
for fixed sufficiently small $\epsilon>0$ their number in
each group, summed over all these primitive characters, is
$$
  \ll_\epsilon (Q^2 T_0)^{(12/5+\epsilon)(i+1)/\ln x}
     =\exp(\alpha(i+1)),\qquad
     \alpha=(12/5+\epsilon)(\lambda+3\eta)<1.
$$
Use $1/2$ as the real-part cutoff if the last group straddles
it. The normalized contribution of each zero is $O(e^{-i})$,
giving the required bounded sum.

For characters whose conductors divide $D$ times a fixed odd
modulus, the same sum over zeros is $o(1)$.
Indeed [the Vinogradov–Korobov region, Thorner and Zaman (2.4)](https://arxiv.org/html/2108.10878v2)
gives $(1-\Re\rho)\ln x\to\infty$ uniformly through height $T_0$,
since $\ln D=O(\ln\ln x)$, apart from a possible real zero.
Such a zero belongs to a primitive real character of conductor
dividing eight times the fixed odd modulus. This finite set
cannot give zeros tending to one. Thus only a vanishing tail
of the preceding geometric series occurs. The principal pole
still contributes $W_\psi(1)=1$. This replaces Siegel–Walfisz
in Section 3, since each Fourier coefficient in question
is $O(P)$ by (7).

Use $X^{\eta/4}$ instead of $X^{1/1000}$ throughout (9) and its
proof, so $DW^{d_0} X^{\eta/4}\le Q$. Take $c$ sufficiently
small in terms of $\eta$ so $DW^{d_0}Q_0\le Q$ in Section 4.
All remaining comparisons and model arguments are unchanged.
The upper bound on the individual prime weight is now
$O(\ln x/(x\tau))$. This inserts the factor $\tau$ in the
final count and proves the shorter interval assertion.
