# A fixed discrete gain by varying the strict gap

We prove two simultaneous bounds for the intact odd pairing
at frequency one. Both have a fixed positive multiple of
$1/N$ whenever the complete discrepancies are nonzero.
They apply at many separated starts with the last row still
available for prescription.

* For **more than 8.62%** of the retained pairs one can lose
  an arbitrarily small fixed fraction of the legal step primes.
* For **all but an arbitrarily small fixed fraction** of the
  retained pairs one can keep **more than 21.99%** of the
  legal step primes.

The first estimate uses two translates of a single vertex.
The second uses four further translates depending on the
step prime. Two draws of the step prime suffice to show
that most pairs see the predicted proportion of hits on
the latter four translates. We also use the two neighbors
of the original vertex on the remaining primes.

The location of the vertex is common to many gaps. To find
it we first average ratios of complete phases over the
failing pairs, then over the steps. Two commuting difference
identities give a single doubling orbit for all the failures.
We apply the distribution estimate to the original sample
before restricting to these pairs.
The gain can still be zero. **Strict separation is open.**

## 1. Statement

Use [Moving §1](paired-intact-moving.md#1-the-comparison)
throughout, with integer scales $x$ in a cell starting at
$X$, its retained pairs, gap $F>0$, legal step primes
$p\in[M,2M]$ and step $h=pH$. Recall
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad
 P=m/10,\quad H=2\prod_{q\le P}q,\quad
 M=m^3,\quad K=\lfloor M/B\rfloor,\quad Z=m e^{\sqrt B/4},\\
 N=\lfloor x^{.8}\rfloor,\quad R=2N-1,\quad
 L=\lfloor\log_2(x/Z)\rfloor,\quad d'=\lceil\log_2 N\rceil,\quad
 T=MH\lfloor X^{.8}\rfloor,\quad I=[2.56X,2.63X]\cap\mathbb Z .
 \end{gathered}
$$
The product runs over primes. With $\Delta_a f(t)=f(t+a)-f(t)$
and $e(u)=\exp(2\pi\mathrm i u)$ put
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<a<n,\ a\mid n\\ (n/a,H)=1}}\varphi(a),&
 Z_j(t)&=\sum_{a=1}^j 2^{-a}\Delta_F V(t+a),\qquad
 D_j(t)=\Delta_h Z_j(t),\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),&
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,&
 g_{i,p}(t)&=\Re\mathbb E_r e(A_{r,i}(t)-Y_{r,i}(t))
                                  (1-e(Y_{r,i}(t))).
 \end{aligned}
$$
The rows $N\le r\le R$ have uniform weights, $i=0,1$,
and $\|\cdot\|$ denotes distance to the nearest integer.
As in Moving let
$$
 \begin{aligned}
   \chi_p(t)&=\mathbf1_{\{H_0(t)+H_1(t)>0\}},\\
   C_p(t)&=H_0(t)+H_1(t)+
      \max_{a\in\mathcal L_p(t)}\|Y_{a,0}(t)\|+\|Y_{R,0}(t-d')\|.
 \end{aligned}
$$
Here $\mathcal L_p(t)\subset[N,R]$ is arbitrary with at most
$b_0$ preimages $(t,a)$ at each $t+2ah$, and an empty maximum
is zero.

Put
$$
 \lambda=\frac1{32\ln 2},\qquad
 d_1=1-e^{-2\lambda},\qquad
 d_2=1-e^{-4\lambda}\big(1-2\lambda(1-6\lambda)\big).
$$
Thus $d_1>.08622$ and $d_2>.21993$.

**Theorem.** Fix $0<\alpha<d_1$, $0<\beta<d_2$,
$0<\delta,\eta,\xi<1$ and $b_0$. There exists $c>0$
depending only on these data such that in arbitrarily
late cells the following assertions hold together.

1. At least an $\alpha$ fraction of the retained pairs have
   at least a $1-\eta$ fraction of good primes.
2. At least a $1-\delta$ fraction of the retained pairs have
   at least a $\beta$ fraction of good primes.

The prime fractions apply in **every** subinterval of
$[M,2M]$ of length at least $\xi M$, among legal primes
there. A prime is good if at every scale in the cell and
for every prescription there are at least $cK$ starts in
$I$ at mutual distances at least $H$, each with
$$
       \boxed{\displaystyle
       g_{i,p}(t)\ \ge\ c\big(\chi_p(t)/N+C_p(t)\big)
                            \qquad (i=0,1).}                    \tag{1}
$$
The starts may depend on all the data. By the identity
in Moving §1, irrationality makes $\chi_p=1$ everywhere,
and rationality makes both sides of (1) vanish throughout
every sufficiently late cell.

### If both losses have to be small

For a fixed integer $j\ge1$ put
$$
 d_1(j)=1-e^{-2j\lambda},\qquad
 d_2(j)=1-e^{-4j\lambda}\big(1-2\lambda(1-6\lambda)\big).
$$
Allow $\alpha<d_1(j)$ and $\beta<d_2(j)$ instead. If the
resulting assertion fails, the actual sum has the form
$$
              S=\sum_{n\ge1}2^{-n}\varphi(n)
               =r_*+\sum_{n\ge1}\varepsilon_n 2^{-n},
 \qquad r_*\in\mathbb Q,\quad \varepsilon_n\in\{-1,0,1\}.       \tag{2}
$$
There are infinitely many nonzero signed digits, but in
$[2.591X,2.599X]$ in **each sufficiently late cell** their
positions are covered by at most $j-1$ intervals of length
$2\sqrt B$. In particular only boundedly many such intervals
are needed per dyadic range. With $j=1$ this is impossible.
Taking $j$ large would allow arbitrarily small losses in
both pairs and primes, subject to excluding this sparse
irrational case.

## 2. The omitted tails at several fixed positions

Let $y_1,\ldots,y_j$ be any integers in $[2.585X,2.605X]$
at pairwise distances at least $\sqrt B$. Put $L_0$ equal
to the smallest cutoff of the cell. For $L=L_0,L_0+1$ use
$$
 \begin{aligned}
 A_L^*(z)&=e\left(-2^{-L}\sum_{a\ge1}2^{-a}V(z+L+a)\right),\\
 W(D,\sigma,L,z)&=
       \frac{A_L^*(z+D+\sigma pH)}{A_L^*(z+\sigma pH)}
                         \frac{A_L^*(z)}{A_L^*(z+D)}
              \qquad(D=\pm F,\ \sigma=\pm1).
 \end{aligned}
$$
The dependence of $W$ on $p$ is implicit. In particular
$W(F,+1,L,z)=e(\Delta_h(Z_L-Z_\infty)(z))$.

Consider the test with prescribed units $\zeta_{i,L,d}$,
independent of the sampled pair and prime. A prime passes at
a pair if for **each** of the two cutoffs there are
$i\le j$, $D=\pm F$, $\sigma=\pm1$ and $0\le d<k$ with
$$
         \Re\big(\zeta_{i,L,d}\, W(D,\sigma,L,y_i-d)\big)
                           >\epsilon .                         \tag{3}
$$
The choices can depend on the cutoff. The following estimate
uses only the true omission.

**Lemma.** For $\alpha<d_1(j)$, $\beta<d_2(j)$ and any
$0<\delta,\eta,\xi<1$, there exist $k$ and $\epsilon>0$
such that in **every** sufficiently late cell, uniformly
in the positions and units, more than an $\alpha$ fraction
of the retained pairs have at least a $1-\eta$ fraction of
passing primes, and more than a $1-\delta$ fraction of the
pairs have at least a $\beta$ fraction of passing primes.
Both prime fractions hold in every interval of length at
least $\xi M$ as in §1.

We give the proof in §§2–4. We can work with a fixed finite
partition into equal intervals of length comparable to $M$,
with all primes sampled before the legality deletion.
Choose slightly stricter prime fractions, then take the
partition sufficiently fine depending on the slack and $\xi$.
The prime number theorem makes the two end pieces negligible
compared with that slack on each requested interval.
The $O(m^2/B)$ primes lost to legality are negligible uniformly.
All assertions involving the partition are simultaneous in
its finitely many intervals.

### Translated sites

Sample the retained pairs uniformly. For one or two fixed
step primes consider strings with base
$$
              z=y_i+D+uH,\qquad D=\pm F,\qquad
              u=0,\ \pm p,\ \pm p'
$$
using the prime or primes at hand. A label is $z+L_0+a$
for $1-k\le a\le\lfloor\sqrt B/2\rfloor$.
Refer to a prime divisor $q$ of a label as a hit when
$$
              a\ge2,\qquad mB^2<q\le Z2^{-a} B^{-10}.          \tag{4}
$$
Draw a new uniform residue of $F$ at each reporting prime
as in the [joint congruence law](paired-intact-pair-law.md).
We use the following consequences.

* Up to errors tending to zero in probability, the turns for
  $A_L^*(z-d)$, simultaneously for $0\le d<k$ and either $L$,
  are the negatives of
  $$
          \sum_{(a,q)\ {\rm hit}}
             \frac{2^{-L_0-a-d}\widetilde n_a F_P(n_a)}q,
       \qquad n_a=z+L_0+a,\quad
       F_P(n)=\prod_{\substack{r\mid n\\r\le P}}(1-1/r).       \tag{5}
  $$
  Here $\widetilde n_a$ is determined by the side information
  of that law. Thus a string with no hit gives units
  $1+o(1)$ except on a set of probability $o(1)$.
* For strings with distinct fixed parts of labels at the same
  sign of $D$, we may compute the joint distribution in
  (5) by using independent Bernoulli hit indicators, of
  parameters $1/q$ for each label and prime in (4). These
  are independent also of the small factors $F_P$ and the
  side information in the comparison experiment. The cost
  in total variation for the recorded data is $o(1)$.
  A single string has mean hit count $\lambda+o(1)$ and
  probability $e^{-\lambda}+o(1)$ of no hit.

### Approximation and independence

To obtain the linear factor in (5), reconstruct the centers
using [Gap Walk §3](chen-gap-walk.md#3-the-step-of-the-gap),
$$
      2W_n/n=2+(1-1/\ell)/2+O(s/X^{\epsilon_0/s}),
$$
and the corresponding expression for $v$ with $\ell'$.
Here $s\asymp B$ and $\epsilon_0>0$ is fixed. The common
$W_n=W_v$ and both distinguished primes are part of the
side information. Replacing $F=n-v$ **only in the prefactor**
costs $O_k(Zs/X^{\epsilon_0/s})=o(1)$ in (5) even with the
trivial bound on the hit reciprocal sum.

For the true ordered sample use the one- and two-prime bounds
of [the congruence law (3)](paired-intact-pair-law.md#consequence-for-specified-classes).
At any slot, writing $S_a=\sum_{q>P,\ q\mid n_a}1/q$, they give
$$
              \mathbb E S_a\ll1/(PB),\qquad
              \mathbb E S_a^2\ll 1/(P^2 B).
$$
Indeed primes above $m^5$ contribute $O(m^{-4})$
deterministically and the diagonal uses
$\sum_{q>P}q^{-3}\ll 1/(P^2B)$ over primes. The identity
$V(n)=nF_P(n)-\mathbf1_{(n,H)=1}-\varphi(n)$ gives
$$
          V(n_a)=n_aF_P(n_a)\big(S_a+O(S_a^2)\big)+O(1).
$$
The geometric weights make the quadratic error
$O_k(Z/(P^2B))=o(1)$ in mean. The positions after the
displayed range through $3m$ cost
$O_k(Z2^{-\sqrt B/2}/(PB))=o(1)$, and the remaining tail
is negligible by $V(n)\le n$.

First use $P<q\le Z2^{-\max(a,0)}$ in the retained slots.
Above that bound the expected weighted contributions sum to
$o(1)$, by summing
$$
       \ll_k\frac{Z2^{-a}}{B\max(P,Z2^{-\max(a,0)})}
$$
over $O_k(\sqrt B)$ slots, with an additional negligible cost
above $m^5$. Removing all slots $a<2$ here costs
$O_k(1/\sqrt B)$ in probability. Tightening the remaining
prime band to (4) costs $O(\ln B/\sqrt B)$ in probability
by the reciprocal sum in the two discarded bands. This
proves (5), since every surviving slot occurs at both
cutoffs with the same dyadic weight.

Use the joint congruence law for all labels, recording also
their small factors through $P$. In its independent residue
experiment, two different labels have the same hit residue at
$q$ only if $q$ divides a difference of their fixed parts at
the same sign, or a sum at opposite signs. The former is
assumed nonzero and the latter is positive. Each such integer
is $O(X)$, so has $O(m/B)$ such divisors, of reciprocal mass
$O(B^{-3})$. The total probability cost of collisions is
$o(1)$ after summing over $O_{j,k}(B)$ label pairs. Replacing
the exclusive choices of labels at each remaining prime by
independent Bernoulli variables costs
$O_{j,k}(B\sum_{q>mB^2}q^{-2})=o(1)$ in total variation.

Finally Mertens' estimate gives the mean for one string,
$$
 \sum_{2\le a\le\sqrt B/2}\ \sum_{q\text{ in (4) at }a}\frac1q
   = \sum_{2\le a\le\sqrt B/2}
           \frac{(\sqrt B/4-a\ln2)_+}{B}+o(1)
   \ \longrightarrow\ \lambda .                              \tag{6}
$$
The maximum individual probability tends to zero, giving
the stated zero probability by independence. The probability
of two or more hits in any one slot is $O(B^{-1/2})$
in the independent experiment by summing the squared slot
means.

### A hit gives a choice of offset

For a fixed step prime, use the independent experiment on
one translated string and its translate by $\sigma pH$.
If either has a hit, use the first occupied slot of that
string and discard the negligible multiple-hit case. Given
the slot, the side information, the small factors and all
the other indicators (including those at the other string),
except those of the selected slot, the selected prime
$q$ has weights proportional to $1/(q-1)$ in (4).
This conditioning is on a single hit at the selected slot.
The tested product in (3), up to errors from (5), takes
the form
$$
                  \omega_{L,d}\,e(A/(2^d q)),\qquad
       |A|=2^{-L_0-a}\widetilde n_a F_P(n_a),                  \tag{7}
$$
for fixed rotations $\omega_{L,d}$, including the two exact
untranslated factors. At either cutoff the set of
$A/(2^{k-1}q)$ modulo one giving real parts at most
$2\epsilon$ at **all** $k$ offsets has length at most
$2^{-k}+O(k\epsilon)$ and $O(2^k)$ components. At threshold
zero each new semicircle selects one preimage out of two
almost everywhere under doubling. Increasing the threshold
adds length $O(\epsilon)$ per test.

Here and below this exceptional set has conditional
probability at most
$$
                        O(2^{-k}+k\epsilon)+o(1) ,             \tag{8}
$$
with an absolute leading constant. Indeed in a dyadic band
$[U,2U]$ meeting (4), put $R_0=|A|/(2^{k-1}U)$. We have
$B^9\ll_k R_0\le m^{o(1)}$ by $F_P(n_a)\gg1/B$.
The inverse derivative costs at most $4U/R_0$ and there
are at most $R_0+2$ periods. By the positive prime weight
[Moving (3)](paired-intact-moving.md#2-a-semicircle-test-at-a-moving-prime)
the exceptional reciprocal sum in that band is bounded by
$$
          O((2^{-k}+k\epsilon)/B)+O_k(R_0 m^{.2}/U).
$$
To avoid an arbitrarily short final slot we may discard the
last two nonempty slots in (4), at cost $o(1)$ in probability.
Then the logarithmic width of the slot's prime interval
is at least $2\ln2$, and Mertens' estimate with the prime
number theorem gives reciprocal mass comparable to that
width divided by $B$. The number of dyadic bands is at
most an absolute multiple of the width. This proves (8)
after summation. Equivalently one can define the hit sets
from the start with those two slots removed. The same
argument applies with weights $1/q$.

Thus any particular one of the two strings having a hit
but failing to give (3) for both cutoffs has probability
bounded by (8), allowing only that $d$ may differ across
cutoffs. This statement bounds the joint event. It uses
no conditioning on any other tests. The change from
$2\epsilon$ to $\epsilon$ absorbs the errors in the actual
units for fixed $k,\epsilon$.

## 3. Two neighbors before translating by the gap

At $y=y_1$ consider just
$$
          B_{\sigma,L,d}(p)=
                    A_L^*(y-d)/A_L^*(y+\sigma pH-d).
$$
There is a set $\mathcal P_0$ of primes, depending on the
positions and units but independent of the pair, such that
for each $L$ one can choose $\sigma,d$ with
$\Re(\zeta_{1,L,d} B_{\sigma,L,d}(p))>2\epsilon$. In each
interval of the partition its fraction is at least
$$
        b_* - O(2^{-k}+k\epsilon)-o(1),\qquad
                      b_*=2\lambda(1-6\lambda).                \tag{9}
$$

To prove this use (4) at the two strings $y\pm pH$,
again dropping the final two slots. Now it is the step
prime that varies. The calculation of
[Prime Margin §2](paired-intact-prime-margin.md#2-testing-two-neighbors-of-an-arbitrary-point)
applies with just one intercept $C_a=y+L_0+a$ per slot,
at each sign. We give details of the changes.

The approximation (5) uses $\widetilde n_a=C_a$ and
$F_P(n_a)=F_P(C_a)$, since $H$ is a multiple of every
prime through $P$. Freezing the real prefactor costs
$o(1)$ since $MH=o(X/Z)$. For $q\le m^{5/2}$ above $P$
the prime probability of a hit is $O_\xi(1/q)$ by
Brun–Titchmarsh, and larger prime divisors have total
reciprocal mass $O(m^{-3/2})$ per label. These estimates
give the same first-moment bounds on omitted slots and
discarded bands as in §2. For the quadratic error, for two distinct primes at
most $m^{1.1}$ the joint probability is $O_\xi(1/(qq'))$
by Brun–Titchmarsh. At a slot, the primes above $m^{1.1}$
have expected reciprocal sum $O_\xi(m^{-1.1}/B+m^{-3/2})$,
so discarding them before linearization costs $o(1)$ in
mean turns by the product formula. The quadratic error on
the rest follows from the second moment as in §2.

Remove the primes $q$ in (4) dividing any $C_a$ or any
nonzero $C_a\pm C_{a'}$ in the tested range. At the same
sign, different slots have nonzero difference. At opposite
signs the relevant sum is positive. By the log-product
bound each integer loses reciprocal mass $O(B^{-3})$,
and even counting all $O(\sqrt B)$ labels per removed
prime the total cost is $o(1)$. The remaining labels
give distinct reduced residues of $p$ at each $q$.

For a uniform step prime on a partition interval let $h_*$
count all surviving hits at both signs. The first moment
agrees up to $o(1)$ with mass $1/(q-1)$ per label, even
with bounded label weights, by Bombieri–Vinogradov as
in Prime Margin §2. At distinct $q,q'$ each two-hit
probability is at most $(6+o(1))/((q-1)(q'-1))$ by
the interval Brun–Titchmarsh bound there. Thus
$$
          \mathbb E\left(h_*-\binom{h_*}{2}\right)
                          \ge 2\lambda-3(2\lambda)^2-o(1).
$$
The expression is one at one or two hits and nonpositive
otherwise. For one hit at a sign, count label angles failing
both-cutoff success by (7)–(8) with $3\epsilon$ as test
threshold, using the first moment. With two at a single
sign, use the upper bound for pair probabilities. In the
product measure with weights $1/(q-1)$ per label, hold
the other hit fixed and apply (8) to the first. The test
rotations then include the other hit. The bad contributions
in both estimates are $O(2^{-k}+k\epsilon)+o(1)$. A hit
at each sign uses the one-hit test at either sign. In
these estimates $A_L^*(y-d)$ is an arbitrary fixed
rotation. The slack in the threshold absorbs the errors
of approximation. This proves (9).

## 4. Four translated neighbors per position

Use (4) for the following two events under the pair law.
$$
 \begin{aligned}
   E&=\{\text{a hit at one of }y_i\pm F,\ 1\le i\le j\},\\
   E_p&=\{\text{a hit at one of }y_i\pm F\pm pH,\ 1\le i\le j\}.
 \end{aligned}
$$
All sign combinations are included. Neither event uses
phase data. The separation of the $y_i$ ensures that the
fixed parts for $E$ are distinct at a given sign of $F$,
including all slots of the strings. Hence
$\Pr(E)=1-e^{-2j\lambda}+o(1)$.

For $E_p$, discard the $O_{j,k}(1)$ primes for which some
two distinct base choices $y_i+\sigma pH$ are within
$\sqrt B/2+k$ of each other. Indeed at equal signs use
separation, and for opposite signs each pair of positions
excludes at most one prime since $H\gg\sqrt B$. Similarly
for fixed $p$ discard $O_{j,k}(1)$ choices of a second
prime $p'$ giving any such collision between the two
families. By §2 uniformly in the remaining choices,
$$
          \Pr(E_p^c)=e^{-4j\lambda}+o(1),\qquad
          \Pr(E_p^c\cap E_{p'}^c)=e^{-8j\lambda}+o(1).
$$
Consequently for any fixed prime weights $0\le b_p\le1$
independent of the sampled pair, in any partition interval
$$
      \mathbb E_p b_p\mathbf1_{E_p^c}
                  =e^{-4j\lambda}\mathbb E_p b_p+o(1)          \tag{10}
$$
outside $o(1)$ of the pairs. This follows by expanding the
variance over pairs, since the discarded prime pairs have
vanishing relative weight. In particular (10) holds with
$b_p=\mathbf1_{\{p\notin\mathcal P_0\}}$ simultaneously in
all partition intervals.

For any fixed $p$, the probability over pairs that $E$ or
$E_p$ occurs and (3) fails is
$O_j(2^{-k}+k\epsilon)+o(1)$ by (8). For a central hit
use the positive step, and for a neighbor hit use its
specified step sign. We need only the two translated
strings of the selected position, orientation and step,
using a union bound over these choices. On the complement
of both events all translated units in (3) are $1+o(1)$
outside a set of probability $o(1)$, so primes in
$\mathcal P_0$ pass by (9). This argument does not require
independence between the central and neighboring hits.

Average the exceptional probabilities over $p$. Given
any fixed $\nu>0$, by taking $k$ large and then $\epsilon$
small, Markov's inequality leaves fewer than $\nu$ of the
pairs on which the preceding conclusions fail for more
than $\nu$ of the primes in any partition interval.
On $E$ the remaining pairs have passing proportion at least
$1-\nu$. All remaining pairs have passing proportion at least
$$
          1-e^{-4j\lambda}
              (1-b_*+O(2^{-k}+k\epsilon))-\nu-o(1)
$$
by (9)–(10). Taking $\nu$ sufficiently small compared with
the fixed slacks proves the lemma, including both cutoffs.

## 5. A single orbit for all failing pairs

Suppose the conclusion for $d_1(j),d_2(j)$ fails. We prove
(2). Choose $c_m\downarrow0$ so slowly that in every late
cell at least one of the two assertions fails at $c_m$,
as in [Moving §3](paired-intact-moving.md). Choose one such
assertion per cell. Use as the failing pairs all those
failing its prescribed prime fraction in some interval.
Their proportion exceeds $1-\alpha$ or $\delta$, respectively.
At each failing pair choose all bad legal primes in one
such witnessing interval and a failing scale and prescription
for each prime. They form a fixed positive proportion of
all primes in $[M,2M]$.

### Sparse exceptional sets

Use Moving §§3–4 through the edge estimate following (12).
The same argument applies with the discrete coefficient
$c_m$ since only its convergence to zero is used there.
For clarity, for each pair keep a subfamily $\mathcal P_F$
of $\gg K$ bad primes with common cutoff and product ratio
$\max pN_p/\min pN_p\le1.01$ for the initial model.
The marks around a maximal $H$-separated set of successes
still cover every success in $o(K)$ intervals of length
$2H+1$ per prime. Their total length is $o(N_p)$, and
their cost per residue is $o(K)$. The high cosine estimate
and all the hypotheses for transfer across consecutive
cells therefore hold. As there, with
$d_*=(2^H-1)(2^{2H}-1)$, for a fitted integer $b_F$ put
$$
 U_F(t)=e(Z_\infty(t)-2^t b_F/d_*),\qquad
             x_{F,q}(t)=U_F(t+qH)/U_F(t).
$$
We index by the pair even when gaps repeat. These units
square on advancing $t$ by one. The fitted model has trivial
parity, so its ratio under one $H$ step is $H$-periodic.
In particular for **every** step prime, even outside the
subfamily, there are the identities
$$
 \begin{aligned}
   e(Y_{r,i}(t))&=x_{F,p}(t+2rh)/x_{F,p}(t+ih),\\
   e(A_{r,i}(t)-Y_{r,i}(t))
         &=W(F,+1,L,t+2rh)\, e(D_\infty(t+ih)-D_m(t+ih)).
 \end{aligned}                                                 \tag{11}
$$
The last factor is $1+O(1/B)$ uniformly.

Work on strict concentric interiors of the middle half of
$I$, always leaving $[2.588X,2.602X]$ available. We use
finitely many translations of size $o(X)$ at each step.
Partition the line into boxes of $H$ consecutive integers.
For each $p\in\mathcal P_F$ the sites with
$|1-x_{F,p}(t)|$ greater than any fixed positive threshold
occupy $o(K)$ boxes. Indeed an edge above the threshold must
meet the exceptional set in Moving §4, occupying $o(K)$
boxes, and the same bound holds after translation.

The same box bound holds for **each** $1\le q\le2M$,
uniformly. Write $q$ as a bounded signed sum of the primes
in $\mathcal P_F$. To see this take residues modulo the
largest member of $\mathcal P_F$. Its radius-two ball has
$\gg M$ elements by the prime collision bound of
[Model §3](paired-intact-model.md). The sums have bounded
multiplicity in reduction from their integer range to this
modulus. The graph is connected because the modulus is prime,
and disjoint radius-two balls along a shortest path give
bounded diameter. Correct the lift by boundedly many copies
of the largest prime. Now telescope using the translated
prime ratios and a smaller fixed threshold. Finally the
bound still holds with threshold
$$
                         \epsilon_0'=2^{-H/100},
$$
since a larger chord must reach $.01$ within $H/3$ forward
advances by doubling. Enlarging boxes backwards costs a
bounded factor.

We also use that a union of $m^{O(1)}$ intervals of length
$O(T)$ contains the gaps of only $o(1)$ of the retained
pairs. Otherwise the normalized gaps of a positive fraction
have a bounded-fold sumset of size at most
$m^{O(1)}T=X^{.8+.1/\ln2+o(1)}$, contradicting the lower
bound $X^{1-o(1)}$ of
[Fixed Linear (2)](paired-intact-fixed-linear.md#a-sumset-of-normalized-gaps).
This applies to the failing subfamily, with multiplicity.

### Averaging first over gaps

For any two failing pairs with gaps $F,G$ we have exactly
$$
 x_{F,1}(t)x_{G,1}(t+F)=x_{G,1}(t)x_{F,1}(t+G).                \tag{12}
$$
Indeed the true factors agree by commuting differences
of the same infinite proper-divisor sum. The quotient of
the model factors is a doubling orbit of odd denominator
dividing $d_*<2^{3H}$. By the four box bounds it is within
$4\epsilon_0'$ of one on some interval of $10H$ consecutive
sites. At the first site its circular norm is $O(2^{-10H})$
by doubling without wrapping. It must be one there, hence
everywhere.

At any fixed $t$, take two independent uniform failing pairs.
Each translated factor in (12) is within $\epsilon_0'$ of
one with probability $1-o(1)$ by the gap bound applied with
the subscript fixed. Hence the two initial factors differ
by at most $2\epsilon_0'$ with probability $1-o(1)$. Choose
a unit $J_1(t)$ within $2\epsilon_0'$ of $x_{F,1}(t)$ for
$1-o(1)$ of the pairs by fixing a suitable second draw.
Now fix **any** failing pair and $t$. Choose $G$ good at
both $t$ and $t+F$ with $x_{F,1}(t+G)$ within $\epsilon_0'$
of one. These three conditions hold together for $1-o(1)$
of the choices. This gives
$$
      x_{F,1}(t)=J_1(t)/J_1(t+F)+O(\epsilon_0').               \tag{13}
$$

The sites with $|1-J_1(t)|>4\epsilon_0'$ occupy $o(K)$
boxes. Select one witness per such box and average the
original bound over pairs, since each witness forces an
exception there for $1-o(1)$ of the pairs. Choosing a pair
good at two consecutive sites gives
$J_1(t+1)=J_1(t)^2+O(\epsilon_0')$.

### Averaging over steps

Put $J_q(t)=\prod_{a=0}^{q-1}J_1(t+aH)$ for $1\le q\le2M$.
Equation (13) gives
$$
     x_{F,q}(t)=J_q(t)/J_q(t+F)+O(M\epsilon_0').
$$
For fixed $q$ the sites with $|1-J_q|>10M\epsilon_0'$
occupy $O(MK)$ boxes by the product definition. Thus at
any fixed $t$ the denominator is within $10M\epsilon_0'$
of one for $1-o(1)$ of the pairs by the gap bound.
With $u=(\epsilon_0')^{.8}$, each witness $|1-J_q(t)|>u$
therefore forces $|1-x_{F,q}(t)|>\epsilon_0'$ for $1-o(1)$
of the pairs. Averaging improves the count to $o(K)$ boxes
at threshold $u$, uniformly for each $q$.

Use independent uniform $p,q$ in the integers $[1,2M]$ in
$$
              J_p(t)J_q(t+pH)=J_q(t)J_p(t+qH).
$$
At any fixed $t$, both translated factors are within $u$
of one with probability $1-o(1)$ since different translates
occupy different boxes. As before choose a unit $U(t)$
within $2u$ of $J_p(t)$ for $1-o(1)$ of the steps. It
has $|1-U|>4u$ in only $o(K)$ boxes and
$U(t+1)=U(t)^2+O(u)$ since $M\epsilon_0'=o(u)$. For each
$t$ choose $p$ good at $t,t+H$ with $J_1(t+pH)$ within
$4\epsilon_0'$ of one. The identity with $q=1$ gives
$J_1(t)=U(t)/U(t+H)+O(u)$.

Replace $U$ on the interior by a single exact orbit
$U(t)=e(2^t E_X)$ at uniform cost $O(u)$. Indeed start at
the right endpoint and take the closer square root at each
preceding time. In turns each error is bounded by half the
next error plus $O(u)$. Consequently
$$
 \begin{gathered}
   x_{F,p}(t)=\frac{U(t)U(t+h+F)}{U(t+h)U(t+F)}+O(Mu),
                    \qquad h=pH,\\
   \{t:|1-U(t)|>(\epsilon_0')^{.7}\}
                    \text{ occupies }o(K)\text{ boxes}.         \tag{14}
 \end{gathered}
$$
The formula follows by telescoping and holds simultaneously
for all failing pairs and **all** step primes. The pairs
need not have any common failing prime.

## 6. From the last changes to the actual comparisons

Call an integer $t$ a crossing if $|1-U(t)|>.1$. In every
sufficiently late cell the crossings in $[2.590X,2.600X]$
can be covered by at most $j-1$ intervals of length
$\lceil\sqrt B\rceil$. We prove this claim now.

Choose an integer $b$ at or just to the right of $2.600X$
such that the next $50T$ integers have no crossings.
This is possible with $b-2.600X=o(X)$ since the $o(K)$
exceptional boxes in (14) can spoil only $o(K)$ disjoint
intervals of this length, and $KT=o(X)$. Starting at $b$
select the last crossing $y_1$ down to $2.590X$, remove
$[y_1-\lceil\sqrt B\rceil,y_1]$ and repeat to the left.
If the claim fails on a subsequence, we can select
$y_1,\ldots,y_j$ there. These positions satisfy §2.
For $0\le d<k$ prescribe
$$
             \zeta_{i,L,d}=
                    \frac{1-U(y_i-d)}{|1-U(y_i-d)|}.
$$
The denominator is at least $.1\,2^{-d}$ by doubling.

Apply the lemma with a slightly larger $\alpha$ and $\beta$,
and a slightly smaller $\delta$ and $\eta$ than in the
assertion being contradicted. Each $y_i$ and all directions
are common to the sample, though chosen using data from the
cell. For all but $o(1)$ of the retained pairs,
$$
             |1-U(t)|\le(\epsilon_0')^{.7}
       \qquad (|t-(y_i\pm F)|\le20T,\ i=1,\ldots,j) .         \tag{15}
$$
Indeed violations restrict $F$ to $o(K)$ intervals of length
$O(T)$, impossible for a positive proportion by §5. Thus there
is a failing pair obeying (15) and having the improved passing
fraction in its witnessing interval. In the first case the
failing proportion exceeds $1-\alpha$ and the lemma gives
strictly more than $\alpha$ with fixed slack. In the second
the proportions exceed $\delta$ and $1-\delta$, again with
slack. There are $\gg K$ primes in the interval that pass
and were chosen as bad, since the prime fractions have
strict slack as well.

### Other columns

Outside $o(K)$ primes we have for all the selected positions
and offsets, uniformly over scales,
$$
 |1-U(y_i+ah-d)|\le 2^{-4m}
          \quad (-2K-2\le a\le-1\ \text{or}\ 1\le a\le2N+2).
                                                               \tag{16}
$$
For negative $a$ center boxes at $y_i+nH$. A violation
places $ap$ among the nonzero indices of boxes meeting the
exceptional set of (14). Changing the origin costs a bounded
factor. Only $o(K)$ indices are possible and each of size
$O(KM)$ has $O(1)$ prime divisors above $M$.

For positive $a$, a violation reaches a crossing within
$5m$ forward steps by doubling without wrapping until then.
This crossing is to the right of $y_i$, at distance at most
$6T$, and hence belongs to one of the removed intervals
around the $y_l$ with $l<i$. Indeed beyond $b$ there are
no crossings for $50T$ steps. Enlarge those intervals by
$5m+k$ on either side. Each meets $y_i+H\mathbb Z$ in at
most one point for large $m$. Each resulting positive index
has $O(m/B)$ prime divisors above $M$, again costing $o(K)$
in total. This proves (16).

### Either orientation and either edge

Keep one of the passing bad primes after this deletion, with
its failed scale and prescription. Choose a witness to (3)
for its cutoff, writing $y=y_i$. Put
$$
      s=y-d-\mathbf1_{\{D<0\}}F,\qquad
      z=s-\mathbf1_{\{\sigma=-1\}}h,\qquad
      \nu=\sigma\operatorname{sgn}D .
$$
Reversing the gap or the step inverts the omitted ratio,
so exactly
$$
             W(F,+1,L,z)=W(D,\sigma,L,y-d)^\nu .
$$
By (14)–(16) the only potentially nonquiet factor of
$x_{F,p}(z)$ comes from $y-d$ and has the same orientation.
Consequently
$$
 \begin{aligned}
 x_{F,p}(z)&=U(y-d)^\nu+O(2^{-4m}),\\
 \Re\left(W(F,+1,L,z)(1-x_{F,p}(z))\right)
                          &\ge .1\epsilon\,2^{-k}-O(2^{-4m}).
 \end{aligned}                                                 \tag{17}
$$
For $\nu=-1$ both factors in the real part have been
conjugated.

Take $t=z-2rh$ with $N\le r<N+K$. All other row receivers
have $x_{F,p}(t+2r'h)=1+O(2^{-4m})$. Indeed their edge
indices relative to $s$ are
$2(r'-r)-\mathbf1_{\{\sigma=-1\}}$, avoiding $0,-1$,
and both endpoints lie within the ranges of (15)–(16).
All starts are in $I$ and have the padding needed for (11).
Discard a source when $|1-x_{F,p}|>\epsilon_0'$ at one of
$$
      t,\quad t+h,\quad t+2ah\ (a\in\mathcal L_p(t)),\quad
                         t-d',\quad t-d'+2Rh .
$$
By §5 these addresses must then meet one of $o(K)$ boxes.
All lie in two fixed residues modulo $h$, and the fixed
translations are injective while the prescribed addresses
have bounded preimage multiplicity. This deletion therefore
costs $o(K)$ starts even if a prescribed row is the last one.

By (11) and (17) each remaining start satisfies
$$
    N g_{i',p}(t)\ge .1\epsilon\,2^{-k}-O(1/B+N2^{-4m}),
        \qquad N C_p(t)\ll 1+N2^{-4m}
                           \qquad(i'=0,1).
$$
The only nonnegligible contribution comes from the chosen
receiver, with rotation error $O(1/B)$ at both references.
This gives $(1-o(1))K$ starts spaced by $2h$ satisfying
(1) with $c_m$, contradicting failure. The covering claim
follows.

## 7. A rational correction valid on the whole tail

For each late cell choose one failing pair, one bad prime
and the associated scale. Put
$$
          A_X=(2^F-1)(2^h-1)(2^{2Nh}-1),\qquad
       a_X=\lceil2.589X\rceil,\qquad b_X=\lfloor2.601X\rfloor .
$$
The multiplier is odd and $2^{o(X)}$. By (11) and (14)
at row $N$, reference zero,
$$
            \|2^t A_X(S+E_X)\|\ll Mu
                          \qquad(a_X\le t\le b_X).
$$
Indeed the ratio in (11) equals $e(-2^t A_X S)$ by affine
cancellation and $e(2^t A_X E_X)+O(Mu)$ by (14).
By exact doubling of the nearest integers throughout this
range, there is $r_X\in(2^{a_X}A_X)^{-1}\mathbb Z$ with
$$
                    |S+E_X-r_X|\le 2^{-b_X}.
$$

For consecutive cells $X,X'$ the two crossing ranges
$[2.590X,2.600X]$, $[2.590X',2.600X']$ overlap in length
$\gg X$ since $X'/X\le1.0001$. Delete their at most
$2(j-1)$ short intervals from §6. On a remaining interval
of length $\gg_j X$ both orbits have chords at most $.1$.
At its first site $t$ their norms are exponentially small
by doubling. Hence
$$
                    \|2^t(r_X-r_{X'})\|\le 2^{-\Omega_j(X)} .
$$
This rational has denominator dividing $A_X A_{X'}=2^{o(X)}$
after multiplication by $2^t$. It must be integral there.
Since $A_X A_{X'}$ is odd, $2^{a_{X'}}(r_X-r_{X'})$ is
also integral.

Fix $r_*$ equal to $r_X$ at the first sufficiently late
cell. Then $2^{a_X}(r_X-r_*)$ is integral for all later
cells. Thus on $[2.590X,2.600X]$ we have
$$
         e(2^t(S-r_*))=\overline{U(t)}+O(2^{-.0009X}).
$$
Let $b_t$ be the centered fractional part of $2^t(S-r_*)$
and set $\varepsilon_{t+1}=2b_t-b_{t+1}$. These signed
digits telescope to (2), after adding an integer to $r_*$
if needed. A nonzero digit requires $|b_t|\ge1/4$ and
therefore a crossing at $t$ in the indicated range.
Translating the covering intervals by one proves the bound
for (2). The inner ranges $[2.591X,2.599X]$ cover the
whole tail with only boundedly many cells meeting each
dyadic range. Finitely many nonzero digits would make $S$
rational, which precludes failure of (1). This completes
the proof.

## 8. Actual means in the exceptional case

The sparse alternative has a further consequence about the
original proper divisors. If the assertion with $d_1(j),d_2(j)$
fails for any fixed $j$ and parameters, there are arbitrarily
late cells with one common $y$ such that, for **every retained
pair** and all its legal step primes outside a common set of
$O_j(1)$ primes, both actual means satisfy
$$
        \mathbb E_r\cos(2\pi A_{r,i}(y-h))=-\rho+o(1),
        \qquad g_{i,p}(y-h)=2\rho+o(1),\qquad
        \rho=\exp(-1/(8\ln2)).                                \tag{18}
$$
This is simultaneous over the whole cell. In fact every complete
row difference at this start is within $O(2^{-4m})$ of a half
turn modulo one. This is a consequence of **failure**. We
have no proof that such failure occurs.

To prove it, set $W_*(t)=e(-2^t(S-r_*))$. At arbitrarily
late cells there is a site in $[2.591X-1,2.599X]$ with
$|1-W_*(t)|>.1$, since nonzero digits in (2) occur arbitrarily
late. On $[2.5905X,2.5995X]$ such sites lie in $O_j(1)$
intervals of length $O(\sqrt B)$. In fact a site with no
nonzero digit in the next ten places has $|b_t|\le 2^{-11}$.
The covering proof in §7 applies with this padding. After
the indicated site there is an interval of length $\gg_j X$
without any such changes, still inside this range. Take $y$
the last change before that interval. By doubling, for some
$\kappa_j>0$,
$$
 W_*(y)=-1+O(2^{-\kappa_j X}),\qquad
 W_*(t)=1+O(2^{-\kappa_j X})\quad(y<t\le y+\kappa_j X).
$$
Also, within $12T$ of $y$, the sites with
$|1-W_*(t)|>2^{-4m}$ are covered by $O_j(1)$ intervals of
length $O(m)$. Indeed each reaches a change in at most
$5m$ advances. Thus all but $O_j(1)$ primes satisfy
$|1-W_*(y-h)|\le2^{-4m}$.

For each retained pair the rational part $r_*$ cancels
from the complete comparison at late scales by the growing
lcm in $F$. Consequently (11) holds exactly with the
complete ratio given by
$$
        x_{F,p}(t)=\frac{W_*(t)W_*(t+h+F)}
                         {W_*(t+h)W_*(t+F)}.
$$
By [Fixed Linear §6](paired-intact-fixed-linear.md) every
retained gap has $F\asymp X/(\ln\ln X)^a$ for fixed $a$.
In particular $T=o(F)$ and $F=o(X)$. Thus all arguments
translated by $F$ in this comparison are in the long
quiet interval to the right. For the remaining primes
$x_{F,p}(y-h)$ and $x_{F,p}(y)$ are both $-1+O(2^{-4m})$,
and the remote ratios are all $1+O(2^{-\kappa_j X})$.
The uniform [omission estimate](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation)
now gives (18).

At the **same start $y$ for all pairs and all legal primes**
there is no exceptional prime for the first reference.
Indeed $x_{F,p}(y)=-1+O(2^{-\kappa_j X})$,
$x_{F,p}(y+h)=1+O(2^{-\kappa_j X})$, and every receiving
ratio is exponentially close to one. In particular
$$
   \Big(\mathbb E_r\cos(2\pi A_{r,0}(y)),
        \mathbb E_r\cos(2\pi A_{r,1}(y))\Big)=(-\rho,\rho)+o(1),
       \qquad \|\Delta_h^2 Z_m(y)\|\ge\tfrac12-O(1/B).
$$
The last estimate uses the ratio of the two complete
reference units and the uniform depth-$m$ tail bound.

## 9. Two consequences for the original harmonic

### A common set of rows

All conclusions of §1 remain true on requiring in addition
that at every counted start at least $f_m N$ rows satisfy
$$
  \cos(2\pi(A_{r,i}-Y_{r,i}))-\cos(2\pi A_{r,i})
           \ge c\,\Lambda_{\rm a}(t)\|Y_{r,i}\|\qquad(i=0,1)
$$
on the **same** rows, with $f_m=(\ln m)^{1-o(1)}/m$
and $\Lambda_{\rm a}$ as in
[Row Set §1](paired-intact-row-set.md#1-statements).

Indeed mark joint successes in §5. For the initial model
take the narrow subfamily $\mathcal Q$ of
[Joint Margin §§2–3](paired-intact-joint-margin.md#2-selecting-the-primes)
with common cutoff and product ratio at most $1+10^{-11}$.
There is a fixed positive fraction of failing primes to start
from in either case. The additive term $c_m/N_p$ is at most
$1.101/N_p$. Thus the argument there gives the same periodic
model, trivial parity, and the polynomial bound (4) there for
every step, with the set of large chords at each prime
also bounded as in (7) there. In the clipping argument of Joint Margin §5
use just $\mathcal Q$. Off the marks where the row condition
holds, failure of (1) implies failure with the larger
$1.101/N_p$ term. The other sources cost $X^{-.6+o(1)}$
per residue by that section. We therefore obtain the sparse
box bound for the primes of $\mathcal Q$ at every fixed
threshold, as in the argument after (12) of Moving. This
suffices to recover all of §5, including the box bound for
every individual step.

At the candidates in §6 discard any $t$ with $[t,t+h]$
meeting a box for this prime containing a chord larger
than $.01$. Each box touches at most one candidate interval
and only $o(K)$ boxes occur. By
[Joint Margin §4](paired-intact-joint-margin.md#4-counting-common-rows)
each remaining candidate has the required common rows.
This gives the same contradiction and proves the extension.

### Complex first harmonic with arbitrarily small losses

For the complex difference
$$
       G_{i,p}(t)=\mathbb E_r\left[e(A_{r,i}-Y_{r,i})
                                          -e(A_{r,i})\right]
$$
one may take **both** losses arbitrarily small with a
fixed coefficient. Namely for every $\delta,\eta,\xi,b_0$
as in §1, in arbitrarily late cells at least $1-\delta$
of the pairs have at least $1-\eta$ of the legal primes
in each requested interval satisfying the good-prime
condition with (1) replaced by
$$
        \Re\big(\zeta G_{i,p}(t)\big)
              \ge c\big(\chi_p(t)/N+C_p(t)\big),\qquad i=0,1.
$$
Here $\zeta\in\{1,e(1/3),e(-1/3)\}$ can be chosen once
per pair, prime and cutoff, for every scale with that cutoff,
every prescription and every counted start. In particular
this bounds $|G_{i,p}|$ at the original frequency. Only
$\zeta=1$ gives the original signed comparison.

Choose $j$ large enough that $d_1(j)>1-\delta$. If the
first assertion in §1 holds with $\alpha=1-\delta$ and
the requested prime fraction, take $\zeta=1$. Otherwise
use §§7–8. In those cells discard $O_j(m/B)$ primes so that
$W_*(y+ah)=1+O(2^{-4m})$ for every nonzero $|a|\le 4\max_x N$.
Indeed the exceptional intervals of length $O(m)$ used in
§8 each meet $y+H\mathbb Z$ in at most one point. Each nonzero
index has $O(m/B)$ prime divisors above $M$. All arguments
here are within $12T$ of $y$, and their translates by $F$
are in the long quiet interval for every retained pair.

Use $t=y-2rh$ for **all** $N\le r\le R$. Both reference
ratios are within $O(2^{-4m})$ of one, and the only remote
ratio that differs appreciably is at row $r$, where it is
$-1+O(2^{-4m})$. From (11) and the depth-$m$ tail estimate,
$$
       N G_{i,p}(t)=2e(D_L(y)-D_m(y))+O(1/B)
                               \qquad(i=0,1).
$$
The best of the three projections of this main term is at
least one. Discard at most $b_0$ starts where $r$ itself is
prescribed at $t$, since their prescribed address is $y$.
For the delayed last row, each of
$t-d',t-d'+h,t-d'+2Rh,t-d'+2Rh+h$ meets the exceptional
intervals for only $O_j(1)$ indices $r$, by their $2h$
spacing. After these deletions $N C_p(t)=O(1)$.
Thus $N-O_{j,b_0}(1)$ starts spaced by $2h$ work in this
case. Exact agreement remains possible in the first case.
