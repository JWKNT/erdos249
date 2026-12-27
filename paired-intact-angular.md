# Counting gains above one row by total angular discrepancy

Use the notation of [the simultaneous theorem](paired-intact-simultaneous.md)
and $Q=2^{h_0}$. Fix the legal strict gap and let $I$ have length
$m^4 T$ as in [the sparse argument](paired-intact-sparse.md). Take $J$ to be the middle
quarter, or any fixed strict concentric fraction. Put
$$
 L_J=\max_{\substack{1\le d\le 2M\\2\le v\le 8NM,\ v\text{ even}}}
       \sum_{t\in J}\|2^t(2^G-1)(Q^d-1)(Q^v-1)S\|.
$$
In particular this dominates each sum of distances for the
common scalar or any one actual reference-zero row in
[the relative theorem](paired-intact-relative.md), by taking
$(d,v)=(1,2)$ or $(q,2rq)$. The maximum is outside the sum. Let $K_p$ count the
starts in $I$ with $g_p(t)>1/N$, and put
$G_p^+=\max_{t\in I}(g_p(t))_+$. Write $\alpha$ for the fixed
fraction deleted at **each** end in defining $J$.

**Theorem.** For any fixed $\varepsilon>0$ and $0<\sigma<\alpha$,
for all but at most an $\varepsilon$ proportion of the legal primes,
$$
             L_J\ll_{\varepsilon,J,\sigma}
                   K_p+2^{-\sigma |I|}G_p^+ .
$$
In particular
$$
         \sum_{t\in I}\min\{1,N(g_p(t))_+\}
                  \gg_{\varepsilon,J,\sigma} L_J
$$
at those primes, with no additive error.
The same conclusion holds if the step and row are allowed
to vary between starts subject to an endpoint multiplicity
bound, as made precise in §7. In particular, at a prime with
few such gains one can cover every reference-zero discrepancy
above any fixed threshold, over **all** steps and rows in $J$,
by a small set of endpoints. None of these estimates forces
a nonzero discrepancy for the actual $S$.

We prove this first when the number of gains is small.

**First estimate.** For every fixed $\varepsilon>0$, apart from at most
an $\varepsilon$ proportion of admissible primes, each satisfies
$$
     \#\{t\in I:g_p(t)>1/N\}\gg_{\varepsilon,J}
                       \min(N,L_J)\qquad (L_J\ge X^{-9}).
                                                        \tag{1}
$$
Dependence on $J$ means dependence only on the fixed fraction.
One can replace $X^{-9}$ by $X^{-A}$ for any fixed $A$.
More generally on intervals of length $\omega(T)$, if
$L_I\ge\delta |I|$ for fixed $\delta>0$, then outside an
$\varepsilon$ proportion each prime has $\gg_{\delta,\varepsilon}|I|$
starts with $g_p(t)\ge c_{\delta,\varepsilon}>0$. This
last assertion has a shorter independent proof in §5.
Section 6 removes the cap $N$ from (1) and handles
arbitrarily small discrepancies.

## 1. Reduction to a weighted upper bound

Assume on a sequence there is a family $\mathcal A$ of positive
relative density with
$$
 K_p=\#\{t\in I:g_p(t)>1/N\}=o(N)
$$
uniformly on $\mathcal A$. All $o(1)$ terms below refer to
such sequences. The proof of §1 of the sparse argument applies
verbatim, with the following bookkeeping. Each weighted test
conditioned on the sampled primes loses
$O(\max_{p\in\mathcal A} K_p/(NM))$ mass. Each walk from
a prescribed class costs $O(\max K_p/N)$ for its finitely
many possible sampled prime tests, by conditioning on the
prime choices and taking the union over their possible strides.
The high-mean bound $\max_i C_i^p\ge\rho-o(1)$ is unchanged.
Thus there is a common exact model $Z^*$ on the middle half
with $M^p=\rho F_p+o(1)$ uniformly for all legal primes. For
a larger $J$ use a fixed larger interior throughout. Thin
$\mathcal A$ by §1 of the simultaneous theorem with sufficiently
small fixed $c$, leaving $\mathcal P$ of positive relative
density, $n=|\mathcal P|$, and put $k=\mathbb E_{p\in\mathcal P}K_p$.

Use brackets for the unnormalized sum on the middle half with
weights $a(t)=\exp(-\operatorname{dist}(t,J)/(mT))$, averaged
in $p\in\mathcal P$. Boundary costs of all $O(T)$ shifts are
$O(X^{-10})$ even multiplied by any fixed polynomial in $X$.
Weight ratios are $1+o(1)$ over these shifts. Use $U,x_p,l_p,
d_p,D_p,E_p,u$ from §3 of the simultaneous theorem, and put
$R=[l_p]$. Then
$$
      [D_p]\le[E_p]+o(R)+O(X^{-10}).                         \tag{2}
$$
Indeed apply (5a) there to selected starts, deleting the $K_p$
exceptions. The chosen $Q_i=1+o(1)$ follows from the common
model, the omitted estimate and $g_p\le1/N$. The proof of (5a)
needs no separated-parity conclusion. The reverse selection
density remains $\kappa+o(1)$ at every interior target by (3)
there since at most $K_p=o(N)$ preimages are deleted.
Multiply (5a) by the selector and $a(t)$, sum and change
variables to the remote sites. Use $D_p,E_p=O(l_p)$ and
$[l_p(t+h)]\le (1+o(1))R+O(X^{-10})$, then divide by
$\kappa>0$. This proves (2).

Doubling also gives, for any sufficiently small fixed $s$,
$$
 [D_p]\ge .185 R-O(X^{-10}),\qquad
 [l_p\mathbf1_{l_p\le s}]\ll sR+O_s(X^{-10}).                 \tag{3}
$$
For the first inequality use twice (G) of §6 there. With
$b=e^{-.01}$ the telescoping contribution is nonnegative
in the interior since $a(t)\ge b a(t-1)$. For the second,
shift by $\lfloor\log_2(1/(4s))\rfloor$ ordinary steps as in
that proof.

## 2. Separating the bad endpoints

At every nonexceptional $(t,p)$, for any fixed small $\tau$
and $X$ sufficiently large,
$$
    l_p(t)\le\tau\quad\text{or}\quad
          |1-\Xi(t)x_p(t+h)|\le\tau.                         \tag{4}
$$
Fix $\gamma=.01$. Put a vertex $t$ in $B_1$ if more than
$\gamma n$ primes have an exception at $t-h$ or $t$.
Put it in $B_2$ if for more than $\gamma n$ primes at least
one of $t-h,t+h,t+2h$ lies in $B_1$. Count exceptions only
in $I$ and define these sets on all integers. By translation
$$
       |B_1|\le 2k/\gamma,\qquad |B_2|\le 3|B_1|/\gamma.
$$
Call a vertex outside both sets clean. We work with sufficient
interior room for any fixed $O_s(Mh_0)$ shifts. Boundary strips
have negligible weight and can be discarded.

For each clean $t$, all but a $2\gamma$ fraction of first
choices $q\in\mathcal P$ allow a stride $dq$ in $h_0$ units,
$d\in\{-1,1,2\}$, preserving $U$ within $2\tau$ and landing
outside $B_1$. Indeed use (4) at $t-h_q,t$, $h_q=qh_0$.
The two second alternatives multiply to give stride $2q$.
At this destination a second prime choice $r$ again allows
such a stride outside a fraction $\gamma$ of choices.
The collision bound in §1 of the sparse argument gives
$\gg M$ distinct endpoints within $8Mh_0$ with value
within $4\tau$ of $U(t)$. Restriction to successful ordered
pairs costs only a constant in the collision bound since
their proportion is bounded below.

Partition each $h_0$ class in the middle half into consecutive
blocks of $M$ vertices. Partial end blocks and a fixed enlargement
at the ends cost $O_s(X^{-10})$. Call a block active if any
incident edge at a vertex in the block for any $p\in\mathcal P$
has $l_p>s$ and **both** endpoints clean. For $\tau<s/100$,
the two walks at the two endpoints then give $\gg M^2$
pairs with values at distance $\ge s/2$ on the $10M$
enlargement. Repeat (8) of §6 of the simultaneous proof,
now through shifts $21M$, which the same prime multiplier
bound permits. The taper contributes $O(M/A)$ for each
shift, with fixed $A$ sufficiently large depending on $s$.
Consequently
$$
  \sum_{t\text{ in active blocks}} a(t)\ll_s R+O_s(X^{-10}).
                                                               \tag{5}
$$
Here we used $d_p\le l_p$, bounded overlap of the enlargements
and the local weight ratios.

Let $f(x)=x+(x^2/2-1)_+$ and $J_p(t)=f(l_p(t))+f(l_p(t-h))$.
Translating one endpoint gives
$$
           [E_p]=[u(t)J_p(t)]+o(R)+O(X^{-10}).                 \tag{6}
$$
Inactive blocks contribute $O(sR)+O(k)+O_s(X^{-10})$ by
(3). Indeed every edge there longer than $s$ has a dirty
endpoint, whose total cost averaged over primes is $O(k)$
by translation and the two cardinality bounds.

## 3. A local bound on the separated lines

The estimate (6) of §4 of the simultaneous proof also holds
with the two neighbor indices $j-p,j+p$ replaced by
$j+p,j+2p$ or by $j-p,j-2p$. For the positive choice take
$x=j+2p$ in the Cauchy step and $y=x-p$. A pair $p,p+k$
then gives
$$
 B_I(y-p)\overline{B_I(y-p-2k)}
                    F(y)\overline{F(y-k)}
$$
in the convolution there. Here $B_I$ denotes that proof's
interval-restricted centered majorant, and $F$ any bounded
single-neighbor test. The intersecting interval is empty for
$|2k|\ge M$, and otherwise (7) there bounds the Fourier
supremum using $c(-2k)$. The sum of its squares over $k$
is bounded by the same sum over all shifts. The Parseval
bound and approximation argument are unchanged. Negating both
prime shifts gives the other choice.

The condition $a_*=|1-\Xi(t)|\le\sqrt\tau$ is invariant
along any $h_0$ class. On active blocks in these classes
replace $J_p(t)$ by
$$
                  f(|U(t-h)-U(t+h)|).
$$
The error is $O(\sqrt\tau)$ per site except at exceptions
at $t-h$, of averaged cost $O(k)$. This follows from (4)
since one incident chord then has length at most $2\sqrt\tau$.

On the other classes put $L(t)=\mathbf1_{l_p(t)>\tau}$
for fixed $p$. A nonexceptional site with $L(t)=1$ forces
$|l_p(t+h)-a_*|\le\tau$ and $L(t+h)=1$. Hence the weighted
count of changes of state, averaged in $p$, is
$$
 O(k)+o_\tau(R)+O(X^{-10}).
$$
Indeed decreases occur only at exceptions. The difference
between increase and decrease counts is bounded by summation
by parts using $O(h/(mT))[L]\ll hR/(\tau mT)$ and endpoint
weights, with the maximum $h$ understood. A bounded number of
translates of these changes or exceptions by multiples of $h$
has the same bound. Outside this set the four chords starting
at $t-2h,t-h,t,t+h$ are all at most $\tau$ or all within
$\tau$ of $a_*$. Include the preceding link from $t-3h$ to
ensure the first large chord also has a large predecessor.
Thus on these active blocks replace $J_p(t)$ by
$$
 f(|U(t+h)-U(t+2h)|)+f(|U(t-h)-U(t-2h)|)
$$
at cost $O(\tau)$ per site apart from the stated changes
and exceptions. This uses only Lipschitz continuity of $f$.

Apply the local estimate to each replacement on its entire
active block, before making the reverse replacement on the
right of the estimate. The constant is
$\mu_*\omega$ from §4 there. Use (5) for all additive
errors, and upper bound the unweighted-in-$u$ total of
$J_p(t)$ on active blocks by its total everywhere. Thus
$$
 [E_p]\le 2\mu_*\omega([D_p]+R)+
   (O(s)+O_s(\sqrt\tau)+o_{s,\tau}(1))R+O(k)+O_s(X^{-10}).
$$
As $2\mu_*\omega<.152$ and $.185(1-.152)>.152$, (2) and
(3) imply after first fixing $s$, then $\tau$,
$$
                  R\ll k+X^{-10}.                             \tag{7}
$$

## 4. Propagation to every short shift

We detail the weight transfer to avoid a taper error in the
answer. Extend $a$ by zero outside the middle half. Put
$b=\sqrt a$ and $V(t)=b(t)(U(t+h_0)-U(t))$, extending
$U$ arbitrarily by unit values where necessary. Let $H$ be
the translation by $h_0$ and $P_d(H)=1+H+\dots+H^{d-1}$.
The multiplier after (A) of the periodic model, divided by
$|e(\alpha)-1|^2$ with the continuous value at zero, gives
$$
     \|P_d(H)V\|_2^2\ll\mathbb E_p\|P_p(H)V\|_2^2
                         \qquad (1\le d\le 2M).
$$
Indeed $|e(d\alpha)-1|^2\ll\min(1,M^2\|\alpha\|^2)$.
Now $P_d(H)V$ differs from $b(H^dU-U)$ in counting
$\ell^2$ norm by at most
$$
 O\left(\frac M{mN}\right)\|V\|_2+O(X^{-20}).
$$
Each of its $\le2M$ terms uses a weight at relative error
$O(1/(mN))$ except for negligible endpoints. Taking $d=1$
first absorbs this cost, since
$\mathbb E_p\|b(H^pU-U)\|_2^2\le2R$. Hence for every $d$
in range,
$$
 \sum_t a(t)|1-x_d(t)|^2\ll R+O(X^{-10}),\qquad
 x_d(t)=U(t+dh_0)/U(t).
$$
The same holds with the first power by
$2l_d(t)-l_d(t+1)\le l_d(t)^2$ and slow weight variation.
Since $v$ is even, the ratio $x_d(t+vh_0)/x_d(t)$ equals
$e(-2^t(2^G-1)(Q^d-1)(Q^v-1)S)$ by periodicity of $F_d$
and the full phase formula. As $vh_0\le 8T$, (7) gives
$L_J\ll k+X^{-10}$. If (1) failed with constants tending
to zero on a fixed positive proportion, this family would
have $\max K_p=o(N)$ and $k=o(L_J)$, a contradiction.

In particular in the setting of the sparse argument the
conclusion (2) there improves to
$$
    \sum_{p\in\mathcal P}\#\{t\in J:l_p(t)>\eta\}\ll_\eta K
$$
by (7), since the residual $O(n X^{-10})$ is negligible
even when $K=0$. The same bound holds summing over all legal
primes by the multiplier argument here. This uses the single
global $Z^*$ available under $\max K_p=o(N)$.

## 5. Positive density at a constant margin

Suppose the second assertion fails along a sequence. Pass
to a family of fixed positive relative density on which,
uniformly in the family, the fraction of starts with
$g_p(t)\ge c_X$ tends to zero for some $c_X\downarrow0$.
Then (H) of [the many-prime proof](paired-intact-many.md)
holds by the uniform omitted means. The proof of (18) there
and its subsequent shift argument give
$$
 \mathbb E_{p,t}|f_p(t+vh_0)-f_p(t)|^2=o(1)
$$
uniformly in even $0\le v\le 8NM$, using a bounded number
of shifts, all with boundary cost $o(1)$. The narrow bins
used there cause no loss. If the estimate failed for a chosen
$v$, a bin of size $M^{1-o(1)}$ with failure bounded below
would follow by averaging, and the same (H) holds in the bin.

By commutation the left side equals
$\mathbb E_{p,t}|f_v(t+ph_0)-f_v(t)|^2$.
Apply the multiplier after (A) to $\mathbf1_I f_v$.
Dividing by $|I|$ and paying $O(Mh_0/|I|)$ on the boundary
gives this same $o(1)$ uniformly with any $d\le 2M$ in
place of $p$. The full phase formula and Cauchy now give
$L_I=o(|I|)$, the contradiction. These estimates do not
give a lower bound on $L_I$ for the actual scalar $S$.

For a digit version, choose any one of the scalars
$(2^G-1)(Q^d-1)(Q^v-1)S$ in the maximum. Every change of
binary digit between positions $t+1$ and $t+2$ in its
fractional expansion contributes at least $1/4$ to the
corresponding summand. Thus positive density of such changes
already implies the constant-margin conclusion.

## 6. Removing the cap $N$

In fact under the same assumptions as (1),
$$
       \#\{t\in I:g_p(t)>1/N\}\gg_{\varepsilon,J} L_J           \tag{8}
$$
outside at most an $\varepsilon$ proportion of primes.
Here is a proof by using a separate exact two-periodic model
in the $h_0$ index at each center, with exact doubling between
consecutive good centers. The two periods here refer to the
two parities of the increments. The absolute phase need not
have period two.

Suppose to the contrary that on a sequence a positive relative
density of primes have $K_p=o(L_J)$ uniformly. Thin by the
omitted-mean screen as before and put $k=\mathbb E_p K_p=o(L_J)$
on the retained family. Write $D=NM$ and $t_j=t+jh_0$.
Use all centers $t$ on a fixed interior interval $I'$ with
$J$ strictly inside, weighted by
$$
 A(t)=\exp(-\operatorname{dist}(t,J')/(mT)),
$$
where the fixed interior fraction $J'$ lies strictly between
$J$ and $I'$. All $O(T)$ translations of the center have weight
ratio $1+o(1)$, with endpoint errors smaller than any fixed
inverse power of $X$. Below $o(L_J)$ absorbs those errors.
Take $H\to\infty$ slowly enough that $H^3 k=o(L_J)$ and
$HT=o(|I|)$. All other window sizes in units of $D$ will be
fixed as $X\to\infty$.

### 6.1. A local model and a way of comparing centers

Call $t$ bad if for some $|s|\le H$ and integer $1\le R\le H$
the fraction of exceptions at $(t_j+s,p)$ over $|j|\le RD$
and uniform $p$ exceeds $1/H$. There are
$O(H^3 k)=o(L_J)$ bad centers by translation.
At every other center the localized estimate (6) of
[the model proof](paired-intact-model.md) applies uniformly
for any fixed window $|j|\le C D$ and shifts $0\le d\le20M$.
Indeed the exponentially weighted random translates at each
fixed ordinary offset in §8 of the many-prime proof see a
vanishing exceptional mass.
For any fixed truncation of the exponential law the bounded
density ratio now gives $o(1)$, and the remaining tail is
arbitrarily small. The same applies to finitely many translates
in that argument. For narrow bins use the averaging reduction
of §4 there, retaining failure and vanishing exceptional mass
simultaneously on each fixed finite list, then diagonalizing.
All of the argument through (6) of the model is local to this center.

For clarity the resulting directions $u_{d,e}$ on parities
$e=0,1$ are within $o(1)$ uniformly of the following two-parameter
model with parameters $a,c\in\mathbb R/\mathbb Z$.
$$
 F_{2r,e}=e(rc),\qquad
 F_{2r+1,0}=e(a+rc),\qquad F_{2r+1,1}=e(c-a+rc).
                                                               \tag{9}
$$
In (9) the letter $e$ as a function still denotes the exponential.
To see this, concentration and the exact shift product give
$u_{d+d',e}=u_{d,e}u_{d',e+d}+o(1)$ with parity read modulo
two, uniformly for $d+d'\le20M$. In particular the two
even-shift values agree within $o(1)$ by comparing a shift by
one before and after an even shift. At the upper endpoint one
can use two shorter even shifts. Set $w_r=u_{2r,0}$,
$0\le r\le10M=L$. Choose $c_0$ with $e(Lc_0)=w_L$.
Then $w_r e(-rc_0)$ for $0\le r<L$ is uniformly approximately
multiplicative on the cyclic group modulo $L$. For a sum
crossing $L$, split the second summand at $L-r$. Such a
unit function $b$ is uniformly $o(1)$ from a character. Indeed
$\mathbb E_{r,s}b(r)b(s)\overline{b(r+s)}=1+o(1)$ gives a
Fourier coefficient of modulus $1-o(1)$ by Parseval. Averaging
$b(r+s)\overline{b(s)}$ then recovers that character uniformly.
This yields $c$ in (9). Choosing $e(a)=u_{1,0}$ determines
the odd shifts by the same product identities.

At **every** center, including bad ones, choose a minimizer
$\theta_t=(a_t,c_t)$ for
$$
 \delta_t=\min_\theta\ \mathbb E_{|j|\le D,p}
      |f_p(t_j)-F_{p,j\bmod2}(\theta)|.
$$
The preceding paragraph yields $\delta_t=o(1)$ uniformly on
good centers. Use the metric
$$
 d(\theta,\theta')=\min(1,\|a-a'\|+M\|c-c'\|).
$$
It is comparable to the mean over $p$ and both parities of
$|F_{p,e}(\theta)-F_{p,e}(\theta')|$. For the lower bound
take the product on the two parities and use
$\mathbb E_p|1-e(p\alpha)|\gg\min(1,M\|\alpha\|)$ from
(A), using the termwise estimate for $M\|\alpha\|\le1/4$.
The first parity then controls $\|a-a'\|$. The upper bound
is immediate and holds separately for all $d'\le20M$ in the
shift variable of (9). Therefore the minimizing model at a
good center is uniformly $o(1)$ from the directions above,
on all these shifts. On overlapping windows and at successive
ordinary times respectively we have
$$
 \begin{aligned}
 d(\theta_t,\theta_{t+vh_0})&\ll\delta_t+\delta_{t+vh_0}
                          &&(v\text{ even},\ |v|\le D),\\
 d(2\theta_t,\theta_{t+1})&\ll\delta_t+\delta_{t+1}.
 \end{aligned}                                                \tag{10}
$$
Indeed the common part in the first comparison contains
$\gg D$ indices of each parity, and the second follows from
exact doubling of $f_p$.

On each run of consecutive good centers shadow the parameters
by an exact doubling orbit $\theta_t^*$, starting at the last
value and choosing the nearest lift backwards in each coordinate.
At bad centers keep the original parameters. By (10),
$d(\theta_t,\theta_t^*)=o(1)$ uniformly on the good centers,
and
$$
       \sum_t A(t)d(\theta_t,\theta_t^*)\ll
                     \sum_t A(t)\delta_t=:R_* .                 \tag{11}
$$
Indeed use the geometric sum towards future times with ratio
$1/2$, and $A(t)/A(t+1)\le\exp(1/(mT))$. On good runs the
untruncated metric in the lift remains $o(1)$ by induction.

At each center form $Z^*(j)$ with $Z^*(0)=1$ and alternating
increments $F_{1,j\bmod2}(\theta_t^*)$. Thus
$Z^*(j+d)/Z^*(j)=F_{d,j\bmod2}(\theta_t^*)$. Use
$U_j=z(t_j)/Z^*(j)$, $x_p(t,j)=U_{j+p}/U_j$, $l_p=|1-x_p|$,
and similarly for other shifts. These depend on the center.
By (10)–(11), for any fixed integer $R\ge1$,
$$
 \sum_t A(t)\mathbb E_p\frac1D\sum_{|j|\le RD}l_p(t,j)
             \ll (1+R)^2 R_*+o(L_J).                          \tag{12}
$$
The implied constant preceding $(1+R)^2$ is independent of $R$.
To check this cover by $O(R+1)$ core intervals of radius $D$
at centers shifted by multiples of the largest even integer
$\le D$. Use the minimizing parameters on the shifted cores,
then compare to $\theta_t$ by $O(R+1)$ applications of
(10), and to $\theta_t^*$ by (11). Translation in the sum
over $t$ costs at most a factor two for large $X$. Conversely
the left side for $R=1$ is at least $2R_*$ by minimality.

### 6.2. Pointwise tests outside a set of integrated size $o(L_J)$

On $|j|\le CD$ at each good center the analogues of (8)–(9)
of the periodic model hold uniformly with the parameters
$\theta_t^*$ just constructed. Thus for each prime $q$ outside
$o(q)$ classes modulo $q$ the remote mean is uniformly
$\rho F_{q,j\bmod2}+o(1)$ on this window by sliding along the
classes, working first on a larger fixed window. We need the
same bound on the remaining classes apart from a set small
in the measure
$$
      \sum_t A(t)\mathbb E_p D^{-1}\sum_j.                     \tag{13}
$$
Fix $p$ and a class modulo $p$ in $|j|\le(C+20)D$.
Average over $j$ in this class and two independent $q,r$
chosen uniformly from the retained primes excluding $p$.
Check the tests for the first step at $j-q,j$ and the
second at $j+dq-r,j+dq$ for all $d\in\{-1,1,2\}$.
Repeat with $j+p$ instead of $j$. Mark the class if the
probability that any test is an original exception is
$>1/H$. The union of marked classes in (13) has size
$O_C(H k)=o(L_J)$ by Markov and translation. Indeed before
Markov, averaging over classes with their actual $j$ masses
is simply averaging over the whole enlarged interval. For
fixed indices and primes, translation of $t$ counts at most
$K_q$ or $K_r$ starts, and deleting $p$ costs a bounded factor.

On every unmarked class at every good center the two-prime
argument of §1 of the sparse proof now applies uniformly.
The $o(q)$ sliding exceptions for $q$ and the corresponding
ones for $r$ still cost $o(1)$ by equidistribution of the
class modulo either other prime. Both second choices multiply
as required because $\Xi(j)=F_{p,j+p}/F_{p,j}$ depends
only on parity and takes conjugate values on the two parities.
The pairwise oscillation in a $10M$ neighborhood is $o(1)$
in class average by the estimates through shift $20M$.
Consequently the mean $l_p^2$ on that class is $o(1)$.
This gives the uniform pointwise remote model for
$|j|\le CD$ there, since each remote list uses $N$ points
of its own enlarged class. Thus except for triples of total
(13) size $o(L_J)$ we may use both (4) above and the selected
inequality (5a) of the simultaneous proof. We included the
bad centers and the original exceptions in this discarded
set. The $o(L_J)$ bound holds for each fixed $C$ and hence
for all required fixed enlargements.

### 6.3. Weighted comparison

Choose $\lambda=.0001$ and then a large fixed integer $R$.
Use brackets now for (13) with $|j|\le RD$ and additional
weight $e^{-\lambda|j|/D}$. Write $W=[l_p]$, so
$W\ge2e^{-\lambda}R_*$. A bounded number of strips
$(R-30)D\le |j|\le(R+30)D$ contributes to any weighted
sum of $O(l_p)$ at most
$$
         O((1+R)^2 e^{-\lambda R})W+o(L_J)                    \tag{14}
$$
by (12), including after the shifts in the argument below.
The first implied constant is independent of $R$. We keep
track of this term whenever there is a boundary in $j$.

Apply the selected inequality as in (2). The reverse selection
sign is constant along the sampled preimages within each center,
so the same uniform density $\kappa+o(1)$ applies. Instead of
deleting exceptions from each reverse list, pay a bounded
error at each discarded source, totaling $o(L_J)$ by (13).
For $|j|\le(R-8)D$ all preimages are present and the source
weight lies between $e^{-8\lambda}$ and $e^{8\lambda}$
times the destination weight. Elsewhere use (14), also for
destinations just outside the window. Thus
$$
 [D_p]\le e^{16\lambda}[E_p]+o(W)+
               O((1+R)^2e^{-\lambda R})W+o(L_J).               \tag{15}
$$
The local reference term in (5a) is $O(m^{-1/2})$ times
the corresponding weighted chord sums and is absorbed by the
same bounds.

The two estimates (3) hold with $o(L_J)$ endpoint errors.
Indeed doubling in $t$ is exact at every link between good
centers, at each fixed $j$. The cost of bad centers and their
boundedly many ordinary translates is $o(L_J)$ for fixed
small-chord threshold $s$. The factor $A(t)$ has slow enough
variation for the same telescoping.

For each $t$ repeat §§2–3 in the $j$ index, treating as
exceptions the triples discarded in §6.2. Translation by
a prime changes the $j$ weight by $1+o(1)$, and translations
by fixed multiples of prime steps preserve the bound $o(L_J)$
for discarded triples on the enlarged window. More explicitly,
form $B_1,B_2$ in the $j$ index for each center, counting
discarded triples on $|j|\le(R+30)D$ only. Their total
mass after summing in $t$ with $A(t)/D$ is $o(L_J)$ by
the same two cardinality estimates. Apply the block
argument to complete $M$-blocks entirely within
$|j|\le(R-1)D$, charging all remaining chords by (14).
In summation by parts for state changes, the two endpoint
states are bounded by $l_p/\tau$, thus also charged by
(14). The enlargements of active blocks are inside the
enlarged window. The local Fourier bound permits arbitrary
unit sequences, hence allows the different models at every
center. The result is
$$
 [E_p]\le 2\mu_*\omega([D_p]+W)
     +(O(s)+O_s(\sqrt\tau)+o_{s,\tau,R}(1))W
     +O_{s,\tau}((1+R)^2e^{-\lambda R})W+o(L_J).              \tag{16}
$$
Here the constants in the first two fixed errors do not
depend on $R$. Since $e^{16\lambda}2\mu_*\omega<.152$,
first fix $s$, then $\tau$, then take $R$ sufficiently
large. Equations (15)–(16) and (3) imply $W=o(L_J)$.

### 6.4. Reading the physical discrepancies

On each center choose a taper $\psi(j)$ equal to one on
$|j|\le12D$, decreasing linearly to zero by $13D$.
Use the multiplier argument of §4 with translation by one in
$j$ and $V_j=\psi(j)(U_{j+1}-U_j)$. This time the error in
counting $\ell^2$ norm is at most
$$
    O(M^2/D)\left(\sum_{|j|\le14D} l_1(t,j)^2\right)^{1/2}
$$
by the Lipschitz constant of $\psi$. The sum under the root
is bounded by
$$
        O(M^2)\mathbb E_p\sum_{|j|\le15D}l_p(t,j)^2 .
$$
Indeed use two distinct primes, a Bézout path of $O(M)$
signed steps with total displacement one, Cauchy and summation
over starts. The intermediate shifts are $O(M^2)=o(D)$.
Average the ordered pair of distinct primes. As $M^3/D=o(1)$,
this proves, uniformly for every $d\le2M$,
$$
 \sum_{|j|\le12D} l_d(t,j)^2\ll
                 \mathbb E_p\sum_{|j|\le15D}l_p(t,j)^2 .
$$
Multiply by $A(t)/D$ and sum in $t$. The right side is
$O(W)=o(L_J)$. The same first-power bound on the left follows
by doubling, with bad centers costing $o(L_J)$ as before.
For $|j|\le D$, $0\le v\le8D$ even, the ratio
$x_d(t,j+v)/x_d(t,j)$ is precisely the full scalar mixed
difference at $t_j$, by (9) and the full phase formula.
The angular distance is bounded by a constant times
$l_d(t,j+v)+l_d(t,j)$. Each physical start in $J$ occurs
as $t_j$ for $2D+1$ such choices of $j$ with $A(t)=1$.
Hence $L_J=o(L_J)$ on the alleged sequence. This proves (8).

The proof of (8) also works for any interval length at least
$m^2T$ by taking the physical plateau decay length $\sqrt m\,T$
in place of $mT$.

### 6.5. No additive error

Fix $\sigma<\sigma'<\alpha$. Apply (8) on $J$ and also
on a larger fixed concentric fraction $J''$ obtained by
deleting a positive fraction smaller than $\alpha-\sigma'$
at each end. Use the [relative comparison](paired-intact-relative.md)
on $J$ with exponent $\sigma'$. Split the exceptional prime
allowance among these three estimates. If $K_p\ge1$ the
theorem follows from (8) or $L_J<X^{-9}$. Otherwise
$L_{J''}<X^{-9}$. Every distance in the sum for any fixed
$d,v$ therefore doubles without wrap throughout $J''$.
It follows by shifting the sum that
$$
               L_J\le 2^{-\lfloor\sigma'|I|\rfloor}X^{-9}.
$$
This suffices if $G_p^+\ge 1/N$. Otherwise the relative
comparison gives
$$
 \max_{t\in J}\|2^t (2^G-1)(Q-1)(Q^2-1)S\|
                       \le 2^{-\sigma'|I|}G_p^+ .
$$
Each allowed mixed difference is an integer multiple of
this scalar at the same $t$, with multiplier at most
$2^{9T}$ since $v$ is even. Thus
$L_J\le |J| 2^{9T-\sigma'|I|}G_p^+\le 2^{-\sigma|I|}G_p^+$.
This proves the theorem, including $G_p^+=0$.

## 7. Variable rows and steps

For $t\in J$ and $(d,v)$ in the maximum defining $L_J$ write
$$
 R(t;d,v)=\|2^t(2^G-1)(Q^d-1)(Q^v-1)S\|.
$$
Associate to this test its four positions
$$
   t,\quad t+dh_0,\quad t+vh_0,\quad t+(d+v)h_0 .
$$
These are positions of the original gap difference, so each
one stands for a pair separated by $G$. If two positions
coincide we count both occurrences.

There exist nonnegative costs $b(s)$ at the individual
positions, independent of the tested prime, with
$$
 \begin{aligned}
   R(t;d,v)&\le b(t)+b(t+dh_0)+b(t+vh_0)+b(t+(d+v)h_0),\\
   \sum_s b(s)&\ll_{\varepsilon,J,\sigma} K_p+2^{-\sigma|I|}G_p^+
 \end{aligned}                                                 \tag{17}
$$
for all the tests at once and all but at most an $\varepsilon$
proportion of the primes $p$ in the second line. In particular
one can sum the first line over an arbitrary family of tests
of position multiplicity at most $C$, at cost at most $C$
times the second bound. Fractional weights are allowed, with
the same bound on total incident weight at each position.

To prove this take a slightly larger fixed concentric fraction
$J'$ still deleting more than $\sigma |I|$ starts at each
end, and denote by $J^+$ the set of positions within $10T$ of
$J$. Use
$$
 b(s)=\frac{\mathbf1_{J^+}(s)}{(2M+1)(4NM+1)}
 \sum_{|i|\le2M}\ \sum_{\substack{|j|\le 8NM\\ j\ {\rm even}}}
                    R(s;i,j),
$$
where $R$ is given by the same formula on signed shifts.
All starts and their translates in use are in $J'$ for large
$X$. The terms with $ij=0$ vanish. For a negative
shift reflect the difference by moving the start back by the
length of that shift, leaving its norm unchanged. Thus
$\sum_s b(s)\le4 L_{J'}$, proving the second line by §6.

For the first line write $H$ for translation by $h_0$ and
$D_i=H^i-1$. Pick $i$ uniformly from $[0,2M]$ and $j$
independently from the even integers in $[0,8NM]$. Expand
$$
     D_d D_v=(D_i-H^dD_{i-d})(D_j-H^vD_{j-v})
$$
on the circle-valued sequence $2^t(2^G-1)S$. The four
terms have origins at precisely the four positions above.
At each position the two random shifts lie in the ranges
defining its cost and every possible pair has probability
at most $1/((2M+1)(4NM+1))$. Taking the triangle inequality
and averaging proves (17).

For example, at a fixed threshold $\eta>0$, the positions
with $b(s)\ge\eta/4$ meet **every** test having
$R(t;d,v)\ge\eta$. Their number is
$O_{\varepsilon,J,\eta,\sigma}(K_p+2^{-\sigma|I|}G_p^+)$ at each of the indicated
primes. The tests include all reference-zero discrepancies
at both cutoffs for the intact odd pair. This leaves open
whether any such positions are necessary at large scales.
