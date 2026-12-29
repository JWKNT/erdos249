# One entering prime at every step

At a single prime boundary we estimate the first harmonic
of the shift of the complete odd difference due to the change
of sieve. The mean deficit is at least a constant times
$1/\ln m$ at **every** legal step prime and every nontrivial
translation by an even number of lower steps. A conditional
estimate holds simultaneously for all these choices at almost
all starts.

At each prescribed remote row this gives a signed gap of
order at least $1/\ln m$ between the actual and omitted
autocorrelations on the entire central interval, unless
both signed gains at the lower scale already exceed a
bound of this order. See §7 for the full alternative.
The same comparison holds for each finite reference.

The proof uses two old primes dividing one of the arguments
in the exact Euler product. The larger prime ensures separation
of the binary words obtained by varying the smaller prime.
This test of the shift does not distinguish a common rotation
of the remote and reference readings after their subtraction.

## 1. The estimate

Use [Entry Shift §§1,3](paired-intact-entry-shift.md) with
$m=10p$, $p$ prime, $B=\ln m$ and $p\nmid G$. Thus
$$
 \begin{gathered}
     \Pi_-=\prod_{w<p} w,\quad \Pi_+=p\Pi_-,\quad
     P_0=2\Pi_-,\quad h_-=qP_0,\quad h_+=p h_-,\\
     F(y)=\prod_{w<p,\ w\mid y}(1-1/w),\qquad
     C(t)=-P_0\sum_{n\ge1}2^{-n}
             \Delta_G(\mathbf1_{p\mid y}F(y))_{y=t+n}.
 \end{gathered}
$$
Products are over primes, and $\Delta_b f(t)=f(t+b)-f(t)$.
In the notation of Entry Shift (4),
$$
        D_{+,\infty}(t)=\Delta_{h_+}Z_{-,\infty}(t)+q C(t).
$$
We use $e(x)=\exp(2\pi\mathrm i x)$ and $\|x\|$ for distance to
the nearest integer.

**Theorem.** Fix $A_0\ge0$. Use any common legal step prime q,
any integer $1\le|k|\le m^{A_0}$ and any two integers
$j\not\equiv j'\pmod p$. Take $\tau=t\bmod \Pi_-$ uniformly
and, given $\tau$, average over the independent uniform residue
$t\bmod p$. Set
$$
 \begin{aligned}
  M_q(\tau)&=\mathbb E_{t\bmod p}
        e\big(kq(C(t+2jh_-)-C(t+2j'h_-))\big),\\
  D_q(\tau)&=1-|M_q(\tau)|^2,\qquad R=\lceil7\log_2m\rceil.
 \end{aligned}
$$
Uniformly in these choices,
$$
                    \boxed{\mathbb E_\tau D_q(\tau)\gg 1/B.}       \tag{1}
$$
Outside a set of old residues $\tau$ of probability at most
$\exp(-B^5)$ we have **simultaneously** for all $q,k,j,j'$
$$
       \mathbb E_{0\le\ell\le R} D_q(\tau+\ell)\gg 1/B,
       \qquad D_q(\tau)\ge B^{-1-o(1)}.                            \tag{2}
$$
Here q can even be any integer in $[m^3,2m^3]$ coprime to p.
The same bounds hold with $1-|M_q|$ in place of $D_q$,
since $1-|M_q|\ge D_q/2$. In particular (1) implies
$$
 \left|\mathbb E_{t\bmod\Pi_+}
          e\big(q\Delta_{2h_-}C(t)\big)\right|\le 1-c_*/B
$$
for an absolute $c_*>0$.

The results apply also to uniform starts in any interval of
length $\gg X^{.2}$ with $X=2^{m-1}$. Indeed $C$ is periodic
modulo $\Pi_+$, and the total variation error of the residue
law is $O(\Pi_+X^{-.2})=X^{-.0557\ldots+o(1)}$. This error bound
also holds for $t\bmod p$ at any given old residue.

## 2. Two sets of old primes

Truncate $C$ at m at exponentially small error even in the
phase multiplied by $2^R$. That phase before multiplication
has form
$$
   K\sum\pm2^{-n} F(t+2i h_-+\epsilon G+n),
                   \qquad K=kqP_0 ,
$$
over labels
$$
      i=j,j',\quad \epsilon=0,1,\quad 1\le n\le m,\qquad
      p\mid t+2i h_-+\epsilon G+n .
$$
At each $t\bmod p$ the list has at most forty labels.
Throughout these lists all differences of indices belong to
one set $\mathcal D$ of bounded cardinality, since the two
coordinates and sides prescribe each difference modulo p.
On each side the indices are distinct by
$p\nmid 2(j-j')h_-$.

Start with primes w in $[p/2,p)$. Discard divisors of nonzero
members of $\mathcal D$ and of nonzero differences of members.
This costs $O(1)$ primes. Any collision within a selected
list at a remaining w is between different sides with
$w\mid G+e$ for a unique spacing $e=n_1-n_0\in\mathcal D$,
since w divides $h_-$. Take a largest class $\mathcal W$
indexed by e or absence of collision. Thus
$|\mathcal W|\ge\delta m/B$ for an absolute $\delta>0$.

With no collision take any target side and coordinate.
For $e\ne0$ choose the earlier side and any coordinate, so
a companion hit by the same w can only come at $n+|e|$.
For $e=0$ the congruence
$$
           2(i_1-i_0)h_-\equiv-G\bmod p
$$
forces a unique nonzero coordinate difference since $p\nmid G$
and $j-j',j'-j$ are distinct modulo p. Thus choose the extreme
coordinate on side zero without any possible companion.
For $e\ne0$ the same congruence with $G+e$ replacing G
determines whether the companion is possible for the chosen
target and, if so, its coordinate.

Vary the target index n over integers in
$\log_2 P_0+[-cm,0]$ with $0<c<.001$ fixed sufficiently small
depending on $\delta$. These are in $[1,m]$ by the prime number
theorem and prescribe distinct residues $t\bmod p$.
Keep a contiguous subinterval J of length $\gg cm$ on which
companion presence is constant, cutting at $m-|e|$ if needed.
Ignoring shifts divisible by $\Pi_-$, denote the target
argument by $y=t+\epsilon G+n$ and the possible companion by
$y'=y+\Delta$ with $\Delta=(1-2\epsilon)G+|e|$.

Now use primes v in $[m^{.05},m^{.10}]$, again discarding
divisors of nonzero members of $\mathcal D$ and of their
nonzero differences. By Mertens the remaining reciprocal
mass is $\ln2+o(1)$. If there is a companion, split these v
according as $v\mid\Delta$ or not, keeping a larger class
by reciprocal mass. Write $\mathcal V$ for the resulting set.
Only the target and, in the class dividing $\Delta$, its
companion can be hit simultaneously by w and v at the target.
Use $\gamma=\pm 2^{-|e|}$ with the companion's relative sign
in the latter case and $\gamma=0$ otherwise. In particular
$|\gamma|\le1/2$. When $\gamma=0$ omit terms involving $y'$
in what follows.

## 3. Comparing four assignments

Condition on residues at all old primes outside $\mathcal W$
and $\mathcal V$. Write $F^o$ for the product over these outside
primes. Give v weights $\mu_v$ proportional to $1/v$ of total
one, and take w and n uniform on $\mathcal W$ and J. Put
$$
          x_{nwv}=K2^{-n}(F^o(y)+\gamma F^o(y'))/(wv).
$$
Uniformly for $0\le\ell\le R$,
$$
 \mathbb E_{\mathcal W,\mathcal V}D_q(\tau+\ell)
   \ge \frac{c_1}{B}\mathbb E_{n,w,v}\|2^\ell x_{nwv}\|^2
                                     -e^{-\Omega(m)}             \tag{3}
$$
for an absolute $c_1>0$.

Indeed $C(t+1)\equiv2C(t)\bmod1$ because $P_0F$ is integral.
Thus shifting the old residue amounts to multiplying the
phase by $2^\ell$ after translating $t\bmod p$ as well.
Write $D_q$ as the average of one minus the real character
of a phase difference at two independent p residues.
Keep only pairs specified by $n,n'\in J$. For fixed $n,w,v$,
discard the $O(1+m/v)$ choices of $n'$ permitting any
collision with the first target at w or v in the second list.
Indeed the second-list indices have form $n'+a$ with
$a\in\mathcal D$.

At every remaining pair compare four events. All primes from
both sets miss both lists, except that w and v may each
hit the first target. The probabilities for neither, w alone,
v alone and both are respectively $\gg1,1/w,1/v,1/(wv)$,
by bounded total reciprocal mass. The combination of the
truncated phases for the double hit minus the two single hits
plus the no-hit phase is $\pm2^\ell x_{nwv}$. Indeed
$(1-1/w)(1-1/v)-(1-1/w)-(1-1/v)+1=1/(wv)$, and only labels
hit by both survive.

The squared norm of the combination is at most four times
the sum of the four squared norms. Sum with weights $1/(wv)$.
Each double hit is used once, each single hit at total weight
$O(1/w)$ or $O(1/v)$ and the no-hit event at total weight
$O(1)$. These are bounded by constants times the event
probabilities. Since $1-\cos(2\pi x)\gg\|x\|^2$, averaging
over the two p residues proves (3), using
$\sum_{\mathcal W}1/w\asymp 1/B$, $\sum_{\mathcal V}1/v\asymp1$
and $|J|\gg m$.

Changing one residue at a prime $l\in\mathcal W\cup\mathcal V$
changes each truncated $D_q(\tau+\ell)$ by $O(1/l)$.
Indeed among all $t\bmod p$ only $O(m/l+1)$ give a label
affected in either assignment, by counting indices per
coordinate and side. The sum of squared bounds is $O(m^{-.05})$.
By the bounded differences inequality, for each D or their
average in (2), a deviation $>B^{-2}$ from its conditional
mean has probability $\le\exp(-m^{.04})$ for large m.
Here we absorbed the exponential truncation error.

## 4. Separation of binary words

For any fixed real A with
$$
          |A|\gg m^3,\qquad \ln|A|\le cm\ln2+O_{A_0}(B),
$$
at least half of w have the property that the points
$$
                        A/(wv)\bmod1,\qquad v\in\mathcal V,
$$
occupy distinct binary intervals of length $2^{-R}$.
Indeed a collision at $v\ne v'$ gives
$$
        |A-a w vv'/(v'-v)|\le m^{1.2}2^{-R}
$$
for some integer a. The approximants over **all** collisions
and all w must coincide, since the denominators are at most
$m^{.1}$. They are nonzero and the reduced numerator is
divisible by every w with a collision as $w>|v'-v|$. Its
log magnitude is at most $cm\ln2+O_{A_0}(B)$. This allows
at most $(c\ln2+o(1))m/B$ such w, fewer than half by
the choice of c.

For each separated w the v-mass of points with fewer than
$\epsilon_0R$ transitions in the first R binary fractional digits
is $o(1)$, for a small absolute $\epsilon_0>0$. Indeed there
are at most $2^{1+R h_2(\epsilon_0)}<m^{.03}$ such words, with
$h_2$ binary entropy, and $\max\mu_v\ll m^{-.05}$. Use terminating
expansions at dyadic points. Each transition costs a squared
norm at least $1/16$ at the corresponding doubling.

For every outside assignment a positive fraction of n have
$F^o(y)>.6$. Indeed restrict to odd y and average $1-F^o(y)$,
which is at most
$$
             \sum_{l\ge3,\ l\ \mathrm{odd}} l^{-2}
                         +O_c(B/m)<.24
$$
by counting n in each old prime class. For each such n apply
the preceding argument to
$A=K2^{-n}(F^o(y)+\gamma F^o(y'))$. Its bracket is at least
$.1$, so A has the required size. Thus
$$
       \mathbb E_{n,w,v,0\le\ell\le R}
                         \|2^\ell x_{nwv}\|^2\gg1 .
$$
Together with (3) and concentration this gives the first part
of (2), taking a polynomial union since $j,j'$ matter only
modulo p. Averaging over $\tau$ and using translation invariance
proves (1).

### Larger individual multipliers

For every fixed $A>0$, (1) holds even for any individual
integer $1\le |k|\le 2^{A m}$ with a constant depending only
on A. Truncate $C$ at $m+\lceil\log_2|k|\rceil$ and translate
the interval for n in §2 by $\log_2|k|$ before taking its
integer points. Then $|K|2^{-n}$ still lies between $q$ and
$q2^{cm}$. There are $O_A(1)$ labels and index differences
modulo p lifted to this longer interval. The discards in §2
cost $O_A(1)$ primes and the largest class has size
$\gg_A m/B$. Choose c sufficiently small in terms of A.
Every estimate in §§3–4 follows with constants depending
on A, including exponential truncation error and binary
separation. This does not need a union over the multipliers.

## 5. Finding independent coefficients at short distances

For the last bound in (2) we cannot shift the start. We instead
compare nearby indices n with different Euler factors.
Put
$$
        u=\lfloor(\ln B)^{.9}\rfloor,\qquad
        Z=\exp((\ln B)^{.8}).
$$
Fix **arbitrarily** the old residues at all primes through
$B^{10}$. Write $a_n,b_n$ for the products as in F at $y,y'$,
respectively, using only these primes. For $\gamma=0$ take
$b_n=a_n$ and consider only y. Call a position usable if no
prime in $(Z,B^{10}]$ divides either tested argument, and
the product of distinct prime factors through Z of both
arguments together is at most $e^u$.

For $\gamma\ne0$ let $\mathcal L$ consist of the odd primes
through Z not dividing $\Delta$. Use the single-coefficient
case if $\gamma=0$, or if $2\mid\Delta$ and
$\sum_{l\in\mathcal L}1/l<1/10$. In all other cases
use two coefficients.

We claim that in all but $o(1)$ of the intervals of u
consecutive indices in J, the following holds, uniformly
in the fixed residues.

* In the single-coefficient case there is a usable position with $a_n=b_n$.
* Otherwise there are two usable positions with different
  ratios $a_n/b_n$.

Here the proportion is for the initial index uniform among
all possible initial indices. We first prove the claim with
independent uniform residues at each prime for that initial
index.

Consider just primes through Z. We specify either one test or
two tests per position, according to the two cases. If $\gamma=0$ take the always successful test. Otherwise,
if the reciprocal mass of $\mathcal L$ is at least $1/10$, take a terminal segment
in increasing order with mass between $1/10$ and $1/10+1/3$.
The first test requires that all primes of the segment miss
both arguments. The second requires exactly one hit on y and
no other hits in the segment. Both tests have probabilities
bounded below absolutely, by the product of $1-2/l$ over
the segment and the sum of $1/l$. Any successes at these
two tests give distinct ratios for the products through Z.
Indeed the prime hit in the second test is the largest
prime contributing differently to the two ratios. Its
denominator cannot cancel against smaller factors.

If instead $\mathcal L$ has mass below $1/10$, require no
hits on either argument at all its primes. This costs at most
$1/5$ in failure probability. For $\Delta$ even this suffices
for equality of coefficients. For $\Delta$ odd take two tests
by specifying also the two parities of y, giving distinct
ratios from the factor at two.

In the independent model each test succeeds at $\gg u$
positions with probability $1-o(1)$. To verify this fix the
residues at primes through $W=\lfloor(\ln u)/3\rfloor$.
Their product is $o(u)$, so periodic averaging gives each
count its unconditional mean up to $o(u)$ after taking
expectation over the remaining primes through Z.
Resampling one such prime l affects $O(1+u/l)$ positions
at most and $O(u/l)$ in expectation. Hence by the
Efron–Stein inequality the variance of the proportion is
$$
         \ll \sum_{W<l\le Z}\left(\frac1{l^2}+\frac1{ul}\right)
                        =o(1).
$$
Also the expected log of the product in the usability test
at one position is $O(\ln Z)=o(u)$ by summing $2\ln l/l$.
Discarding positions where this log exceeds u loses $o(u)$
positions in probability by Markov's inequality.

Given these residues, require also the misses at primes in
$(Z,B^{10}]$. Each position survives with probability
$\gg(\ln Z/\ln B)^2=(\ln B)^{-.4}$ by Mertens.
For each specified set of $\gg u$ positions, the variance
of the surviving count divided by $u^2$ is
$O(\sum_{Z<l\le B^{10}}1/(ul))=o((\ln B)^{-.8})$
by the same resampling estimate. Hence with probability
$1-o(1)$ each required test has a usable success.

Finally the law for the initial index uniform on the actual
interval differs by $o(1)$ in total variation on the required
divisibility table from the independent model, for any fixed
residue shifts at the primes. Here are details. A prime
through $B^{10}$ hits if it divides some tested argument in
the window. Its report is one of at most $2u$ hit classes
or a miss. The total expected number of hitting primes in
the independent model is $O(u\ln\ln B)$. For any test bounded
by one on these reports, expand in differences from the miss
value at each prime, stopping each term as soon as
$s=\lceil B^{1/2}\rceil$ primes are used. The remaining
terms cost at most $2^s\binom hs$ if h primes hit, since
a mixed difference on s coordinates is bounded by $2^s$
and vanishes without all s hits. Their independent-model
expectation is at most $(O(u\ln\ln B))^s/s!=o(1)$.
For every simultaneous hit prescription the Chinese
remainder theorem gives rounding error $O(1/m)$.
Summed over all terms and the remainder bound this costs
$\exp(O(s\ln B))/m=o(1)$. This proves the claim.

## 6. Reading the binary digits without shifting the start

Continue with arbitrary fixed residues through $B^{10}$.
Over the larger outside primes the products at $y,y'$ have
a joint law $(X_1,X_2)$ independent of n by translation.
If the companion term is absent put $X_2=1$.
We have $\Pr(X_1\ge .8)=1-o(1)$ since the expected loss
is bounded by $\sum_{l>B^{10}}l^{-2}$. Fix any
$X_1\in[.8,1], X_2\in[0,1]$ and use these same values at
every n. We prove
$$
 \mathbb E_{n,w,v}
     \|K2^{-n}(a_n X_1+\gamma b_n X_2)/(wv)\|^2
                             \ge B^{-o(1)}.                    \tag{4}
$$

Partition J into consecutive windows of length u with an
initial offset so that all but $o(1)$ of them satisfy §5.
Such an offset exists by averaging over the u choices.
Group consecutive windows into blocks of
$\lceil R/u\rceil$ windows each. Ignore incomplete blocks
and the two end pieces of J. In a $1-o(1)$ proportion of
the blocks the fraction of failing windows is $o(1)$.
Fix such a block, and for every successful window choose
the one or two positions given by §5 independently of w,v.

Say v is sparse at w in the block if the norm in (4)
reaches $e^{-100u}$ at fewer than $R/u^2$ positions.
Put
$$
        T_n=K2^{-n}X_* /(wv),\qquad
        X_*=\begin{cases}
           X_1+\gamma X_2 &\text{in the single-coefficient case},\\
           X_1 &\text{in the two-coefficient case}.
        \end{cases}
$$
In particular $X_*\ge .3$.
For each successful window on which all norms are smaller
than $e^{-100u}$, at its right endpoint b we have
$$
      \|d_b T_b\|\le e^{-90u},\qquad 1\le|d_b|\le e^{6u}       \tag{5}
$$
with an integer $d_b$ fixed independently of w,v.

Indeed, at a selected n multiply by the product of primes
in the usability test. This clears the denominators, and
$2^{-n}=2^{b-n}2^{-b}$. In the single-coefficient case
this gives (5) directly. With two coefficients this gives
two linear forms in $T_b$ and $K2^{-b}\gamma X_2/(wv)$
of norm $<e^{-99u}$, with integer coefficients bounded by
$2^u e^u$. Their determinant is nonzero by the different
ratios. Eliminating the second variable proves (5)
with the determinant as $d_b$.

Let N be the right endpoint of the whole block. The sparse v
give at most $\exp(o(R))$ possible initial R binary digits of
$T_N\bmod1$. In fact (5) holds except in $o(R/u)$ windows.
Specify the exceptional windows and, in right-to-left order,
give their corresponding u digits, costing $o(R)$ bits.
Across consecutive remaining windows the nearest rational
approximations $z_b/d_b$ to $T_b$ from (5) obey
$$
            z_{b-u}/d_{b-u}=2^u z_b/d_b
$$
exactly. Indeed $T_{b-u}=2^uT_b$, and unequal rationals
here would be separated by at least $e^{-12u}$.
Thus in a run of r consecutive remaining windows starting
at the right endpoint b, the initial approximation error
is less than $2^{-ru}$. This leaves at most $3|d_b|$
possibilities for the corresponding $ru$ digits, since
the initial approximant modulo one has denominator dividing
$|d_b|$. The $o(R/u)+1$ runs therefore require $o(R)$
extra bits.

Apply §4 with $A=K2^{-N}X_*$. For at least half of w,
the sparse v have mass $o(1)$ by the digit count and
$\max\mu_v\ll m^{-.05}$. Summing within these blocks
proves (4) since $u^{-2}e^{-200u}=B^{-o(1)}$.

Integrate (4) over the common law of the two outside
products above $B^{10}$. Linearity gives a lower bound
$B^{-o(1)}$ for the expected average of $\|x_{nwv}\|^2$
in (3), at every assignment through $B^{10}$.
Changing one larger outside residue at l affects at most
$O(m/l+1)$ positions n, so the sum of squared bounds on
changes of this average is $O_c(B^{-10})$.
By bounded differences a deviation greater than $B^{-1}$
has probability at most $\exp(-\Omega(B^8))$.
Now (3) and the concentration in §3, followed by the
polynomial union as in §4, prove the last bound of (2).

## 7. Full-scan autocorrelations for individual rows

Use [Entry Shift §1](paired-intact-entry-shift.md) on its whole
central interval I, at every common legal prime q. Take the
upper readings and corresponding omissions from the roster
$$
           (A(\cdot,r),U(\cdot,r))\quad (N\le r<2N),\qquad
           (T_i,U_i^*)\quad (i=0,1).
$$
These are the unaltered odd differences. The remote points are
$t+2rh_+$ at cutoff L and the reference points $t+ih_+$ at
cutoff m. The omission is the indicated reading less its
complete version. Choose **any** two members $(F_0,O_0)$ and
$(F_1,O_1)$, allowing repetitions. No average over the chosen
rows is used. Put
$$
 \begin{gathered}
     1\le a<p,\qquad s=2a h_-,\qquad
     z(t)=e(q(C(t+s)-C(t))),\\
     \delta_a=1-\Re\mathbb E_{t\bmod\Pi_+}z(t),\qquad
     R_a(F)=\mathbb E_{t\in I} e(F_1(t+s)-F_0(t))
 \end{gathered}
$$
and similarly $R_a(O)$. Thus
$\delta_a\ge \tfrac12\mathbb E_\tau D_q(\tau)\gg1/B$ by
(1) at $j=a,j'=0,k=1$. Let d count the remote members with
multiplicity. With the central tapers at the respective scales,
let $\eta_{\pm,i}$ be the full-row mean discrepancy of
[Entry Rows §1](paired-intact-entry-rows.md), and put
$\eta_-=\min_i\eta_{-,i}$. Define an upper cost H by
$$
 H=\begin{cases}
   0&\text{identical members},\\
   6\eta_{+,i}&\text{one remote and reference }i,\\
   12\min_i\eta_{+,i}&\text{distinct remotes},\\
   \eta_{+,0}+\eta_{+,1}&\text{distinct references}.
 \end{cases}
$$
Then, uniformly, for $\rho=\exp(-1/(8\ln2))$,
$$
 \boxed{\begin{aligned}
    R_a(O)&=\rho^d+o(1),\\
    \Re(R_a(O)-R_a(F))
          &\ge(\rho^d-o(1))\delta_a-8\pi a\eta_- -2\pi H .
 \end{aligned}}                                                 \tag{6}
$$
In particular at $a=1$ either both lower signed gains with
the [Four Advances](paired-intact-four-advances.md) weight
exceed $\delta_1/100$ or the real autocorrelation of **each**
upper reading, at every remote row and both references,
is smaller than its omission autocorrelation by at least
$\delta_1/2$. Indeed if the gain alternative fails then
$\eta_-\le\delta_1/200$ and $\rho^2-8\pi/200>.56$.

For the mixed pair the comparison is the original signed
comparison with a displacement of **just one endpoint** by
$s$. The condition $p\nmid a$ excludes zero displacement.
The same phase rotation can occur at both endpoints and
cancel in the undisplaced comparison.

### Complete turns

At any upper point, the mean chord cost of replacing the
ratio of the complete units at lag s by $z(t)$ is at most
$8\pi a\eta_-+O(a X^{-.05})$, by telescoping
[Entry Shift (6)](paired-intact-entry-shift.md) and using
periodicity of C. This holds also with $t$ restricted to
one old residue $\tau\bmod\Pi_-$ if all discrepancies are
evaluated conditionally on that residue. Indeed all
translations preserve it and the endpoint costs on this
progression remain $O(X^{-.05})$, as in Entry Rows §3.

At zero lag the mean distance in turns between different
complete readings is at most $H+O(X^{-.05})$.
For a remote and reference i use the overlap argument of
[One Sign §6](paired-intact-one-sign.md). Within $N/2$ of
the prescribed row some row has discrepancy at most
$2\eta_{+,i}$. Comparing the two rows costs at most
$4\eta_{+,i}+O(X^{-.05})$ by averaging over their translated
copies within the row range, then translating the start
back. For distinct remotes compare through a common reference,
and for distinct references compare through a uniform remote
row. These comparisons also apply on every old residue.
Hence up to an error in mean chord at most
$8\pi a\eta_-+2\pi H+O(m X^{-.05})$, the measured unit is
$$
                    z(t)e(O_1(t+s)-O_0(t)).                    \tag{7}
$$

### Averaging the omissions

In (7) and in the omission unit alone drop reference omissions
at cost $O(1/(mB))$ in mean chord also on every old residue,
as in Entry Rows §3. Denote the remaining omission unit by
$W(t)$. In either mean average over translations
$t\mapsto t+2u h_+$ with $0\le u<J=\lceil\exp(B^3)\rceil$.
This fixes $z(t)$ exactly and costs $O(Jh_+/X)$ by counting
endpoints. Uniformly at each t we have
$$
         \mathbb E_{0\le u<J}W(t+2u h_+)=\rho^d+o(1).          \tag{8}
$$

Indeed apply [Poisson §§2–4](paired-poisson.md) to d copies
of the four-column list. For any retained slot n the offsets
have the form
$$
          (2r_b+i)h_+ + b s+vG+n,\qquad i,v,b=0,1,
$$
with b indexing the remote members. Distinct labels give
different offsets. Across v this follows by
$q\nmid G+j$ for $|j|\le3m$, and for equal v we use
$p\nmid2a$, $h_+=p h_-$ and $h_->3m$. Thus for K slots
there are $O(K)$ distinct differences, bounded by $O(X)$.
Each coefficient still has its smooth product independent
of u and i, and the row step is invertible at all primes
above p except q. These are the same hypotheses used in
[Entry Shift §5](paired-intact-entry-shift.md). Even if a
row index exceeds $2N-1$ in this averaging, the upper size
bound and freezing error are unchanged up to constants.
The collision and CRT estimates apply unchanged and the
logarithm of the model mean is multiplied by d up to $o(1)$.
For $d=0$ the formula is immediate.

We have $z(t+1)=z(t)^2$. Since $|1-z^2|\ge2|1-z|-|1-z|^2$,
averaging over the period gives
$$
               \mathbb E_{t\bmod\Pi_+}|1-z(t)|
                                    \le2\delta_a .
$$
Consequently in $\mathbb E_t(1-z(t)) W(t)$ the uniform
$o(1)$ error in (8) costs only $o(\delta_a)$, by the same
translation averaging followed by periodic replacement at
cost $O(\Pi_+/X)$. Taking real parts and applying (7) proves
(6), absorbing $O(1/(mB)+m X^{-.05})$ into $o(\delta_a)$.

## 8. Modulus separation on individual old residues

Compute the means in §7 on one old residue $\tau$ instead,
using conditional discrepancies and $D_q(\tau)$ at $j=a$,
$j'=0$, $k=1$. We have uniformly
$$
 \boxed{
  |R_a(O)|-|R_a(F)|
   \ge (\rho^d-o(1))D_q(\tau)/2-8\pi a\eta_- -2\pi H
                                     -m^{-1+o(1)} .}            \tag{9}
$$
By (2) the first term on the right is $\ge B^{-1-o(1)}$
simultaneously for all the indicated choices outside one
exceptional set of old residues of probability $\le\exp(-B^5)$.

To see this, the left side of (8) has form
$$
          b(\tau,\lfloor t/X^{.2}\rfloor)+O(m^{-1+o(1)}),
              \qquad b=\rho^d+o(1),
$$
as in [Entry Rows (5)](paired-intact-entry-rows.md).
Use both lists together for two remotes. In the linearization
through $\lceil10B\rceil$ slots and primes up to $m^6$,
the only change in the smooth product relative to old data
comes from p. This costs at most $1/p$ there, hence in
expected turns at most a constant times
$$
       \frac{X2^{-L}}p\sum_{\substack{p<l\le m^6\\
                                   l\ne q,\ l\ \mathrm{prime}}}
                  \frac1l\left(\frac1l+\frac1J\right)
                     \le m^{-1+o(1)}.
$$
The independent prime model for the remaining hit classes
is invariant under translating t, since all classes at
each prime move by the same residue. The table comparison
in [One Sign §6](paired-intact-one-sign.md) still uses
$O(B)$ labels and hence has the same error bound. Freezing
the size factors on the stated coarse cell costs a power
saving. This proves the claimed form.

On each full cell and fixed old residue, the residue modulo
p is uniform with error $O(\Pi_+ X^{-.2})$ by counting.
The partial cells at the ends of I together have negligible
mass. Thus writing $\bar b$ for the mean of b, we get
$$
 \begin{aligned}
     |R_a(O)-\bar b|&\le m^{-1+o(1)},\\
     |R_a(F)-M_q(\tau)\bar b|&\le
                8\pi a\eta_-+2\pi H+m^{-1+o(1)}
 \end{aligned}
$$
by (7). This gives (9) by $1-|M_q|\ge D_q/2$.
