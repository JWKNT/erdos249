# Predicting the two parts of an actual row requires linearly many bits

Fix a legal gap, step and **one prescribed row** of
[the original odd pairing](paired-disjoint.md). Both references
use this row. Put
$$
 A_i=D_L^t(2r)-D_m^t(i),\qquad Y_i=D_\infty^t(2r)-D_\infty^t(i),
 \qquad U_i=A_i-Y_i .
$$
These are the actual angle, complete lift and omitted angle in
turns. The statistic is the ordinary first harmonic. Use
subscripts $\le D$ and $>D$ to split each reading by the
proper divisor $d$. Every coefficient, slot, sign and cofactor
test is unchanged.

## 1. A bound for simultaneous prediction

Take $t$ uniform in any scan interval of length at least
$X^\epsilon$ for fixed $0<\epsilon<1$. One fixed class modulo
12 is also allowed. Fix $0<\delta<1/4$, $0<\eta<1$. Put
$$
             J=\lfloor c\sqrt m\rfloor,\qquad D_j=2^j,
                    \qquad J\le j\le2J .
$$
Here $c>0$ is sufficiently small depending on $\min(\epsilon,.79)$.
For each $j$ consider the **eight** turns
$$
  A_{i,\le D_j},\quad Y_{i,\le D_j},\quad
  A_{i,>D_j},\quad Y_{i,>D_j}\qquad (i=0,1).                  \tag{1}
$$
A prediction assigns a separate list of at most $2^{(1-2\delta)j}$
arcs of radius $2^{-(1-\delta)j}$ to each turn. It scores
at $j$ if **any** list contains its assigned turn.

**Theorem.** There exist $\kappa,c_1>0$, a positive integer
$b$ and a constant $C$ such that even a family of
$2^{\kappa m}$ prediction rules satisfies
$$
 \Pr_t\big\{\text{some rule scores at at least }\eta J
                     \text{ levels}\big\}\le e^{-c_1 J}.       \tag{2}
$$
The rule can be selected with full knowledge of $t$. Within
each rule, the lists at $j$ can be arbitrary functions of
the following data, supplied without charge.

* Use the first $N_0=20J$ slots at each distinct column of
  the two readings, so the arguments have the form
  $t+uh+vG+n$ with
  $u=0,1,2,2r,2r+1$, $v=0,1$ and $1\le n\le N_0$.
  Supply all valuations at primes through $D_j/m^C$, capped at
  $\lfloor\log_p D_{2J}\rfloor+1$ for prime $p$.
* At these slots supply all individual indicators of eligible
  proper divisors $d\le D_{j-b}$, where $D_l=2^l$ also for
  $l<J$. Thus even the full record of which terms occurred
  at slightly earlier cutoffs can be used.
* Supply the first $4J$ binary places of each **unsplit**
  turn $A_i,Y_i,U_i$ modulo one. More generally any common
  message of $o(m)$ bits about the entire trial is allowed.
  A message is common in that the same bits are available
  at every level. The two preceding records can grow with $j$.

Consequently, an extra message that enables this many
successful levels with probability bounded away from zero
has Shannon entropy $\gg m$ in bits. Indeed (2) applies to
all message values of probability at least $2^{-\kappa m}$,
and all smaller probabilities cost at least $\kappa m$ bits
of information when realized.

For example, take the centers at the **true omissions**.
For all but $\exp(-\Omega(\sqrt m))$ of the starts, at all
but $\eta J$ of the levels both actual large-divisor phases
differ from their own omitted phases and from the unsplit
omitted phases by at least $\frac12 2^{-(1-\delta)j}$ in
circular distance. The first difference is $Y_{i,>D_j}$
and uses a center at zero. The second uses the supplied bits
of $U_i$. This conclusion holds for the small-divisor phases
as well. All four estimates per reference are simultaneous.

All estimates are uniform in the prime and row. Thus on
averaging over all $N$ rows, one can also select a common
level for a prescribed positive tolerance on the fraction
of exceptional start-row pairs. These results concern the
two contributions separately. They allow the exact relation
$Y_{i,>D_j}=-Y_{i,\le D_j}$ modulo one at every level.
A bound for the recombined phase remains open.

The proof changes the residue of a prime $q$ whose first
eligible divisor enters between two successive tested
cutoffs. Keeping the earlier records fixed permits us to
repeat this operation at order $\sqrt m$ cutoffs, with
order $\sqrt m$ bits of uncertainty at each.

## 2. Coupling all the short records

Consider every prime through $D_{2J}$ and give it modulus $p^{\lfloor\log_p D_{2J}\rfloor+1}\le D_{2J}^2$. For the first $N_0$ slots at the ten columns, couple their entire capped valuation record with that of independent uniform residues of the start at these moduli. In a fixed class modulo 12 use the uniform residues **conditional on that class** at 2 and 3. The total variation error is $\exp(-\Omega(J))$.

Here are details of the truncation by prime ranges. Partition the primes into blocks $2^{u/2}<p\le2^u$ for $u=2J,J,J/2,\ldots$ down to $1\le u<2$. Put $R=\lceil C_* J\rceil$ with $C_*$ a sufficiently large absolute constant.

For a precise expansion, the coordinate record for a prime is a vector of capped slot valuations. Its cap at level $a$ is determined by the start modulo $p^a$. The test of that record is the test at level zero plus the sum of consecutive differences between levels $a-1$ and $a$ up to the final cap. The level-$a$ difference has norm at most two and vanishes unless some slot hits $p^a$. Take the product expansion over primes, keeping the mixed differences for which each block has sum of levels at most $R$. This cap on the **sum** of levels avoids any independent deletion of high powers.

Order primes within the block. For each coordinate take the untruncated sum of level differences until the first selected level taking the total above $R$, then leave all later coordinates exact. Sum over levels of this last prime exceeding the remaining budget by telescoping, giving norm at most two and requiring a hit at least at the first level $h$ beyond the budget. Thus the norm of the block error is at most
$$
 E_u=\sum_{\substack{(a_p)\ge0\\\sum_{p\ {\rm in\ block}} a_p=R+1}}
       2^{\#\{p:a_p>0\}}\prod_{p:a_p>0}
          \mathbf1_{\{\text{a slot hits }p^{a_p}\}},
$$
with terms beyond the final cap omitted. Indeed the largest chosen prime in the fixed ordering is the crossing coordinate. Expanding the block truncations around the exact operators, the total error is at most $\prod_u(1+E_u)-1$.

In the independent model, using $z=3/2$,
$$
 \mathbb E E_u\le z^{-R-1}
       \prod_{p\ \text{in block}}
       \left(1+2\sum_{a\ge1} z^a\min(1,120N_0/p^a)\right)
     \le z^{-R-1}\exp(O(J)).
$$
Here the factor 12 covers a fixed class. The sum over $p$ of $(z/p)/(1-z/p)$ is bounded in each block by the reciprocal prime estimate. Thus the expected total error is exponentially small in $J$ for the chosen $C_*$.

For both the retained mixed differences and the positive error majorant, each term involves residue conditions of total modulus at most $\prod_u 2^{u(R+1)}=\exp(O(C_*J^2))$. The number of terms, including all residue choices and norm factors, is at most $\exp(O(C_*J^2))$ as well, by encoding each level vector by a nondecreasing list of at most $R+1$ primes with repetitions in its block and using $\sum_u u\le4J$. The CRT rounding discrepancy per residue class is $O(X^{-\epsilon})$. Taking $c$ sufficiently small proves the claimed coupling for the actual scan, uniformly over bounded tests.

The first $N_0$ slots determine both low comparisons up to $O(D_{2J}^2 2^{-N_0})$ since the sum of all potentially used weights per vertex is $O(D_{2J}^2)$. They are all proper at these cutoffs. The cofactor conditions are determined since $P=m/10<D_J$ and all the necessary extra valuations have been supplied.

Write $Z_{i,j}$ for the low reading truncated after these
slots. Both lengths $L,m$ exceed $N_0$, so it is common to
the actual and complete comparisons, to error $O(2^{-16J})$.
It is a sum of signed terms $\pm2^{-n}\varphi(d)$ for eligible
$d\le D_j$ at the indicated slots. Distinctness of all ten
lists follows from legality of the step as in the
[disjointness proof §1](paired-disjoint.md).

We can absorb the common message into the choice of a rule,
increasing the family size by $2^{o(m)}$. In particular we
do this with the six full readings rounded to $4J$ bits.
A hit in (1) now implies a hit by $Z_{i,j}$ in one of at
most $4\cdot2^{(1-2\delta)j}$ arcs of radius
$2\cdot2^{-(1-\delta)j}$ for that reference. For the high
readings reflect and translate each arc using the supplied
approximation to $A_i$ or $Y_i$. All centers are now functions
only of the rule and the first two records of §1. The union
event over the enlarged family depends exclusively on the
coupled records. We estimate it in the independent model
**before** paying the total variation error once.

## 3. Primes first entering a short range of cutoffs

Use the column $t+2rh+n$ common to both references. Write
$a_n$ for the full part at primes $p\le P$ of the argument
at slot $n$ in this column. We may extend the model residues
to all prime powers to define $a_n$. For a constant $C_0$
depending on $\delta$, with probability
$1-\exp(-\Omega(J))$, at every level $j$ at least
$\delta j/10$ positions satisfy
$$
 (1-\delta/2)j\le n\le(1-\delta/4)j,\qquad a_n\le m^{C_0}.     \tag{3}
$$
These tests are determined by the capped records.

Indeed put $F=\sum_{n=1}^{2J}\ln a_n$. At each prime let
$u=\lfloor\log_p(2J)\rfloor$. The powers through $p^u$
contribute in total $O(J\ln m)$ by counting at most
$2J/p^l+1$ hits at $p^l$ and using
$\sum_{p\le 2J}(\ln p)/p\ll\ln J$. All powers above $p^u$
at that prime can hit only one position. The chance of a
hit at $p^{u+s}$ for $s\ge1$ is at most $24J/p^{u+s}$.
Hence with $\lambda=1/\ln m$, the exponential moment of
the extra contribution at this prime is bounded by
$$
     1+\frac{24J(p^\lambda-1)}{p^{u+1}(1-p^{\lambda-1})}.
$$
Since $\sum_{p\le P}(p^\lambda-1)/p\ll1$, independence
gives $\mathbb E\exp(\lambda F)\le\exp(O(J))$.
A failure of the count in (3) forces
$F\ge C_0(\delta/8)J\ln m$ for large $m$, proving the assertion.

Fix a large integer $b$, independent of $m$, and use
$C=C_0+1$. Write $\mathcal R_j$ for the first record in §1
and $\mathcal F_j$ for this record together with all
eligible divisor indicators up to $D_j$ in the first $N_0$
slots. These are increasing fields, defined also down to
$j=J-b$. The predictor sees $\mathcal R_j\vee\mathcal F_{j-b}$
after fixing the common message.

For $D=D_j$ and a slot in (3), take primes
$$
                2^{-b}D/a_n<q\le D/a_n,                      \tag{4}
$$
excluding divisors of any nonzero difference among the
$10N_0$ labels. There are only $m^{O(1)}$ exclusions by the
size of the differences. For large $m$ all primes in (4)
exceed $D/m^C$. Each remaining prime can hit only one label.
Call level $j$ active when there is a hit at some slot (3)
by one of its designated primes. This is determined by
$\mathcal F_j$, via the presence of the divisor $a_n q$.

Given just the records at primes $p\le P$ satisfying the count in (3),
inactivity on a set $T$ of levels in one residue class
modulo $b$ has probability $\le\exp(-c_\delta b |T|)$.
Indeed each slot gets reciprocal weight $\gg b/j$ by
prime counts on the $b$ dyadic intervals in (4). No pair
$(q,n)$ repeats in the class since $a_n q$ lies in just
one band. Different slots requested of a common prime are
mutually exclusive, and the primes are independent. Thus,
choosing $b$ sufficiently large in terms of $\delta,\eta$,
$$
     \Pr(\#\{\text{inactive levels}\}>\eta J/2)
                       \le\exp(-\Omega(J)).                   \tag{5}
$$
Some class would have at least $\eta J/(2b)$ such levels,
and each class has at most $2^{J/b+2}$ subsets. This estimate
includes the exceptional probability for (3).

## 4. Removing a single hit

For any arc of radius $2D^{-(1-\delta)}$ specified by
$\mathcal R_j\vee\mathcal F_{j-b}$, and either reference,
$$
 \Pr\{j\text{ active and } Z_{i,j}\text{ in the arc}
             \mid\mathcal R_j\vee\mathcal F_{j-b}\}
                 \le D^{-1+\delta+o(1)}.                     \tag{6}
$$
We prove this on each atom of the conditioning.
Change a witnessing hit by $q$ to no hit at any label.
An eligible divisor through $D$ containing $q$ must be
$q a_n l$ with $l<2^b$, by (4) and the cofactor test.
Every prime of $l$ would exceed $P=m/10$, so $l=1$.
Consequently the change preserves the conditioning and removes
precisely the term
$$
                      \pm 2^{-n}\varphi(a_n)(q-1)              \tag{7}
$$
from each truncated reading. This is where knowing every
earlier eligible divisor still leaves room for a change.

With other primes fixed, the ratio of the hit probability
to that of no hit is
$(1/q)/(1-10N_0/q)\le 2/q$, including all higher digits.
Sum the charges at one common record after removal. At a
fixed $n$, its low turn and target are fixed and
$Q=D/a_n$ is fixed. The reduced modulus in (7) as a
function of $q$ is
$$
       M_n=2^{n-v_2(\varphi(a_n))},\qquad
                     D^{1-\delta}<M_n<Q
$$
by (3). Even counting **all integers** through $Q$, at most
$$
       O\big((1+Q/M_n)(1+M_nD^{-1+\delta})\big)
                                  =O(Q D^{-1+\delta})
$$
put the resulting phase in the arc. Summing the ratios
$2/q\ll_b1/Q$ and then summing over $O(J)$ possible slots
gives (6).

For a fixed rule with its extra bits fixed, the event
that $j$ is active and one of the enlarged lists in §2
contains its truncated reading is $\mathcal F_j$-measurable.
By (6) its conditional probability given $\mathcal F_{j-b}$
is at most $2^{-\delta J/2}$ for large $m$. For any set of
levels in one residue class modulo $b$, successive conditioning
therefore multiplies these upper bounds.

Outside (5), a successful rule must pass this test on a set
of at least $\eta J/(2b)$ levels in one residue class.
Sum over all subsets of levels and all rules and message
values, at cost
$$
      2^{\kappa m+o(m)+J+1-\delta\eta J^2/(4b)}
                      \le 2^{-\Omega(m)}
$$
for sufficiently small $\kappa$. Together with (5) and the
single total variation transfer in §2 this proves (2).

## 5. Fixing the start and using the actual progression of rows

Fix also $0<\xi<1$. On every interval of at least
$C_\xi m/\ln m$ consecutive starts, for **each** start outside
a fraction $\xi$, (2) holds with probability taken over the
original row $N\le r<2N$. One may use any subinterval of
at least $X^\epsilon$ rows when available. The exceptional
set of starts works for all legal gaps and steps. The rules
can depend on the prescribed start, gap and step, hence on
all fixed reference data as well.

On intervals of just $C_\xi\sqrt m$ consecutive starts
the same conclusion holds if the valuation record in §1
is reduced to primes through $D_j^{1-\delta/4}$. Keep
**all** the eligible divisor indicators through $D_{j-b}$
in this version too. In §5 the constants, including $C$ and $C_0$ in the first
version, may depend on $\xi$ as well as $\epsilon,\delta,\eta$. Both interval orders are sharp up
to constant factors for these records.

### Records in the row variable

All reference columns are fixed. At any varying slot
$y+2hr$ and prime $p$, put $u=v_p(2h)$. If $p^u\nmid y$,
the valuation is fixed. Otherwise it is
$$
                  u+v_p(y/p^u+(2h/p^u)r).
$$
The additional valuation at level $l$ tests one residue
class modulo $p^l$. Apply §2 to the additional levels
in the row variable, using independent uniform residues at
the various primes. The size and modulus bounds only improve.
The primes used in (4) exceed $2m^3$, so the varying stride
is invertible there. Exclude the primes dividing differences
between any two varying labels, whose stride is common.
The switch now uses only the four remote columns. The
reference values never change.

The deterministic part of $a_n$ for the column used in
§3 is $a^0(t+n)=(4\Pi,t+n)$ since $2h=4p_*\Pi$.
This does not depend on the gap or on the auxiliary prime.
For any $D_0$ consecutive integers we have
$$
      \sum_x\ln a^0(x)\le\ln(4\Pi)+O(D_0\ln m)
$$
by counting at most $D_0/p^l+1$ hits for each prime
power in $4\Pi$. Thus among $D_0$ consecutive starts the
number with more than $\delta J/40$ slots $1\le n\le2J$
having $\ln a^0(t+n)>V$ is
$$
           \ll_\delta (m+(D_0+2J)\ln m)/V .
$$
Indeed enlarge the interval by $2J$ and count each large
position with multiplicity at most $2J$.

For $D_0\ge C_\xi m/\ln m$ take $V=C_0\ln m/2$.
With $C_\xi$ and $C_0$ sufficiently large this excludes at
most $\xi D_0$ starts. For the others the extra part of
$\sum_{n\le2J}\ln a_n$ has the same exponential moment
bound as in §3. Indeed the added levels at any one prime
use one progression of positions of step $p^u$, of length
at most $2J$. Indexed in that progression the arguments
after division by $p^u$ are consecutive and have uniform
random shift in the model. Consequently (3) holds in
the required quantity with probability
$1-\exp(-\Omega(J))$, increasing $C_0$ if necessary.

For $D_0\ge C_\xi\sqrt m$ take
$V=(\delta J/16)\ln 2$. Now use $a_n\le D_j^{\delta/8}$
in (3) instead of $m^{C_0}$. The same reasoning proves
the required count. In (4) the primes still exceed
$D_j^{1-\delta/4}$. In (7) we still have
$D^{1-\delta}<M_n<Q$ because $Q\ge D^{1-\delta/8}$
and $n$ is in (3). This proves the two row assertions.

### A matching obstruction for short intervals

Fix the gap. Choose $D_0$ consecutive starts beginning at
$t_0$ by the following CRT conditions. For $v=0,1$ and each
$1\le n\le D_0+20J$ make $t_0+vG+n$ divisible by the
product of its own disjoint group of primes in $(P/2,P]$.
Require the products to exceed $m^C$ in the first version,
and $2^{2J}$ in the second. In the first case take
$D_0=\lfloor c' m/\ln m\rfloor$ for sufficiently small
fixed $c'$. In the second take $D_0=J$. This is feasible
since the primes supply $(.05+o(1))m$ logarithmic mass
and the greedy construction needs at most
$$
 2(D_0+20J)(\ln m+\ln(\text{required threshold}))<.04m
$$
on choosing $c',c$ small. The modulus is below
$\exp(.04m)$, so the interval fits in the scan.

Every column at all these starts inherits the divisibilities,
since $\Pi\mid h$. Every eligible divisor contains the
assigned product. For the second version this leaves no
eligible divisor through $D_{2J}$ in the first $N_0$ slots.
For the first, any eligible divisor through $D_j$ factors
as the full $\Pi$-part times an integer below $D_j/m^C$.
Membership is thus determined entirely by the supplied
valuation record, which also detects a $\Pi$-part exceeding
$D_j$. In either case $Z_{i,j}$ is predictable exactly.
With the supplied whole turns this gives a one-arc prediction
at every level, step and row, proving the claimed sharpness.
