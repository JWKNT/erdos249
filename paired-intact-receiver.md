# A comparison using the two incident edges of a row

This is a lemma for the [original odd pairing](paired-disjoint.md).
We use the full length $N$ at every start. All comparisons are
at frequency one. The lemma allows both incident edges at a
vertex to have large errors. The special case with at least
one small edge at every vertex is useful first.

## 1. Setting and statement

Use the notation of [the simultaneous proof §§1–3](paired-intact-simultaneous.md).
In particular $M=m^3$, $D=NM$, $h_0=2\Pi$, $h=ph_0$,
$T=Dh_0$ and $B=\ln m$. Use a set $\mathcal P$ of legal
primes in a band $[P_0,1.01P_0]$ in $[M,2M]$, of cardinality
$\asymp M/\ln M$, satisfying the imaginary estimate (1) there.
Work inside one tile of $m^4T$ starts with the common model of
[the angular proof](paired-intact-angular.md). Use its notation
$$
 U(t)=z(t)/Z^*(t),\qquad x_p(t)=U(t+h)/U(t),\qquad
 w_p(t)=w(t+h)\overline{w(t)},\qquad
 W_p(t)=\mathbb E_{N\le r<2N}w_p(t+2rh).
$$
Thus $x_p(t+1)=x_p(t)^2$ and the reference parity $\Xi$
is periodic with period $2h_0$. We assume at most
$X^{\gamma+o(1)}$ events $|1-x_p|>.1$ per prime on the
controlled interior, where $\gamma=.1/\ln 2$. Assume also
at most $X^{\gamma+o(1)}$ successes per prime on the tile,
where a success means that both $C_i^{o,p}-C_i^p$ are at
least $2^{-h_0}$. It suffices to bound this count at these
primes. A bound at smaller relative thresholds also works.
Alternatively, for a fixed $\eta>0$ we may allow $X^{.8-\eta}$
successes on the tile per prime if at each tested time for
that prime at most $X^{.65-\eta+o(1)}$ occur in the two
short source intervals in §2.

Write $t_j=z_0+jh_0$ and take integer spatial indices in
$[a,b]$ of length $\asymp D$ and at least $100D$.
All shifts used below, including $10D$ extra spatial sites
on each side, are in the controlled interior. Let
$$
 x_p(t_j)=e(a_{p,j}),\quad |a_{p,j}|<.016,\qquad
 l_{p,j}(t)=|1-x_p(t_j+t)|,\quad
 d_{p,j}(t)=\min(1,2^t|a_{p,j}|).
$$
Assume that in the strips of width $W=DX^{-.15}$ next to
both ends all lifts have size below $X^{-5}$, and that
$$
 A=\sum_{p\in\mathcal P}\sum_{a\le j\le b}|a_{p,j}|
                    \ge m^{-O(1)} .
$$
Fix $b_1=.58$, $t_0=\lfloor .19m\rfloor$ and
$\sigma=-\log_2 b_1$. We will use
$\gamma-.19\sigma<-.005$.

**Lemma.** Under these assumptions the following properties
cannot hold together on an unbounded sequence. Partition
$[a,b]$ into intervals $I$ of length $L=m^{C_1}$, with
$C_1\ge300$ a fixed integer. Here $L$ denotes a block size
only. Write $cI$ for concentric enlargement by factor $c$.
Use only blocks with some $|a_{p,j}|\ge X^{-5}$ in $20I$
inside the array, taking the endpoint strips to have strictly
smaller lifts. Those blocks, including their enlargements,
are away from the ends. At each time $0\le t\le t_0$ we may
except some of them at total cost
$$
     \sum_t b_1^t L\,\#\{\text{blocks excepted at }t\}
                   =o(A/|\mathcal P|).                       \tag{1}
$$

The two properties required on the remaining blocks at $t$
are as follows.

1. For each prime $p$ there are unit values $c_{p,j}$,
   periodic of period $2p$ in $j$, such that at all but
   $\varepsilon L$ vertices $j\in I$ at least one of
   $x_p(t_{j-p}+t),x_p(t_j+t)$ differs from $c_{p,j}$
   by $o(1)$.
2. On $5I$ and $9I$ use any residue of $j$ modulo $2p$.
   If at some such $j$ both $d_{p,j}(t),d_{p,j+p}(t)$
   exceed $\theta$, then on at least half the sites of
   that residue in the indicated interval their maximum
   exceeds $\theta/10$.

We suppose the construction is available for arbitrarily
small fixed $\varepsilon>0$ and any fixed positive thresholds
$\theta<1$ needed in property 2. A finite list of thresholds
suffices and $C_1$ may be chosen after the tolerances. The
implicit constants in the prime density and the spatial
length are fixed first. In particular if the minimum of
the two incident $d$'s is uniformly $o(1)$, both properties
hold with $c_{p,j}=1$ and no exceptions.

## 2. Testing all rows from earlier starts

Use $q=2Np$ and $d=\lfloor W/2\rfloor$. Give the source
indices the following weights with $C=1000$,
$$
 B_p(j)=C\mathbf1_{[a-q,b-2q)}(j)+
 \frac qd\left(\mathbf1_{[a-q,a-q+d)}(j)
        +\mathbf1_{[b-2q-d,b-2q)}(j)\right).
$$
Its total mass is $O(D)$. Every receiving index lies in $[a,b]$.
The continuous receiver weight
$V_p(j)=q^{-1}\int_q^{2q}B_p(j-u)\,du$ depends on
$x=\min(j-a,b-j)$ there as
$$
 V_p(j)=C\min(1,x/q)+
      d^{-1}|[0,d]\cap[x-q,x]|.
$$
In particular $V_p\ge1$ for $x\ge d$, even next to either pad.
Write $V=V_{P_0}$ at the lower end of the prime band, with
$q_0=2NP_0$. For $x\le q_0$ the second term is common, and the
first terms differ by at most a ratio $1.01$. For $x>q_0$ the
first terms are all between $C/1.01$ and $C$ and the additional
term is between zero and one. Thus $V/1.012\le V_p\le1.012V$.
In fact for $x>q_0$, $V_p\le V+1$, and for $x\le q_0$,
$V_p\le V$. Hence everywhere on $x\ge d$,
$$
                  V/1.012\le V_p\le1.001V .                   \tag{2}
$$
The variation of $V$ over any polynomial in $m$ consecutive
sites is $o(1)$. For $x<d$ and in any polynomial enlargement
of those end strips, the chords at the times under consideration
are $O(2^{t_0}X^{-5})$.

At each $t$ keep sources $t_j+t$ satisfying $H_p=1$ and
$|T_i|\le m^{-1/2}$ for both references as in §2 of the
simultaneous proof. Delete successes and sources where either
reference chord exceeds $X^{-5}$. For each retained source,
at least one gain is below $2^{-h_0}$. Therefore
$$
     \mathbb E_r R_p(t_j+t+2rh)
         \le o(1)\mathbb E_r l_p(t_j+t+2rh)+O(X^{-5}),
     \qquad R_p=\Re[w_p(1-x_p)],\quad l_p=|1-x_p|.
$$
Indeed use (5) of §3 there locally. The rotated reference
giving the small gain has direction $1+o(1)$ since the
remote mean divided by its model phase is $\rho+o(1)$.
This last fact also follows directly by sparsity. Only
$X^{\gamma+o(1)}$ rows have a chord over $X^{-5}$ by
doubling through the next $10m$ starts. The choice of
$H_p$ makes the parity sine term nonpositive in the
upper estimate for $C_i^p-C_i^{o,p}$.

Multiply this inequality by $B_p(j)$ and collect each
receiving site by summing over its possible source rows.
In the reverse selection (10) of
[the simultaneous proof](paired-intact-simultaneous.md)
the coefficient is $(\kappa+o(1))V_p$ uniformly at $x\ge d$.
Indeed the three interval weights reduce to interval sums in
$r$. Discard any partial intersection shorter than $NX^{-.15}/m^7$
at additive cost $O(m^{-7})$ after the maximum weight
$O(X^{.15})$. On all longer intervals the CRT estimate (3)
there applies since the lengths are $X^{.65+o(1)}$ or larger. Replacing the original length in its proof by
this power of $X$ leaves the CRT and tail errors negligible.
The Riemann error is $O(X^{.15}/N)$. Removing successes and
source chords above $X^{-5}$ costs at most
$X^{.15+\gamma+o(1)}/N$ on any individual row list. These arguments
also bound the coefficient above by $O(1)$ on the end strips.

The same conclusion holds if we instead bound the number
of successes on the tile per prime by $X^{.8-\eta}$ and
their count on the two end packets in $B_p$, at each time
and prime, by $X^{.65-\eta+o(1)}$, with fixed $\eta>0$.
Indeed the flat part loses $O(X^{-\eta})$ and the raised
parts lose $X^{.15+.65-\eta+o(1)}/N=o(1)$.

Use the brackets
$$
 \langle F\rangle=\sum_{t=0}^{t_0} b_1^t
       \sum_{a\le j\le b} V(j)\mathbb E_{p\in\mathcal P} F_{p,j}(t),
 \qquad \mathcal Q=\langle l\rangle\gg A/|\mathcal P|
$$
by time zero and the empty end strips. The last fixed number
of times and one further time cost
$O(X^{\gamma-.19\sigma+o(1)})=o(\mathcal Q)$ even for chords
of size up to two, using sparsity above $X^{-5}$ and the
trivial estimate below that threshold. More explicitly one
bounds the sum of the chords, or of functions dominated by
a constant times the chord. The source error $O(DX^{-5})$
is also negligible.

Write $u_j=|1-w(t_j+t)|$, and put $J(j,p)=l_{p,j}(t)+l_{p,j-p}(t)$,
taking zero outside the array for the latter edge.
We have
$$
 R_p(t_j+t)\ge l_{p,j}(t)^2/2-(u_j+u_{j+p})l_{p,j}(t).
$$
Thus by (2) and the reverse coefficients just calculated,
$$
    \langle l^2/2\rangle
       \le 1.012\cdot1.001\langle u_j J(j,p)\rangle
                              +o(\mathcal Q).                \tag{3}
$$
Here translating the second endpoint costs $o(\mathcal Q)$
by the slow variation of $V$ off the end strips. We will
prove
$$
 \langle u_j J(j,p)\rangle
     \le (2\mu_*\,4/\pi+o(1))\mathcal Q,
                 \qquad \mu_*=1/(16\ln2).                    \tag{4}
$$

## 3. Local Fourier estimate with a periodic multiplier

Fix a spatial block $I$ of length $L$ at a fixed $t$.
Write $U_j=U(t_j+t)$. For any choice of $2p$-periodic
unit coefficients $c_{p,j}$ and arbitrary unit sequences
$U_j$ we have
$$
 \begin{aligned}
 B(j,p)&=|1-c_{p,j}|+|1-\bar c_{p,j}U_{j+p}\bar U_{j-p}|,\\
 \mathbb E_{j\in I,p\in\mathcal P}u_j B(j,p)
  &\le(\mu_*4/\pi)\mathbb E_{j,p}B(j,p)+o(1).                  \tag{5}
 \end{aligned}
$$

Use §4 of [the simultaneous proof](paired-intact-simultaneous.md),
using the chord without clipping. This function is still even,
subadditive and Lipschitz. Its mean on a circle is $4/\pi$
and the larger supremum costs only an absolute factor in the
error estimates.
The same estimate $u_j\le H(j)+r(j)$ with nonnegative
$\mathbb E_I r=o(1)$ holds on this longer interval, since the
freezing cost is still exponentially small and residue rounding
only improves. The mean of $H$ is $\mu_*4/\pi+o(1)$. Write
$B_0=H-\mu$ for its centered periodic expansion, with
$\mu$ the exact model mean. It is a sum of mean-zero functions
$b_q(j)$ of $j\bmod q$ over primes $m/10<q\le m^{1+o(1)}$.
Each has supremum $O(1)$ and mean absolute value $m^{-1+o(1)}$
because a prime can hit at most one active slot on each of the
two sides, each with $O(\sqrt{\ln m})$ possible slots.
All fixed moments through order 128 of $B_0$ on $I$ and fixed
translates are $m^{o(1)}$, by expanding and using CRT.
In particular the second moment is $O(1)$ since the sum of
hit intensities is bounded. Terms of a fixed order $s\le128$
in these averages can be transferred to independent prime
records with total error $O(m^{2s+o(1)}/L)$ by expanding
the prime choices and using a period at most $m^{s+o(1)}$.

By uniform polynomial approximation on the circles, it suffices
to prove, for $|f|,|g|,|C|\le1$, $C(p,j+2p)=C(p,j)$,
$$
                 \mathbb E_{p,j} C(p,j)B_0(j)f(j-p)g(j+p)
                                     =o(1).                   \tag{6}
$$
Average the product after $C$ over shifts $j\mapsto j+2ip$,
$1\le i\le K$, $K$ fixed. Boundary errors are $o(1)$.
Cauchy over $(p,j)$ removes $C$. The diagonal after squaring
costs $O(1/K)$. Each off-diagonal, after translating, has form
$$
 \mathbb E_{p,j} B_0(j) B_0(j+2dp)
       \prod_{a\in\{-1,1,2d-1,2d+1\}} f_a(j+ap)                \tag{7}
$$
with fixed $d\ge1$ and bounded $f_a$. Merge repeated forms.
It suffices to show a power saving in $m$ here before letting
$K$ grow.

Remove the prime restriction by Cauchy in $p$ at loss
$O((\ln m)^{1/2})$ in the original mean, using
$|\mathcal P|\gg M/\ln m$. More explicitly, first average
the entire integrand over a shift $j\mapsto j+h$,
$1\le h\le m^2$, preserving the prime weight. Then apply
Cauchy in $(p,j)$ with $p$ uniform on $[M,2M]$, removing
that weight at the stated cost. The new expression is a
mean over two independent shifts $h,h'$ of a product of
two origin factors $B_0(j+h),B_0(j+h')$ and translated
factors at the nonzero slopes $a$ in (7), including $2d$.

For each distinct nonzero slope $a$ in turn, average the
remaining factors after replacing $(j,p)$ by $(j-a v,p+v)$,
$1\le v\le m^2$. The factors at slope $a$ are unchanged.
Remove them by Cauchy in all variables except $v$, paying
only $m^{o(1)}$ in the second moment. Indeed any removed
unbounded factors are translates of $B_0$ and their number
before a squaring is at most 32. Hölder with the moment
bounds suffices. The remaining expression has two copies
with independent $v,v'$. At each such step the change of
averaging domain costs $O(m^{-1+o(1)})$. For the $p$ ends
use Hölder in $j$ at every fixed $p$ and shifts, giving
$m^{o(1)}$ on each of the $O_K(m^2)$ deleted rows.
For the $j$ ends the trivial bound $|B_0|\le m^{1+o(1)}$
suffices since $L\ge m^{300}$. All functions may be extended
to the indicated translates by the same formulas.

After at most five such steps the remaining expression is the
average of at most 64 factors $B_0(j+e)$, with $e$ all the
sums formed by taking $h$ or $h'$ and one of $-a v,-a v'$
at each slope. Distinct $e$'s here mean distinct linear forms
in the independent shifts. For fixed shifts average in $j$
and expand by primes. A prime appearing once gives zero
in the model. For each partition with all multiplicities
at least two bound every distinct prime group but one by
$m^{-1+o(1)}$ in absolute model mean, uniformly in the
shifts. The remaining group costs $m^{-2+o(1)}$ after
averaging the shifts. Indeed take two different forms in
that group. Their difference has a fixed nonzero coefficient
of an independent uniform shift and hence point probabilities
$\ll 1/q$ modulo $q$. Average the absolute value of the two
factors first in $j\bmod q$, then over this difference,
and use the sup bound for any further factors. Summing the
prime choices gives $O(m^{-1+o(1)})$, and the CRT rounding
error is smaller. The finite number of Cauchy inequalities
therefore gives a fixed power saving in (7), even allowing
the logarithmic cost. This proves (6) and (5).

## 4. Charging a block to earlier times

For an interval $J$ let
$$
          D_t(J)=\sum_{j\in J}\mathbb E_{p\in\mathcal P} d_{p,j}(t).
$$
If some vertex $j\in 3I$ has both incident $d$'s exceeding
a fixed $\delta>0$ for some $p$, we claim
$$
                        D_t(9I)\gg_\delta L .                 \tag{8}
$$
Here $cI$ denotes concentric enlargement by a factor $c$.
We need only blocks whose fixed enlargements fit. We give details
because the existence of just one active residue class modulo
$2p$ does not by itself prove (8).

Apply property 2 on $5I$ to get $\gg L/M$ active edges $(i,i+p)$
with $d_{p,i}(t)>\delta/10$. Their initial vertices belong
to at most two residues modulo $2p$. For each such edge
some ordinary time $t_i\le t$ has
$l_{p,i}(t_i)\gg\delta$. Indeed use the first doubling
reaching a small fixed multiple of $\delta$ in raw magnitude,
starting at $|a_{p,i}|<.016$. Suppose $D_t(9I)=o_\delta(L)$
on a subsequence. Fix $\eta>0$ sufficiently small compared
with $\delta$. For each prime $q$ flag the residues modulo
$2q$ on which at some vertex of $7I$ both incident
$d$'s exceed $\eta$. Index the residues by the vertex itself.
By property 2 applied on $9I$, the average over $q$ of the fraction
of flagged residues is $o_\delta(1)$. In fact each such
residue forces $\gg L/M$ edges with $d>\eta/10$ on $9I$
or within $2M$ of it, with bounded multiplicity for that $q$.
The $O(M)$ end cost is negligible.

Choose $i$ uniformly among the active edges above, and $q,r$
independently in $\mathcal P$, excluding $p$ at negligible cost.
At either endpoint $x=i,i+p$, the chance of meeting a flagged
$q$ residue at $x$, or a flagged $r$ residue at $x\pm q$,
is $o_\delta(1)$. To check this, hold $q,r$ fixed. The two
full progressions of possible $i$'s, of spacing $2p$, traverse
all residues of the appropriate parity modulo $2q$ or $2r$
with multiplicity $O(L/M^2)$ per residue, since the primes
differ from $p$. Restriction to the active $i$'s costs only
a constant in the upper bound. Then average the flagged
fractions.

Thus for a proportion $1-o_\delta(1)$ of these $i$, a positive
proportion of pairs of primes permit two successive moves
from **each** endpoint, by $\pm q$ then $\pm r$, along edges of
$d\le\eta$. At time $t_i$ both moves therefore change the unit
value $U$ by at most $2\pi\eta$ each. The two-prime collision
bound gives $\gg M$ distinct final positions at each endpoint,
hence $\gg M^2$ pairs within the fixed enlargement differing
by $\gg\delta$ at that same time. Apply the tapered Parseval
argument (8) of [the simultaneous proof §6](paired-intact-simultaneous.md)
to obtain
$$
      \sum_{|j-i|\le C_\delta M}\mathbb E_q l_{q,j}(t_i)
                                            \gg_\delta M .
$$
Since $l_{q,j}(t_i)\le 2\pi d_{q,j}(t)$, summing this over
the good $i$ contradicts the supposition. The overlap is
bounded in terms of $\delta$ by the two progressions above.
This proves (8).

With the brackets of §2,
$$
       \sum_{t=0}^{t_0} b_1^t\sum_j V(j)\mathbb E_p
                       d_{p,j}(t)\ll\mathcal Q .              \tag{9}
$$
Indeed before $2^t |a_j|$ reaches $1/8$ the terms are
comparable. The first crossing has chord bounded below and
pays the whole later geometric tail. This also covers a
vanishing lift. By the empty pads all relevant active blocks
are far inside $[a,b]$ and have $1\le V\le1001$ on fixed
enlargements. Thus by (8)–(9) the total weight of blocks
with such a pair, counting **all their sites**, is
$O_\delta(\mathcal Q)$.

## 5. The comparison

For (4) charge the exceptional blocks trivially by (1).
On a block with no retained lift in $20I$, every incident
chord costs $O(2^{t_0}X^{-5})$. Even summing over the whole
spatial interval that error is negligible. Any incomplete
final block lies in an empty end strip.

On the other blocks at each time proceed as follows. Fix
$\theta>0$ small and next $\delta>0$ sufficiently small in
terms of $\theta$.

* For a block meeting the hypothesis of (8), use property 1. There is a $2p$-periodic
  choice $c_{p,j}$ such that one of $x_p$ on the two incident
  edges is within $o(1)$ of $c_{p,j}$ at time $t$, apart
  from $O(\varepsilon L)$ sites per prime. Their product is
  $U_{j+p}\bar U_{j-p}$, so $J(j,p)$ differs from $B(j,p)$
  in §3 by $o(1)$ there, and by $O(1)$ on the exception.
  Thus (5) gives the desired comparison on this block at
  additive cost $O(\varepsilon)+o(1)$ per site since
  $u_j\le2$. The total cost is
  $O_\delta(\varepsilon)\mathcal Q+o_\delta(\mathcal Q)$.
* On any other block, subdivide into $M$-site intervals.
  There is no incomplete piece if $L$ is a power of $m$
  with integral exponent at least 300. At each vertex on
  the required enlargements one incident chord is at most
  $2\pi\delta$. If some incident chord exceeds $\theta$,
  the two moves and tapered Parseval estimate at the **current**
  time give cost $\gg_\theta M$ in $\sum\mathbb E_p l_{p,j}(t)$
  nearby, exactly as in §6 of the simultaneous proof. This
  requires only $8\pi\delta<\theta/2$. These active intervals
  have total weight $O_\theta(\mathcal Q)$ independent of
  $\delta$. There $J$ differs from
  $|U_{j+p}-U_{j-p}|$ by $O(\delta)$, so the original
  short-interval estimate gives cost
  $O_\theta(\delta)\mathcal Q+o_\theta(\mathcal Q)$.
  The inactive contribution is
  $O(\theta^{1+\log_2 b_1})\mathcal Q+o_\theta(\mathcal Q)$
  by advancing a chord of size at most $\theta$ by
  $k_0=\lfloor\log_2(1/(4\theta))\rfloor$ times, increasing
  its size by a factor $\gg2^{k_0}$ and decreasing its
  weight by $b_1^{k_0}$. The last $k_0$ times are negligible.

Take the limit for fixed tolerances and then successively
$\varepsilon,\delta,\theta$ to zero. This proves the required
estimate (4), since $\langle J\rangle=2\mathcal Q+o(\mathcal Q)$.
Only property 2 on the blocks in use at that time entered
the proof. The earlier times in the proof of (8) contribute
to (9) whether or not their blocks are exceptional.

By (3) and (4) we obtain
$$
  \langle l^2/2\rangle
   \le (1.012\cdot1.001\cdot2\mu_*4/\pi+o(1))\mathcal Q
                                 <.234\mathcal Q .
$$

## 6. A potential for the doubling map

For the opposite bound put $\alpha=.235$, $b_1=.58$ and
$$
 K(t)=\sum_{n\ge1}b_1^{-n}
       \left(\alpha \sin(t/2^n)-\sin^2(t/2^n)\right).
$$
On $0\le t\le\pi/2$, $K(t)\ge0$ since
$$
 K(t)\ge\frac{\alpha t}{2b_1-1}-\frac{t^2}{4b_1-1}
                           -\frac{\alpha t^3}{6(8b_1-1)} .
$$
For $0\le x\le\pi/2$, one has
$K(\pi/2+x)\le K(\pi/2-x)$. Indeed the difference of the
positive sine terms is at most
$\alpha x(2/(2b_1-1)-(1-1/\sqrt2)/b_1)\le2.82x$.
The difference in the subtracted squares is at least
$$
  \sum_{n=1}^6 b_1^{-n}\sin(\pi/2^n)\sin(2x/2^n)
       \ge (2x/\pi)\sum_{n=1}^6 b_1^{-n}\sin^2(\pi/2^n)
       >2.86x
$$
for positive $x$, by concavity. Therefore
$$
 \sin^2\phi-\alpha \sin\phi\ge
 K(\phi)-b_1 K(\min(2\phi,\pi-2\phi)),\quad
                    0\le\phi\le\pi/2 .
$$
This follows by the recurrence with $2\phi$, then the
comparison just proved. Taking $\phi=\arcsin(l_{p,j}(t)/2)$ and
telescoping gives $\langle l^2/2\rangle\ge .235\mathcal Q-
o(\mathcal Q)$, since $K(\phi)=O(l_p)$ controls the terminal
strip. This contradicts §5 and proves the lemma.
