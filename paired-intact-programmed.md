# Many starts controlling prescribed individual rows

A single row has weight $1/N$ in the original cosine mean.
We give both signed gains a fixed positive coefficient on
the discrepancy of a prescribed row, at many separated starts.
The prescription may depend on the starting residue. The
count is larger than in [Fixed Count](paired-intact-fixed-count.md)
by a factor $m^{5/2}\exp(\sqrt{\ln m}/8)/\sqrt{\ln m}$,
with a shorter separation and a different discrepancy term.

The main issue is an interval with a few large discrepancies
on each progression. We locate a step prime for which very
few of the large discrepancies can line up. At earlier ordinary
times the corresponding arguments double without wrapping.
Their signed ratios are fixed, so we can choose divisibility
conditions that favor the desired signs of the true omitted
sines. The argument only needs a bound on the weighted sum
of the errors over these sites. For the spacing we start
just after an interval where the mean change over the
primes is small. This leaves only boxes with nonzero index
to be controlled by divisibility.

## 1. The count

Use the retained strict pairs of
[Fixed Linear §§2–6](paired-intact-fixed-linear.md#2-the-constrained-count-in-the-fixed-walk-construction)
and the cells of [Fixed Count §1](paired-intact-fixed-count.md#1-the-trial-and-the-count).
Each bit range $[2^{m-1},2^m)$ is partitioned into $10^5$
consecutive cells with nearly equal numbers of integer scales.
Let $X$ be the first scale in a cell and $x$ any scale in it.
Write
$$
 \begin{gathered}
 B=\ln m,\qquad P=m/10,\qquad \Pi=\prod_{q\le P}q,\qquad
 H=2\Pi,\qquad M=m^3,\qquad Z=m\exp(\sqrt B/4),\\
 N=\lfloor x^{.8}\rfloor,\qquad R=2N-1,\qquad
 L=L_x=\left\lfloor\log_2(x/Z)\right\rfloor,\\
 I=[2.56X,2.63X]\cap\mathbb Z,\qquad
 D_0=M\lfloor X^{.8}\rfloor,\qquad T=D_0H,\\
 n_0=\sqrt{Z/B},\qquad K_0=m^2 n_0,\qquad
                       W_1=\lfloor H/n_0\rfloor .
 \end{gathered}
$$
Products indexed by $q$ run over primes. The legal step
primes for a pair of gap $F$ are $M\le p\le2M$ with
$p\nmid F+j$ for every $|j|\le3m$. Put $h=pH$.
The interval $I$ lies inside the original scan at each
scale in the cell.

Use $\Delta_d f(t)=f(t+d)-f(t)$, $e(z)=\exp(2\pi\mathrm i z)$,
and let $\|z\|$ denote distance to the nearest integer.
The original turns and comparisons are
$$
 \begin{aligned}
 V(a)&=\sum_{\substack{1<d<a,\ d\mid a\\(a/d,\Pi)=1}}\varphi(d),&
 Z_k(t)&=\sum_{j=1}^k2^{-j}\Delta_F V(t+j),&
 D_k(t)&=\Delta_h Z_k(t),\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),&
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),&
 U_{r,i}&=A_{r,i}-Y_{r,i},\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,&
 g_{i,p}(t)&=\mathbb E_r\big[\cos(2\pi U_{r,i}(t))
                                -\cos(2\pi A_{r,i}(t))\big] .
 \end{aligned}
$$
Here $i=0,1$ and $\mathbb E_r$ is uniform on $N\le r\le R$.
We use $k=L,m,\infty$. The dependence on the scale, pair
and step is implicit.

Fix a positive integer $b_0$. As in
[Prescribed §1](paired-intact-prescribed.md#1-the-comparisons),
allow a set of rows $\mathcal L_p(t)$ at each $t\in I$
subject only to
$$
       \#\{(t,a):t\in I,\ a\in\mathcal L_p(t),\ t+2ah=z\}
                              \le b_0\qquad(z\in\mathbb Z).    \tag{1}
$$
For example one may choose up to $b_0$ rows separately on
each class modulo $2h$. All the choices may use the actual
data. Set an empty maximum to zero. Put
$$
    d=\lceil\log_2 N\rceil,\qquad
    C_p(t)=H_0(t)+H_1(t)+
        \max_{a\in\mathcal L_p(t)}\|Y_{a,0}(t)\|
                         +\|Y_{R,0}(t-d)\| .
$$

**Theorem.** Fix $0<\eta,\delta<1$ and $b_0$ as above.
There is $c=c(\eta,\delta,b_0)>0$ such that in arbitrarily
late cells at least a $1-\delta$ proportion of the retained
strict pairs have the following property. For all but at
most an $\eta$ fraction of the pair's legal step primes,
at every integer scale in the cell and for every prescription
(1) with $\mathcal L_p(t)\subset[N,R-1]$, there are at least
$$
                             cK_0 X/T
$$
starts in $I$ at pairwise distances at least $W_1$, each with
$$
             \boxed{\displaystyle
                   g_{i,p}(t)\ge c\, C_p(t)\qquad(i=0,1).}    \tag{2}
$$
On allowing $\mathcal L_p(t)\subset[N,R]$ the same conclusion
holds with count $cK_0$. This second assertion holds in the
same cells for the same pairs and primes. The starts in
either assertion may depend on the scale and prescription.

In particular one may require spacing $H$ and counts
$c' m^2 X/T$ and $c' m^2$, respectively. More generally at
any real spacing $W\ge W_1$ one retains at least a fraction
$W_1/(2W)$ of the counts by retaining the starts of
index $1+j\lceil W/W_1\rceil$, $j\ge0$, in increasing order.

The first count allows the last row read $d$
ordinary starts earlier, together with any fixed number of
the rows immediately before it read at $t$ itself. For each
prescribed $a$ one may include both $\|Y_{a,1}(t)\|$ and
$\mathbb E_r\|Y_{a,0}(t)-Y_{r,0}(t)\|$ after decreasing $c$.
Indeed the second quantity is bounded by
$\|Y_{a,0}\|+H_0$, and the first by this bound plus $H_1$.
The cells include the proportional windows of Fixed Linear.
Both counts permit equality at zero. By the
[exact identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$$
  Y_{r,i}(t)\equiv
       -2^t(2^F-1)(2^h-1)(2^{2rh}-2^{ih})S\pmod1,\qquad
           S=\sum_{a\ge1}2^{-a}\varphi(a),
$$
irrationality of $S$ would give strict positivity at the
counted starts.

## 2. The high cosine model

Suppose the theorem fails. As in Fixed Count §2 choose
$c_m\downarrow0$ slowly enough that in every sufficiently
late cell at least a $\delta$ fraction of the pairs fail
with this coefficient in both the count and (2). For each
of these pairs more than an $\eta$ fraction of its legal
primes each have a failing assertion, scale and prescription.
Fix such witnesses. Within each pair pass to a fixed
positive fraction of primes $\mathcal P$ with the same
failing assertion and the same short cutoff $L$, since
there are at most two choices of $L$ on the cell.
Then $|\mathcal P|\gg_\eta M/B$ by the prime number
theorem and the $O(m^2/B)$ exclusions due to legality.
Write $N_p,R_p,d_p'$ for the corresponding $N,R,d$.
Use $D=M\max_{p\in\mathcal P}N_p$ so $D_0\le D\le1.01D_0$
for large scales. Let
$$
   K=K_0X/T\quad\text{in the first assertion},\qquad
   K=K_0\quad\text{in the second}.
$$

For each retained prime choose a maximal $W_1$-separated
set of successes and mark intervals of radius $W_1$ around
its points, intersecting them with $I$. Write $\mathcal I_p$
for these intervals and $B_p$ for their union. The marks
cover every success. Uniformly in the witnesses,
$$
      |\mathcal I_p|=o(K),\qquad
      |B_p|=o(KW_1)=o(N_p),                                  \tag{3}
$$
since $KW_1\le m^2HX/T=m^2X/D_0$. At every unmarked start
some reference has actual cosine mean at least $\rho-o(1)$,
where $\rho=\exp(-1/(8\ln2))$. This follows from failure
of (2), boundedness of $C_p$ and the uniform omission law
of [Signed Mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).

Apply [Fixed Count §§2–4](paired-intact-fixed-count.md#2-a-periodic-model-with-intervals-of-marked-starts)
to this contrary sequence on all late cells. We detail the
hypotheses because the marks are more numerous here.
The model and the transport across cells there use the
unmarked high cosine estimate and an $o(D/w)$ upper bound
on marks in any class of step $wH$, $1\le w\le2M$.
This last bound follows even from the total in (3).
In the initial narrow bins of row counts the lost mass
of the spatial translate is $O(\max_p|B_p|/D)=o(1)$.
The subsequent estimates use the actual row counts.
When filling a class after two prime moves, each translated
test still costs at most $O(w\max_p|B_p|/D)=o(1)$.
The choice of an interval free of marks and the count of
nearby marking intervals in Fixed Count are used only from
§5 there. No such choice is needed here. One can also
thin to its band of products $pN_p$ by a bounded partition.
The proportion of failing pairs and the retention of primes
at each such pair still meet the sumset and model hypotheses.

Consequently on strict concentric interiors of $I$ the
model has trivial parity for every sufficiently late
failure. In detail, put $d_*=(2^H-1)(2^{2H}-1)$ and let
$k\bmod d_*$ be the index obtained there. Write
$$
 \begin{aligned}
 Z^*(t)&=e(2^t k/d_*), & U(t)&=e(Z_\infty(t))/Z^*(t),\\
 F_p(t)&=Z^*(t+h)/Z^*(t),&
 x_p(t)&=U(t+h)/U(t),& l_p(t)&=|1-x_p(t)|,\\
 w(t)&=e(Z_L(t)-Z_\infty(t)),&
 w_p(t)&=w(t+h)/w(t),&
 \mathcal A_p f(t)&=\mathbb E_r f(t+2rh).
 \end{aligned}
$$
Here $\Xi(t)=e(2^t k/(2^H+1))\equiv1$, by the common
zero lag and stride recurrence of Fixed Count §§3–4.
Thus $F_p(t+h)=F_p(t)$. The model estimate there and
the omission law give, uniformly,
$$
 \begin{aligned}
  \mathcal A_p e(D_L)(t)&=\rho F_p(t)+o(1),&
  \mathcal A_p w_p(t)&=\rho+o(1),\\
  T_i(t)&=D_\infty(t+ih)-D_m(t+ih)=O(1/B).
 \end{aligned}                                                   \tag{4}
$$
The function $w$ is common to the retained primes.
We have exactly
$$
 \begin{gathered}
      x_p(t+1)=x_p(t)^2,\qquad
      e(Y_{r,i}(t))=x_p(t+2rh)\overline{x_p(t+ih)},\\
      e(U_{r,i}(t))=w_p(t+2rh)e(T_i(t)).
 \end{gathered}                                                  \tag{5}
$$
The squaring follows from integrality of the departing
slot. We use the model on the middle three quarters of
$I$ with room for enlargements by any fixed multiple of
$T=o(X)$.

## 3. A bound on every residue class

Put
$$
  d_p(t)=l_p(t)^2/2,\qquad u_0(t)=\min(1,|1-w(t)|),\qquad
  E_p(t)=2(u_0(t)+u_0(t+h))l_p(t).
$$
At $t\notin B_p$ the reference witnessing failure
has $x_p(t+ih)=1+o(1)$ by (4) and the high cosine bound.
In particular
$$
                    \min(l_p(t),l_p(t+h))=o(1).              \tag{6}
$$
With $d=d_p'$ and $R=R_p$ define
$$
  P_p(t)=\max_{a\in\mathcal L_p(t)}l_p(t+2ah)
                           +l_p(t-d)+l_p(t-d+2Rh).
$$
For all interior starts,
$$
 \mathcal A_p(d_p-E_p)(t)\le 2\mathbf1_{B_p}(t)+
   o(1)\big(\mathcal A_p l_p(t)+l_p(t)+l_p(t+h)+P_p(t)\big).
                                                                    \tag{7}
$$
Indeed the charges in (2) are bounded by a constant
times the expression in parentheses by (5) and the triangle
inequality. At an unmarked start let $Q_i=\overline{x_p(t+ih)}$
for the witnessing reference and
$\Gamma_p=\mathcal A_p(w_p(x_p-1))$. Then
$$
   -g_{i,p}=\Re\big(e(T_i)Q_i\Gamma_p+
                       e(T_i)(\mathcal A_p w_p)(Q_i-1)\big).
$$
The second term has real part at most $o(1)l_p(t+ih)$ by
(4) and $\Re(Q_i-1)\le0$. The first differs from
$\Re\Gamma_p$ by $o(1)\mathcal A_p l_p$.
Use $\Re(w_p(1-x_p))\ge d_p-E_p$ and failure of (2).
On a marked start use $d_p\le2$.

### Choosing the interval and weights

In the first assertion choose a tile $J$ of $\lfloor200T\rfloor$
consecutive starts in the middle half of $I$. In the second
use that entire middle half as $J$. We may arrange that
$$
 k_1=\mathbb E_p\sum_{B'\in\mathcal I_p}
       \exp(-\operatorname{dist}(B',J)/(10^4T))=o(K_0),         \tag{8}
$$
where the prime mean is uniform on $\mathcal P$. This is
immediate in the second assertion. In the first, average
over a disjoint tiling ignoring a final remainder. Each mark
contributes $O(1)$ summed over the tiles by geometric decay
and $W_1=o(T)$, and there are $\gg X/T$ tiles.

For any $s\bmod H$ use brackets
$$
 [f_p]_s=\sum_{\substack{t\in I'\\t\equiv s\bmod H}}
              \alpha(t)\mathbb E_p f_p(t),\qquad
 \alpha(t)=\exp(-\operatorname{dist}(t,J)/(10^4T)),\qquad
 \mathcal L_*=\max_s [l_p]_s ,
$$
where $I'$ is the middle three quarters of $I$.
Shifts of size $\le30T$ change the weight by factors
between $e^{-.003}$ and $e^{.003}$. At the ends of $I'$
any strips of this width cost $O(X^{-100})$ on bounded
functions, since $X/T$ grows as a positive power of $X$.
Each marking interval meets any one residue in at most
one site for large scales. Thus $[\mathbf1_{B_p}]_s\le k_1$
for every residue. Summing over residues, the sharper
bound for the total is $(2W_1+1)k_1=o(m^2H)$.

Use a maximizing residue $s$ from now on. We have
$[P_p]_s\ll_{b_0}\mathcal L_*+O_{b_0}(X^{-90})$.
For the maximum in $P_p$ majorize by the sum and change
variables to $t+2ah$ at each fixed prime. The residue is
preserved, the displacement is $\le9T$, and there are
at most $b_0$ preimages by (1). For each of the other
two terms the shift is constant at a given prime and the
destination residue is $s-d_p'$. There are at most two
such residues since $\max N_p/\min N_p<2$. Split by
destination, then use nonnegativity to restore the full
prime mean in each class. Thus (7) gives
$$
            e^{-.001}[d_p]_s
        \le e^{.001}[E_p]_s+o(\mathcal L_*)+O(k_1+X^{-90}).
                                                                    \tag{9}
$$
Indeed all remote translations are at most $9T$ and preserve
the residue. Implicit constants from this point on may
depend on $\eta,\delta,b_0$.

### Controlling large chords in a short spatial block

Define the sets of vertices
$$
 \begin{aligned}
   B_1^*&=\{y:\Pr_p(y-h\in B_p)>.05\},\\
   B_2^*&=\{y:\Pr_p(y-h\in B_1^*\ \text{or}\ y+h\in B_1^*)>.1\},
                  &\mathcal B&=B_1^*\cup B_2^* .
 \end{aligned}
$$
The shifts $h=pH$ here depend on the sampled prime.
For any residue $s'$,
$$
                  [\mathbf1_{\mathcal B}]_{s'}
                                  \ll k_1+X^{-90},             \tag{10}
$$
by translation and Markov's inequality, first for $B_1^*$
and then for $B_2^*$. The same bound holds with the vertex
translated by $\pm h$ inside the prime mean.

At a vertex $y\notin\mathcal B$, a fixed positive fraction
of ordered pairs of retained primes admit two successive
signed moves by their steps, preserving $U(y)$ to $o(1)$.
For the first prime avoid $B_p$ at $y-h$ and $B_1^*$ at
both possible destinations. This costs at most $.15$ in
probability. By (6) one of the two moves preserves the
value. From its destination the next test at the preceding
site for a fresh prime is unmarked with probability at
least $.95$, so (6) applies again. The resulting destinations
occupy $\gg M$ indices within $4M$ steps of size $H$.
Indeed by the [prime collision estimate](paired-intact-model.md#3-filling-every-omitted-class-using-two-other-primes)
each fixed signed sum law has squared atom masses totaling
$O_\eta(1/M)$. The law of the successful moves is bounded
by the sum of the four laws. Use Cauchy's inequality.

We use the following consequence as in
[Signed Mean §5](paired-intact-signed-mean.md#5-controlling-short-intervals).
Take an edge from $y$ to $y+h$ with $l_p(y)>\theta$
for some fixed $\theta>0$. Suppose at each endpoint there
are $\gg M$ vertices within $4M$ spatial indices whose
values of $U$ differ from the endpoint value by at most
$\theta/4$. Then on an enlargement by $O_\theta(M)$
indices on the same residue we have
$$
                    \sum_j\mathbb E_q d_q(y+jH)
                                         \gg_\theta M,       \tag{11}
$$
with $q$ uniform on $\mathcal P$. In particular (11) holds
if both endpoints lie outside $\mathcal B$. To recall the
proof, the two sets provide $\gg M^2$ ordered pairs at
chord distance at least $\theta/2$. Cut off the values
of $U$ by a function one on their neighborhood decreasing
linearly to zero over $A M$ further sites on either side.
For every spatial shift of at most $15M$ the sum of squared
differences of the cut-off sequence is
$$
 \ll_\eta \sum_j\mathbb E_q d_q(y+jH)+M/A
$$
on the support enlarged by $2M$. This is Parseval with the
multiplier bound $\mathbb E_q|e(q\xi)-1|^2
\gg_\eta\min(1,M^2\|\xi\|^2)$ from the same model estimate,
and the sum of squared changes of the cutoff is $O(M/A)$.
Sum over those shifts and choose the fixed $A$ sufficiently
large. This form of (11) will also apply with different
ways of obtaining the two vertex sets.

### Summation

We claim
$$
 [d_p]_s\ge .49\mathcal L_*-O(X^{-90}),\qquad
 [E_p]_s\le .32\mathcal L_*+O(k_1+X^{-90}).                   \tag{12}
$$
By (5), $2l_p(t)-l_p(t+1)\le l_p(t)^2$. The term at
$t+1$ costs at most $(1+o(1))\mathcal L_*+O(X^{-100})$
by maximality and the weight ratio, proving the first
bound. For small fixed $\theta$, chords $\le\theta$
contribute at most $O(\theta\mathcal L_*)+O_\theta(X^{-90})$
to $[l_p]_s$. Indeed advance by
$\lfloor\log_2(1/(4\theta))\rfloor$ ordinary steps, with
no wrap of the centered argument. The chord grows by a
factor $\gg1/\theta$ and the destination residue also has
bracket at most $\mathcal L_*$.

Translate the second endpoint in $[E_p]_s$ to obtain
$$
 [E_p]_s=2[u_0(t)(l_p(t)+l_p(t-h))]_s
                        +o(\mathcal L_*)+O(X^{-90}).
$$
Tile the progression by blocks of $M$ indices. Call a block
active if at some site one of the two incident chords for
some prime exceeds $\theta$ and both endpoints are outside
$\mathcal B$. The weighted mass of the active blocks is
$O_\theta(\mathcal L_*+X^{-90})$ by (11), bounded overlap,
$d_p\le l_p$ and relative weight changes $o(1)$ over any
fixed multiple of $M$ indices. End blocks and their
enlargements can be charged in full to the end error.

On whole active blocks replace the incident sum by
$|U(t+h)-U(t-h)|$, with error $o(1)$ per site and prime
by (6) at $t-h$ except where $t-h\in B_p$. Those exceptions
cost $O(k_1+X^{-90})$ by translation. On every such block
[Signed Mean (12)](paired-intact-signed-mean.md#5-controlling-short-intervals)
bounds the mean over sites and primes of
$u_0(t)|U(t+h)-U(t-h)|$ by $.076$ times the mean of the
outer chord plus $o(1)$. It applies to arbitrary unit
vertices, at a representative scale with our common cutoff.
The total of additive errors is $o_\theta(\mathcal L_*)+
O_\theta(X^{-90})$. Bounding the outer chord by the incident
sum gives leading coefficient $4\cdot .076=.304$.
On inactive blocks large incident chords have an endpoint
in $\mathcal B$ and cost $O(k_1+X^{-90})$ by (10).
Use the small-chord bound also after translating by $h$.
Choosing $\theta$ small first gives (12). Combining with
(9) and (8), we have proved
$$
                  \mathcal L_*\ll k_1+X^{-90}=o(K_0).         \tag{13}
$$

## 4. Locating the large chords

We show that for every retained prime
$$
       l_p(y)\le .1\qquad
          (y\text{ in the middle three fifths of }J).         \tag{14}
$$
Suppose on a subsequence there is a violation. Every estimate
below stays within $J$, using the fact that the violation
has padding of at least $39T$ on either side.

First consider any $y\in J$ at least $T$ away from the
ends. An edge with $l_p(y)>.01$ has at least one endpoint
in $\mathcal B$. Otherwise (11) costs $\gg M$ in a region
where $\alpha=1$, contradicting (13) since $K_0=o(M)$.
We need two counts concerning $\mathcal B$.

* Partition the line into intervals of $H$ consecutive
  integers, with arbitrary origin. Only $o(K_0)$ such
  intervals meeting $J$ contain a point of $\mathcal B$.
  Indeed an interval meeting $B_1^*$ has probability
  above $.05$ of meeting a mark after translation by
  $-h$. For a fixed prime every mark meets at most two
  intervals of the translated partition. Only marks within
  $T$ of $J$ are needed, even on enlarging the tested
  range by $10MH$. Their mean number is $o(K_0)$ by (8).
  This proves the assertion for $B_1^*$. Apply the same
  counting argument with both translations to the intervals
  meeting $B_2^*$, since these shifts are multiples of $H$.
* The total number of points in $\mathcal B\cap J$ is
  $o(m^2H)$. Indeed, in the proof of (10) sum over all
  residues before bounding the marked terms. Translations
  by $\pm h$ change the weights by bounded factors and
  the only end errors are $O(HX^{-90})$. Use the bound
  $(2W_1+1)k_1=o(m^2H)$ from §3 and $\alpha=1$ on $J$.
  Moreover $\mathcal B\cap J$ is a union of $m^{O(1)}$
  intervals. To see this, restrict to marks
  within $T$ of $J$. There are $O(|\mathcal P|k_1)$ such
  intervals over all primes. For $B_1^*$ the indicator
  can change only at translated boundaries. For $B_2^*$
  use the same boundaries translated once more by any
  of the signed steps.

### Starting after an interval of small mean change

Put $A(y)=\mathbb E_p l_p(y)$ and $\tau=10^{-5}$. In the
part of $J$ at least $2T$ from its ends we have
$$
 \begin{gathered}
   A(y)>\tau\quad\Longrightarrow\quad y\in\mathcal B,\\
   l_p(y)>.01\quad\Longrightarrow\quad
                      \max(A(y),A(y+h))>\tau .
 \end{gathered}
$$
For the first assertion, a fixed positive fraction of primes
have $l_p(y)>\tau/2$. If $y\notin\mathcal B$, the argument
using (11) at threshold $\tau/2$ puts all the corresponding
neighbors in $\mathcal B$. They lie in distinct boxes of
length $H$, impossible since $K_0=o(M/B)$.

For the second assertion, at a vertex $z$ with $A(z)\le\tau$
at least $.99$ of the positive prime moves end within chord
distance $.001$ of $U(z)$. Only $o(1)$ of the moves can
reach $B_1^*$, by the same box count. From each remaining
destination the second move, with a suitable sign, changes
the value by $o(1)$ for at least $.95$ of the primes by (6).
As in §3 the resulting destinations occupy $\gg M$ indices
and their values are within $.002$ of $U(z)$. If both
endpoints had small mean change, (11) would contradict (13).

The violation of (14) therefore supplies a vertex with
$A>\tau$ at least $38T$ from the ends of $J$. From there
move backwards to the earliest such vertex $y_*$ in the
same chain of these vertices with successive gaps at most
$H/4$. This costs $o(T)$ in ordinary displacement. Indeed
all boxes between any two vertices of such a chain must
meet $\mathcal B$, and $K_0H=o(T)$. In particular the
chain cannot reach the strip within $2T$ of the ends.
We have obtained
$$
   A(y_*)>\tau,\qquad A(y_*+s)\le\tau\quad(-H/4\le s<0).
$$

### Averaging two counts over nonzero indices

Partition the line into boxes
$$
  C_a=[y_*+aH-H/2,y_*+aH+H/2),\qquad a\in\mathbb Z ,
$$
and let $b_a$ count the points of $\mathcal B\cap J$ in
$C_a$. For the $\gg M/B$ primes with $l_p(y_*)>\tau/2$,
consider their aligned nonzero boxes $p\mid a$, $a\ne0$.
Such an index with $b_a>0$ has $|a|=O(X)$, so at most
$O(m/B)$ primes of this size divide it. By the two counts
above the mean number of aligned nonzero boxes with
$b_a>0$ is $o(K_0m/M)=o(n_0)$. The mean of the sum of
$b_a$ over the same boxes is $o(m^2 Hm/M)=o(H)$.
Choose a prime achieving both orders by Markov's inequality.
Use its $h,N,R,L,d$ for the rest of the proof of (14).

Consider the array of edge starts
$$
                 y_*+jh+s,\qquad |j|\le5N,\quad |s|\le H/4.
$$
Both endpoints are at least $2T$ from the ends of $J$.
Over all these $s$ the indices $j$ at which the chord
can exceed $.01$ belong to a single set $\mathcal J$
of $n=o(n_0)$ indices containing $0,-1$. Indeed the
endpoints lie in boxes $jp,(j+1)p$, and each nonzero
aligned box with $b_a>0$ contributes at most two indices.
Box zero accounts for $0,-1$.

For $-H/4\le s<0$ the vertex in box zero has small mean
change by construction. A chord above $.01$ then requires
a vertex of $\mathcal B$ in a nonzero aligned box.
The offsets so covered form a union of polynomially many
intervals in $m$ with total size $o(H)$, by the sum of
the $b_a$ and the boundary count above. Thus there is an
interval of offsets of length at least $e^{.09m}$ where
every chord in the array is at most $.01$, since
$H=\exp((.1+o(1))m)$ by the prime number theorem.

Use the first half $\mathcal I$ of that interval. Let
$\theta_j(s)$ be the centered real argument in turns of
$x_p(y_*+jh+s)$. For $s\in\mathcal I$,
$$
 \begin{gathered}
     \theta_j(s+1)=2\theta_j(s),\qquad
                  \max_j|\theta_j(s)|=o(1),\\
     |\theta_0(s)|\gg 2^s,\qquad
     |\theta_j(s)|\ll2^{s-H/4}\quad(j\notin\mathcal J).
 \end{gathered}                                                  \tag{15}
$$
The first line follows from the long remaining run of
small chords and (5). The lower bound uses $l_p(y_*)>\tau/2$
and the forward Lipschitz bound for doubling to offset zero.
The upper bound follows by real doubling through
$\lfloor H/4\rfloor$ in the indicated columns.

## 5. Choosing signs in the omitted sums

We prove a statement for any set $\mathcal S$ of even
indices in $\mathcal J$ and any real $c_j$ with
$\sum_{j\in\mathcal S}|c_j|=1$. There is an $s\in\mathcal I$
with
$$
              \sum_{j\in\mathcal S}c_j
                        \Im w_p(y_*+jh+s)>.5.                \tag{16}
$$
All terms are the original omitted factors. It suffices to
give a common distribution of $s$ under which each
$\sigma_j\Im w_p(y_*+jh+s)$ has mean above $.6$, where
$\sigma_j$ is the sign of $c_j$, chosen arbitrarily at zero.

The inputs for column $j$ are
$$
     y_*+s+(j+u)h+vF+L+a,\qquad u,v=0,1,\quad a\ge1.
$$
Use the exact formula of
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$$
 V(z)=zF_P(z)\left(1-\prod_{\substack{q>P\\q\mid z}}(1-1/q)\right)
                  -\mathbf1_{(z,\Pi)=1},\qquad
          F_P(z)=\prod_{\substack{q\le P\\q\mid z}}(1-1/q).
$$
At $a=1,v=0$ choose $u=u_j$ giving the sign $\sigma_j$
in $D_L-D_\infty$. The two signs are opposite. Put
$$
      A_j=(y_*+(j+u_j)h+L+1)2^{-L-1}\asymp Z,\qquad Q_1=mn_0.
$$
First prescribe
$$
                y_*+s+L+1\equiv1\pmod{\prod_{q\le.001m} q}.
$$
Each selected label then has $F_P=1+O(1/B)$ since the
modulus divides $h$ and the remaining sum of reciprocal
primes through $P$ is $O(1/B)$.

Draw primes uniformly without replacement in $[Q_1,2Q_1]$.
Take the columns in any fixed order. Assign successive
draws to the current column until their reciprocal sum
there first reaches $1/(4A_j)$, then move to the next
column. Impose that every drawn prime divide its selected
label. These are compatible congruences on $s$. Since
$Z/Q_1=o(1)$, the total number of draws is bounded by
$$
                  O(nQ_1/Z)=o(m/B)
$$
using $n=o(n_0)$ and $n_0^2=Z/B$. There are $\gg Q_1/B$
available primes. The modulus including the small primes
has logarithm at most $.001m+o(m)$. Having made the draws,
choose $s$ uniformly in this residue class in $\mathcal I$.
There are at least $e^{.08m}$ representatives for large $m$.

At each selected label the assigned primes alone give
$\sigma_j/4+o(1)$ turns in that column. The reciprocal
overshoot is at most $1/Q_1$, the product expansion has
error $O(Z^{-2})$ before multiplication by $A_j$, and
$|s|=o(X)$. All indicator terms are negligible and the
entire tail $a>3m$ is negligible by $V(z)\le z$.
There are two other sources of error.

### Drawn primes at unintended labels

For a fixed column and an unintended label through $a=3m$,
a drawn prime can only hit if it divides the difference
from its assigned label. The difference is nonzero. For
opposite sides of the gap equality would violate
$p\nmid F+e$ for $|e|\le3m$. On the same side $h>3m$
and all the $j$ are even, so each index $j+u$ determines
both $j$ and $u$. Each nonzero difference has size $O(X)$,
hence $O(m/B)$ prime factors in the drawing range.
Conditional on the past of the draw the probability of
this unintended hit is $O(m/Q_1)$, since the assigned
column is already determined. The error per hit is
$O(Z2^{-a}/Q_1)$ in turns by the product inequality
$1-\prod(1-v_i)\le\sum v_i$ for $0\le v_i\le1$.
Sum over the slots and then over the deterministic upper
bound on draws. The expected absolute error per column is
$$
        O\left(\frac{nQ_1}{Z}\frac m{Q_1}\frac Z{Q_1}\right)
                                 =O(n/n_0)=o(1).             \tag{17}
$$
No simultaneous avoidance of all such hits is required.

### The remaining primes

Conditional on the draws, each prime $q>P$ outside the
drawn set divides any given label with probability at most
$1/q+e^{-.08m}$. Put $z_a=x2^{-L-a}$.
For one column the probability of any such hit with
$P<q\le z_a$ is at most
$$
      4\sum_{a\ge1}\sum_{P<q\le z_a}\frac1q+o(1)
                       =\frac1{8\ln2}+o(1)<.181.             \tag{18}
$$
Indeed $\ln(z_a/P)=\sqrt B/4-a\ln2+O(1)$ and the inner
sum equals the positive part of this expression divided
by $B$, to $O(1/B)$ on each of the $O(\sqrt B)$ possible
slots by Mertens' estimate. The rounding cost in (18) is
$O(Z e^{-.08m})$. All larger primes have total expected
absolute error in turns
$$
 \ll \sum_{a\le3m}\frac{z_a}{\max(P,z_a)B}
                                 + Z B e^{-.08m}=o(1)
$$
by summing reciprocal squares and first powers through
$O(X)$. The first sum uses $O(\sqrt B)$ terms of size
$O(1/B)$ followed by a geometric tail.

On the event in (18) bound the signed imaginary part below
by $-1$. Off that event use its Lipschitz bound and the
unconditional expectations of the absolute errors above.
The mean is at least $1-2/(8\ln2)-o(1)>.6$, uniformly for
each column. Weighting by $|c_j|$ proves (16).

## 6. Turning a large chord into many successes

For $N\le r\le R$ use sources
$$
                         t=y_*+s-2rh,\qquad s\in\mathcal I.
$$
Delete the $O(n)$ values of $r$ with $-2r$ or $1-2r$ in
$\mathcal J$. Partition the remaining $r$ into $O(n)$
consecutive intervals on each of which
$$
             \mathcal S=\mathcal J\cap
                     \{2(r'-r):N\le r'\le R\}
$$
is constant. Indeed each even index of $\mathcal J$
enters and leaves at most once. Every such $\mathcal S$
contains zero. On one interval put
$$
        \tau_s=\sum_{j\in\mathcal S}|\theta_j(s)|,\qquad
        c_j=\theta_j(s)/\tau_s .
$$
The coefficients are independent of $s$ by (15), with
$\sum|c_j|=1$ and $\tau_s\gg2^s$. The real arguments in
(5) for row $r'$ can be taken as
$$
                \theta_{2(r'-r)}(s)-\theta_{i-2r}(s).
$$
The references and all terms outside $\mathcal S$ have
total absolute cost $O(N2^{s-H/4})=o(\tau_s)$, counting
each reference $N$ times. The maximum argument is $o(1)$,
so the sum of squares is $o(\tau_s)$. Taylor expansion
using (4) and (5) gives, uniformly for both references,
$$
 \begin{aligned}
   H_i(t)&\le (1+o(1))\tau_s/N,\\
   g_{i,p}(t)
        &=\frac{2\pi\tau_s}N\left(
           \sum_{j\in\mathcal S}c_j\Im w_p(y_*+jh+s)
                                       +o(1)\right).
 \end{aligned}                                                  \tag{19}
$$
In particular the $O(1/B)$ reference tail contributes only
$o(\tau_s)$ before division by $N$. Use (16) to choose
one $s$ for this entire interval of $r$. Do this for all
intervals. The resulting starts are distinct since different
$r$ are separated by at least $2h$ before the offsets,
and the range of offsets has length at most $H/4$.

It remains to bound each prescribed discrepancy at these
starts. Remove a start if any required endpoint
$$
      z=t,\quad t+2ah\ (a\in\mathcal L_p(t)),\quad
                          t-d,\quad t-d+2Rh
$$
has $l_p(z)>2^{-\lfloor H/2\rfloor}$. Such an endpoint
has a chord exceeding $.01$ at some forward advance of
at most $\lfloor H/2\rfloor+1$ ordinary steps. Otherwise
the centered arguments would double without wrapping,
contrary to the starting lower bound and the small final
chord. Every site here, including the forward advances,
is inside $J$ by at least $T$. Indeed the displacement
from the initial violating edge is at most $20T$ since
$2Rh\le9T$, $d=O(m)$ and $H=o(T)$.

By §4 every crossing chord has an endpoint in $\mathcal B$.
Thus its starting site lies in one of $o(K_0)$ boxes of
length $H$ or their translates by $-h$. Extending each
box backwards by $\lfloor H/2\rfloor+1$ gives at most
$O(HK_0)=o(N)$ possible $z$. By (1), injectivity of the
three fixed translates and distinctness of our starts,
only $o(N)$ starts have been removed. At all remaining
starts each extra discrepancy is
$$
                 O(2^{-H/2})=o(\tau_s/N)
$$
by (5), (15) and $s\ge-H/4$. Hence (19) gives (2)
with coefficient $c_m$ at $(1-o(1))N$ distinct starts
in $I$. This contradicts (3), proving (14).

## 7. The last row and the two counts

In the first assertion fix one retained prime. On the
middle three fifths of $J$ write $x_p(t)=e(v(t))$ with
centered real $v(t)$. By (14) this lift doubles without
wrapping there and has constant sign, or vanishes throughout.
On the central $10T$ ordinary starts the complete arguments
may be taken as
$$
            a_{r,i}(t)=(2^{2rh}-2^{ih})v(t).
$$
They are exponentially small in $T$ by the further advances
still available. With $a_*=\|Y_{R,0}(t)\|$ we have
$$
 \begin{gathered}
       |a_{r,i}|\le2^{1-2(R-r)h}a_*,\qquad
       |a_{R,1}|\ge a_*/2,\\
       \|Y_{R,0}(t-d)\|=2^{-d}a_*\le a_*/N.
 \end{gathered}
$$
Thus $C_p(t)\ll a_*/N$ since every unshifted prescribed
row is at most $R-1$ and $2^{2h}\gg N$.

A progression of $N$ starts of step $2h$ fits in that
central interval. On a positive proportion of the progression
the sines of both omitted last-row turns times the common
sign are above $.1$, as in
[Signed Mean §7](paired-intact-signed-mean.md#7-both-gains-at-one-start).
This uses the omission law on the translated last-row
progression and the two $O(1/B)$ reference tails. Use either
sign in the zero case. At these starts
$$
      Ng_{i,p}(t)=2\pi a_{R,i}(t)\sin(2\pi U_{R,i}(t))
                            +O(2^{-2h}a_*+a_*^2).
$$
Both gains are therefore $\gg a_*/N$, allowing equality
when $a_*=0$. Again this contradicts (3).

Consequently on the assumed contrary sequence, every
sufficiently late failing pair must now have been retained
with the second assertion. There $J$ is the middle half
of $I$. Choose one such pair and one retained prime in
each late cell. By (14) the two chords in (5) for $Y_{R,0}$
are at most $.1$ on
$[2.59X,2.60X]$, including the translated site since
$2Rh=o(X)$. The exact formula in §1 gives
$$
 \|2^t A_X S\|<1/3,\qquad
 A_X=(2^F-1)(2^h-1)(2^{2Rh}-1)=2^{o(X)}
$$
on this interval. The size uses $F=o(X)$ for retained
strict pairs by Fixed Linear (2).

Put $a_X=\lceil2.59X\rceil$ and $b_X=\lfloor2.60X\rfloor$.
The nearest integers to $2^t A_X S$ double exactly, since
the integer difference has absolute value below one.
Thus we have a rational approximation to $S$ with denominator
$2^{a_X}A_X$ and error at most $2^{-b_X}/A_X$.
For the next cell $X'\le1.0001X$, so
$b_X-a_{X'}\gg X$. Multiply the difference of the two
approximations by $2^{a_{X'}}A_X A_{X'}$. This is an integer
of magnitude $o(1)$. All late approximations therefore agree,
forcing $S$ to be rational.

For rational $S$ the odd part of its denominator eventually
divides $2^F-1$ for every legal strict gap by the growing
lcm condition. The powers of two at the tested starts
absorb the remaining part. Every complete discrepancy in
(2) then vanishes and both gains are zero, so every start
satisfies (2). This contradicts (3) and proves the theorem.
