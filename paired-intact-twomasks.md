# Simultaneously negative cosines outside at most two masks

For every fixed $d>0$, both actual cosine means can be made
$\le-d/N$ together on a positive proportion of starts, outside
at most **two masks** and a bounded number of step primes per
mask and gap. For a prescribed gap the mask count drops to one.
The same bound of one holds across all gaps $\le .025X$.
In the full range, if two masks are exceptional, one of
them has at most **two exceptional gaps**.

There is also a transfer from a failure at **one individual
reference and one step**. It forces simultaneous negative
values at every other mask, even at different gaps. For a
sufficiently short obstructing gap this transfer works at
**every** step prime.

The [Fibonacci count](paired-intact-fibonacci.md) treats all
primes with a larger number of possible mask exceptions. Here
we use many prime directions to obtain conditional independence
at three consecutive vertices. A bounded moving sum needs
separate treatment. Its endpoint increments force point masses
on two other paths, which give the same bound on average.

## 1. Statements

Use the [disjoint trial](paired-disjoint.md#1-the-statistic)
with its full interval $I$ of physical starts, of length
$.078X+O(1)$. Write $h_0=2\Pi$ and $h_q=qh_0$ for legal step
primes $q\in[m^3,2m^3]$. All legal gaps are positive and at
most $.075X$. Use $J=\lfloor c\sqrt m\rfloor$ and
[the band masks](paired-intact-nearby.md#1-conditional-haar-law).
A mask $S$ deletes the eligible divisors in any subset of
$(2^{j-1},2^j]$, $J\le j\le 2J$, and optionally also
$1<d\le2^{J-1}$. The empty mask keeps the original table.
Use the same mask at both original lengths, with the original
cofactor tests, odd pairing and frequency one.

For a mask $S$, gap $G$ and step $h=h_q$, set
$e(x)=\exp(2\pi\mathrm i x)$, $\Delta_u f(t)=f(t+u)-f(t)$ and
$$
 \begin{aligned}
 Y_{S,k}(t)&=\sum_{n=1}^k 2^{-n}V_S(t+n),\qquad Y_S=Y_{S,\infty},\\
 A_k(t)&=e(\Delta_h\Delta_GY_{S,k}(t)),\qquad R_i(t)=A_m(t+ih),\\
 M(t)&=\frac1N\sum_{r=N}^{2N-1}A_L(t+2rh),\qquad
 C_i(t)=\Re\big(M(t)\overline{R_i(t)}\big),\\
 P_i(t)&=\frac{M(t)\overline{R_i(t)}}{N^{-1}+|M(t)|},
                                  \qquad i=0,1 .
 \end{aligned}
$$
The complete turns double modulo one at an ordinary advance
by integrality. The [reference bound](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives $R_i(t)=A_\infty(t+ih)+o(1)$ uniformly, since deleting
the bands costs $O(2^{4J-m})$ in the reference tail.

**Theorem.** Fix $d>0$. For all sufficiently small fixed $c>0$
there are $a,\eta,\delta,\epsilon>0$ and integers $b,K\ge1$
such that the following statements hold at all sufficiently
large scales. Call a trial successful if at least $aX$ starts
$t$ have this property. The path $t+vh$, $0\le v<b$, lies
in $I$, and for **every pair** of unit complex numbers
$\kappa_0,\kappa_1$ at least $\eta b$ sites $s$ on the path
satisfy
$$
   \max_{i=0,1}\Re\big(\kappa_i M(s)\overline{R_i(s)}\big)
                        \le -d/N-\eta |M(s)|.                 \tag{1}
$$
In particular a successful trial has at least $a\eta X$
distinct starts with $\max_i C_i\le-d/N-\eta|M|$. Take the
two directions equal to one and use the multiplicity bound
$b$ for a site.

**Mask counts.** In each row, outside the indicated number
of masks, for every indicated gap all but at most $K$ legal
step primes give successful trials.

| Gaps | Maximum number of exceptional masks |
|---|---:|
| All legal gaps | 2 |
| All legal gaps $G\le .025X$ | 1 |
| Any one prescribed legal gap | 1 |

The exceptional masks are common across the gaps of each
row and can differ between rows. In the last row they may
depend on the prescribed gap. Step exceptions may depend on
the mask and gap.

More precisely, call a gap bad for a mask if more than
$K$ legal primes fail at that gap. If two masks have
bad gaps, the one with the larger least bad gap has at
most two bad gaps. If it has two, they are consecutive
multiples $kD_0,(k+1)D_0$ with $1\le k\le26$ and
$D_0\ge .0027X$. Also any two bad gaps $A<B$ for distinct
masks satisfy $A+2B-3\gcd(A,B)\ge .0777X$. See §10.
Thus one can also exclude one mask and at most two additional
individual mask and gap pairs.

**Transfer.** Suppose at some mask $S$, gap $F$ and step $h$
fewer than $aX$ starts have a path in $I$ satisfying
$$
   \{z:|z|\le\delta\} \subseteq \operatorname{conv}\{P_i(t+vh):0\le v<b\},
                         \qquad i=0,1.                          \tag{2}
$$
This is the [individual hull test](paired-intact-negative.md#7-both-reference-directions-on-one-short-path).
Then at **every** $T\ne S$ and every legal gap $G$ all but
at most $K$ legal step primes give successful trials. There
are **no step exceptions** in this transfer if $F\le\epsilon X$
or $G$ is a positive integer multiple of $F$, including $G=F$.

For example the premise follows if just one reference at
$S,F,h$ has fewer than $aX/b$ starts with
$C_i\le -\delta(N^{-1}+|M|)$. In particular the same holds
if fewer than $aX/b$ starts satisfy $C_i\le D_*/N$ for any
$D_*\ge0$. Indeed every successful hull supplies the first
inequality at some site for that reference, and a site belongs
to at most $b$ paths. Thus the transfer also applies to the
[individual positive threshold](paired-intact-clusters.md)
on choosing the constants together.

All conclusions concern signed projections. They give no
bound of order $1/N$ for a complex modulus. The empty mask
may be exceptional. We do not establish the transfer premise
at any mask.

## 2. Finite grids of prime directions

We prove the assertions by contradiction. Use a large integer
$H$ and set
$$
   b=2H,\qquad D=H,\qquad L_1=\lfloor H^{1/3}\rfloor,\qquad
                  \epsilon=.0001/L_1 .
$$
The prime exception budget $K$ will be sufficiently large
depending on $H$. For each fixed $H$ we take the arithmetic
scale limit first. We then let $H$ tend to infinity.

If the theorem fails, there are arbitrarily small fixed $c$
for which no choice of constants works. For each $H$ choose
such a $c$ sufficiently small for all the finite grids below.
Take a contrary sequence with $a,\eta,\delta\to0$ at this
fixed $H,c,b,K,\epsilon$. Pass to subsequences to keep the
same failed assertion, first in the scale and then in $H$.
There are three cases.

1. For the table of mask counts take $r=3$ failing masks $S_s$ in the
   first row or $r=2$ in either other row. They are distinct.
   Each has a gap $G_s$ and more than $K$ failing step primes.
2. For the transfer with $K$ step exceptions we have a source
   $S,F,h_p$ failing (2) and a target $T,G$ with $T\ne S$
   and more than $K$ failing primes.
3. For the transfer without step exceptions we have the same
   source and just one failed target prime $q$, with the
   additional gap hypothesis.

Section 10 uses a version of case 1 with a bounded number
of failing gaps per mask. Its choices are made together
with the other constants.

In cases 1 and 2 select $H$ primes per failing family.
Take a grid with one direction for each selected prime,
also including the source prime in case 2. In case 3 use
the distinct primes among $p,q$, allowing $p=q$.
For the list of directions $p_i$, write grid positions as
$$
     y=\sum_i(2N l_i+v_i)h_{p_i},\qquad
          0\le l_i<D,\quad 0\le v_i\le2H+1.                  \tag{3}
$$
There are $n=[D(2H+2)]^{\#\{i\}}$ positions. With $H$ fixed
all are $o(X)$.

### Bases in case 1

For either of the first two rows choose a bounded set of
bases $E$ and a set $V=E\cup\bigcup_s(E+G_s)$ as follows.
Use only the gaps as generators in
[the translate count](paired-intact-fibonacci.md#2-a-finite-set-of-translates-inside-the-scan).
Let $D_k$ be their distinct sums with coefficients in
$[0,k)$ integral. For some bounded $k$ we have
$|D_{k+1}|\le1.001|D_k|$, since $|D_k|\le k^r$.
Put $I'=[2.55605X,2.63395X]$ and
$E_z=\{x\in D_k:z+x\in I'\}$ for each integer $z$.
The corresponding $V_z$ is contained in $D_{k+1}$ and
$z+V_z$ lies in $I'$ extended to the right by
$G_*=\max_s G_s$. Hence
$$
       \sum_z |E_z|=|I'||D_k|,\qquad
       \sum_z |V_z|\le(|I'|+G_*)|D_{k+1}|.
$$
Choose $z$ with $E=E_z$ nonempty and
$$
      |V|/|E| < 2r/3-.005.                                   \tag{4}
$$
Indeed $1.001(1+.075/.0779)<1.995$ and
$1.001(1+.025/.0779)<4/3-.005$.
For the prescribed gap use $E=\{0\}, V=\{0,G\}$,
$z=2.557X$ and a separate count in §8.
Take $t$ uniform on $[z,z+.00001X]$ in case 1.
For cases 2 and 3 take $t$ uniform on $[2.557X,2.558X]$.
All intervals of starts mean their integer points. By passing
to subsequences we fix the sizes, ordering and gap incidences
of these finite sets, also as $H$ varies.

### Choosing the primes

In case 1 require all $x+y$ with $x\in V$ and $y$ in (3)
to be distinct. In case 2 require all $y$ distinct. Starting
with the source prime if present, choose the other primes
one at a time. A collision gives an equation
$$
         \sum_i(2N a_i+b_i)p_i h_0=x-x'
$$
with $|a_i|,|b_i|\le 2H+2$, using $x=x'=0$ in case 2.
At the last nonzero coordinate of the equation the coefficient
is nonzero since $N\gg H$. Given the earlier primes there is
at most one value to exclude per equation. There are only
boundedly many equations depending on $H$, so $K$ can ensure
all these choices, even when the families overlap. In case 3
all $y$ are already distinct. The terms with $N$ in a
collision must cancel separately since $N\gg m^3$, and two
distinct large primes have no nonzero relation with those
bounded coefficients.

## 3. A conditioned law on each grid

At each grid site $y$ and each required displacement $x$
use the complete turns at $t+y+x$, actual units at length
$L$ and compactified
moving sums
$$
               B=NM,\qquad P(B)=B/(1+|B|).
$$
The unit circle in this closed disk represents infinity with
a direction. Include all integer ordinary translates
$t\mapsto t+u$ in the limiting law. At the finitely many raw
columns $t+z'$ used in the arrays, including any needed
neighbors beyond the grid, record the raw omission units
$$
            O_{z'}=e((Y_{\varnothing,L}-Y_\varnothing)(t+z')).
$$
Identify repeated physical columns. The limiting ratio of
a finite vertex to its complete version is the corresponding
product of these units and their conjugates, since deletions
change each omitted turn by $O(2^{4J-L})$.
For fixed $H$ take a joint subsequential limit, fixing finite
incidences as needed. This law is stationary in ordinary time.
Choose path witnesses by a fixed measurable rule on the data
of each path, translated with the path at each ordinary time.
The complete and omission units square at each advance, by
integrality and the vanishing mean entering-slot cost as in
[the individual sign proof §§1–2](paired-intact-negative.md).
Only fixed ordinary translates are needed in any finite test.

Use [the nearby-offset theorem §§1 and 6](paired-intact-nearby.md).
Every distinct pair of raw offsets differs by at least
$(\ln m)^4$ since the steps and gaps are multiples of the
primorial through $\sqrt{\ln\ln X}$. The averaging interval
has length $\asymp X$ and the actual inputs are $\asymp X$.
The number of columns is bounded before choosing $c$.
The distinct $O_{z'}$ at time zero are independent with law
$\rho^{1/4}\delta_1+(1-\rho^{1/4})\mathrm{Haar}$,
$\rho=\exp(-1/(8\ln2))$. Complete raw ratios between
affinely independent masks at distinct offsets are independent
Haar units independent of the $O_{z'}$. Any two or three
distinct masks are affinely independent, since a line through
two different binary vectors contains no third binary vector.

Condition the limiting law on **all** these $O_{z'}$ being
different from one. This has positive probability for fixed
$H$ and is invariant modulo null sets under the ordinary
advance. Stationarity persists. The $O_{z'}$ now have product
Haar law, and the ratio law is unchanged. The independence
also holds for whole trajectories, by squaring from the
earliest time in each finite test. We use no lower bound
on the conditioning probability as $H$ grows.

Each failed target trial is evaluated at every indicated
base on the grid. In its direction and for each fixed
$l_i$ and other indices, use the path $0\le v_i<2H$.
All physical test starts have fixed positive scan margins,
as checked for cases 2 and 3 below. At each ordinary time
there is a pair $\kappa_0,\kappa_1$ of directions common to
this path such that at **every** site on it
$$
        \max_i \Re\big(\kappa_i P(B)\overline{R_i^\infty}\big)
                                      \ge -d(1-|P(B)|),        \tag{5}
$$
where $R_i^\infty$ uses the complete reference. Indeed for
fixed $H$ only $o(X)$ starts have successful paths and
$\eta b<1$ eventually. Select witnessing directions before
passing to the limit. Multiply the failed inequality by
$N/(1+|B|)$, use the uniform reference approximation and
let $\eta\to0$. The term involving $\eta|M|$ disappears.
This holds almost surely before the conditioning on the
$O_{z'}$, hence also after it. We keep the selected directions
in the joint law. Extend them constantly through the two
spare sites of each path.

For a source failure the identical limiting procedure gives
one separating direction and one reference on each source
path as in [the hull proof](paired-intact-negative.md#7-both-reference-directions-on-one-short-path).
The separating inequality has right side zero. Source paths
will be used only for an entropy estimate.

## 4. Independent angles at translated positions

In the conditioned law choose a grid origin uniformly,
independently of all the arrays. Here and below a fixed
collection of translations of the origin may use varying
coordinate indices, but changes only boundedly many of the
$l_i,v_i$ by bounded amounts. These translations stay in
the grid outside probability $o(1)$ as $H\to\infty$.
They may also be sampled independently of the arrays and
the origin.

We specify a vector of complete turns $U$ at each site and
a vector $z$ of differences of its coordinates. We claim
that at any fixed number of distinct translates of the
random origin, the $z$ vectors have asymptotically independent
Haar coordinates, jointly independent of the local omission
units. The latter statement is in the sense of joint weak
limits. We specify a slightly different choice of $z$ in
case 3.

### Case 1

At a grid site $y$ use the vector
$$
         U_{s,x}=Y_{S_s}(t+y+x)\pmod1,
                         \qquad 1\le s\le r,\quad x\in V,
$$
and $z=(U_{s,x}-U_{1,x}:s>1,\ x\in V)$.
The gap vertices for trial $s$ are
$X_{s,x}=U_{s,x+G_s}-U_{s,x}$, $x\in E$.
The claim follows directly from §3 and the distinctness of
all $x+y$. Its independence statement holds on the entire
fixed grid.

### Source entropy in cases 2 and 3

We use entropy rates in bits per ordinary advance, with
$h(\cdot\mid O)$ conditioning on the entire raw omission
trajectory. For any displacement $w$ for which the starts
$t+w+y$ are in the scan with fixed slack, the source failure
gives
$$
 h\big((\Delta_F Y_S(t+w+y))_y\mid O\big)
                       \ll n\log(2H)/H .                       \tag{6}
$$
Here and in the rate formulas take turns modulo one.
To see this, apply [the individual sign proof (6) and §7](paired-intact-negative.md)
to the complete **edges** in the source direction, with
the other directions held as extra line indices. The edge
omissions are independent Haar in this single array. In
a nonzero Fourier test their least active raw corner has
nonzero coefficient, since both increments are positive.
Thus the hypothesis on the omission array there is satisfied.
Conditioning on all of $O$ can only reduce the rate.
The number of parity lines used there is
$R=2(D-2)n/[D(2H+2)]$. The estimate is
$n-HR+O(R\log(2H))=O(n\log(2H)/H)$, with an absolute
constant since its arrangement count is per line.
The linear relations used there remain independent by the
distinctness of grid coordinates. To pass from the edges to
the gap vertices in (6), supply one origin at $v_i=0$ per
source line at rate at most $n/(2H+2)$, then take successive
products. Each grid is fixed when taking the entropy rate,
so bounded rounding costs in integer combinations of turns
are negligible, as in §6 of that proof.

### Case 2

Use two gap vertices at every site
$$
       U_i=\Delta_GY_T(t+y+iF)\pmod1,\qquad i=0,1,
       \qquad z=U_1-U_0 .
$$
Both $U_i$ are tested in the target direction. Use (6) at
$w=0,G$. These source and target translates all fit since
$\max(F,G)\le.075X$ and $t\le2.558X$.

The turns $\Delta_F\Delta_G(Y_T-Y_S)(t+y)$ have conditional
rate $n$. Indeed they are independent Haar given $O$ by
§3, using the raw ratios at the distinct required columns.
In every nonzero Fourier test the least active $y$ has
nonzero coefficient at its first corner, regardless of
later coincidences. Adding the two source terms of (6)
with their signs therefore gives
$$
               h((z_y)_y\mid O)\ge n-O(n\log(2H)/H).          \tag{7}
$$
This uses subadditivity on writing the known Haar vector
as the difference of the target vector and the source terms.

Here is how (7) gives the claimed law on fixed translates.
For fixed $m_1\ge1$ take the first $m_1$ binary digits
$Q_y$ of each angle, using terminating expansions. The joint
entropy of all the words given $O$ is at least $m_1 n-o(n)$
by stationarity and the rate lower bound. In any ordering
of the grid, sum the deficits
$$
     m_1-\operatorname{Ent}(Q_y\mid O,\text{ earlier words}).
$$
They are nonnegative and total $o(n)$. On any subset the
joint entropy deficit given $O$ is at most the sum of these
whole-grid deficits there, by the chain rule. For $s$
fixed translations each site is counted at most $s$ times
over the possible origins. Thus the mean deficit of the $s$
words given the indices and $O$ tends to zero. The conditional
word law is asymptotically uniform in mean total variation
by strict maximality of entropy on a fixed finite alphabet.
Arbitrary fixed precision proves the claimed convergence.

### Case 3

Use just one gap vertex $U=\Delta_GY_T$ at a base specified
below, with $z=U$. If $F>\epsilon X$ and $G=kF$, then
$k\le .075/\epsilon=O(H^{1/3})$. Use the base $t+y$.
The source contribution $\Delta_GY_S$ telescopes into $k$
terms of (6) at $w=jF$, $0\le j<k$, all within the margins.
The shell $\Delta_G(Y_T-Y_S)$ has conditional rate $n$
by the same least-corner test. This gives rate $n-o(n)$ for
the $z$ vector, enough for the preceding word argument.

If $F\le\epsilon X$ choose an independent uniform
$j\in\{0,\ldots,L_1-1\}$ and use the base $t+y+jF$
throughout the target array. Include all these choices in
the fixed grid law of §3. For two indices $i<j$ the vector
of differences
$$
   \big(\Delta_{(j-i)F}\Delta_GY_T(t+y+iF)\big)_y
$$
has conditional rate $n-o(n)$ uniformly in the pair.
Indeed its shell has rate $n$, and the source cost is at
most $2L_1$ terms of (6), with displacements $vF,G+vF$,
$0\le v<L_1$. All fit since $G+L_1F\le .0751X$.

For a fixed nonzero Fourier test on any given finite list
of translated sites, let $Z_j$ be its character at the
$j$th base, and let $W_j$ be a bounded test of the local
omissions there, of modulus at most one. The words argument
for each difference gives
$\mathbb E Z_j\overline{Z_i}W_j\overline{W_i}=o(1)$
uniformly for $i\ne j$. Here the expectation includes the
random origin. The $W$ factors depend only on the indices
and $O$. Cauchy gives
$$
          |\mathbb E Z_j W_j|^2
           \le \mathbb E\left|L_1^{-1}\sum_j Z_j W_j\right|^2
           \le L_1^{-1}+o(1),
$$
with the left side averaging also in $j$. This proves the
claim in the last case. It only uses the selected random
base in the limit.

## 5. Compressing the moving sums

For cases 1 and 2 we now show that the uniform difference
at a site remains uniform given suitable data about the
other sites. We use a version of
[the prime sampling argument](paired-intact-diverging.md#2-independence-at-the-central-vertex)
that keeps the entire moving sum, including bounded values.

Write $y$ for the random grid origin. For any target prime
direction $q$ and $v=(l,j)\in\mathbb Z^2$, let $y+v[q]$
mean adding $(l,j)$ to the pair of coordinates for $q$.
The step is $e_q=(0,1)[q]$. Use $w(y)$ for the vector of
local omission units at the target vertices, including the
fixed ordinary advances used below. Thus for each tested
gap turn $Z$ and ordinary time $u$ the actual vertex
unit is
$$
             a(y)=e(2^u Z(y))w_u(y).
$$
This uses only the $w$ factor for that vertex. Suppress the
vertex and time from the notation for the corresponding
edge $A_q(y)=a(y+e_q)\overline{a(y)}$ and moving sum $B_q(y)$.
Exact sliding gives
$$
 B_q(y+2e_q)-B_q(y)=
          A_q(y+(2,0)[q])-A_q(y+(1,0)[q]).                  \tag{8}
$$
In the closed disk this means translation by the right side,
extended continuously by fixing the boundary points. The
identity holds whenever the required positions fit.

Let $c_q(y)$ contain the compactified sums and the pairs of
directions in (5) at all $y+je_q$ on this line, recording
their positions relative to $y$. Include these for each tested
vertex of the prime's own family and each ordinary time
$0\le u<U_*$ for any fixed $U_*\ge1$. Use bounded extensions outside the grid, with
arbitrary values also when defining other arrays there.
Only fixed finite lists of relative positions will enter
any approximation.

For any fixed number $m_0$ of independent prime draws $q_i$,
each uniform from its indicated family of $H$ directions,
and finite $V_0\subset\mathbb Z^2\setminus\{0\}$, we claim
$$
 \mathbb E\ F(z(y)) W(w(y))
     \prod_{i=1}^{m_0}\left[g_i(c_{q_i}(y))
         \prod_{v\in V_0} f_{iv}(y+v[q_i])\right]=o(1).      \tag{9}
$$
Here $F$ is continuous and centered under the product Haar
law of §4, $W,g_i$ are fixed continuous tests on finitely
many coordinates, and $f_{iv}$ are arbitrary arrays, allowed
to depend on the random grid data but fixed before drawing
the primes and the origin. All functions have bound one.
The limit is as $H\to\infty$.

### Sampling many copies of each direction

Fix large integers $L_2,k$. Choose an even integer $h_*>0$
larger than every $|j|$ with $(0,j)\in V_0$, and set
$$
 \mathcal A=\{(0,h_*),(0,2h_*),\ldots,(0,L_2h_*)\}.
$$
Take $D_0$ equal to $V_0$ together with all pairs
$(l,j+s)$ for $l=1,2$, $j$ used in the coefficient tests
$g_i$ and $-L_2h_*\le s\le1$. We may add $(1,0)$ to
ensure this set is nonempty. Then
$\mathcal B=\mathcal A+D_0$ is disjoint from $\mathcal A$
and $|\mathcal B|=O(L_2)$ for the fixed tests.

Sample $m_0 k$ independent prime directions in $m_0$ blocks
of $k$, using the family for $q_i$ throughout block $i$.
For fixed $k$ all are distinct with probability $1-o(1)$.
A label assigns to these directions vectors with exactly
one entry in $\mathcal A$ in each block and all others in
$\mathcal B$. Its $\mathcal A$ position in block $i$ selects
$q_i$. There are
$$
                   E_0=(k L_2 |\mathcal B|^{k-1})^{m_0}
$$
labels. Average (9) over the samples and a uniform label,
translating $y$ by the assigned vector in each sampled
direction. Translation costs $o(1)$ at boundaries for
fixed $k,L_2$. By §4 the $E_0$ translated central $z$'s
converge jointly to independent Haar vectors independent
of their local omission data, since the labels give distinct
translations.

### How many values suffice

For a specified block and shift $v\in D_0$, filling the
selected entry by its value plus $v$ leaves that block
entirely in $\mathcal B$. Hence each neighbor test uses at
most $|\mathcal B|E_0/(kL_2)$ distinct array positions.

For the coefficient tests first replace the selected
$(0,a_*)$ by zero, retaining its position and hence the
chosen prime. Only $E_0/L_2$ indices then remain per block.
At such an index $s$, recover a needed moving sum by
$$
 \begin{split}
 B_q(s+(j+a_*)e_q)=B_q(s+je_q)
   +\sum_{v=0}^{a_*/2-1}\big(&A_q(s+(2,j+2v)[q])\\
                           &-A_q(s+(1,j+2v)[q])\big).
 \end{split}                                                  \tag{10}
$$
Relative to the original label the two vertices of each
edge in this sum are at shifts $(l,j+2v-a_*)$ and
$(l,j+2v-a_*+1)$ in $D_0$. For any fixed family the
vertex arrays $a$ are the same for every prime in that
family. Thus the endpoint values use the filled indices
above without retaining the chosen prime's identity.
The directions in (5) are constant along the line and
may be recorded at the zeroed index.

For fixed $\xi>0$ the coefficient tests need only fixed
precision $\tau>0$ on their compactified arguments to give
product error at most $\xi$. For an initial sum on the right
of (10) use a planar net of sufficiently small mesh times
$\tau$ on the disk of radius $C(L_2+1)/\tau$ and a net of
directions at infinity beyond it. Indeed $P$ is $2$-Lipschitz
and the added sum is $O(L_2)$, so the latter replacement
costs $O(\tau/C)$ for sufficiently large $C$.
This needs only polynomially many choices in $(L_2+1)/\tau$.
Use a mesh of sufficiently small constant times
$\tau/(L_2+1)$ on the endpoint units and fixed nets on
the test directions and neighbor values. Keep the resulting
factors bounded by one and the total error $O(\xi)$.

The logarithm of the number of assignments divided by $E_0$
is at most
$$
               O_\xi(\log(2L_2)/L_2)+O_{\xi,L_2}(1/k).
$$
The first term counts the zeroed indices and the second
the filled indices. At each origin maximize the absolute
sum over labels over all these assignments. For any fixed
assignment, conditional on the central omission data in the
joint limit, the summands are independent centered bounded
variables by §4. The expected maximum divided by $E_0$
is at most a constant times the square root of the last
display with $1/E_0$ added. This follows from the exponential
moment bound for bounded centered real variables, applied to
both parts and both signs and summed over assignments.
The maximum passes to the limit by continuity for fixed
finite nets and fixed label set. Send $k\to\infty$, then
$L_2\to\infty$, then $\xi\to0$. This proves (9), including
the case of no prime draws directly by §4.

## 6. Two conditional product laws

Continue with cases 1 and 2. Use the construction of
[the many-prime proof §4](paired-intact-many.md#4-a-stationary-law-on-the-remote-blocks).
At each site start with the type $T^0(y)=w(y)$. Define
$T^{j+1}(y)$ by keeping $T^j(y)$ and appending, separately
for each family, the empirical law for $q$ uniform in that
family of
$$
    \left(c_q(y),\,
      (U(y+v[q]),T^j(y+v[q]))_{v\in\mathbb Z^2\setminus\{0\}}
    \right).
$$
All levels take values in fixed compact metrizable spaces.
Let $T(y)$ denote their sequence, using the argument to
distinguish a type from a mask. For each family sample
one independent direction $q$. Take a joint weak limit
as $H\to\infty$ of the types, turns and coefficient data
on the grids $y+(l,j)[q]$, $(l,j)\in\mathbb Z^2$, allowing
subselection. Each grid law is stationary in $l,j$ since
the origin was uniform. A path means the sites with one
fixed $l$ on one such grid.

We need the following assertions.

* At one vertex the conditional law of $z$ given its own
  type is product Haar. Indeed products of moments of the
  empirical laws expand as (9), with a fresh prime draw for
  each integral. The previous levels at neighbors are just
  bounded arrays after applying coordinate tests. For a
  finite set of levels this proves independence by continuous
  approximation, first on finite coordinates of the tuple
  and then by products of moments of probability measures.
  All levels together give the assertion.
* For any finite set of vertices of one grid, the $U$ vectors
  conditional on their types have the product of their
  individual laws given their own types. This also holds
  conditional on the types of the **whole grid**.
* If the vertices lie on one path, we may condition on
  their types and **the coefficients of that path**, including
  the moving sums and chosen directions.

For the last two assertions rebase at each vertex in turn.
For each fixed set of offsets this costs $o(1)$ at the
boundary before taking the limit. Given the original arrays
and the origin, the empirical law at the next level gives
the law of the other vertices through any chosen finite
level, including the coefficient tuple at the root. Rebasing
within a path simply reindexes the tuple. Test against
continuous functions of the root vector and its type and
pass to the limit. The conditional law of the other vertices,
and the indicated coefficients when used, given the root
vector and type thus depends only on that type. Applying
this at each vertex gives product. The extension to conditioning
on all grid types follows by adjoining any finite number of
additional vertices and testing against their types.

In particular we will use the second assertion for endpoint
increments on two remote paths. It requires no independence
conditional on the moving sums of their preceding path.

## 7. Two thirds of the supports lie in semicircles

Fix a family, one tested gap turn $Z$ of that family and
an ordinary time $0\le u<U_*$. Write $S_{l,j}$ for the
support of the conditional law of $Z$ at $(l,j)$ given its
own type. Call the site narrow at this time if $2^u S_{l,j}$
lies in a closed semicircle in turns. This is measurable,
for instance by minimizing the mass integral of the distance
to the semicircle over its center. We show
$$
                    \Pr(\text{narrow})\ge 2/3 .               \tag{11}
$$

### Infinite moving sums

If the compactified sum at $(l,j)$ is on the boundary, at
least two of $(l,j),(l,j+1),(l,j+2)$ are narrow. In fact by
(5) and the one-path product law, for every
$y_i\in 2^u S_{l,j+i}$,
$$
      \max_{i=0,1} \Re\big(\kappa_i P(B_{l,j})
                                      e(y_i-y_{i+1})\big)\ge0.
$$
The inequality extends to the product of supports by
continuity. If the first support is not narrow, then for
each middle point one can choose a first point violating
the first edge inequality strictly. All middle and last
points must then pass the second edge. This puts both
their supports in semicircles. The reverse reasoning works
if the last support is not narrow. If both ends are narrow
there is nothing more to prove.

### Finite moving sums

Let $Z_l$ be the event that some moving sum on path $l$ is
finite, meaning its compactified value is in the open disk.
Let $D_l$ be the event that $2^u S_{l,j}$ is a singleton for
every $j$. We claim that almost surely
$$
                         Z_l\ \Longrightarrow\ D_{l+1}\cap D_{l+2}.
                                                                  \tag{12}
$$
Indeed finiteness at a fixed $j$ persists along that parity
by (8). On this event
$$
 B_{l,j+2R}-B_{l,j}
       =\sum_{v=0}^{R-1}(A_{l+2,j+2v}-A_{l+1,j+2v})             \tag{13}
$$
for each positive integer $R$, using the actual edges at the
time in question. The right side is tight on the event of
finiteness since this event is invariant under a shift by
two and the terms on the left are identically distributed
finite variables there.

Given all the types of this grid, the $2R$ edge units in
(13) are independent, since their pairs of vertices are
disjoint. The omission factors are fixed. The conditional
variance of an edge unit, $1-|\mathbb E(A\mid\text{types})|^2$,
is positive if either endpoint has a nonsingleton doubled
support at the specified time. This follows by factoring
the conditional mean into the two endpoint means.
If either $D_{l+1}$ or $D_{l+2}$ fails, the total variance
in (13) therefore diverges as $R\to\infty$, almost surely.
The edges with all integer $v$ cover both paths. By stationarity
in $v$, a variance above a fixed positive rational threshold
cannot occur somewhere but have a last occurrence, since
each possible last index has the same probability.

Here is the needed concentration estimate. For independent
complex summands of modulus at most one with total variance
$V_0>0$, project to the real or imaginary coordinate with
total variance at least $V_0/2$. For one projected summand
$Y$ and an independent copy $Y'$ we have, for $|t|\le1/2$,
$$
 1-|\mathbb E\exp(\mathrm i tY)|^2
      =\mathbb E(1-\cos(t(Y-Y')))
      \ge (2/3)t^2\operatorname{Var}(Y).
$$
The modulus of the characteristic function of the projected
sum is at most $\exp(-t^2 V_0/6)$. Average against the
triangular probability density on $[-s,s]$, $s=1/(2+C)$,
for fixed $C>0$. Its transform
$(\sin(sx/2)/(sx/2))^2$ is nonnegative and bounded below
on $[-C,C]$. It follows that the complex sum has modulus
at most $C$ with probability $O_C(1/\sqrt{V_0})$.

Thus on the type event of divergent variance, the probability
of the right side of (13) having modulus at most $C$ tends
to zero by bounded convergence. Tightness on the finiteness
event excludes their intersection by sending $C$ to infinity.
This comparison used independence given the types alone.
Taking the countable union over $j$ proves (12).

### Counting the paths

Set $E_l=Z_l\setminus D_l$. By (12) the events
$E_{l-1},E_{l-2}$ are disjoint and both imply $D_l$.
Stationarity gives $\Pr(D_l)\ge2\Pr(E_l)$. On $D_l$ every
site is narrow. Outside $D_l\cup E_l$ every triple has at
least two narrow sites. Both events are invariant in $j$,
so
$$
 \Pr(\text{narrow})\ge
    \Pr(D_l)+\tfrac23(1-\Pr(D_l)-\Pr(E_l))\ge\tfrac23 .
$$
This proves (11).

## 8. Counting binary cells at one vertex

The previous sections allow us to choose $U_*$ arbitrarily
large depending on the fixed bounds on $|E|,|V|$ in §2.

Fix a type at one vertex. If a tested gap support is narrow
at $n_*$ times among $0\le u<U_*$, it meets at most
$$
               10(U_*+1)^2 2^{U_*-n_*}                      \tag{14}
$$
dyadic cells of length $2^{-U_*}$. As in
[the individual covering argument](paired-intact-clusters.md#1-a-short-list-of-possible-complete-angles),
choose one semicircle at each narrow time, fix a terminal
angle and lift backwards. An unrestricted time at most
doubles the count. At a narrow time only the common image
of the endpoints can have both predecessors in the
semicircle, so the count increases by at most one. This
gives at most $(U_*+1)2^{U_*-n_*}$ preimages.
As the terminal angle varies in $[0,1)$, the admissible
preimage indices can change only at the forward images of
the chosen endpoints. Counting the open pieces and endpoints
separately gives at most $4U_*+3$ pieces. This proves (14).

In case 1 write $n_{s,x}$ for the count at each tested gap
vertex. To specify the raw vector, first give arbitrary
$U_*$-bit cells for each $U_{s,x}$ with $x\in V\setminus E$.
Give also the cells of $X_{s,x}$ on $E$ using (14).
For each trial recover all $U_{s,x}$ up to $O_V(2^{-U_*})$
in decreasing order of $x$ from the gap differences, since
$G_s>0$. Thus $z$ is determined to the same precision. Its
conditional product Haar law requires
$$
      (r-1)|V|U_*\le r|V|U_* - \sum_{s,x} n_{s,x}
                                    +O_{r,V}(\log(2U_*)).
$$
Indeed a fixed description covers a box of volume at most
$O_{r,V}(2^{-(r-1)|V|U_*})$ in the product torus. Take
expectations and use (11) for each family, whose root has
the same law of the type. This gives
$$
             (2r/3)|E|\le |V|+O_{r,V}(\log(2U_*)/U_*),
$$
contradicting (4) on choosing $U_*$ large.

For the prescribed gap the difference of the two tested
gap vertices is already Haar given the type, since it is
a difference of independent raw ratio coordinates. The
same holds for the two tested vertices in case 2 by §4.
The differences of two cells have length $2^{1-U_*}$,
so (14) for the two counts gives
$$
             n_0+n_1\le U_*+\log_2(200(U_*+1)^4).
$$
This contradicts $\mathbb E(n_0+n_1)\ge 4U_*/3$ already
at $U_*=256$. We have proved the mask counts and the
transfer with boundedly many exceptional primes.

## 9. The transfer at one fixed target step

In case 3 there is just one target direction. Take the
limiting grid of that direction at the random origin of §4
as $H\to\infty$. It is stationary in both spatial indices.
At ordinary time zero the complete target gap vertices form
an independent Haar array, independent of the omission
factors, by §4. Conditional on those factors the actual
vertex units are therefore independent Haar too.

For every fixed $j$ the sum in (13) now consists of
independent Haar units with total variance $2R$. The
tightness argument of §7 shows that the moving sums are
infinite almost surely. Hence by sliding their boundary
directions are invariant under the shift by two sites
within a path. The two rotations in (5) are invariant as
well, since the original paths have length $2H$ and any
fixed translate stays in the same path with probability
tending to one.

These three invariant directions are jointly independent
of the three complete gap vertices of any fixed triple.
Indeed translate a continuous test of the triple by a
uniform number of even steps from $0$ to $2R-2$. Its
average tends to its mean in $L^2$ as $R\to\infty$
by counting the overlapping triples. Stationarity and
invariance allow the same averaging when multiplied by
any bounded function of the three directions. This proves
independence. The two successive edge references of this
triple are independent Haar units by taking successive
ratios of three independent Haar units. Given the directions,
both projections in (5) are then strictly negative with
probability $1/4$. This contradicts (5) at infinity.

This finishes the remaining case. All arithmetic couplings
and all conditioning on continuous omission components were
performed at fixed finite grid size before any limit in
the number of prime directions.

## 10. How many gaps can the second exceptional mask have?

Suppose one mask has a bad gap $G$ and a different mask has
bad gaps
$$
                G\le F_1<\cdots<F_j,\qquad j=2\text{ or }3 .
$$
We prove that $j=3$ is impossible, and for $j=2$ obtain the
divisibility restriction in §1. The prime sets witnessing
the different gaps need not coincide.

### A count using forests

Take a bounded set $V$ of distinct offsets, all multiples
of the primorial through $\sqrt{\ln\ln X}$. For each mask
draw a graph on $V$ with edges $x,x+F$ at its bad gaps $F$.
Require that for some common integer $z$ each edge's smaller
endpoint $x$ has $z+x\in I'$ of §2. All vertices used below
have $z+x\asymp X$. Let $R_s$ be the number of edges in
a spanning forest of graph $s$, including all components.
Write $k_0$ for the number of components in the union of
the two graphs. The necessary bound is
$$
                       2(R_1+R_2)\le3(|V|-k_0).               \tag{15}
$$
As in §2 the bound is used for configurations of bounded
size fixed before choosing $K,c$. If a forbidden configuration
occurred on a contrary sequence, choose $H$ prime directions
for each gap separately, avoiding collisions as in case 1.
Use the same vector of raw turns for the two masks at every
$x\in V$ and test all indicated edges of each gap in its own
family. The proof of (11) applies to every edge.

Choose a distinguished vertex in each component of the
union. For each mask separately subtract the raw angle at
the distinguished vertex from the other angles of that
component and set the distinguished angle to zero.
The resulting $|V|-k_0$ differences between masks away
from the distinguished vertices are still conditionally
independent Haar by the product Haar law of the original
raw differences. In (14) specify one unrestricted cell per
tree of each mask except the $k_0$ trees with a known zero,
then one cell per forest edge. Recover the normalized raw
angles to $O_V(2^{-U_*})$ by walking through the trees.
Thus
$$
 (|V|-k_0)U_*\le 2(|V|-k_0)U_*-\sum_{\text{forest edges}}n_*
                                          +O_V(\log(2U_*)).
$$
Taking expectations and using (11) gives (15).

### One bad gap per mask

For two distinct masks, any two bad gaps $A<B$ satisfy
$$
                      A+2B-3\gcd(A,B)\ge .0777X.              \tag{16}
$$
First, $A+2B<.0778X$ is impossible. Use the sums $D_k$
of the two gaps as in §2, taking $|D_{k+1}|/|D_k|$ as
close to one as needed. For each integer $z$ take all
$A$ edges from the bases $x\in D_k$ with $z+x\in I'$,
and all $B$ edges from the same set with $I'$ shortened
at the right by $B-A$. With $W=|I'|$, the sum of their
ranks over $z$ is $(2W-B+A)|D_k|$, since each graph is
a forest. The number of vertices summed over $z$ is at
most $(W+A)|D_{k+1}|$. The assumed inequality gives
$2(2W-B+A)>3(W+A)$ with fixed slack times $X$,
contradicting (15).

Now if (16) fails, $g=\gcd(A,B)> .0001X/3$. Write
$A=ag,B=bg$ with $a<b$ bounded integers. Take vertices
$0,g,\ldots,(s-1)g$ with $s=2(a+b)-2$ and every edge of
the two lengths within this list. The last smaller endpoint
is $(s-1-a)g=(a+2b-3)g<.0777X$, so the required bases fit
in $I'$ after translation. These offsets are integer
combinations of the gaps. Each graph is a forest and
$2(R_1+R_2)=2(2s-a-b)=3(s-1)+1$, contradicting (15).

### Available displacements

Put $W=|I'|=.0779X+O(1)$ and identify $I'$ with
$[0,W-1]$ by translation. Write $F=F_1$ and $d_i=F_i-F$.
Consider moves of lengths $F$ and $d_i$ for $i>1$ in either
direction, keeping both positions inside $I'$. In the
second graph a move of length $F$ is one edge. A move
$x\mapsto x+d_i$ uses two edges since $x+F_i=(x+d_i)+F$.
Call a positive length $u$ available if every pair of
positions $x,x+u$ in $I'$ can be connected by a bounded
number of these moves within $I'$, with a common absolute
bound. We use only the explicit constructions below.

We show that (15) rules out every such $u$ satisfying
$$
                         W-F-2u\ge .0001X.                   \tag{17}
$$
Let $B_k$ be the set of sums of $G,F,d_i,u$ with integral
coefficients in $[-k,k]$. For fixed $L_0$ greater than the
number of moves needed and any fixed small $\gamma>0$ we
can take $k$ bounded with
$|B_{k+L_0}|\le(1+\gamma)|B_k|$ by polynomial growth.
Write $B=B_k$. For all but $O_{L_0}(\gamma)|B|$ points $x\in B$,
all translates of $x$ by up to $L_0$ signed generator moves
remain in $B$. Indeed for each fixed translate the number
leaving is at most $\gamma|B|$ by injectivity, and the list
is bounded. Call the remaining points interior.

At each integer $z$ take
$$
 E_z=\{x\in B:z+x\in I'\},\qquad
 V_z=E_z\cup(E_z+G)\cup(E_z+F).
$$
Use all $G$ edges from $E_z$ on the first graph and all
$F$ edges there on the second. On the second include also
the $F_i$ edge from $x$ whenever $x,x+d_i\in E_z$.
Its larger endpoint is already in $E_z+F$. The first graph
has rank $|E_z|$, since equal positive increments form paths.
In the second graph restricted to $E_z\cup(E_z+F)$ every
component contains a base. Its largest base $x$ must either
be noninterior in $B$ or satisfy $z+x+u\notin I'$, since
otherwise the available moves connect it to the larger base
$x+u$. Summed over $z$, these possibilities count at most
$(u+O_{L_0}(\gamma)W)|B|$ components.

Moreover
$$
 \begin{aligned}
    \sum_z|V_z|&\le(W+F)(1+\gamma)|B|,\\
    \sum_z|E_z\cup(E_z+F)|&\ge(W+F)(1-\gamma)|B|.
 \end{aligned}
$$
For the first inequality every vertex is in $B_{k+L_0}$ and
the allowed positions span at most $W+F$ integers since
$G\le F$. For the second count each point of $B\cap(B+F)$.
It occurs for $W+F$ choices of $z$ since $F<W$.
Thus the sum of the two ranks over $z$ is at least
$(2W+F-u-O_{L_0}(\gamma)W)|B|$. Under (17), choosing
$\gamma$ small gives some $z$ violating (15).
All generators used for offsets are integer combinations
of legal gaps.

### Applying the obstruction

We use a subtraction rule. If $0<A<B'$ are available,
$A+B'\le W$ and $A$ is at least a fixed positive multiple
of $X$, then $B'-A$ is available. From $x$ move down by
$A$ repeatedly to the residue in $[0,A)$. Move up by
$B'$, down by $A$, then undo the initial descent.
The intermediate positions stay in $[0,W-1]$, and the
number of moves is bounded. We will use the rule only a
bounded number of times.

If $F<W/4$, length $F$ already satisfies (17). Otherwise
for $j=3$ we can use
$$
                      u=\min(d_2,d_3-d_2).
$$
For the second option descend first by $F$ repeatedly,
then move up by $d_3$ and down by $d_2$, and undo the
descent. This works since $F+d_3=F_3<W$ and $F\ge W/4$.
Thus $2u\le .075X-F$, which satisfies (17) and is impossible.

Finally suppose $j=2$ and put $d'=F_2-F$. Using $u=d'$
in (17) shows
$$
      F_2+d'=F+2d'> W-.0001X,\qquad d'\ge .0027X .
$$
If $d'$ does not divide $F$, let $r$ be the positive
remainder of $F$ modulo $d'$. Repeated subtraction gives
the available length $r$, since $F+d'=F_2<W$ and
$F/d'$ is bounded. If $r>d'/2$, subtract $r$ from $d'$,
which is permitted since $r$ is then bounded below by a
fixed multiple of $X$ and $r+d'\le F+d'$. Thus
$u=\min(r,d'-r)$ is available and
$W-F-2u\ge W-F_2>.0001X$, impossible. Hence $F=kd'$
with $k\le26$, as $(k+1)d'\le.075X$.

Choosing $G$ to be the smaller of the two masks' least
bad gaps proves the additional assertion in §1.
