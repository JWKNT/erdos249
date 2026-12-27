# Approaching exponent one fifth with consecutive cuts

**Theorem.** Fix $0<a<.2$ and a gap $G_m$ through each bit length $m$.
At all but $o(2^m)$ integer scales with $m$ bits where the gap is legal, one of
the following alternatives holds for a proportion $1-o(1)$
of the legal step primes, with a common choice of alternative.
Use the [original rows and both references](paired-disjoint.md) at
frequency one and put $g_p=\min_i(C_i^{o,p}-C_i^p)$. Each such
prime has more than $X^a$ starts on the full scan with

* $g_p>1/N$, or
* both relative gains (2) of [the moments proof](paired-intact-moments.md)
  and $g_p<1/N$, using $D_0=h_0$ and the contributing tile's
  middle-half discrepancies.

The lower bounds on both gains in the second alternative are
positive for irrational $S$. This
does not exclude eventual exact agreement under rationality.

The [two-length argument](paired-intact-scales.md) gives a smaller
exceptional set of scales, and a larger count in its weak
alternative. Here we can increase the guaranteed count of
simultaneous comparisons. Fixing a cut of the remote interval
while the number of rows varies lets us test two consecutive
cuts. Their signed sums differ by exactly one marked term.
Rectangles at different lengths control the error from the
spatial variation of the summands.

## 1. Tile and two types of packets

Use $Y=2^{m-1}$, $n=\lfloor Y^{.8}\rfloor$,
$\gamma=.1/\ln2$, $f=.2-\gamma$. Fix $0<k<\gamma$ and
$\ell>0$. The exponents produced by this proof can be any
two strictly below
$$
                  f+k,\qquad .2-\ell.                         \tag{1}
$$
Use §1 of the two-length proof, including its partition
of the bit range at changes in $L$. Take $M=m^3$, $h_0=2\Pi$,
$D_0=h_0$, and disjoint tiles of $m^4 n M h_0$ consecutive
physical starts. Use strong count $>Y^k$ at threshold $g_p>1/N$
and weak count $>D_0 Y^{-\ell}$ with $g_p<1/N$ and the two
relative bounds measured on the middle half of the tile.

For each tile the following minimum tends to zero uniformly.
Take the worst fraction of failures of the strong count
over its lengths, and the sum of failure fractions of the
weak count over its lengths divided by $n$. Use the lesser
of those two numbers. Here lengths are the distinct values
$N=\lfloor X^{.8}\rfloor$ in the subinterval being considered.
This suffices by retaining the more frequent type among
$Y^{f+o(1)}$ tiles. Average the failure fractions over
retained tiles and then, for the weak type, over lengths.
Apart from $o(n)$ lengths, almost all primes pass on at
least half of the retained tiles. Each length accounts for
$O(Y^{.2})$ scales. This gives (1), since $f+\gamma=.2$.

Suppose both quantities stay bounded below. As in §1 of
the two-length proof a single length with many strong
failures gives the exact model and at most $Y^{k+o(1)}$
events $|1-x_p|>.1$ on the middle $19/20$ at every prime,
since $Y^k=o(n)$. Screen at each length for the imaginary
estimate, losing a sufficiently small fixed prime fraction.
A positive proportion of primes each have $\gg n$ screened
lengths failing the weak count. Two event-free primes on
the middle $9/10$ would already give the weak count at
every length, so choose one of the former primes $p$ with
an event $y$ there. Put $h=ph_0$.

In the integer array $[-20n,20n)$ record all events at times
$y+2ih+v$, $|v|\le10h$. Include $10n$ indices of extra buffer
on each side for the occupation test only. The total number
of occupied indices and event pairs is $\le Y^{k+o(1)}$ by
bounded overlap. All these times fit the controlled interior.

List the distinct event offsets $v\in[-D_0/2,0]$ in the
array, through zero, with preceding gaps $g_v$ starting at
$-D_0/2$. Let $B_v$ count the array pairs in $[v,v+10m]$,
including those past zero, so $\sum B_v\le Y^{k+o(1)}$.
For fixed $0<\epsilon<\gamma-k$, discard gaps with
$g_v<10Y^{\gamma-k-\epsilon}B_v$. These cost $o(D_0)$.
For each remaining gap take
$$
          z=y+v-1,\qquad H=\lfloor g_v/5\rfloor ,
                  \qquad H\le s\le 2H.
$$
Count every weak success at the chosen lengths of the form
$t=z-s+2(j-N)h$ with $[j,j+N)$ in the array. For each
length the starts are distinct between gaps, shifts and cuts,
by disjointness of the offset ranges and $D_0< h$.
Since $\sum H\gg D_0$, one can select a gap with at most
$O(nH Y^{-\ell})$ such successes over all lengths. Use this
gap throughout.

Put $z_i=z+2ih$ and take $x_p(z_i)=e(a_i)$ in centered turns.
Set magnitudes below $Y^{-5}$ to zero. Some $|a_i|\gg1$
by the event at $v$, and each retained coefficient forces
an event within $6m$ forward steps. Thus, with $D$ the number
retained and $A=\sum|a_i|$,
$$
    1\ll A\le D\le B_v\le Y^{k+o(1)},\qquad
                   D/H\le Y^{k-\gamma+\epsilon}.              \tag{2}
$$
Backward division by $2^s$ is exact prior to truncation.

### Length packets with movable sources

Partition $[n,2n]$ into packets of $U=\lfloor nY^{-.35}\rfloor$
consecutive lengths. Keep packets in which a fixed positive
fraction of lengths belong to our failing screened family
and whose total number of the counted successes on that
family is $O(UH Y^{-\ell})$. Using a small enough density
and a large enough implied constant leaves $\gg n$ family
lengths by the count in §1. Ignore a final incomplete packet.

Use normalized coefficients $b_i=a_i/A$ of total absolute
mass one. At every retained index $i$ test consecutive
windows with starts $i,i+1$ if $i\le0$, or $i-N,i-N+1$
if $i>0$. Thus in the first pair the left cuts are fixed,
and in the second the right cuts are fixed. Call these
the anchored tests. Count duplicates once. Discard packets where
the availability of these tests changes, where a moving cut
passes an occupied index or is within two sites of one, or
where any tested source index $j-N$ is occupied. In the
moving-cut exclusion only use the cut **opposite** the fixed
one. Thus a left pair loses lengths with $i+N$ near an
occupation, and a right pair loses lengths with $i-N$ near
one. These exclusions cost $O(UY^{2k+o(1)})=o(n)$ lengths,
since each of the $O(D+1)$ tests has constant affine speeds
of absolute value one or two at the moving cut and the
source. If two test descriptions coincide at an isolated
length discard its packet too, at the same cost.

The remaining family $\mathcal N$ has $\gg n$ lengths.
Within each remaining packet the retained membership is fixed
for each test and all its sources are unoccupied. Each anchored
pair differs in membership exactly at $i$.

### Signs on the selected subset of a packet

At a fixed test and $s$ the reference starts as $N$ varies
are $b-2Nh$ or $b-4Nh$ with $b=z-s+2ch$ for a fixed integer
$c$. For all but $O(m)$ **test and shift pairs in the packet
altogether**, every requested pair of reference tail signs
is realized at $\gg U$ selected lengths with the sizes in
§2 of [the power proof](paired-intact-power.md). The
constants can depend on the packet density.

Here are details of this assertion. Separate the two speeds.
For any fixed number $J$ of pairs of this speed, suppose the
argument lists of the leading $O(\sqrt{\ln m})$ slots after
$m$ in the six reference labels are disjoint as integers
between pairs. On the **full** packet, the simultaneous
first-hit sign selectors of the power proof tend to independent
events of fixed positive probabilities. In detail put
$B=\ln m$, use the fixed screen parameter $c_0>0$ and the
same two outer sites with hit costs in $[c_0/5,2c_0/5]$
and no other hit up to $c_0/2$. Each prescribed outer sign
uses the appropriate side of the gap. At any tested prime
above $P=m/10$ the packet stride is invertible except at
$p$, which lies above the hit range. The joint factorial
moments for any fixed order transfer by CRT since there are
$m^{O_J(1)}$ labels and primes for fixed orders and the packet
has length $Y^{.45+o(1)}$. Coincident hit residues cost $o(1)$. The primes through $mB^4$ have total hit probability
$O_J(\sqrt B\ln B/B)$ even before checking coincidences.
Above this, each nonzero label difference of size $O(Y)$
has at most $O(m/B)$ prime factors and there are $O_J(B)$
pairs of labels. The sum of the reciprocal collision costs
is therefore $O_J(B^{-4})$. Independent Poisson counts in the
cost bins now follow as in the cited proof. The usual tail
bound for costs above $c_0/2$ is marginal, so its union
over fixed $J$ still loses $o(1)$ of the full packet.
This gives the asserted joint selector law uniformly.
Within any one reference list the labels are disjoint by
legality.

If many pairs are deficient on the selected lengths in the
packet, fix the deficient sign pattern, then greedily choose
$J$ with disjoint lists. Each previously chosen pair forbids
only $O(m)$ others. Indeed a collision forces the other $b$
to differ by one of $O(m)$ specified shifts involving
$0,\pm h,\pm2h$ and $0,\pm G$. Each $b$ determines $s,c$
uniquely because the $s$ range is shorter than $2h$.
The test descriptions have bounded multiplicity.
Choose $J$ so large that the limiting probability of missing
the selector at all $J$ pairs is less than one quarter of
the selected density. Then choose the required lower
proportion at a single pair less than the selected density
divided by $4J$. The union bound would leave more than half
the selected density missing every selector, a contradiction.
This proves the $O(m)$ bound.

### Moving the origin

Also use horizontal packets at a **fixed** $N\in\mathcal N$.
For any fitting start $j$, move it to $j'\in[j,j+U)$
as in §1 of [the drift proof](paired-intact-drift.md).
Exclude indices where this does not fit, where occupied
membership changes, or where any source $j'-N$ is occupied.
For fixed $N$ this costs $O(UY^{k+o(1)})$ starts. At all
others each sign choice occurs $\gg U$ times for every
shift by §2 of [the power proof](paired-intact-power.md).
Here the whole packet is used and the number of weak
successes on the entire tile is at most $D_0Y^{-\ell}=o(U)$
at this length.

## 2. Distances and two centered moments

Write $I=[j,j+N)$ for a fitting window and use
$$
 \begin{gathered}
 w_i=w_p(z_i-s),\qquad
 F_I=\sum_{i\in I} b_i w_i,\qquad W_I=N^{-1}\sum_{i\in I}w_i,
       \qquad S_I=\sum_{i\in I}b_i,\\
 \theta_s=\frac{\arg\Xi(z-s)}{2\pi 2^{-s} A},\qquad
 d_I(s)=\operatorname{dist}_{\mathbb C}(F_I/W_I,\{0,N\theta_s\}).
 \end{gathered}
$$
The principal argument is common to all sources by $2h$
periodicity. Uniformly $W_I=\rho+o(1)$, $|w_i|=1$.
For $r=1,2$ let $c_{t,N}^{(r)}$ be the value
$((t-(N-1)/2)/N)^r$ minus its mean over $0\le t<N$. Put
$$
 T_I=\sum_{r=1}^2\left|\sum_{t=0}^{N-1}c_{t,N}^{(r)} b_{j+t}\right|,
 \qquad R=H^{-1}+Y^{-.16},\qquad Q=Y^{-\ell}+H^{-1}.
$$
Hereafter $\lesssim$ permits a factor $Y^{o(1)}$, uniformly.

There are nonnegative costs $p_I$ for every window, and
alternative costs $e_I$ at the anchored tests, satisfying
$$
 \begin{aligned}
 \mathbb E_s d_I(s)&\lesssim R+Y^{-f}T_I+p_I,
            & n^{-1}\sum_{j}p_{[j,j+N)}&\lesssim R,\\
 \mathbb E_s d_I(s)&\lesssim R+Y^{-f}T_I+e_I,
            &\sum_{I\ \mathrm{anchored},\ |I|=N}e_I&\lesssim Q
 \end{aligned}                                                  \tag{3}
$$
for each $N\in\mathcal N$. To see this, in the sign test
(4) of §2 of the drift proof use tolerance $Y^{-.16}$
in place of $Y^{-.12}$. In both packets the sliding and
length errors in units of $\lambda=2\pi 2^{-s} A/N$ are $O(Y^{-.35})$, the
truncation cost is $O(nY^{-5})$, and $H$ grows as a fixed
positive power by (2). Indeed within either packet $F_I$ stays fixed while $W_I$ and
the relative value of $\lambda$ change by $O(Y^{-.35})$.
In the two brackets of the power proof (5), $\Xi$ is common
and the source lifts are $O(2^{-3h})$ by nonoccupation at
the source index through $10h$ ordinary steps. Thus one can
keep the brackets at the violating test and choose the signs
on the other starts. As $2H\le D_0/5$, a violation gives $\gg U$ weak
successes by that proof, outside the deficient pairs on
length packets. Thus
$$
 \Im(F_I\overline{W_I})+
     \tau |W_I|^2\operatorname{dist}(\Re(F_I/W_I),\{0,N\theta_s\})
                       \le Y^{-.16},
               \qquad \tau=m^{-1-o(1)}                         \tag{4}
$$
holds on every shift at a regular horizontal start. For
$p_I$ use the irregularity indicator, of average
$\lesssim Y^{k-.35}\le R$. In an anchored packet a
violation at even one of its selected lengths suffices,
using that length as representative. For $e_I$ use the
fraction of shifts deficient or with a violation anywhere
in that packet at that test. Its sum is $O(m/H+Y^{-\ell})$
by the disjoint count in §1. This is where the count over
the entire packet is used.

For (3) it remains to show
$$
       |\mathbb E_s\Im(F_I\overline{W_I})|
                                \lesssim R+Y^{-f}T_I.          \tag{5}
$$
Indeed (4) bounds the positive part outside the exceptional
shifts. Twice its expectation minus the signed expectation
bounds the mean absolute imaginary part, and (4) then bounds
the real distance. All distances are $O(1)$ by the zero
choice.

## 3. Signed estimates with two or four copies

Here are details of the transfer for (5) and for the
rectangle below. Conditional on the common records at primes
dividing $2h$, let $\mu(x)$ be the free mean of one truncated
exponential with normalized endpoint coefficients at
$z+v'G$ on side $v'=0,1$, both translated by $x$. Normalize
by $Y$ and keep $Y2^{-L}$ outside. Put
$$
 \mu_i=\mu(2ih/Y),\qquad \nu_I=N^{-1}\sum_{i\in I}\mu_i,
                  \qquad B_I=\sum_{i\in I}b_i\mu_i .
$$
Use $\mathbb E_*$ for the shared-record average. For any
two fitting windows of the chosen lengths,
$$
 \begin{aligned}
 \mathbb E_s F_I\overline{W_I}
        &=\mathbb E_* B_I\overline{\nu_I}+O(Y^{o(1)}R),\\
 \mathbb E_s F_I\overline{W_I}|W_J|^2
        &=\mathbb E_* B_I\overline{\nu_I}|\nu_J|^2
                                              +O(Y^{o(1)}R).
 \end{aligned}                                                  \tag{6}
$$
In each product expand the one signed sum with absolute
coefficient total at most one. Open each of the other factors
by a separately averaged row index, including both indices
in $|W_J|^2$. Use the truncations of §3 of the drift proof,
$.2m$ slots and primes through $Y^{.2}$. In the affine
prefactors keep $2ih/Y$ and the corresponding normalized
row displacements, ignoring changes of size
$O((h+H+m)/Y)$ at cost $\lesssim Y^{-.2}$. Taylor expand
the product through total degree two. All derivatives
through degree three cost $Y^{o(1)}$ since each phase is
affine with slope $O(Y2^{-L})$. The total remainder is
$\lesssim Y^{-3f}\le R$.

For each term apply the unweighted transfer of §3 of the
moments proof with the derivative extension in §3 of the
drift proof. More explicitly the integrands are products
of at most four exponentials with at most two additional
phase derivative factors. In the mixed difference expansion
assign each selected prime to the exponential part or either
derivative factor. This gives at most $3^{O(m/\ln m)}=Y^{o(1)}$
assignments. Each nonempty derivative factor forms a
distinguished block with the old majorant, each empty one
costs $Y^{o(1)}$. The number of ways of distinguishing two
blocks in a partition is polynomial in $m$. Thus the same
bound $\sum_{D'}D'A_{D'}\le Y^{o(1)}$ holds. The unit
coefficient of $s$ still supplies the single prime
probability even with three rows fixed. At modulus
$L_1=D'Y^{o(1)}\le Y^{.4+o(1)}$ the separately opened row
counts each have additive error $O(L_1/n)$ relative to
uniform mass, including the normalized row powers of
degree at most two by summation by parts. The transfer
therefore costs $\lesssim Y^{-.2}+H^{-1}$ per product.
At primes outside $2h$ the three new row records are free
and independent of the first and one another by
invertibility of $2h$. At the remaining primes all four
share the same record. Restoring the Taylor remainders in
the model proves (6).

Since $\mu_i$ itself is a quadratic in the centered row
coordinate up to $O(Y^{-3f+o(1)})$, with both nonconstant
coefficients $O(Y^{-f+o(1)})$, we have pointwise
$$
             |B_I-S_I\nu_I|\lesssim Y^{-f}T_I+R.              \tag{7}
$$
This proves (5). Also $\mathbb E_*|\nu_I|^2|\nu_J|^2\gg1$
uniformly. Indeed both means equal $\mu(0)+o(1)$ and
$\mathbb E_*|\mu(0)|^2\gg1$ by the unweighted real estimate
of §2 of the drift proof.

## 4. Rectangles and means over all starting positions

Write $S(j,t)$ for the signed difference of the prefix
sums at $j+t$ and $j$. For $N,L\in\mathcal N$ with
$|N-L|\ge c n$, use the four windows
$$
 I=[j,j+N),\quad J=I+L,\quad I'=[j,j+L),\quad J'=I'+N.
$$
Here $c>0$ is small enough that each length has $\gg n$
partners, and all four windows must fit. Write $u_K=p_K$
or, at any anchored test, optionally $u_K=e_K$. We claim
$$
 |S(j,N)-S(j+L,N)|
       \lesssim R+\sum_{K=I,J,I',J'}(Y^{-f}T_K+u_K).          \tag{8}
$$
In fact at each $s$ one has exactly
$F_I-F_J=F_{I'}-F_{J'}$. Approximate each $F_K$ by
$\eta_K |K|\theta_s W_K$ with $\eta_K\in\{0,1\}$,
at cost at most $d_K(s)$. If $\eta_I\ne\eta_J$, the
coefficient of $\theta_s$ in the resulting identity
has modulus at least $\rho c n-o(n)$, since $W_K=\rho+o(1)$
and the second pair contributes $0$ or $\pm L$ after
replacing $W_K$ by $1$. Thus $n|\theta_s|\ll\sum_K d_K(s)$
in this case. If $\eta_I=\eta_J$ the two ratio targets
coincide. In either case
$$
                 |F_I/W_I-F_J/W_J|\ll\sum_K d_K(s).
$$
Multiply by $|W_I|^2|W_J|^2$ before averaging. Apply
(3), (6) and (7). The main term is
$(S_I-S_J)\mathbb E_*|\nu_I|^2|\nu_J|^2$ with positive
multiplier bounded below. This proves (8) with no
first-order error times the possibly nonzero signed mass.

Define
$$
 M_0=\max_{N\in\mathcal N} n^{-1}\sum_j T_{[j,j+N)},\qquad
                         Z=R+Y^{-f}M_0.
$$
All sums over starts use every fitting start. For each fixed
$N$, summing (8) with $u_K=p_K$ gives
$$
       n^{-1}\sum_j|S(j,N)-S(j+L,N)|\lesssim Z                 \tag{9}
$$
for every partner $L$. It follows that there is a real
$m_N$ with
$$
                  n^{-1}\sum_j |S(j,N)-m_N|\lesssim Z .        \tag{10}
$$
Here is the deduction including boundaries. Write
$A(j)=S(j,N)$ and $\mathcal L$ for the partner set.
For any positive difference $l=L'-L$ of partners, compare
$A(j),A(j+l)$ through $A(j-L)$ if it fits, and through
$A(j+L')$ otherwise. At least one fits. By (9) the sum
of absolute differences for this $l$ is $\lesssim nZ$.
The same is true for $l=1$ since
$\sum_j|A(j+1)-A(j)|\le2$. Negative steps follow by translation.
For any $t\ge0$ up to the diameter of the allowed starts,
join $0$ to $t$ in $[0,t]\cap\mathbb Z$ by a shortest path
with steps in $(\mathcal L-\mathcal L)\cup\{1,-1\}$. At
alternate vertices the translates of $\mathcal L$ are
disjoint since an intersection would shorten the path.
They lie in $[n,42n]$, so there are only $O(1)$ steps.
Translate this same path by every fitting $j$ and sum the
differences to obtain (9) for shift $t$. Averaging over
all such shifts and their negatives proves (10) with
$m_N$ the mean.

Repeat the path argument with $\mathcal N$ in place of
$\mathcal L$, now for the prefix sums themselves. For
$l=L'-L$ use $S(j,l)=S(j-L,L')-S(j-L,L)$ when this fits,
and $S(j,l)=S(j,L')-S(j+l,L)$ otherwise. By (10) either
expression is $m_{L'}-m_L$ up to total absolute error
$\lesssim nZ$ over $j$. On unit steps use zero as constant
and $\sum |b_i|=1$. Thus for every $1\le t\le2n$ there is
a constant $m'_t$ with
$$
                 \sum_j|S(j,t)-m'_t|\lesssim nZ.              \tag{11}
$$

To control both centered moments, observe that (11) implies
$$
     \sum_j |S(j,t)-(t/N)S(j,N)|\lesssim nZ,
                           \qquad 1\le t<N,\quad N\in\mathcal N.
                                                                    \tag{12}
$$
In $[j,j+N)$ the mean of all $N$ cyclic sums of length $t$
equals $(t/N)S(j,N)$. Compare each to $S(j,t)$.
For a nonwrapping sum, (11) gives total absolute difference
$\lesssim nZ$ over $j$, since both sums have length $t$.
For a wrapping sum, subtract both from $S(j,N)$ and use
(11) at length $N-t$. Averaging proves (12).

A centered weight $c_t=c_{t,N}^{(r)}$ has $|c_t|=O(1)$
and $|c_t-c_{t-1}|=O(1/N)$. By summation by parts,
$$
 \sum_{t=0}^{N-1} c_t b_{j+t}
    =\sum_{t=1}^{N-1}(c_{t-1}-c_t)
                       \big(S(j,t)-(t/N)S(j,N)\big).
$$
It follows that $M_0\lesssim Z$. Absorbing the term
$Y^{-f+o(1)}M_0$ proves $M_0\lesssim R$ and $Z\lesssim R$.

## 5. Returning to the consecutive cuts

Treat the left endpoints and the right endpoints separately.
Reflect the array for the latter, sending $b_i$ to $b_{-1-i}$
and treating every window and cost as its reflection.
The two centered moments in absolute value are unchanged.
Relations (3), (8) and (10) hold in this notation as well,
since (8) just interchanges the two starts under reflection.
Thus we can write all the anchored windows in one orientation
as $[x,x+N)$, $x\in\mathcal X$, where there is room for
two consecutive lengths to the right. There are $O(D)$
cuts, counting a shared endpoint once. Put
$$
                  M_1=\sum_{x\in\mathcal X}
                \mathbb E_{N\in\mathcal N} T_{[x,x+N)}.
$$
For each cut apply (8) at $j=x$, averaging over $N$ and
uniformly over partners $L$ of $N$. The law of a pair is
bounded by a constant times the uniform product law. Use
$e_K$ on the two edges at $x$ and $p_K$ on the other two.
The starts $x+L$ at fixed $N$, or $x+N$ at fixed $L$,
run injectively over fitting starts. Thus (3), (10) and
$M_0\lesssim R$ give
$$
     \sum_{x\in\mathcal X}\mathbb E_{N\in\mathcal N}
                    |S(x,N)-m_N|
              \lesssim D R+Y^{-f}M_1+Q.                      \tag{13}
$$
In detail $S(x+L,N)$ differs from $m_N$ by $\lesssim R$
on average per cut. Each nonanchored edge costs
$\lesssim R$ on average per cut, and the costs of all
anchored edges sum to $\lesssim Q+Y^{-f}M_1$.

Now average over independent uniform $L,N\in\mathcal N$.
For either $c_t=c_{t,N}^{(r)}$ the change in its moment
under translation of $x$ by $L$ is
$$
  -c_0 S(x,L)+c_{N-1} S(x+N,L)
        +\sum_{t=1}^{N-1}(c_{t-1}-c_t)S(x+t,L).
$$
The coefficients sum to zero, so subtract $m_L$ in each
term. The first term is controlled by (13). The second
costs $\lesssim R$ per cut on average over $N$ by (10),
and the remaining terms cost $\lesssim R$ per cut by
(10) and their $O(1/N)$ coefficients. The translated
moment costs $\lesssim R$ per cut on average over $L$
since $M_0\lesssim R$. Consequently
$$
              M_1\lesssim DR+Y^{-f} M_1+Q,
                \qquad M_1\lesssim DR+Q .                     \tag{14}
$$
By (3) the sum over anchored cuts of the mean distances,
averaged over lengths, is $\lesssim DR+Q$.

Finally fix any retained index $i$. The two adjacent
anchored windows $I,J$ from §1 have $|F_I-F_J|=|b_i|$
and $|W_I-W_J|=O(1/n)$. Hence the modulus of their ratio
difference is $(1/\rho+o(1))|b_i|+O(1/n)$. The corresponding
target difference has modulus zero or $N|\theta_s|$. For
any fixed $s$ the latter lies within $\delta |b_i|$ of
$|b_i|/\rho$ on at most $O(\delta n+1)$ lengths. This follows
by linearity since if any length qualifies then
$|\theta_s|\gg |b_i|/n$. Take $\delta$ small enough after
the density of $\mathcal N$. On averaging,
$$
                |b_i|\ll n^{-1}+\mathbb E_{N,s}(d_I+d_J).
$$
Each anchored test is used at most twice in its orientation.
Summation and (14) imply
$$
           1\lesssim DR+Q
             \le D/H+D Y^{-.16}+Y^{-\ell}+H^{-1}.
$$
Every term decays by a fixed power by (2), $k<\gamma<.16$
and $\ell>0$. This contradiction proves (1).
