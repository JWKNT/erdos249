# Few exceptional scales for both exponents below one fifth

Fix one gap on a bit length, and use
[the common-scale setup](paired-intact-scales.md#1-a-tile-common-to-the-scales)
and [the consecutive cuts](paired-intact-cuts.md).
Write $Y=2^{m-1}$, $n=\lfloor Y^{.8}\rfloor$,
$\gamma=.1/\ln2$, $f=.2-\gamma$. For any fixed $0<a<.2$, outside
$$
                   Y^{1-f/2+o(1)}=Y^{.9721347520\ldots+o(1)}
                                                                \tag{1}
$$
integer scales one common alternative holds at frequency one
for a proportion $1-o(1)$ of the legal primes. Each such prime
has more than $X^a$ starts with
$g_p=\min_i(C_i^{o,p}-C_i^p)>1/N$, or each has more than
$X^a$ starts with $0\le g_p<1/N$ and both relative bounds
as in the consecutive cut theorem. Use only scales where the
gap is legal, with the original odd pairing and all rows.
The exceptional set bound is uniform in the gap.
In particular the conclusion holds simultaneously for up to
$Y^{f/2-\epsilon}$ prescribed gaps, with at most
$Y^{1-\epsilon+o(1)}$ exceptional scales. The weak count uses
both relative tests of the contributing common tiles as before.
The weak bound permits exact agreement. Under irrationality
both gains in it are strictly positive.

Use [the two medians](paired-intact-adjacent.md) to get a strict loss in
the **signed imaginary parts** at one length. The rectangle
argument averaged over the other available lengths has to control
only the drift in these signed parts. Consequently it can afford
polynomial-in-$m$ total errors at the anchors in the real distance
estimate. For the remaining loss we express a short interval
as the difference of two actual windows in two distinct ways.
The short interval is used only in the estimates. All counted
trials still use the full lengths.

## 1. A thin set of lengths and one interval of offsets

Fix $0<\alpha<f/2$, $0<k<\gamma$, $\ell>0$. Work at fixed prime
tolerance as in the common-scale setup. The full-scan exponents
can be any numbers strictly below $f+k$ and $.2-\ell$,
respectively. On a common tile supporting a sparse strong failure
at one length, take an event prime $p$ satisfying both the
imaginary screen and [the short-list screen (1)](paired-intact-adjacent.md).
The second screen is independent of the length and costs $o(1)$
of all primes. We claim there are fewer than $nY^{-\alpha}$
screened lengths with at most $D_0Y^{-\ell}$ weak successes,
where $D_0=h_0$. Suppose otherwise and write $h=ph_0$.

Use §1 of the consecutive cut argument through the choice of
one common ordinary gap. Choose the left and right endpoints
of the spatial array with magnitudes between $20n$ and $21n$,
with no occupations within $m^{40}$ of either endpoint,
possible because the padded list has $Y^{k+o(1)}$ occupations.
Use $10n$ extra positions on both sides for source occupations.
The gaps in ordinary offset are as in
[the original construction](paired-intact-cuts.md#1-tile-and-two-types-of-packets).
By averaging over gaps the selected one has
$O(HY^{-\ell})$ counted weak successes **on average per failing
length**. Thus retain at least half of the lengths with this
bound individually, increasing the constant. We have the
common marks at $z_i=z+2ih$, $x_p(z_i)=e(a_i)$, the unmarked
lifts below $Y^{-5}$ discarded, $b_i=a_i/\sum|a_i|$, and
$$
   \sum |b_i|=1,\quad D=\#\{b_i\ne0\}\le Y^{k+o(1)},
    \quad D/H\le Y^{k-\gamma+\epsilon},\quad H\le D_0/10,
                                                               \tag{2}
$$
with $0<\epsilon<\gamma-k$. Before truncation the lifts divide
by $2^s$ at every remote index for $H\le s\le2H$. All
expectations in $s$ use this interval. In particular the
interval length is at least a fixed power of $Y$.

For every retained $i$ take one anchor window at $j=i$ if
$i\le0$, at $j=i-N$ if $i>0$, with window $[j,j+N)$.
Discard lengths where any anchor has an occupied site within
$10m^{30}$ of the opposite endpoint or of the source $j-N$.
This costs $Y^{2k+o(1)}=o(nY^{-\alpha})$ lengths since both
indices vary at speed one or two. All nearby source references
are now protected, including the one at displacement $h$ by the
ordinary occupation buffer. On site $i$ the one-step change
from $j$ to $j+1$ involves exactly that mark and a zero opposite
endpoint. Write $\mathcal N$ for the remaining lengths, of
size $\gg nY^{-\alpha}$. The oriented anchors at a given length
have bounded multiplicity. Only these anchors are needed.

## 2. A coarse distance estimate at the anchors

Use §§2–3 of [the consecutive cut argument](paired-intact-cuts.md)
with their $F_I,W_I,S_I,T_I,d_I,\theta_s$ and
$R=H^{-1}+Y^{-.16}$. All physical rows and weights here are
those of the original scan. Put $V_I=\Im(F_I\overline{W_I})$.
Write $\lesssim$ for bounds up to $Y^{o(1)}$. We have
$$
 \begin{aligned}
 |\mathbb E_s V_I|&\lesssim R+Y^{-f}T_I,\\
 \mathbb E_s d_I&\lesssim R+Y^{-f}T_I+p_I,\qquad
              n^{-1}\sum_j p_{[j,j+N)}\lesssim R,\\
 \mathbb E_s d_I&\lesssim R+Y^{-f}T_I+e_I,\qquad
             \sum_{I\ \mathrm{anchored},\ |I|=N}e_I\lesssim1.
 \end{aligned}                                                \tag{3}
$$
The first and second lines are unchanged since they involve
only one length and the horizontal packets of $\lfloor nY^{-.35}\rfloor$
starts. Our slightly adjusted array endpoints do not affect
any transfer. For the last line use a horizontal list of
$L_*=\lceil m^{30}\rceil$ consecutive starts from the anchor.
The two prescribed sign choices are available on this list
at every shift. The proof below uses only a cubic polynomial in the
hit indicators and CRT counting. Use the notation
$$
 u_j=|b_j|+|b_{j+N}|,\qquad U_l(j)=\sum_{|v-j|\le 4l}u_v
$$
with the $b$'s extended by zero. On the list the change in
$F_I$ is at most $U_{L_*}(j)$ and that in $W_I$ is $O(L_*/n)$.
Unless one of the cuts gives a counted weak success at this shift,
(4) of the consecutive cut argument follows at the anchor with
an additional error $O(U_{L_*}(j)+L_*/n)$. Indeed choose the two
signs for the original brackets and use their variation in
projection units, as in the original sign test. The parity
factor is unchanged under the move. The first reference gain
is $<1/N$ in magnitude at all these cuts by the protected
sources and $s\ge H$.

Each success at this length affects only $O(L_*)$ anchors,
and $\sum_j U_{L_*}(j)\ll L_*$. The total exceptional shift
fractions are $O(L_*Y^{-\ell})$. Thus on averaging the sign
inequality all additional errors cost $Y^{o(1)}$ summed over
the anchors, including the factor $1/\tau=m^{1+o(1)}$ in the
real distance bound. This proves the last line of (3).

### A polynomial lower bound for the two prescribed signs

Use the two outer reference sites and notation of
[the sign test](paired-intact-cuts.md#signs-on-the-selected-subset-of-a-packet).
Write $B=\ln m$, $b=\sqrt B$ and take the screen constant $c_0>0$
sufficiently small. Prescribe any pair of signs. At a physical
source $t$ take the six reference columns, three endpoints on
each side of the gap. For a hit of a prime $q>P=m/10$ in slot
$m+1+j$, $j\ge0$, its cost is
$$
           (\ln(q/P)+j\ln2)/b .
$$
Use $q\le m^3$ excluding $p$ and $0\le j\le 10B$.
The omission of $p$ and larger primes and of later slots costs
$O(m^{-2})$ deterministically in the reference arguments. Indeed
a site $O(Y)$ has $O(m)$ prime divisors, and later slots have
geometrically decreasing weights.

Let $Z$ be the number of hits of cost at most $.9c_0$ and $Z_i$
the number at the specified outer site of reference $i$ in the
cost bin $[.2c_0,.4c_0]$, using the side producing its prescribed
sign. Let $T$ be the total of $2^{-j}/q$ over the remaining
hits of cost above $.9c_0$, including multiplicities of sites.
With $t_0=m^{-1}\exp(-.7c_0 b)$ the polynomial
$$
                     P_*= Z_0Z_1(3-Z)-T/t_0                  \tag{3a}
$$
is bounded above pointwise by the indicator of the requested
signs with the sizes needed in the cut proof. Indeed positivity
requires exactly the two specified early hits and $T<t_0$.
Each target site then contributes $\gg m^{-1}B^{-1}
\exp(-.4c_0 b)$ with the required sign since the proper divisor
$\text{site}/q>1$ contributes at least a constant times
$\text{site}/(Bq)$ before the slot weight, whereas the other sites together cost $O(t_0)$ by
$V(n)\le n\sum_{q>P,q\mid n}1/q$. The two outer sites
are distinct, and each occurs in just its own reference.

In the independent uniform prime-residue model the mean of (3a)
is at least a fixed $\kappa>0$. Here are details. The marginal
sum of hit probabilities for either target is asymptotic to
$(.4^2-.2^2)c_0^2/(2\ln 2)$, and that for all six columns
is $O(c_0^2)$ by the hit calculation in the sign proof.
The sum of the probabilities of same-prime double hits is $o(1)$.
For primes through $mB^4$ the expected hit count is
$O(\ln B/\sqrt B)$, and multiplicity at one prime is at most six
since the slot range is shorter than $q$. Above $mB^4$ use the
$O(B)$ differences of leading labels and $O(m/B)$ prime divisors
of each nonzero difference. These estimates also make repeated
prime contributions to the third factorial moment $o(1)$.
Thus the main pair term has order $c_0^4$ and the subtracted
third factorial term is $O(c_0^6)+o(1)$. Finally
$\mathbb E T\ll B m^{-1}\exp(-.9c_0 b)$ by summing reciprocal
squares, so its cost is negligible.

All hit predicates in (3a) depend on one residue, and the
polynomial has degree at most three, $O(m^{12})$ terms and bounded
coefficients. Hence on **every** interval of $L=\lceil m^{30}\rceil$
consecutive sources in a progression with stride $2h$ or $4h$ the same
positive lower bound, halved, holds by CRT counting with error
$O(m^{12}/L)$. The step prime was omitted and every other relevant
prime is invertible. This will be used only for the short
horizontal moves.

## 3. How much is lost in the two-length calculation

Take $C=Y^\alpha$. Every length has $\gg n/C$ partners
with separation $\gg n/C$. The identical rectangle (8) of the
consecutive cut proof holds with a factor $C$ on its right.
Indeed the coefficient of $\theta_s$ when $\eta_I\ne\eta_J$
has modulus $\gg n/C$. Use the exact identity
$$
     N W_I-N W_J=L W_{I'}-L W_{J'}
$$
to complement all labels when the primed labels are both one.
When both pairs differ the two remaining terms either have
the same sign, or are a difference of nested sums about a fixed
endpoint. The latter is a sum over $|N-L|\gg n/C$ rows with
mean $\rho+o(1)$ by the four-column omitted law. This row
estimate is uniform on subintervals of that length. In the
proof of [the omitted law](paired-poisson.md) the material
changes are a CRT rounding denominator $\gg n/C$ and the same
shorter length in the tail counts, both still larger than
$Y^{.7}$. The complement interval is part of the longer
remote sum at its own physical source. The rectangle therefore
costs just $C$, with no need to bound a general $o(1)$ error
by $o(1/C)$. Use the signed transfer after multiplying by both
squared denominators exactly as there.

### Mean on an arbitrary large set

Let $d=|\mathcal N|\gg n/C$ after exclusions, $K=Y^{k+o(1)}$
bound the occupation count, $U=\lfloor nY^{-.35}\rfloor$,
$v=Y^{-f}$, $R=H^{-1}+Y^{-.16}$. Write $\lesssim$ for a
uniform loss $Y^{o(1)}$. On fitting starts use the norm
$$
 [A]=\frac1d\sup_{|E|\le d}\sum_{j\in E}|A(j)|.
$$
Extend by zero, restricting each comparison to starts on
which every displayed interval fits. Translation preserves
the norm and restriction only decreases it. It controls the
average over any set of $d$ distinct starts, in particular
over all translates of the length set. It also controls
$n^{-1}$ times the total absolute sum on an array of length
$O(n)$, up to an absolute constant, by partition. Write
$$
 \mathcal M=\max_{N\in\mathcal N}[T_N],\quad
 R_0=R+UK/d+1/d,\qquad Q=R_0+v\mathcal M .
$$
Here $T_N(j)$ is the sum of absolute centered moments from
the cut proof. We have
$$
            D R_0=o(1)
$$
by a fixed power, since $D/H$ has power saving,
$k<.16$ and $2k-.35+\alpha<0$. By (3), $[\mathbb E_s d_I]\lesssim Q$ for every available
length. Indeed one can take the irregularity term $p_I$ to be
the indicator of the excluded horizontal packets, of total
$O(UK)$, as in [the cut proof §2](paired-intact-cuts.md). Also $[b]\le 1/d$.

Let $\Omega(t)$ denote the supremum over shifts $a$ of
$[S_t(j)-S_t(j+a)]$, on fitting pairs, with
$S_t(j)=\sum_{i=j}^{j+t-1}b_i$. For every $N\in\mathcal N$,
$$
                    \Omega(N)\lesssim C^2 Q.                      \tag{4}
$$
Indeed the ordinary rectangle at two lengths separated
by $\gg n/C$ gives $[S_N(j)-S_N(j+L)]\lesssim C Q$.
Apply just the first shortest path of §4 of the cut
proof. Differences of two partners can be realized in
two steps through a common translated start, splitting
into the two possible fitting domains. Unit shifts cost
$2/d$. The path has length $O(C)$ by disjointness of
alternate translates of the partner set. Averages over
every possible displacement in (4) also show
$[S_N-m_N]\lesssim C^2Q$ for the ordinary mean $m_N$.
For fixed $j$ every other start occurs exactly once
among those displacements for which it fits.

### Two representations of a short interval

For $1\le l\le n$ write
$\mathcal A_l=\{L:L,L+l\in\mathcal N\}$ and suppose
$w=\max\mathcal A_l-\min\mathcal A_l\ge Y^{.7}$. Then
$$
            \Omega(l)\lesssim (n/w+(l/n)C^2) Q.                    \tag{5}
$$
Take $L<L'$ the two extreme representatives, $B=L+l$ and
$B'=L'+l$. Express the same short interval $[j,j+l)$
as a difference $I\setminus J$ of nested windows of lengths
$B,L$ and also $I'\setminus J'$ of lengths $B',L'$.
Extend both decompositions to the same side, which always
fits on the long array. Put $U_I=|I|W_I$ temporarily.
The identity $F_I-F_J=F_{I'}-F_{J'}$ and the analogous
identity for $U$ hold exactly.

At each shift, if the labels of $I,J$ agree, then
$(L/B)F_I/W_I-F_J/W_J$ has modulus at most $d_I+d_J$.
Otherwise the coefficient of $\theta_s$ in the identity
has modulus $\gg w$. If the other pair agrees, complement
all labels when needed to leave just one long term.
If both pairs disagree, either the two surviving terms add
with the same sign or they are nested with common endpoint
and length difference $w$. Use the omitted row law on
that difference. Consequently in all cases
$$
 \left|(L/B)F_I/W_I-F_J/W_J\right|
           \ll (n/w)(d_I+d_J+d_{I'}+d_{J'}).
$$
Multiplying by both squared denominators and applying
the four-copy transfer as in the original rectangle gives
$$
           [S_l(j)-(l/B)S_B(j_*)]\lesssim(n/w)Q
$$
on either fitting domain, with $j_*$ the start of $I$.
The positive multiplier is the same for both terms before
taking absolute values and is uniformly bounded below.
Subtract the relation at $j+a$ and use (4) on the at most
four domains for the two extensions to obtain (5).

For $r\le2n$ with $r\ge cC$ and $c$ sufficiently large,
partition $[n,2n]$ into $O(n/r)$ intervals of diameter
at most $r$. Pairs within intervals and Cauchy give
$$
 \sum_{l\le\min(n,r)}|\mathcal A_l|\gg d^2r/n .
$$
The diagonal loss $O(d)$ is absorbed by the choice of $c$.
Thus there is a step $l$ with
$l|\mathcal A_l|\gg d^2 r/(n\log n)$, and hence
$w\gg n r/(C^2 l\log n)\gg Y^{.7}$.
At remaining length $r$ choose this step and subtract it.
Its cost in (5) is $\lesssim C^2(l/r)Q$. The sum of
$l/r$ over the decreasing residuals is $O(\log n)$ by
the harmonic series. Complete the last $O(C)$ unit steps
at $O(C/d)$. Since oscillations are subadditive under
concatenation, this gives
$$
                 \Omega(t)\lesssim C^2Q\quad(1\le t\le2n).
$$
In particular, the cyclic-interval comparison (12) of
the cut proof holds in this norm with that bound, by
using $\Omega(t)$ on the nonwrapping sums and $\Omega(N-t)$ on
complements. Centered summation by parts gives
$\mathcal M\lesssim C^2 Q$. Since $2\alpha<f$, absorption gives
$\mathcal M\lesssim C^2R_0$, $Q\lesssim R_0$.

### Return to the anchors

Use each orientation separately, reflecting the array for the
right anchors as in §5 of the cut proof. This leaves both
absolute centered moments unchanged, with estimates on the
corresponding original windows. The fixed left endpoints $x$
are nonpositive in these coordinates and have room for at
least two lengths to the right. Put
$M_1=\sum_x\mathbb E_N T_N(x)$. Apply the rectangle at $x$,
averaging over $N$ and then its partners $L$, those
lengths in $\mathcal N$ at distance at least $d/10$ from $N$.
Use $e_I$ in (3) on the two edges starting at $x$ and $p_I$
on the others. The translated sum $S_N(x+L)-m_N$ now costs
$\lesssim C^2 R_0$ per anchor on average, by (4) in
the norm above. Each translated distance cost is
$\lesssim R_0$ per anchor. Here the partner distribution
is bounded by a constant times the product measure, so
one can also condition on $L$ for the start $x+N$.
It follows that
$$
  \sum_x\mathbb E_N|S_N(x)-m_N|
       \lesssim C^2 D R_0+C(1+vM_1).                     \tag{6}
$$
Now take $N,L$ independently uniform in $\mathcal N$. In the
[translation formula preceding (14)](paired-intact-cuts.md#5-returning-to-the-consecutive-cuts)
subtract $m_L$ from all the sums of length $L$. Use (6) at
$x$. After summing and averaging,
the translated moment costs $\lesssim C^2 R_0$ per anchor,
as do the second endpoint and the whole interior term.
For the latter use the norm bound on $n^{-1}$ times the
sum over every fitting start and the $O(1/n)$ coefficients.
Thus $M_1\lesssim C^2 DR_0+C(1+vM_1)$, and $vM_1=o(1)$
by a power. Use the signed estimate (3) and $DR=o(1)$ for its first term.
Summing over both orientations shows there is a length
$N\in\mathcal N$ such that
$$
              \sum_{j\ \mathrm{anchored}}
                     |\mathbb E_s V_{[j,j+N)}|=o(1).           \tag{7}
$$
Only the real distance estimates at the anchors could incur
a total error as large as $Y^{o(1)}$. The factor $Cv$ makes
that error negligible here.

## 4. The signed loss at this one length

We give the application of [the median argument §§2–5](paired-intact-adjacent.md)
to spell out the changes of hypotheses. In particular none of its
restrictions on $k$ enter here. Put $V_j=V_{[j,j+N)}$. Each
anchor has all source references clean to distance $10m^{30}$
in spatial index, so the thresholds $B_{j,0},B_{j,1}$ there
can both be taken zero at a negligible error. The relative
parity factor is the same for all horizontal shifts. Thus for
each anchor $j$ and fixed $s$ there is just one choice among
four pairs of signs, based on its two real projections, such
that at every matching cut $j'$ within distance $2l$,
$l\le L_*$, either the cut is a counted weak success or
$$
                V_{j'}\le o(1)U_l(j)+O(L_*/n+Y^{-3}).         \tag{8}
$$
This is (5) of that proof, normalizing by the total mass and
using the change in real projection from the anchor. Only an
unfavorable sine sign costs $O(U_l)$ in projection units, with
multiplier $o(1)$ from the imaginary part of the rotated mean.
Here $H\le s\le2H\le D_0/5$, so the cap and first-reference
upper bound have ample slack.

For each fixed odd $l$ take the two lists $j\pm2t$,
$1\le t\le l$. Use the certificates and $Z$ in the median
argument, with just the four possible constant sign patterns,
writing $Z_j$ for its minimum of maxima of $V_{j'}-V_j$.
As in (10) there,
$$
 \mathbb E_s Z_j\ge c_2 u_j
      -(C_3 e^{-c_3l}+o_l(1))U_l(j)-O_l(n^{-1/2}).             \tag{9}
$$
Indeed the changes have limiting law given by (9) there,
with the $a_i$ replaced by $b_i$. The two finite lists have
independent limiting certificates, independent of the entering
and leaving omitted factors. These laws apply to our ordinary
interval because $H$ is at least a fixed power by (2). The
CRT truncation and low-prime splitting in §§3–4 there cost
$\exp(o(m))/H=o(1)$, and the same disjointness holds for all
these sites. Only a fixed number of cuts is used for (9).
The difference of the right and left medians contains the
independent central jump of mean absolute magnitude
$\gg u_j$. The median comparison gives (9) after normalization
by $U_l(j)+n^{-1/2}$ as in that proof. The sign at the anchor
may depend arbitrarily on the other variables since one takes
the minimum over all four patterns.

For clarity, the tail estimate used with (9) needs only the
**short** lists in (6) there. Up to $m^{.02}$ its exponential
bound uses exactly the extra prime screen of §1 and our
$\exp(o(m))/H$ rounding error. For longer lists cap the last
step at $L_*$ and use the deterministic horizontal availability
from §2 here for each fixed sign. It holds also at spacing
two by the same argument with stride $4h$. This last list
may use the degree-three sign selector instead of the shorter
lists' certificates. A missing pattern at the two short lists
is dealt with by enlarging dyadically until there is a match.
At the first successful larger size $l'$ the sliding estimate
and (8) give
$$
           V_j+Z_j\ll U_{l'}(j)+O(L_*/n+Y^{-3})
$$
unless there is a counted weak success nearby. Since
$\sum_{j\ \mathrm{anchored}}U_t(j)\ll t$, the total expected
cost from enlargement is bounded by
$O(\sum_{t\ge l/2}(t+1)^3 e^{-c_4 t})+o(1)$. Above $m^{.02}$
the tail at $\lfloor m^{.02}\rfloor$ beats all powers of $m$.
Weak successes in the neighborhoods cost
$O(L_*Y^{-\ell})=o(1)$ by the individual gap count at this
length. On the original short lists (8) gives
$V_j+Z_j\le o_l(1)U_l(j)+O_l(L_*/n+Y^{-3})$ whenever all
patterns have a match and there is no success nearby.

Finally $\sum_{j\ \mathrm{anchored}}u_j=1$ counting the anchors
once per retained index, since the opposite endpoint is empty.
Also $D n^{-1/2}=o(1)$. Sum (9) and the last upper bounds,
using (7). We obtain
$$
           c_2\le O(l e^{-c_3l})+
              O\left(\sum_{t\ge l/2}(t+1)^3 e^{-c_4t}\right)+o_l(1),
$$
impossible with $l$ fixed sufficiently large. This proves the
claim on the number of failing lengths.

## 5. Count over scales

At fixed prime tolerance, sum over tile-prime pairs in the
weak branch of the [common-scale argument](paired-intact-scales.md).
The extra short-list screen loses $o(1)$ of the primes. For each
remaining pair with an event, fewer than $nY^{-\alpha}$ screened
lengths fail the weak count on that tile. The no-event case
and strong branch are unchanged. More explicitly, at tolerance
$\eta$ assign a tile to the strong branch if at every length
at most $\eta/10$ of the primes fail the strong count. If at
least half the tiles are of this type, at every length at most
$\eta/5$ of the primes fail on more than half of these tiles.
Otherwise use the remaining tiles. At each length the two
screens together and a possible single event-free prime cost
at most $\eta/10$ of the pairs of a remaining tile and a prime.
The sum over lengths of the fractions of pairs with further
weak failures is $O(nY^{-\alpha})$. Delete the
$O_\eta(nY^{-\alpha})$ lengths where this fraction exceeds
$\eta/10$. At each surviving length all but at most $2\eta/5$
of the primes pass on at least half of these tiles.
There are $Y^{f+o(1)}$ contributing tiles in either case.
Each has $O(Y^{.2})$ integer scales, and the number of common
subintervals is bounded. Diagonalizing in $\alpha\uparrow f/2$
and decreasing the tolerance proves (1). The argument bounds the
number of exceptional scales for each gap. It does not assume
that their positions are independent for different gaps.
