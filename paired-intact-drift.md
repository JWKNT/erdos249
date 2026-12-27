# Keeping the linear variation across overlapping row windows

Use [the weighted moments](paired-intact-moments.md) with the
same notation, frequency one, all original rows, both references
and any legal gap.
The following proof uses its signed estimates (3)–(4) and
the residue transfer (6), with a first derivative in the
argument size.

**Theorem.** On the full scan one of these alternatives holds for
a proportion $1-o(1)$ of the individual legal primes, with the
same choice of alternative.

* More than $X^{.09707}$ starts have $g_p>1/N$.
* More than $X^{.89707}$ starts have $0\le g_p<1/N$.
  Both gains can be taken positive under irrationality.

Here are the local thresholds and constants. Put
$$
 f=.2-.1/\ln2,\quad k=.04134,\quad a=.00672,\quad
 g=k+a=.04806,\quad b=.14426,\quad L_0=.09620.
$$
Take any interval $I$ of $\lfloor X^aT\rfloor$ consecutive starts
in the scan. Take $D_0=\lfloor X^b\rfloor$ or $h_0$.
Call a start a weak success if it has $g_p<1/N$ and satisfies both
inequalities (2) of the moments theorem with these $I,D_0$.
In particular the absolute cap is $2^{-D_0}$ and the discrepancies
are taken on the middle half of this tile. We prove the common
alternative locally with respective counts
$$
                       X^g,\qquad ND_0 X^{-L_0}.                \tag{1}
$$
The full result follows as in §5 of the moments theorem.
The number of complete disjoint tiles has exponent $f-a$.
Keep the more frequent choice among these tiles and average
over primes. The exponents before rounding are $f+k=.09707049\ldots$
and at least $.8+b-L_0+f-a=.89707049\ldots$.

## 1. A common offset with a small total error

Assume positive proportions of primes fail the two local counts,
possibly on different families. Use §§1–4 of
[the angular estimate](paired-intact-angular.md) on the first
family, where each prime has $K_p\le X^g=o(N)$ exceptions.
Those sections apply on this longer interval without change.
The weight is one on the chosen plateau, decays on scale
$mT$ outside it and gives negligible endpoint errors as
$|I|/(mT)\gg m^3$. Take the middle $19/20$ as the plateau
with a fixed extra buffer. We obtain the common periodic
model for the remote means and, by (7) and the propagation
in §4 there, at most $X^{g+o(1)}$ events $|1-x_p(t)|>.1$
on this plateau at **each** legal prime.
Screen the second family for the imaginary estimate as in the
moments proof. If none of its retained primes has an event
in the middle $9/10$, §5 there gives $\gg ND_0$ weak successes
per prime. Indeed $D_0\le h_0$, $T=o(|I|)$ and its late block
still has the same buffers. This contradicts the second family.

Otherwise fix such a prime and event $y$. Put
$R=\lfloor NX^a/1000\rfloor$. For $|i|\le4R$ record the event
pairs $(i,v)$ at $y+2ih+v$, $|v|\le10h$. These have bounded
overlap and all fit the controlled interior since $Nh\le2T$.
Call an index with such a pair occupied.

Use every integer $|j|\le2R$ with remote window $[j,j+N)$.
For each $j$ take $P=\lfloor NX^{-.2}\rfloor$ consecutive
physical windows starting at $j'\in[j,j+P)$. The source at
ordinary offset $n$ is
$$
                    t=y+n+2(j'-N)h .
$$
The remote indices for that source are exactly $[j',j'+N)$.
Call $j$ irregular if these windows change their occupied
membership or any source index $j'-N$ is occupied. At most
$O(PX^{g+o(1)})=o(NX^{-L_0})$ indices are irregular.
Write $L_j(n)$ for the fraction of this packet giving weak
successes at offset $n$. Since $D_0<h$, each start determines
$n,j'$ uniquely for $|n|\le D_0$, and occurs in at most $P$
packets. Consequently
$$
             \sum_{j,\,|n|\le D_0} L_j(n)\le ND_0X^{-L_0}.
$$

Put $\epsilon=10^{-9}$ and $H_*=\lfloor X^{.075}\rfloor$.
For each distinct event offset $v\in[-D_0,2D_0]$ of the
array let $B_v$ count all event pairs in $[v,v+10m]$.
Use the analogous list and $B_{j,v}$ in each remote window,
and write $M_j$ for the number of all pairs in that window.
Then
$$
 \sum_v B_v\le X^{g+o(1)},\quad \sum_v B_{j,v}\ll mM_j,
                \quad \sum_j M_j\le NX^{g+o(1)}.
$$
Choose an integer $w\in[-D_0/4,0]$ with the following properties.

1. For every global offset $v$ avoid
   $[v-5X^{b-g-\epsilon} B_v,v+4H_*]$.
2. All but $o(R)$ windows are typical, meaning $M_j\le X^{k+\epsilon}$
   and $w$ avoids every local interval
   $[v-5X^{b-k-3\epsilon}B_{j,v},v]$.
3. Put
   $$
     \psi_j=\mathbf1_{j\ \mathrm{irregular}}+
             \sum_{|n|\le D_0}\frac{L_j(n)}{1+|n-w|}.
     \qquad \text{Require}\quad
                   \sum_j\psi_j\le NX^{-L_0+o(1)}.             \tag{2}
   $$

Indeed $D_0\ge X^{b-o(1)}$ and $g+.075<b$.
The global exclusions have total length $o(D_0)$, and so do
the local ones at each window satisfying the stated count cutoff.
All but $o(R)$ windows satisfy that cutoff by summing $M_j$.
Averaging over $w$ proves the first two properties with probability
$1-o(1)$. The harmonic sum costs $O(\log X/D_0)$ per unit of
$L_j(n)$ on average, proving the simultaneous selection.

## 2. The two sign tests

Set $z=y+w$ and take centered angles in turns
$x_p(z+2ih)=e(a_i)$, setting magnitudes below $2^{-.75D_0}$
to zero. We have $|a_0|\gg2^{-D_0/4}$ by doubling to $y$.
On $[j,j+N)$ form
$$
 A_j=\sum |a_i|,\qquad S_j=\sum a_i,\qquad
 P_j=\sum \frac{i-j-(N-1)/2}{N}\,a_i.
$$
We will obtain one real $c$, $|c|\le1$, and one real $u$ with
$$
 \begin{aligned}
 |S_j|&\le (X^{-.045}+E_j)A_j+
          C|u|\mathbf1_{A_j\ge |u|/C}+e_1,\\
 c P_j&\ge (r_j-E_j)A_j-e_1,                                 \tag{3}
 \end{aligned}
$$
where
$$
 E_j=X^f\psi_j,\quad e_0=2^{-.4D_0},\quad e_1=X^{.2}e_0,
 \quad r_j\ge r=X^{-.0404},\qquad
 r_j\ge X^{-.006719}\quad\text{except at }o(R)\text{ windows}.
$$
We can take $r_j$ equal to one of these two lower bounds.
At irregular windows the inequalities are trivial with $r_j=r$.

First use $H_*\le s\le2H_*$ backwards from $z$. No event
intervenes in the array by the exclusions in §1. The entire
backward interval is inside the offset list, since $w\ge-D_0/4$.
Thus before truncation the angles at $z+2ih-s$ are exactly
$2^{-s}$ times their values at $z+2ih$. Both reference angles
at an unoccupied source have size $O(2^{-3h})$ at $s=0$ and
divide exactly, since nonoccupation through $10h$ protects
both sites. Put
$$
 F=\sum_{i=j}^{j+N-1}a_i w_p(z+2ih-s),\quad
 W=N^{-1}\sum_{i=j}^{j+N-1} w_p(z+2ih-s),\quad
 V=\Im(F\bar W),\quad J=\Re(F\bar W).
$$
Write $\lambda_s=2\pi 2^{-s}/N$ and $u_s=\arg\Xi(z-s)/\lambda_s$
in principal radians. The values of $u_s$ with
$|u_s|\le X^{.05}$ are identical, by exact doubling from the
larger shift to the smaller with no wrap. Denote this value
by $u$, or set $u=0$ if absent. It is independent of $j$
because $\Xi$ has period $2h$.

For some $\tau=m^{-1-o(1)}$, except on an $O(\psi_j)$
fraction of these shifts at a regular window, we have
$$
       V+\tau\min\big(|J|,\big|J-u_s |W|^2\big|\big)
                    \le X^{-.12} A_j+e_0 .                    \tag{4}
$$
To see this, use (5) of
[§2 of the power count](paired-intact-power.md#2-simultaneous-reference-choices-force-a-one-sided-imaginary-part).
For $j'$ in the packet, the two gains are the real projections
of the brackets
$$
      1-\overline{\Xi(z-s)}^{\,i}(1+\mathrm i\lambda_s F/W)
                         \quad(i=0,1)
$$
against the actual omitted mean times the reference tail factor.
The packet has the same retained entries. Sliding $W$ inside
the brackets and expanding the lifts cost, in units of $\lambda_s$,
$$
 O(X^{-.2}A_j+2^{-s} A_j+N2^{-.75D_0}+N2^{-3h}).
$$
The two outer-column sign choices of that section still supply
a positive proportion of $P=X^{.6+o(1)}$ starts, choosing
imaginary signs opposite to the brackets. The real factors are
bounded above and below by positive constants. Thus a bracket
$1-r' e^{\mathrm i\theta}$ gives a lower bound after dividing by
the real factor of $1-r'+\tau'|\theta|$, $\tau'=m^{-1-o(1)}$,
by $1-\cos\theta$ and $|\sin\theta|$ for principal $\theta$.
Here $1-r'=\lambda_s V/|W|^2+O(\lambda_s^2 A_j^2)$ and the
unrotated argument is $\lambda_s J/|W|^2+O(\lambda_s^2 A_j^2)$.
Its circular distance to the principal argument of $\Xi$
is at least half the absolute difference for large $X$, since
the unrotated argument is tiny. Taking $\tau$ sufficiently small
gives (4) or $\gg P$ weak successes. Indeed a violation gives
both gains $\gg\lambda_s e_0>2^{-D_0}$, and the first has
magnitude $<1/N$ since $s\ge H_*$. The tested offsets
$n=w-s$ are within $O(H_*)$ of $w$, so the violation fraction
is $O(\psi_j)$ by (2).

The second term in the minimum can be smaller only when
$|u_s|\ll A_j$, since $|W|\gg1$. In that case $u_s=u$
because all retained entries are occupied and $A_j\le X^{g+o(1)}$.
The minimum is then at least $|J|-C|u|$. By the unweighted
case of (6) in the moments theorem and freezing at $z+v'G$
on side $v'$,
$$
         \mathbb E_s F\bar W=c_* S_j+
             O(A_j X^{-f+a+o(1)}),\qquad c_*\gg1
$$
with $c_*$ real. The unweighted CRT error is $X^{-.075+o(1)}$
per product, and $c_*$ is the mean square modulus of the
conditional free mean, bounded below by the four-label estimate
(10) of the power count. On exceptional shifts the left side
of (4) is $O(A_j)$ from above. Averaging, using
$\mathbb E|J|\ge |\mathbb E J|$ and $f-a>.049$, proves
the first line of (3).

For the forward test advance each regular window separately
to $z'=y+v-1$, just before its first event after $w$ through
$w+D_0/2$. If none exists then $A_j\ll N2^{-D_0/2}$ and
the second line of (3) is automatic, even with the larger
$r_j$. Otherwise write
$$
 H=\lfloor(v-w)/5\rfloor,\qquad
 L'=z'-z,\qquad H\le s\le2H.
$$
Through $z'$ all remote lifts of the packet double exactly
from their original values at $z$, since no event intervenes.
Retain the lifts at $z'$ having magnitude at least $X^{-5}$.
Their number $D$ satisfies $1\le D\le B_{j,v}\le B_v$, since
each forces an event within $6m$ steps. At least one is
$\gg1$ by the event at $v$. Every retained entry was retained
at $z$, as $L'\le D_0/2$. Write primes on the advanced sums.
Then
$$
    A'_j\gg1,\qquad (A'_j,P'_j)
                 =2^{L'}(A_j,P_j)+O(NX^{-5}).                 \tag{5}
$$
Using the advanced origin and coefficients in the sign argument
and dropping the nonnegative real correction gives
$$
                  V'(s)\le X^{-.12}A'_j                       \tag{6}
$$
except for a fraction $O(\psi_j)$ of the shifts. The deletion
cost is now $O(NX^{-5})$, the offset $n=v-1-s$ is within
$O(H)$ of $w$, and $2H\le D_0/5$. A violation therefore gives
both gains above $2^{-D_0}$ and the first below $1/N$.

## 3. Keeping the linear variation in the weighted moments

Use $d=\log_X D$, $Q=X^{d+\epsilon}$, $l=\log_X H$.
The avoidance tests give
$$
 l\ge b-g+d-2\epsilon,
 \qquad l\ge b-k+d-4\epsilon\quad\text{on typical windows},
 \qquad d\le k+\epsilon\quad\text{there}.
$$
Use $U$ of the moments theorem with normalization $D^{-1/2}$,
first sites at the advanced positions, and signs of the
advanced coefficients as there. For $v_*\ge d/2$ put
$$
 \Phi=(1+tU)^2,\qquad t=m^{-4} X^{d/2-v_*}.
$$
Then $\sup\Phi\ll_\epsilon X^{(2d-2v_*)_+}$ by (3) there,
and the model mean is in $[1,2]$. In the frozen exponents
keep $.2m$ slots and primes through $X^{.2}$, using the
**same** base $z+v'G$ on side $v'$ in every window.
By the proof of (4) there
$$
 \mathbb E_* V'_f\Phi/A'_j\ge X^{-d-v_*-\epsilon-o(1)}.
$$
In applying that estimate at small $d$, keep its explicit
linear lower bound $\gg Y/(BQ\ln X\sqrt D)$ and signed
square upper bound $O(Y/(DQ)+Y/Q^2+Y^2/(D Q^2))$ with
$Y=X2^{-L}$ and $B=\ln m$. The square times $t^2$ is
negligible even for $D=1$ by the factor $m^{-4}$ in $t$.
All constants in the prime exclusions can depend on
$\epsilon$, since $Q\ge X^\epsilon$.

By (6) there, transferring the three degrees separately costs
per product
$$
 X^{o(1)}\left(
     X^{-.17}+H^{-1}(1+X^{d-v_*}Q+X^{d-2v_*}Q^2)
          \right).                                            \tag{7}
$$
Indeed the linear term has total indicator mass $O(t\sqrt D)$
and a single reserved prime, and the square uses (7) of
that proof. The truncation terms use $t\sqrt D\le X^{.025}$.
The modulus with a reserved probe is still $\le X^{.45}$.
For the real mean above use the same expansion taking real
parts. The actual mean of $\Phi$ is bounded by the same
degree estimates (or Cauchy for its linear part) in both
choices of $v_*$ below.

For clarity we give the extension to first derivatives.
In a first-copy exponential restore $2ih/X$ to the normalized
linear prefactor on both sides. In the conjugate opened row
restore $2(j+r)h/X$, $0\le r<N$. Ignoring the other changes,
including the advancement, costs $O(Y(D_0+h+m)/X)$
per product. The Taylor remainder costs $X^{-2f+2a+o(1)}$
since the restored parameters are $O(X^a T/X)$ and phase
derivatives are $O(Y)$. Transfer the linear terms by (7).
Their integrands have the same exponentials times one phase
derivative, a sum of terms $c_n F_n(1-B_n)$ in the notation
of the power count's mixed differences with
$\sum|c_n|\ll Y$. In forming the selected mixed derivatives
this extra factor receives any subset of the selected primes,
giving at most $2^{O(m/\ln m)}=X^{o(1)}$ choices.
Treat a nonempty subset as one additional derivative block
with the same majorants, and bound the undifferentiated
factor by $O(Y)$. Equivalently in the partition expansion
one block may be distinguished, at a cost polynomial in
the number of coordinates. This preserves the summed majorant
bound used for (7). For the factor $j+r$ first divide by
$NX^a$. This weight is bounded with bounded variation, so
summation by parts incurs $O(L_1/N)$ additive error relative
to the uniform residue mass at each modulus $L_1$.
Thus the opened row index contributes its ordinary mean
$j+(N-1)/2$ in the model.

At primes dividing $h$ the two copies share their records,
and all other records of the second are free independently
by invertibility of $2h$. The starting shift $z'-z$ translates
the uniform records, preserving the common distribution.
Conditioning on the shared records, let $\mu(x)$ denote the
free mean first exponential when both normalized endpoint
coefficients change by $x$. Its conjugate is the other mean.
The imaginary coefficients of the linear terms are opposite,
with common first coefficient
$$
                   b_*=\mathbb E_*\Im(\mu'(0)\overline{\mu(0)}).
$$
This is independent of the window and $|b_*|\le X^{o(1)}$.
With the weight these coefficients are multiplied by
$\mathbb E_*\Phi$, up to $X^{o(1)}/Q$. Indeed delete the
probe band at all sites in the derivative integrands.
At a given probe the conditional mean of $\Phi$ given its
record is bounded by centering and independence at the
other probes. Thus the weighted hit probability is $O(1/q)$.
Each deletion costs $O((Y+Y^2)/q)$ per hit. Summing and
then applying the same argument without the weight gives
the asserted error, since the deleted product is independent
of the probe band.

It follows that
$$
 \frac{\mathbb E V'\Phi}{A'_j}
 \ge X^{-d-v_*-\epsilon-o(1)}
       +(\mathbb E_*\Phi)b_*\frac{2hN}{X}\frac{P'_j}{A'_j}
       +O\big(X^{-d-v_*-3\epsilon}\big).                     \tag{8}
$$
Here we need just two settings.
$$
\begin{array}{c|c|c}
 &v_*&\text{signal exponent }d+v_*\\\hline
 \text{all windows}&d&2d\\
 \text{typical windows}&d/2+.000437&1.5d+.000437
\end{array}
$$
For the first, $l>3d+20\epsilon$ by $3g=.14418<b$.
For the second $l>\max(3d,3.5d-.000437)+20\epsilon$
by $3.5k-.000437=.144253<b$. These conditions make (7)
negligible in (8). Also $2f-2a>.098$, $2g=.09612$ and
$f-a+d>d+v_*+20\epsilon$ in both settings. Thus the Taylor
remainder and the derivative deletion errors suffice.

Put $c=-X^{f-\epsilon}b_*2hN/X$. This has modulus at most
one eventually. By (6) the left side of (8) is bounded above
by $O(X^{-.12}+\psi_j\sup\Phi)$. In the first setting
$\sup\Phi=O(1)$ and $f-2g>-.0404$, so we obtain the second
line of (3) with $r_j=r$ and $E_j=X^f\psi_j$. On typical
windows exclude those with $\psi_j>X^{-.102916}$, numbering
$o(R)$ by (2) since $.102916<L_0+a=.10292$. For the rest,
$$
  d+v_*+(2d-2v_*)_+\le
       \max(1.5d+.000437,2.5d-.000437)
                           \le .102913+O(\epsilon).
$$
Hence the error here is negligible and the second setting
gives $r_j=X^{-.006719}$ since
$f-1.5k-.000437>-.006719$. In both cases first lower the
positive multiplier by a fixed factor before undoing (5).
The error $O(NX^{-5})$ is negligible relative to $A'_j\gg1$,
even multiplied by $E_j\le X^{f+o(1)}$. This proves (3).

## 4. Summing between well-chosen cuts

Extend $E$ by zero. Call an integer cut $q$ good if every
interval $[q,q+r')$ and $[q-r',q)$ for integral $1\le r'\le N$
has mean $E$ at most $r/20$. All but $o(N)$ cuts are good
since $\sum E_j/N\le X^{f-L_0+o(1)}=o(r/\ln N)$.
Indeed enlarge any failing length to the next power of two,
losing at most a factor two in its mean, then sum the means
over cuts at each dyadic length. For **every** interval $J$
with good endpoints inside the domain,
$$
                   \sum_J E_j A_j\le (r/20)\sum_J A_j.         \tag{9}
$$
Each absolute mass $|a_i|$ is present on $N$ consecutive
windows. Intersecting them with $J$ gives a prefix, a suffix,
all of $J$ if its length is at most $N$, a complete interval
of length $N$ or the empty set. In the complete case use
the total bound on $\sum E_j$, and otherwise the cut property.
Sum over $i$.

For $J=[q,q+N)$ the identity
$$
      \sum_J P_j=\sum_J\frac{j-q-(N-1)/2}{N}S_j
$$
follows by exchanging the two indices in a square of side $N$.
Hence for such a block with good endpoints, (3), (9) and
$X^{-.045}=o(r)$ give
$$
      r\sum_J A_j\ll Ne_1+|u|\#\{j\in J:A_j\ge |u|/C\}.       \tag{10}
$$
Choose such a block containing at least $N/2$ windows through
the central mark. This is possible since only $o(N)$ cuts
or their translates by $N$ were lost. The bound
$|a_0|\gg2^{-D_0/4}$ implies $|u|\gg r2^{-D_0/4}$ and some
central $j_*$ has $A_{j_*}\ge |u|/C$. Also every $|j|\le R$
satisfies $A_j\ll r^{-1}|u|$. Indeed half of this mass persists
for at least $\lfloor N/2\rfloor$ successive windows in one
direction, by splitting the entries at the midpoint. These
windows fit into a good-ended block of length $N$.

Finally set
$$
 Z_j=c\sum_{v=0}^{N-2}
          \frac{(v+1)(N-1-v)}{2N^2}a_{j+v}+je_1/N.
$$
The centered consecutive kernel difference gives
$N(Z_{j+1}-Z_j)=c P_j+e_1$, including both endpoints of
the kernel. By (3), (9), for good cuts $p<q$ we have
$$
                   Z_q-Z_p\ge\frac1{2N}
                                  \sum_{j=p}^{q-1} r_j A_j .
$$
Thus $Z$ increases along the good cuts, even across irregular
windows. Around $j_*$ choose good cuts enclosing the persistent
half of its mass. The increase is $\gg r|u|$ on this central
segment. To the right or to the left there are therefore
$\gg R$ outward steps starting with that magnitude and the
corresponding sign. The term $je_1/N$ is negligible relative
to $r|u|$. For adjacent good cuts $j,j+1$ along this outward path
with $r_j=X^{-.006719}$, the two absolute endpoint values
are at most $2A_j$. Indeed each sum uses only the entries of
window $j$ and the additive terms are negligible compared
with the magnitudes on this path. The outward step
multiplies the magnitude by at least $1+r_j/(4N)$.
All but $o(R)$ positions have such adjacent cuts and the large
$r_j$. Since $R X^{-.006719}/N\gg X^{.000001}$, this gives
superpolynomial growth, contradicting the interior bound on
$A_j$. This excludes the event case and proves (1).
