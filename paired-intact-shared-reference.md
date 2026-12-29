# An exact shared reference or an exact shared start at every step

At every legal gap and step a large change in the complete phase
gives **two positive signed means** for the intact odd pairing at
frequency one. Either both means use the same start, or both use
the same physical reference. In the latter case at least **29%**
of row indices give simultaneous gains on the two lists.
The proof compares the remote means to two doubling orbits, one
per parity of the spatial translates. It uses the large atom of
the omitted phase to exclude assignments to the opposite orbit.

The result allows exact agreement throughout the scan. It does
not decide irrationality or force both means to succeed at the
same start in the second case.

## 1. The two alternatives

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) and
the notation of [Weighted §1](paired-intact-weighted.md#1-statement).
For an integer scale $X$ let $I$ be the full consecutive scan
of $t=3n-3+j_0$ with $4\mid n$, $.852X\le n\le.878X$,
$0\le j_0\le11$. Write
$$
 \begin{gathered}
 m=\lfloor\log_2X\rfloor+1,\qquad B=\ln m,\qquad P=m/10,
 \qquad \Pi=\prod_{q\le P}q, \\
 h=2p\Pi,\qquad N=\lfloor X^{.8}\rfloor,\qquad T=Nh,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
The product is over primes. Take any legal strict gap $G$ of
the disjoint trial and any prime $p\in[m^3,2m^3]$ with
$p\nmid G+j$ for every $|j|\le3m$. In particular $G=3g$,
$4\mid g$, $Q_X\mid g$ with
$Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$,
and $m^{1.08}\le G\le .075X$.
With $\Delta_a F(t)=F(t+a)-F(t)$ put
$$
 \begin{aligned}
 V(z)&=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d),
 &D_k(t)&=\sum_{a=1}^k2^{-a}\Delta_h\Delta_G V(t+a)
                          \qquad(k=L,m,\infty),\\
 f(t)&=D_\infty(t),& W(t)&=D_L(t)-f(t).
 \end{aligned}
$$
For $i=0,1$ use the actual and complete turns
$$
 \begin{aligned}
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),&
 Y_{r,i}(t)&=f(t+2rh)-f(t+ih),\\
 g_i(t,r)&=\cos(2\pi(A_{r,i}(t)-Y_{r,i}(t)))
                         -\cos(2\pi A_{r,i}(t)),\\
 g_i(t)&=\mathbb E_r g_i(t,r),&
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|.
 \end{aligned}
$$
The means use all integers $N\le r<2N$ with equal weights.
Here $\|y\|$ denotes distance to the integers. A positive gain
means the actual cosine is smaller than the omitted cosine.
Define
$$
 \begin{aligned}
   \mathcal A&=\{t\in I:g_0(t)>.034,\ g_1(t)>.034\},\\
   \mathcal B&=\{t\in I:t-h\in I,\ g_0(t)>.86,\ g_1(t-h)>.34,
                                                  \ t\in\mathcal Q\}.
 \end{aligned}
$$
In $\mathcal A$ the two means use the same original start.
In $\mathcal B$ the means use **exactly the same physical
reference** $t$, and the two remote lists are offset by precisely
$h$. Here $\mathcal Q$ requires at least $.29N$ common row
indices $r$ with
$$
    g_i(t-ih,r)>\max\{.015,.32\|Y_{r,i}(t-ih)\|\}
                         \qquad(i=0,1).                          \tag{0}
$$
Both inequalities use the same $r$ and reference, with the two
remote positions still separated by $h$.

**Theorem.** At unbounded scales, simultaneously for every legal
strict gap and every legal step, either all discrepancies vanish
modulo one on the scan or $\mathcal A\cup\mathcal B$ is nonempty.
On arbitrarily late whole cells of scales, one can keep
**the same physical start and the same alternative** for each
gap and step across all scales of the cell where they are legal.
In $\mathcal B$ one can also keep the same row indices for (0),
as specified in §7.

More precisely, at every large scale take any $s$ and any integer
$1\le k\le2N$ such that
$$
     \|f(s+2kh)-f(s)\|\ge1/4,\qquad
               [s-h,s+(8N+1)h+40]\subset I .                         \tag{1}
$$
Then some start of the form
$$
                    s+nh+j,\qquad -1\le n\le8N+1,\quad 0\le j\le40
                                                                    \tag{2}
$$
lies in $\mathcal A\cup\mathcal B$. In fact either a site in
(2) lies in $\mathcal A$, or a site of the restricted form
$$
                     s+nh+j,\qquad n\in\{0,2k\},\quad 0\le j\le5
$$
lies in $\mathcal B$.

**Corollary.** In the positive alternative there is a common
set $J$ of one start or two starts separated by $h$ such that
$$
            \frac1{|J|}\sum_{y\in J} g_i(y)>.034
                        \qquad(i=0,1).
$$
Use $J=\{t\}$ in $\mathcal A$ and $J=\{t-h,t\}$ in
$\mathcal B$. Indeed every gain mean is at least
$\rho-1-o(1)>-.166$ by §2. Thus in $\mathcal B$ the averages
exceed $.347$ and $.087$ respectively. On at least $.29N$ common
rows there, the corresponding averages of $g_i(y,r)$ both
exceed $.007$ by §5. These choices persist through the cells
of §7.

The weighted count in §6 bounds the total discrepancy at
reference zero by the counts of these two types of starts,
with a factor $N$ only on the count of $\mathcal A$.

## 2. Shadowing the two means

Suppose (2) avoids $\mathcal A$. At a position $x=s+nh+j$ write
$$
       R(x)=\mathbb E_r e(D_L(x+2rh)),\qquad e(v)=e^{2\pi\mathrm i v}.
$$
The [omission mean](paired-poisson.md#1-statements) and
[reference tail](paired-disjoint.md#2-disjointness-and-exact-cancellation)
give
$$
       g_i(x)=\rho-\Re\big(R(x)e(-f(x+ih))\big)+o(1)
$$
uniformly, where $\rho=e^{-1/(8\ln 2)}>.8349$.
Say a turn $y$ matches $R$ when $\Re\big(R\,e(-y)\big)\ge .80$.
As $x\notin\mathcal A$, at least one of $f(x),f(x+h)$
matches $R(x)$. In particular $|R(x)|\ge .80$.

Use the doubling orbits of
[Every §2](paired-intact-every.md#shadowing-on-the-same-parity).
Fix $n$ and write $R_j=R(s+nh+j)=m_j e(\sigma_j)$.
The complete turns satisfy $f(x+1)\equiv 2f(x)\pmod1$ exactly
by integrality of $V$. The finite remote units square in mean
absolute error $o(1)$ at each advance, by [Threshold (4)](paired-intact-threshold.md#2-detecting-a-large-chord-at-a-fixed-prime).
Centering the sample gives
$$
          |R_{j+1}-R_j^2|\le 1-m_j^2+o(1).
$$
Write $\operatorname{ctr}$ for the representative in $[-1/2,1/2)$.
For $\delta_j=\operatorname{ctr}(\sigma_{j+1}-2\sigma_j)$
this implies
$$
   \cos(2\pi\delta_j)\ge
   \frac{m_{j+1}^2+2m_j^2-1}{2m_j^2m_{j+1}}-o(1)
             \ge \frac{3(.80)^2-1}{2(.80)^3}-o(1)
             =.8984375-o(1).
$$
Indeed the quotient is increasing in $m_j$ at fixed $m_{j+1}$,
and after setting $m_j=.80$ it increases in $m_{j+1}\ge.80$.
Thus $|\delta_j|<.073$. The turns
$$
    \psi_{n,j}=\sigma_j+
        \sum_{l=j}^{39}2^{j-l-1}\delta_l \pmod1
$$
double exactly and differ from the corresponding $\sigma_j$
by less than $.073$.

For indices $n,n'$ of the same parity with $|n-n'|\le N/4$
the means differ by at most $1/4$ by sliding.
Since the moduli are at least $.80$, the direction distance
is $<.051$ in turns. Thus the two doubling orbits have
distance $<.051+2(.073)<1/4$ at all $0\le j\le40$.
Their distances double without wrap and are $<2^{-32}$
for $j\le8$. Any two indices of the same parity in (2)
can be joined by at most 40 such steps for large $N$.
Consequently, putting $\Psi_{0,j}=\psi_{0,j}$ and
$\Psi_{1,j}=\psi_{-1,j}$, for $0\le j\le8$ and $e_0=n\bmod 2$,
$$
    \|\sigma_j-\Psi_{e_0,j}\|<.0731,\qquad
    \Re\big(R_j e(-\Psi_{e_0,j})\big)>.71 .                     \tag{3}
$$

If $y$ matches $R_j$ and $j\le7$ we have the stronger conclusion
$$
                       \|y-\Psi_{e_0,j}\|<.14 .                  \tag{4}
$$
First $\|y-\Psi_{e_0,j}\|<\arccos(.80)/(2\pi)+.0731<.18$.
Also Jensen on the real part of the rotated remote units gives
$\Re(R_{j+1}e(-2y))\ge2(.80)^2-1-o(1)=.28-o(1)$.
Since $m_{j+1}\le1$, it follows that
$$
      \|2y-\Psi_{e_0,j+1}\|
        \le \arccos(.28)/(2\pi)+.0731+o(1)<.28 .
$$
The earlier bound $.18$ and exact doubling select the unwrapped
branch, proving (4).

## 3. When separated, each turn must match its own parity

Write $d_j=\|\Psi_{0,j}-\Psi_{1,j}\|$. For any $j\le7$
such that $d_j>.285$ we claim that at every $0\le n\le4N+1$
the turn $f(x)$ matches $R(x)$.

If this fails at one such $n$, absence of $\mathcal A$ at
$x$ forces $f(x+h)$ to match $R(x)$. Thus $f(x+h)$ lies within
$.14$ of its opposite parity orbit by (4). Since $2(.14)<d_j$,
it cannot match $R(x+h)$. Induction gives this opposite-parity
conclusion for every site from $n+1$ through $n+4N$ at this time.

In particular each complete remote turn $f(x+2rh)$ is
at distance $>.285-.14=.145$ from $\Psi_{e_0,j}$.
The omission $D_L-f$ on this same remote list has distribution
tending to $\rho\delta_0+(1-\rho)\,du$ modulo one, by
[Poisson](paired-poisson.md). At least $\rho-o(1)$ of the
omissions have norm below $.001$. On those rows the actual
remote turn has distance $>.144$ from $\Psi_{e_0,j}$.
This gives
$$
       \Re(R(x)e(-\Psi_{e_0,j}))
          \le\rho\cos(2\pi\,.144)+1-\rho+o(1)<.69 ,
$$
contrary to (3). The argument uses the mass of small omissions
without assuming any independence with the complete turns.

This gives a stronger conclusion one clock earlier. For $j\le6$
and $0\le n\le4N$, an own match is compulsory whenever
$d_j>.21$. It remains to check $.21<d_j\le.285$.
In that case $d_{j+1}>.38$, so $f(x+h+1)$ matches
$R(x+h+1)$ by the preceding paragraph. If $f(x)$ fails
to match $R(x)$, then $f(x+h)$ must match $R(x)$. Its
distance from its own orbit $\Psi_{1-e_0,j}$ is therefore
between $d_j-.14$ and $d_j+.14$, strictly within $(.07,.425)$.
After doubling this distance exceeds $.14$, contrary to (4)
at $x+h+1$.

## 4. Errors at the other times

For $0\le n\le4N$ let $E_j=\|f(x)-\Psi_{e_0,j}\|$.
If $E_j\ge.33$ at some $0\le j\le5$, (3) gives
$$
     \Re(R(x)e(-f(x)))\le.80\cos(2\pi(.33-.0731))<-.034 ,
$$
so $g_0(x)>.86$. Also §3 and (4) imply $d_j\le.21$.
We claim that
$$
                 \|f(x)-\Psi_{1-e_0,j}\|>.22 .
$$
If $d_j\le.105$ this follows from $E_j\ge.33$. Otherwise
$d_{j+1}=2d_j>.21$, so §3 at the next time gives $E_{j+1}<.14$.
Since $E_{j+1}=\|2E_j\|$ we must have $E_j>.43$, proving
the claim by $d_j\le.21$.

If $\Re(R(x-h)e(-f(x)))\ge.49$, the initial distance bound
for $f(x)$ from $\Psi_{1-e_0,j}$ is
$\arccos(.49)/(2\pi)+.0731<.25$. The same Jensen argument
as in (4) gives projection at the next clock at least
$2(.49)^2-1-o(1)$. As this lower bound is negative, divide
by the lower bound $.80$ on the modulus to bound the cosine.
After halving on the unwrapped branch, the distance would be
at most
$$
             \arccos((2(.49)^2-1)/.80)/(4\pi)+.0731/2+o(1)<.22 ,
$$
a contradiction. Thus $g_1(x-h)>.34$ and $x\in\mathcal B$
once (0) is verified below.

Thus if neither $n=0$ nor $n=2k$ yields such a site,
the centered errors at both indices are below $.33$ in
absolute value throughout $0\le j\le5$. As $3(.33)<1$,
they double as real numbers. Hence $E_0<.33/32$ at both
indices, comparing both complete turns to the same orbit
$\Psi_{0,0}$ in contradiction to (1). This proves the local
claim.

## 5. A positive proportion of paired rows in the shared-reference case

Keep a position $x$ as in §4 with $E_j\ge.33$. A row is quiet
if both $W(x+2rh),W(x-h+2rh)$ have norm below $.001$, with
$W$ as in §1. At least $.762N$ rows are quiet by
[Positive Rows (4)](paired-intact-positive-rows.md#3-two-spatially-adjacent-remote-omissions)
at the base $x-h$. Indeed the three independent vertex atoms
have joint mass $\rho^{3/2}>.762$. We also discard $o(N)$
rows where either finite remote unit fails to square at the
next ordinary advance within an error tending uniformly to
zero on the retained rows. This uses the same mean absolute
entering-slot estimate as §2.

For a quiet row with $\|Y_{r,0}(x)\|<.03$, the finite
remote turn lies within $.031$ of $f(x)$, hence at distance
at least $.299$ from $\Psi_{e_0,j}$. Its projection deficit
(one minus its projection on this orbit) is thus at least
$1-\cos(2\pi\,.299)>1.29$. The mean deficit on the full
list is below $.29$ by (3). This excludes fewer than
$(.29/1.29)N<.225N$ rows.

Put $D=\|f(x)-\Psi_{1-e_0,j}\|>.22$.
For a quiet row with $\|Y_{r,1}(x-h)\|<.03$, the finite
remote turn of this second test is also within $.031$ of
$f(x)$. If $D\ge.31$, its projection deficit on the
opposite orbit is at least $1-\cos(2\pi\,.279)>1.18$.
Otherwise $\|2D\|>.38$, so at the next advance its distance
from that orbit is at least $.38-.062-o(1)$. The deficit
there is again above $1.18$ for large scales. The time used
is fixed across all rows in this second test. Applying (3)
therefore excludes fewer than $(.29/1.18)N<.246N$ rows.

More than $.29N$ rows remain. For either comparison there,
write $y=\operatorname{ctr}Y$, $u=\operatorname{ctr}(A-Y)$.
Then $|y|\ge.03$ and $|u|<.002$ by the reference tail bound.
The two sines in the gain $2\sin(\pi y)\sin(\pi(y+2u))$
have the same sign. The gain is bounded below both by
$2\sin(.03\pi)\sin(.026\pi)>.015$ and by
$4|y|\sin(.026\pi)>.32|y|$. This proves (0). At each of
the two starts the other comparison on the same row has the
same remote omission and a reference error $O(1/B)$, so its
gain is at least $\cos(2\pi\cdot.002)-1>-.00008$. Together
with (0) this proves the row assertion of the corollary.

## 6. Weighted count at every scale

Take any nonempty subinterval $I_0$ of $I$ at distance $R_0$
from the complement of $I$, and a sufficiently large fixed $C$.
Use the taper of [Weighted §1](paired-intact-weighted.md#1-statement)
and write
$$
 \lambda(t)=\exp(-\operatorname{dist}(t,I_0)/(CT)),\qquad
 [F]=\sum_{t\in I}\lambda(t)F(t),\qquad
 E=T e^{-R_0/(CT)} .
$$
The local result gives at every sufficiently large scale
$$
  [H_0]\le\max_{N\le r<2N}[\|Y_{r,0}\|]
      \ll N [\mathbf1_{\mathcal A}]+[\mathbf1_{\mathcal B}]+E.            \tag{5}
$$
Indeed for each fixed $r$ the distance $D(t)=\|Y_{r,0}(t)\|$
satisfies $2D(t)-D(t+1)\le\mathbf1_{D(t)\ge1/4}$. Summing
with the taper bounds $[D]$ by a constant times the weighted
count of such crossings plus $O(E)$, since translating the
taper by one costs a factor at most $e^{1/(CT)}$. The outer $9T$ strips
cost $O(E)$. For the other crossings apply (1) with $k=r$
and count (2) by translation for each $n,j$ separately,
with bounded weight ratios. For $\mathcal B$ only twelve
translations are needed. This proves (5).

## 7. Simultaneity through whole cells

Use the cells of [Programmed §1](paired-intact-programmed.md#1-the-count),
dividing each bit range $[2^{m-1},2^m)$ into $10^5$ consecutive
cells with nearly equal numbers of integer scales. We retain the
full scan $I$ of §1 at each scale. On arbitrarily late cells
the theorem holds simultaneously at every scale and for every
legal gap and step. In (5) the term $E$ can then be removed
for $I_0=[2.557X,2.633X]\cap\mathbb Z$.
The physical start $t$, the choice of $\mathcal A$ or $\mathcal B$,
and in the latter case the common set of rows in (0) can be
fixed for each gap and step in the nonvanishing case. This
includes cells in which the short cutoff changes. Each full
signed mean continues to use all rows at its own scale.

Here are details of the overlap argument of
[Weighted §6](paired-intact-weighted.md#6-absorbing-the-endpoints-on-an-unbounded-sequence-of-scales).
Let $S=\sum_{a\ge1}2^{-a}\varphi(a)$, and let $U$ be the
first scale in a cell. At any scale $X$ in it, the interval
$$
         [a_U,b_U]=[\lceil2.5572 U\rceil,\lfloor2.6328 U\rfloor]
$$
has padding $9T$ inside the specified $I_0$ for large $U$,
since $X/U\le1.00002$ and $T=o(X)$. By
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
  f(s+2h)-f(s)\equiv -2^s K S\pmod 1,\qquad
  K=(2^G-1)(2^h-1)(2^{2h}-1)<2^{.0751 U}.
$$

Suppose $S$ is irrational. If in each sufficiently late cell
one could choose a scale and legal gap and step with no
$s\in[a_U,b_U]$ giving distance at least $1/3$, the nearest
integers to $2^s K S$ would double exactly through the
interval. This gives a rational approximation of denominator
$2^{a_U}K$ with error below $2^{-b_U}/(3K)$.
For consecutive cells with first scales $U,U'$ and factors
$K,K'$, multiply the difference of these approximations by
$2^{a_{U'}}KK'$. The result is integral with modulus at most
$$
            (2^{a_{U'}-b_U}K'+2^{a_{U'}-b_{U'}}K)/3=o(1)
$$
since $U'/U\le1.00002$ and $b_U-a_{U'}>.0755U$.
All sufficiently late approximations would thus be equal,
contradicting irrationality. Consequently there are arbitrarily
late cells where every legal gap and step at every scale gives
(1) with $k=1$ inside this interval. The resulting witness is
in $I_0$, so the right side of (5) without $E$ is at least
one, and absorbs $E=o(1)$.

### Retaining one witness

Fix such a cell and any $G,p$ legal together at some scale
in the cell. Write $X_*$ for their first legal scale there
and $N_*,L_*$ for its parameters. At $X_*$ use the local
result at the crossing just found, increasing the threshold
in $\mathcal A$ from $.034$ to $.0345$. This is valid since
$\rho-.0345>.80$ in §2. For the other alternative §4 gives
$g_0(t)>.868$ and $g_1(t-h)>.344$, using $\rho>.8349$.
The count in §5 leaves at least $.291N_*$ common rows since
$.762-.225-.246=.291$ and the numerical bounds on the two
losses are strict with fixed slack. On these rows both gains
exceed $.0153$ and $.326\|Y\|$, with $\|Y\|\ge.03$ in each
comparison, by the same sine bounds.

By the padding of $[a_U,b_U]$, these starts lie in $I_0$
at every scale under consideration. For each such $X$,
the complete turns and length-$m$ references at any fixed
positions are unchanged, since $m,G,h$ are fixed. Also
$$
            0\le N-N_*\le .00002N_*,\qquad
            L\in\{L_*,L_*+1\}.
$$
Passing from the uniform law on $[N_*,2N_*)$ to that on
$[N,2N)$ costs $2(N-N_*)/N$ in total variation by their
overlap. This changes the mean of any gain in $[-2,2]$
by at most $.00016$.

To handle the possible cutoff change, use the original $N_*$
rows at either tested start $y$ and put $z=y+2rh$. Then
$$
      D_{L_*+1}(z)-D_{L_*}(z)
         =2^{-L_*-1}\Delta_h\Delta_G V(z+L_*+1).
$$
This is half the entering term in the ordinary advance.
It is $o(1)$ in probability as a real number, uniformly,
by the [one-slot estimate](paired-intact-weighted.md#2-the-omission-on-a-moving-progression).
Indeed at each of the four arguments, primes between $P$
and $m\exp(\sqrt B)$ occur on an $o(1)$ fraction of the
rows by reciprocal prime summation and rounding. For larger
primes use [Disjoint (4)](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Writing $Z=m\exp(\sqrt B/4)$, their contribution after
scaling has mean at most a constant times
$$
       Z\left(\frac1p+
          \sum_{m\exp(\sqrt B)<q\le4X_*}
                    \left(\frac1{q^2}+\frac1{qN_*}\right)\right)
           =o(1)
$$
over primes $q$, with the step prime $p$ paid separately.
Thus changing the cutoff on these rows costs $o(1)$ in each
signed mean. Together the two changes preserve the asserted
thresholds for the full means at all scales.

In $\mathcal B$, discard from the $.291N_*$ rows the
$o(N_*)$ indices for which the cutoff change alters either
gain by more than $.0001$ or has either real increment above
$.0005$ in absolute value. Thus both omitted turns at both
starts still have norm below $.002$, preserving the corollary.
Since $\|Y\|\ge.03$, both
inequalities in (0) persist. To keep the rows common to
all scales discard also those with $r$ below the largest
$N$ in the cell, at most $.00002N_*$ further indices.
The remainder numbers at least $.29N$ at every such scale,
as claimed.

### Exact agreement

If $S$ is rational, the growing divisibility $Q_X\mid g$
ensures that $2^t(2^G-1)S$ is integral throughout the scan
eventually. Indeed the odd part of the fixed denominator
divides $2^G-1$ once the order of two modulo that part divides
$G$, and $2^t$ clears its power of two. Affine cancellation
then gives $Y_{r,i}(t)\equiv0\pmod1$ for all trials, and
(5) holds without $E$ as well.
