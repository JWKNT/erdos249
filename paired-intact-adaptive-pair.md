# Simultaneous adaptive weights for the intact gains and changed inputs

One bounded weight gives at least **$2.29$ times each discrepancy**
at the two intact references. If either weighted intact gain
is small, this weight also gives strict positive gains for all
marked trials. A second weight gives at least **$2.15$ times
each discrepancy** and simultaneously controls every fixed
marked trial, with no condition on the intact gains.

Both weights use only the finite measured cosine means and
a prescribed taper. The estimates hold at every legal step,
with the original odd pairing, the complete rows and frequency
one. They permit zero discrepancy and do not prove irrationality.

## 1. Statement

Use [Adaptive §1](paired-intact-adaptive-weight.md#1-results-and-the-combined-threshold)
at any sufficiently large scale $X$, for every legal gap $G$
and step $h$. Write $e(x)=\exp(2\pi\mathrm i x)$,
$c(x)=\Re e(x)$, $\rho=\exp(-1/(8\ln2))$, and take
the uniform row mean over $N\le r<2N$. Thus for $i=0,1$
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
 C_i(t)&=\mathbb E_r c(A_i),\qquad H_i(t)=\mathbb E_r\|Y_i\|,\\
 g_i(t)&=\mathbb E_r c(U_i)-C_i(t),\qquad \widehat g_i(t)=\rho-C_i(t).
 \end{aligned}
$$
Here $\|\cdot\|$ denotes circular distance to zero in turns.
Uniformly, $g_i=\widehat g_i+o(1)$ by [Poisson](paired-poisson.md).
Choose a nonempty subinterval $I_0$ of the consecutive scan
$I$ and put $R_0=\operatorname{dist}(I_0,\mathbb Z\setminus I)$.
For a sufficiently large fixed absolute $C_{\rm tap}$ set
$$
 T=Nh,\quad \lambda(t)=\exp(-\operatorname{dist}(t,I_0)/(C_{\rm tap} T)),
 \quad \bar F=\frac{\sum_I\lambda F}{\sum_I\lambda},\quad
 [F]_\omega=\frac{\overline{\omega F}}{\bar\omega},\quad
 \mathcal B=\frac{T e^{-R_0/(C_{\rm tap}T)}}{\sum_I\lambda}.
$$

At any start a **marked trial** is any prescription from
[All Changes §1](paired-intact-all-changes.md#1-statement)
with at least one marked address. This includes its real
coefficients $|\ell|>m^{500}$ at arbitrary addresses
$(u,v,j)$ subject to its budget (3), and simultaneous
permitted unmarked choices including the late options.
Use $R_t$ for the turn subtracted in such a trial and put
$$
  m_R(t)=|\mathbb E_r e(A_i-R_t)|,\qquad
  g_i(R_t)=\mathbb E_r(c(U_i)-c(A_i-R_t)).
$$
The modulus is independent of $i$. Call a sequence **admissible**
if at each consecutive pair at least one mark at $(u,v,j)$
disappears, meaning $j=1$ or no mark at $(u,v,j-1)$ at the
next start. This includes every fixed marked trial, and even
pointwise optimization when the smallest marked slot is fixed.

**Theorem.** There are weights $1\le\omega,\omega'\le K_*$
for an absolute $K_*$, determined solely by $C_i(t)$ on the
scan and the taper, with the following properties.

* Both intact references satisfy
$$
       \boxed{[g_i]_\omega\ge 2.29\,\bar H_i-O(\mathcal B).}   \tag{1}
$$
  Either both $[g_i]_\omega>.27$ or every sequence of marked
  trials satisfies $[m_R]_\omega\le .8346$. This alternative
  allows arbitrary variation from start to start.
* With the second weight, simultaneously for $i=0,1$ and
  every admissible sequence,
$$
 \boxed{[g_i]_{\omega'}\ge 2.15\,\bar H_i-O(\mathcal B),\qquad
        [m_R]_{\omega'}\le .8346+o(1).}                         \tag{2}
$$

Each asserted modulus bound implies $[g_i(R_t)]>.0003$
eventually with its indicated weight. Both intact estimates
also hold with denominator one on the left. On the central
plateau $I_0=[2.557X,2.633X]\cap\mathbb Z$ the boundary
errors can be dropped at unbounded scales simultaneously for
every legal gap and step.

## 2. A four-step angular test

Use $F_{(\theta)}=\theta F_0+(1-\theta)F_1$ for $0\le\theta\le1$.
Define
$$
 E_\theta=\{t\in I:t<\max I,\ \widehat g_{(\theta)}(t)>.5325\},
 \qquad q_\theta=\overline{\mathbf1_{E_\theta}},\qquad
 q_{\min}=\min_\theta q_\theta.
$$
There are only finitely many distinct events on a scan.
The objective is $\bar H_0\ll q_{\min}+\mathcal B$.
Write $f(t)=D_\infty(t)\bmod1$, so $f(t+1)=2f(t)$ in turns.

Set
$$
      B_j(x,d,s)=s c(2^jx)+(1-s)c(2^j(x-d)).
$$
For every $1/2\le s\le1$ and $|d|\le1/2$, there are
$\lambda_0,\ldots,\lambda_3\ge0$ summing to one and
$v\ge0$ such that for every $x$
$$
      \sum_{j=0}^3 \lambda_j B_j(x,d,s)+v(.21-c(x))
                                                    < .3023 . \tag{3}
$$
It suffices to use $d\ge0$ by joint reflection.

The [table](experiments/paired_adaptive_pair.csv) contains 217 rectangles
in $(s,d)$ covering $[1/2,1]\times[0,1/2]$. Each row contains
the two $s$ endpoints in units $1/256$, the two $d$ endpoints
in units $1/512$, then the four $\lambda_j$ and $v$ in units
$10^{-5}$. The [integer verifier](experiments/paired_adaptive_pair.py)
checks the cover and (3) on each rectangle. At both endpoints
in $s$ it checks all vertices in $(x,d)$ at spacing $1/512$.
The cost of passing from vertices to the full rectangle
at each such $s$ is at most
$$
    \frac5{512^2}\left[(2-s)\sum_j4^j\lambda_j+v\right],
$$
by successive linear interpolation and the separate second
derivatives as in Adaptive §2. The bound extends across $s$
by affinity. Cosine upper bounds on the grid use scale
$10^8$ with the rational degree-24 calculation of Adaptive,
shifting by a half turn also for $-c(x)$. Before the final
rational interpolation the absolute integer sums are below
$8\cdot256\cdot10^5\cdot(10^8+1)<2^{62}$.
The maximum including interpolation is below $.302244$.
The verifier also checks $.83498887<\rho<.834989$ via the
positive series for $2\operatorname{arctanh}(1/3)=\ln 2$
and the alternating exponential series.

Take $t$ with $t+3<\max I$. If the dominant reference is
$i$, put $s$ equal to its weight, $x=D_L(t+2rh)-f(t+ih)$ and
$d=f(t+(1-i)h)-f(t+ih)$ in turns. By Adaptive §1
the mixed actual mean after $j$ ordinary advances is
$\mathbb E_r B_j(x,d,s)+o(1)$, uniformly for $0\le j\le3$.
If $g_i(t)>.626$, then $\mathbb E_r c(x)<.21$ eventually.
Thus (3) forces at least one of the mixed actual means
below $.3023+o(1)$, and $\rho-.5325>.30248$.
Consequently one of these four starts belongs to $E_\theta$.
Conversely, if all four avoid $E_\theta$ then the dominant
individual gain is at most $.626$.

The tapered mass of $\{g_i>.626\}$ is therefore
$O(q_\theta+\mathcal B)$ after normalization. The four
translates change the taper by a bounded factor and the last
four starts cost $O(\mathcal B)$. The charging argument of
[Adaptive §§1,4](paired-intact-adaptive-weight.md) gives
$$
                  \bar H_0\ll q_\theta+\mathcal B.             \tag{4}
$$
Indeed [Threshold §2](paired-intact-threshold.md) controls
$\|f(s+2kh)-f(s)\|$ for $|k|\le\delta' N$ by $1/4$ strictly
outside a bounded number of translates of the exceptional
set and starts with a fixed positive proportion of exceptional
remote rows. Use $s=t+ih$ and the same dominant reference
throughout. Translations of size $O(T)$ and averaging over
the remote rows preserve the bound on the exceptional mass
with $O(\mathcal B)$ endpoint cost. Charge smaller distances
by ordinary doubling and decompose each $r$ as a bounded sum
of such $k$, translating the base for each term. This proves
(4) uniformly, as required.

## 3. One weight for both individual references

For $0<\gamma\le2.292$, there is a fixed $C>0$ such that
$$
       \bar g_i-\gamma\bar H_i\ge-Cq_{\min}-O(\mathcal B)
                    \qquad(i=0,1).
$$
For reference zero use (4) and $g_0\ge-2\pi H_0$.
For reference one write $\ell(t)=\|f(t+h)-f(t)\|$.
Adaptive (8) gives
$$
  |g_1-\rho(1-c(\ell))|\le 2\pi H_0+o(1)\ell,\qquad H_1\le H_0+\ell.
$$
The tapered doubling estimate of
[Weighted §3](paired-intact-weighted.md#3-ordinary-advances-and-the-two-distances)
gives $\overline{1-c(\ell)}\ge3.39\bar\ell-O(\mathcal B)$.
Now $3.39\rho>\gamma$ suffices.

Also Adaptive §2 gives $\bar g_i\ge5.13\bar H_i-.6573$ for
each reference separately. Its invariant limiting law of
$(Y_i,U_i)$ uses only simultaneous doubling and the second
marginal $\rho\delta_0+(1-\rho)\mathrm{Haar}$, both valid
with $i$ fixed. Set
$$
 \widehat P_i=(\overline{\widehat g_i}+.6574)/5.13,\qquad
 D_i=\max(-Cq_{\min},(5.13-\gamma)\widehat P_i-.6575).
$$
Using $|g_i-\widehat g_i|<10^{-5}$ eventually, we have
$\bar H_i\le\widehat P_i$ and
$D_i\le\bar g_i-\gamma\bar H_i+O(\mathcal B)$.

Choose $\alpha_t\in[0,1/3]$ using only the measured means.
Set $\alpha_{\max I}=0$ and let
$$
 h_i(t)=(1-\alpha_t)\widehat g_i(t)+\alpha_t\widehat g_i(t+1)
$$
with the last term suppressed at the final start.
We use two choices, requiring $h_{(\theta)}>c_*$ on $E_\theta$.

| Choice | $\gamma$ | $p$ | $c_*$ |
| --- | --- | --- | --- |
| $\alpha_t=0$ | 2.292 | .232 | .5325 |
| Split as in §5 | 2.151 | .22075 | .4753 |

Define vectors with entries
$$
   R_{i,\theta}=\overline{\mathbf1_{E_\theta}
                                (h_i-\gamma\widehat P_i-.0001)}.
$$
The convex hull of $D$ and $D+4000C R_{\cdot,\theta}$ for
all $\theta$ contains a nonnegative vector. Indeed test
any probability mixture $\theta$. If $\widehat P_{(\theta)}
\ge p$, the first vector works by $(5.13-\gamma)p>.6575$.
Otherwise
$$
       R_{(\theta),\theta}
          \ge (c_*-\gamma p-.0001)q_\theta\ge.00036q_\theta.
$$
This pays $Cq_{\min}$ after multiplication by $4000C$.
Only finitely many distinct vectors occur, so convex separation
from the nonnegative quadrant would contradict this test.

Let $b_\theta$ be the masses on the augmented vectors in
a successful convex combination, using finite support. Set
$$
 B_t=4000C\sum_\theta b_\theta\mathbf1_{E_\theta}(t),\qquad
 W(t)=1+(1-\alpha_t)B_t+
      \frac{\lambda(t-1)}{\lambda(t)}\alpha_{t-1}B_{t-1},
$$
omitting the final summand at the initial start. The taper
ratio bounds $W$ absolutely and $\bar W=1+\bar B$ since
$B_{\max I}=0$. Reindexing gives
$$
 \overline{(W-1)(g_i-\gamma\bar H_i)}
             \ge4000C\sum_\theta b_\theta R_{i,\theta},
$$
using $\widehat P_i\ge\bar H_i$ and the uniform approximation.
This proves $[g_i]_W\ge\gamma\bar H_i-O(\mathcal B)$.
The alternative normalization follows since $\bar W$ is
bounded above and at least one. Use the first row for
$\omega$ and the second for $\omega'$.

For the endpoint conclusion, under irrationality
[Weighted §6](paired-intact-weighted.md#6-absorbing-the-endpoints-on-an-unbounded-sequence-of-scales)
gives $\sum_I\lambda H_i\ge(1-1/N)/3$ on the central plateau at
unbounded scales simultaneously for every legal trial. The
fixed slack to $2.29$ and $2.15$ absorbs the boundary cost
there since $T e^{-R_0/(C_{\rm tap}T)}=o(1)$. Under rationality the
intact gains and discrepancies eventually vanish.

## 4. Single-start estimates for marked trials

With $C_i=C_i^{\rm act}$ we claim uniformly for each marked
trial on consecutive starts in the scan
$$
       (15/4)m_R(t)+2C_i(t)+C_i(t+1)<4.331 \qquad (i=0,1).     \tag{5}
$$
Here $R_t$ alone is used. By [Adaptive §1](paired-intact-adaptive-weight.md)
the actual unit at $t+1$ may be replaced by its doubled
power at $t$ at cost $o(1)$ in row mean. Allow arbitrary
constant rotation at both times. Rotate the modified
summand at $t$ to attain its modulus. With $c(x)=\cos(2\pi x)$
and arbitrary constant turns $\alpha,\delta$ to accommodate
rotations, the left side is bounded above by the row mean of
$$
      F(R_t+\alpha,\delta)=
        \max_z\big((15/4)c(z-R_t-\alpha)+2c(z)+c(2z+\delta)\big)
$$
up to $o(1)$. Here $0\le F\le 6.75$ by averaging in $z$
and the trivial upper bound. It is uniformly Lipschitz.

Use the record proof of All Changes §§3–4 at one start.
The maximum cutoff remains $X^{.05+o(1)}$, now with sum
of log cutoffs at most $(.05+o(1))\ln X$. The single budget
allows using $b=1$ in [Large Sliding (8)–(9)](paired-intact-sliding-large.md).
Take $g=.4,a=3,t_*=2.7$, with $\beta=.05$ and level $.799$
as there. We get
$$
 (A_*,p_{\max},M_1,M_2)
       <(1.5\cdot10^{-7}, .015, 2.2\cdot10^{-6}, 7\cdot10^{-11})
$$
coordinatewise, hence the true upper estimate for $F$ costs
at most $6.75\cdot .0000024+o(1)$ beyond the model mean.
At a selected mark of magnitude $y=|\ell|$ the common prediction
uses cutoff $m^4y$, and reinsertion gives $|\Lambda|\gg y/\ln y$
in All Changes (7), since the coefficient is $\ell$ itself.
Thus the law on a successful candidate hit gives the uniform
integral of $F$ up to $o(1)$ in total expectation, with failure
probability below $.0041+o(1)$.

The [integer verifier for the marked trials](experiments/paired_adaptive_marked.py)
checks these moment bounds by the same rational series as
Large Sliding. It also checks
$$
               \max_\delta\int_0^1 F(x,\delta)\,dx<4.320824 .
$$
Independently round $x,z,\delta$ to the two neighbors with
correct mean on a lift of the grid of size $n=512$. At a
maximizing $z$ the variance error bounds cost at most
$5(30+8+20)/(4n^2)$ in total by the method of Large Sliding
§4. Replacing rounded $z$ with the grid optimum and averaging
uniform rounded $x$ leaves a maximum over the independent
rounded $\delta$. Grid cosines are bounded above using a
lower bound for $\pi$ and the degree-20 Taylor upper bound
after folding to $[0,\pi]$. At scale $10^7$ the integer
maximum after clearing $4n$ is $88484799911$. The bound
$$
   (1-.0041)4.320824+(.0041+.0000024)6.75<4.331
$$
proves (5).

### A dichotomy with no persistence condition

For any marked trial,
$$
                |\mathbb E_r e(R_t)|<.005.
$$
Indeed the same record and hit argument applied to
$1+c(R_t+\delta)$ for arbitrary rotation gives an upper
bound $1+.0041+2\cdot.0000024+o(1)$. The successful hit
contributes mean one up to $o(1)$ in total expectation,
and the test is bounded by two.

The two unit row vectors $1,e(R_t)$ in normalized $L^2$
therefore have Gram matrix of norm at most $1.005$.
Projecting $e(A_i)$ against both gives
$C_i(t)^2+m_R(t)^2\le1.005$. For any prescribed positive
weight $W$, Jensen then gives
$$
                    [C_i]_W^2+[m_R]_W^2\le1.005.
$$
If any sequence of marked trials has $[m_R]_W>.8346$, then
both $[g_i]_W\ge\rho-\sqrt{1.005-.8346^2}-o(1)>.27$.
Taking $W=\omega$ proves the alternative following (1).

### At most one exceptional single change

Fix any positive weight $W$ on the starts. Consider the
family of individual whole integer changes at one address
each with
$$
           m^{500}<X2^{-j}\le |k|X2^{-j}\le X^{.05}.
$$
Then **all but at most one** of these changes satisfy
$[m_R]_W\le.712$ and hence $[g_i(R)]_W>.122$ for both
references eventually. In particular $W$ can be the intact
weight in (1). No admissibility condition is used.

For two distinct such changes $R,S$ at the same address,
the difference is a whole action of magnitude
$y=|k-k'|X2^{-j}$ between $m^{500}$ and $2X^{.05}$.
The proof above with that magnitude gives
$|\mathbb E_r e(R-S)|<.005$. The constant factor two
changes the logarithmic cutoff estimates by $o(\ln X)$.
For distinct addresses use the record for both changes.
Its budget is now at most $(.10+o(1))\ln X$. Apply
[All Changes (5)](paired-intact-all-changes.md) to
$1+c(R-S+\delta)$, with arbitrary $\delta$. At either
chosen address the candidate insertion argument there
applies unchanged, since the other address is distinct.
The test has mean at most $1+.0041+o(1)$ under the
untilted law, and is at most two for every law. Hence
$$
 |\mathbb E_r e(R-S)|\le
 .0041+2(.00036+.00254+.000053/(1-.364))+o(1)<.011.
$$
The same Gram estimate on $e(R),e(S)$ gives
$[m_R]_W^2+[m_S]_W^2\le1.011<2(.712)^2$, as claimed.
It works also for two sequences in this family that
choose distinct changes at every start.

## 5. Controlling every admissible sequence

Set $u=.8346$, $b=.82876$, $L_*=4.331$, and
$$
    x_t=\frac{L_*-\max_i(2C_i(t)+C_i(t+1))}{3.75},
    \quad
    \alpha_t=
    \begin{cases}
       0 & x_t\le u,\\
       (x_t-u)/(3(x_t-b)) & x_t>u .
    \end{cases}
$$
For the final start put $\alpha_t=0$ and suppress the
extra weight of §3. Everywhere $0\le\alpha_t<1/3$.

By (5), $m_R(t)\le x_t$. For every sequence of marked
trials admissible as in §1, All Changes (4) gives
$2m_R(t)+m_R(t+1)\le 3b$ eventually by its strict slack.
Consequently
$$
       (1-\alpha_t)m_R(t)+\alpha_t m_R(t+1)\le u.               \tag{6}
$$
Indeed split this as $(1-3\alpha_t)m_R(t)$ plus
$\alpha_t(2m_R(t)+m_R(t+1))$. This holds away from the
final start. The unboosted tapered mean is at most $b+o(1)$
by averaging the same two-time bound, since normalized
taper variation and endpoint mass are $o(1)$.

For $\widehat g_i=\rho-C_i$ put
$$
    h_i(t)=(1-\alpha_t)\widehat g_i(t)+
                                       \alpha_t\widehat g_i(t+1).
$$
Use parenthesized subscripts $(\theta)$ for the mixture of
coordinates zero and one with probabilities $\theta,1-\theta$.
For $t$ before the final start, whenever
$\widehat g_{(\theta)}(t)>.5325$, one has
$$
                         h_{(\theta)}(t)>.4753.                 \tag{7}
$$
This is immediate at $\alpha_t=0$. Otherwise the lower bound
for the two-time combination of gains with weights $2/3,1/3$
is $\rho-L_*/3+1.25 x_t$. The asserted calculation follows from
$$
 (.5325-.4753)(x-b)-
          (x-u)(.5325-.83498+L_*/3-1.25x)>0,
$$
a quadratic of leading coefficient $1.25$ and discriminant
less than $-10^{-5}$.

This verifies the second row in §3 and proves its intact
estimate. For the marked estimate, (6) gives
$\overline{(\omega'-1)m_R}\le u\bar B$, by the same
reindexing. Since $b<u$, this proves (2).

## 6. Small integer changes with sufficiently many active labels

The weight $\omega'$ also gives the second estimate in (2)
for the following unmarked trials. Use the slot scales
$Y_j=X2^{-j}$, distinguished from $Y_i(t,r)$ by the
absence of row arguments, and $B=\ln m$, $c_j=\ln Y_j/B$,
$1<c_-<2$ as in All Changes. At each $t$ make only
integer changes $k_a(t)$ with $c_j\ge c_-$, $|k_a|Y_j\le
m^{500}$, writing $a=(u,v,j)$ and using no top actions.
Extend the coefficients by zero outside the slots. For a
coefficient array $k$ on the labels define
$$
          Q(k)=\prod_{a:k_a\ne0}\frac{\ln(|k_a|Y_j)}B .
$$
Use any sequence satisfying
$$
        Q(k(t))\ge250,\qquad Q(d(t))\ge100,\qquad
           d_{u,v,j}(t)=k_{u,v,j}(t)-k_{u,v,j-1}(t+1)
$$
at each start, with the second test only at consecutive pairs.

Indeed [Terminal §§2–3,6](paired-intact-terminal-changes.md)
show that $R_t$ has the law in continuous tests of an
atom of mass $1/Q(k(t))$ plus the remaining uniform part,
up to $o(1)$ in expectation. The deterministic prime of the
step gives an arbitrary rotation. For clarity, each fixed
nonzero Fourier coefficient uses that same character of
the deterministic rotation, as multiplying its index by
a fixed nonzero integer changes the miss probability by
$o(1)$ for a bounded number of labels. For growing sets
both the predicted mass and each fixed nonzero Fourier
coefficient tend to zero. This is uniform for varying
translations of any fixed continuous test. Thus §4 uses
a miss bound of $.004$ with no transfer cost and gives (5).

The turn $2R_t-R_{t+1}$ has coefficients $2d(t)$ on the
physical inputs at time $t$. Every nonzero entry has amplitude
at most $3m^{500}$ and $c_j\ge c_--o(1)$. In particular,
it still lies within the cutoff since $c_L=1+o(1)$.
Apply the same one-list law with a slightly smaller fixed
lower exponent. The atom is at most $.01+o(1)$ since
$Q(2d)\ge Q(d)$. Entering terms in the doubled difference
are $o(1)$ in row mean as in §4. The two-time bound of
All Changes §2 is therefore at most
$$
                .827+.173\cdot.01+o(1)<.82876.
$$
This proves the two inputs to §5, so the marked estimate
in (2) holds unchanged for these trials as well.

In particular the result covers every fixed integer trial
with at least one changed position of $c_j\ge250$, since
in a fixed list the smallest occupied index in that column
must supply a difference of at least that exponent. This
includes marked trials by (2). For another example take any
eight nonconsecutive slots at exponents at least two and
change one input at each. Even allowing arbitrary changes
of coefficients with time at those labels, with no zeros,
the two estimates for $Q$ hold for unmarked trials. The
bounds do not extend by this argument to a single change
at an arbitrary exponent below two.

## 7. Absolute differences after arbitrary matched changes

Keep (1) with its finite weight and internal coefficient
$2.292$. For $c(x)=\cos(2\pi x)$ and fixed $K\ge100000$
define
$$
  D_{i,K}(t)=\mathbb E_r\sup_{R\in\mathbb R/\mathbb Z}
     \frac1K\sum_{j=0}^{K-1}
     \left|c(2^j(U_i(t,r)-R))-c(2^j(A_i(t,r)-R))\right|.
$$
Thus even the initial rotation can be chosen after seeing
the row. There is a frequency-one interpretation. Apply
an arbitrary change $R$ on both copies at the initial
start, then at the following starts retain the same
physical inputs and move newly entering terms out of
the readings. More precisely set
$$
 S_0=R,\qquad
 S_{j+1}=2S_j+A_i(t+j+1,r)-2A_i(t+j,r)\pmod1 .
$$
The added increment consists exactly of the entering
remote and reference terms by integrality. As $Y_i$
doubles, the two terms in $D_{i,K}$ are the cosines
at frequency one of $U_i(t+j,r)-S_j$ and
$A_i(t+j,r)-S_j$. In particular $R$ can be any
prescription of [All Changes](paired-intact-all-changes.md)
including any of the interior inputs. The same change
is made to both copies in this comparison. Take
$D_{i,K}=0$ if the window crosses the right end.

The same weight as in (1) satisfies
$$
 \frac{\overline{\omega g_i}}{\bar\omega}
       \ge .5002\,\overline{D_{i,K}}-O_K(\mathcal B)
                                   \qquad(i=0,1).             \tag{8}
$$
For $G_*=(g_0+g_1)/2$ and the **sum** weight
$\omega_{\rm sum}$ of Adaptive (1) we get
$$
 [G_*]_{\omega_{\rm sum}}
       \ge .5458\frac{\overline{D_{0,K}}+
                        \overline{D_{1,K}}}2-O_K(\mathcal B).
                                                               \tag{9}
$$
These statements admit the unbounded-scale endpoint option.
The supremum in $D$ includes all initial changes even though
the weight was chosen from the unchanged finite lists.
Both sides can vanish.

### Absolute projection at two consecutive starts

Write $x=\|y\|\in[0,1/2]$, $\sigma x=\|2x\|$, and
$g(z,y)=|c(z)-c(z+y)|$. The pointwise bound is
$$
 \frac{g(z,y)+g(2z,2y)}2
    \le 4.5797x+V(\sigma x)-V(x),                             \tag{10}
$$
where
$$
    V(x)=4.015264x+.046841x^2-6.943788x^3+2.214520x^4.
$$
By subtracting cosines, the maximum on the left is
$$
  h(x)=\sin(\pi x)
        \max_{0\le r\le1}\sqrt{1-r^2}(1+2kr),
                  \qquad k=2\cos(\pi x).
$$
Indeed $r$ is the absolute cosine of the middle angle
$2\pi z+\pi y$. Differentiating gives the maximizer
$r=4k/(1+\sqrt{1+32k^2})$, including $k=0$ by continuity.

The [rational check](experiments/paired_adaptive_pair.py) verifies
$$
        h(x)/x+(V(x)-V(\sigma x))/x <4.5797
$$
using the limit at zero. At mesh $1/4096$ it bounds the
left side by $4.579558$. The quantities $\sin(\pi x)/x$
and $k$ are bounded above by the degree-16 upper series
for $\sin t/t$ and $\cos t$ at $t=3.14159265x$,
multiplying by $3.14159266$ and two respectively.
Both series bound decreasing functions on the folded
range, and the maximum is increasing in $k$.
Square roots use rational intervals of width $10^{-12}$
from integer square roots.

For interpolation take each fixed $r$ separately before
the maximum. Its sine terms divided by $x$ have total
second derivative bounded by $3\pi^3$, by writing
$\sin(ax)/x=\int_0^a\cos(tx)\,dt$ and using
$2r\sqrt{1-r^2}\le1$. On $[0,1/4]$ the potential quotient
is polynomial with second derivative bounded by $150$.
On $[1/4,1/2]$, $|V|\le4$, $|V'|\le11$ and $|V''|\le28$
give a second derivative bound
$4\cdot5\cdot28+32\cdot3\cdot11+128\cdot2\cdot4=2640$
for the quotient. Thus the total interpolation cost
is at most $2800/(8\cdot4096^2)$. This proves (10).

### Averaging windows

Apply (10) in succession to $z=U_i-R$, $y=Y_i$
and their doubles. Writing $x_j=\|2^jY_i\|$, the sum
of the $K$ absolute differences is bounded by
$$
      4.5797\sum_{j<K}x_j+(7+\pi)(x_0+x_{K-1}).
$$
Indeed $|V(x)|\le7x$ and the two half-weighted endpoint
terms cost at most $\pi x$ each. This bound is independent
of $R$. After averaging over $r$ the mean of $x_j$ is
$H_i(t+j)$ exactly. Therefore
$$
         \overline{D_{i,K}}
          \le e^{K/(C_{\rm tap}T)}(4.5797+2(7+\pi)/K)\bar H_i
          \le 4.58\,\bar H_i
$$
for sufficiently large scales. Equations (8)–(9) follow
from $4.58\cdot.5002<2.292$ and $4.58\cdot.5458<2.5$.
In particular a genuine obstruction to zero discrepancy
would be needed to obtain a strict unconditional intact
gain. An unmatched gain after removing a marked input
need not produce any matched absolute difference here.

## 8. Separate weights against cosine loss directly

Let $V_i(t)=\mathbb E_r(1-c(Y_i))$ as in
[Cosine Loss](paired-intact-cosine-loss.md). Adapting the
weights directly to $V_i$ gives the following bounds
$$
 \boxed{\begin{aligned}
    [g_i]_{\omega_V}
        &\ge .601\,\bar V_i-O(\mathcal B)\quad(i=0,1),\\
    [G_*]_{\omega_*}
        &\ge .639\,\frac{\bar V_0+\bar V_1}2-O(\mathcal B).
 \end{aligned}}                                                \tag{11}
$$
As before both normalizations and the unbounded-scale
endpoint assertion hold. These weights can differ from
those of §§3–7. This proof does not need the quartic
potential. It uses the four-step angular test for the
first assertion, and just Adaptive (2) for the second.

### An integrated cost for the omission

We have for both individual references
$$
                   \bar g_i\ge\bar V_i-.3525.                  \tag{12}
$$
Indeed use the invariant limiting law $\nu$ of Adaptive §2
at the fixed reference $i$, with coordinates $y=Y_i,u=U_i$.
The loss from $1-c(y)$ to $c(u)-c(y+u)$ is
$$
                   1-c(u)+c(y+u)-c(y).
$$
The first part integrates to $1-\rho$. By simultaneous
doubling the other part has integral at most that of
$$
     \tfrac12\big(|c(y+u)-c(y)|+|c(2y+2u)-c(2y)|\big)
                 \le h(\|u\|).
$$
This is the maximum in §7, now applied to the omission.
Since $h(0)=0$, the total loss is bounded by
$$
     (1-\rho)\left(1+\frac1\pi\int_0^2 M(k)\,dk\right),
       \qquad M(k)=\max_{0\le r\le1}
                         \sqrt{1-r^2}(1+2kr).
$$
Here we used $k=2\cos(\pi x)$ in $2\int_0^{1/2}h(x)\,dx$.
The maximum is convex in $k$, being a maximum of affine
functions. Thus the trapezoidal rule on 16 equal subintervals
gives an upper bound. The [rational verifier](experiments/paired_adaptive_pair.py)
gives the integral divided by $\pi$ below $1.13573$ by the
same formula for the maximizing $r$. The loss is strictly
below $.3525$, proving (12) at all sufficiently large scales.

### The weights

Use two versions of the argument. In the first take all
mixtures and events $E_\theta$ of §2. In the second take
only $\theta=1/2$ and the original event $E$ of Adaptive,
using $E_{1/2}=E$ and $q_{\min}=\overline{\mathbf1_E}$ here.
The threshold $c_0$, internal coefficient $\gamma$ and
crossing $p$ are as follows.

| Goal | $c_0$ | $\gamma$ | $p$ |
| --- | --- | --- | --- |
| Both individually | .5325 | .6013 | .8849 |
| Equal mixture | .6255 | .6392 | .978 |

In the first case (4) and Adaptive (8) give
$$
       \bar g_i-\gamma\bar V_i
                 \ge-C q_{\min}-O(\mathcal B).
$$
For reference zero this uses $1-c(x)\le 2\pi\|x\|$.
For reference one, both $V_1$ and $g_1$ can be replaced
by $1-c(\ell)$ and $\rho(1-c(\ell))$ respectively at
cost $O(H_0)+o(1)\ell$ by the chord bound and Adaptive (8).
To absorb $o(1)\bar\ell$ use
$\overline{1-c(\ell)}\ge3.39\bar\ell-O(\mathcal B)$
as there and $\gamma<\rho$. In the second case Adaptive
(2) bounds both $\bar H_i$ by the single event probability
plus the boundary cost, giving the corresponding assertion
directly.

Take $\widehat V_i=\overline{\widehat g_i}+.3526$, so by
(12) we have $\widehat V_i\ge\bar V_i$. Repeat §3 with
$$
  D_i=\max\{-Cq_{\min},(1-\gamma)\widehat V_i-.3527\},
  \qquad
  R_{i,\theta}=\overline{\mathbf1_{E_\theta}
                    (\widehat g_i-\gamma\widehat V_i-.0001)} .
$$
Use $5000C$ in place of $4000C$. In the equal mixture case
test just that one mixture, so no minimax is needed.
The comparisons for both rows of the table are
$(1-\gamma)p>.3527$ and $c_0-\gamma p-.0001>.00025$.
All the bounds on $D_i$ and $R_{i,\theta}$ follow as before
by uniform approximation of $\widehat g_i$ within $10^{-5}$.
This proves (11) with fixed slack.

For the endpoint assertion in (11) use
$\bar V_i\ge3.39\bar H_i-O(\mathcal B)$ from
[Weighted §3](paired-intact-weighted.md#3-ordinary-advances-and-the-two-distances).
Hence the fixed slack in the cosine loss coefficient
absorbs the boundary cost on the same unbounded central
subsequence as in Adaptive.
