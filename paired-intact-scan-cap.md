# A signed upper bound for every legal gap and step

In the [original disjoint trial](paired-disjoint.md#1-the-statistic),
the equal average of the two signed reference means is below
**$.847372$** at every sufficiently large scale. The same
estimate holds for reference zero alone. We retain all rows,
their uniform weights, the original odd pairing and frequency one.
The bound remains above the true omitted mean
$p+o(1)$ with $p=\exp(-1/(8\ln2))=.83498887288\ldots$.

The proof uses the Haar part of the true omissions in two ways.
Six successive squarings constrain the moduli of the conditional
means. Three inequalities on triples of translates then constrain
how those moduli change along the directed row shifts.
Section 6 gives a limitation with a single free scalar in place
of the totient sum, keeping all the true omissions.

## 1. Statement

Use [Sharp shifts §1](paired-intact-sharp-shifts.md#1-statement)
with legal gap $G$, step $h$, cutoff $L$ and bit length $m$.
In particular $N=\lfloor X^{.8}\rfloor$, $B=\ln m$,
$e(z)=\exp(2\pi\mathrm i z)$, and for the original proper-divisor
sum $V$ write
$$
 D_k(s)=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(s+j),\qquad f=D_\infty .
$$
Take $t$ uniform on the full interval $I$ of consecutive physical
starts, or any subinterval with $Nh=o(|I|)$.
Independently take $r$ uniform on $N\le r<2N$. At reference
$i=0,1$ put $s=t+ih$, $s'=t+2rh$ and
$$
 \begin{aligned}
 C_i(t)&=\Re\mathbb E_r e(D_L(s')-D_m(s)),\\
 b_*(s)&=\mathbf1_{\{\|D_m(s)-D_L(s)\|\le B^{-1/2}\}},\\
 H_i&=p^{-2}\mathbb E_{t,r}\,b_*(s)b_*(s')
                  [1-\Re e(D_m(s')-D_m(s))].
 \end{aligned}
$$
Here $\|\cdot\|$ measures distance to an integer.
Use an independent $i$ with $\Pr(i=1)=\xi$ and let
$\mathcal C=\mathbb E_{t,i} C_i(t)$, $H=\mathbb E_i H_i$.

**Theorem.** Uniformly along all sequences of the indicated
choices, at all sufficiently large scales,
$$
 \boxed{\displaystyle \mathcal C+p^2H<.847372
                            \qquad (0\le\xi\le.68).}           \tag{1}
$$
Thus $H\ge.017762$ would give strict separation from the true
omitted mean in this average. No such lower bound is obtained here.

## 2. The mixed and continuous parts

Let $q=1-p$, $J=(1+p^2)/2$.
Use the limiting laws from
[Sharp shifts §2](paired-intact-sharp-shifts.md#2-the-atom-and-its-two-neighbors).
At each base consider the pair $(e(D_L),e(f))$ along the
$\lfloor\sqrt N\rfloor$ consecutive shifts by $2kh$ starting at
$k=0$. Use the joint distribution of the empirical laws at
$s$ and at $s\pm\ell$, $\ell=(2r-i)h$. In any subsequential
limit the marginal distributions agree, the triple is invariant
in distribution under simultaneous squaring pushforward, and
the ratio within each law has distribution $p\delta_1+q\,d\theta$,
where $d\theta$ is Haar probability.
The finite indicator $b_*$ selects exactly the atom in this limit.

Draw $A,B_1$ from the pair conditioned off the atom at the
center, with conditional means $a,b$. Independently given
the laws, draw common units $m_-,m_+$ on the two neighboring
atoms. Use $+$ for translation by $\ell$. By the expansion
in Sharp shifts (3), all quantities now taken in the limit,
$$
 \mathcal C+p^2 H=p+pq g+q^2\Re\mathbb E a_+\bar b,\qquad
 g=\Re\mathbb E(A\bar m_-+B_1\bar m_+)-1 .
$$
The two units in $g$ have Haar ratio even after conditioning
on the neighboring atom draws and the three laws. Their
unconditional joint law is invariant under squaring, since
the atom and its complement push forward separately.
Thus $g<.0036$ by the
[two-angle bound](paired-intact-haar-cap.md).
Write
$$
 x=|a|,\quad y=|b|,\quad u=\min(x,y),\quad v=\max(x,y),
 \quad w=x-y,\quad d=1-u^2-v^2,
 \quad D=\mathbb E d,\quad \Delta=\mathbb E(x_+-y)^2.
$$
Bounding the last product by its modulus gives
$$
 \mathcal C+p^2 H\le J+.0036pq-\tfrac12 q^2(D+\Delta).          \tag{2}
$$

## 3. Six successive squarings

Use the following seven pairs $(M,c)$,
$$
 \begin{gathered}
 (2.521,72.57),\ (2.130,51.89),\ (1.561,23.43),\ (1.284,14),\\
 (1.183,10.51),\ (1.083,7.42),\ (1.752,31.77).
 \end{gathered}
$$
We claim
$$
 F(u,v)=\max_{M,c}c\big(u-M(1-v)\big)_+^2,
                    \qquad \mathbb E F(u,v)\le D.              \tag{3}
$$
Within the off-atom law order the units and rotate them
separately as $U,UZ$ with means $v,u$ respectively. Write
$\mathbb E_*$ for integration in this law. Then
$$
 \mathbb E\sum_{j=1}^6
 \left(|\mathbb E_*U^{2^j}Z|^2+
       |\mathbb E_*U^{2^j}\overline Z|^2\right)\le D.           \tag{4}
$$
Indeed, start from a law written as $(P,PW)$ with $W$ Haar.
Evaluate the $j$th summand after $6-j$ squarings, which
preserves its expectation. Both integrands now use $P^{64}$
multiplied, up to a constant phase, by powers of $W$ with
exponents $\pm 2^{6-j}$ or $64\pm2^{6-j}$ depending on the
order. The selected two are distinct, with valuation $6-j$
at $2$. Different $j$ therefore select disjoint frequencies.
Adjoin $0,64$ to capture the two squared means after the
sixth squaring. Bessel's inequality within the starting law
and stationarity give (4).

For each $(M,c)$ the
[verifier](experiments/paired_intact_scan_cap.py) supplies real
coefficients $a_j,b_j$, $1\le j\le6$, padded with zeros, with
$c\sum(a_j^2+b_j^2)\le2$ and
$$
 \begin{aligned}
 &\left(\cos\theta-1-\sum b_j(\cos(2^j\theta)-1)\right)^2\\
 &\qquad+\left(\sin\theta-\sum a_j\sin(2^j\theta)\right)^2
                         \le M^2(1-\cos\theta)^2.
 \end{aligned}
$$
For $U=\exp(\mathrm i\theta)$, $Z=\exp(\mathrm i\phi)$
take the inner product of the residual vector with
$(\cos\phi,-\sin\phi)$ and integrate. Constant multiples
of $\cos\phi$ vanish. The residual contributes at most
$M(1-v)$ and the two coefficients at $j$ are
$(b_j\pm a_j)/2$. By Cauchy the sum inside (4) dominates
$c(u-M(1-v))_+^2$ for each row separately. Taking the
maximum before averaging proves (3).

## 4. Three inequalities on directed translates

Set
$$
 L_0=.398,\ k=.25485,\ H'=5.2,\ B'=1.04,\ z=1.05025,\quad
 \delta=.055 .
$$
Use three triples $(\sigma,d',c)$,
$$
 (+1,.42,.07505),\quad(-1,1.25,.03004),\quad(-1,1.07,.01346).
$$
Their positive weights sum to $h'=.11855$.
The desired estimate is
$$
 \Delta\ge\mathbb E[k w^2-L_0(x+y-z)^2-H'(B'|w|-1)_+^2]-h'.      \tag{5}
$$
Work first on the finite interval $I$ treated cyclically.
Take $x,y$ from the two empirical means restricted to
$b_*=0$, divided by $q$, using their moduli clipped to $[0,1]$.
Their joint limits at the required sites are the $x,y$ above
by convergence of the selected submeasures in Sharp shifts §2.
The cyclic boundary costs $o(1)$ for all the shifts below.
For each triple choose $j$ uniformly among the integers of
$[(d'-\delta)N,(d'+\delta)N]$, with an extra independent fair bit $l$.
For Fourier phase increment $\theta$ per $h$-step put
$$
 T_N=\sum c\,\mathbb E_{j,l}
  [\sigma(\cos(2j\theta)+\cos(2(j+l)\theta))
                       -\cos(2(2j+l)\theta)].
$$
For a real field $\eta$ on the cycle with $|\eta|\le1$, Parseval gives
$\sum T_N|\widehat\eta|^2\le h'$ by
$\sigma(ab+bc)-ac\le1$ on $[-1,1]^3$ at displacements
$0,2jh,2(2j+l)h$. Use $\eta$ equal to $B'w$ clipped to $[-1,1]$.
At each frequency
$$
 k|a'|^2-T_N|b'|^2-H'|b'-B'a'|^2\le
 A(T_N)|a'|^2,\qquad A(T)=k-\frac{B'^2 T}{1+T/H'},
$$
by maximizing in $b'$. Take $a'=\widehat w,b'=\widehat\eta$.
Hence (5) follows if $\Delta+L_0\mathbb E(x+y-z)^2$ dominates
$\sum A(T_N)|\widehat w|^2$ up to $o(1)$. In coordinates
$w,x+y-z$ the diagonal entries after this subtraction at
a frequency are $(1+\Re K)/2-A(T_N)$ and $(1-\Re K)/2+L_0$,
and the off-diagonal has modulus $|\Im K|/2$. The second
diagonal is at least $L_0$, so by Parseval it suffices to verify
$$
   (1-2A(T_N))(1+2L_0)+2(A(T_N)+L_0)\Re K-|K|^2\ge-o(1)            \tag{6}
$$
where $K=\mathbb E_{r,i} e^{\mathrm i(2r-i)\theta}$.
If $N|\sin\theta|\to\infty$, both multipliers tend to zero.
In the last cosine, averaging the bit gives a factor of
modulus $|\cos\theta|$, cancelling the other resonance in
the geometric sum with denominator $\sin(2\theta)$.
Otherwise on a subsequence $\theta=j'\pi+t/(2N)+o(1/N)$.
Then $K\to m'e^{1.5\mathrm i t}\operatorname{sinc}(t/2)$
with $m'=1$ or the limit of $1-2\xi$, and $T_N\to T$ given by
$$
 T=\sum c[2\sigma\cos(d't)\operatorname{sinc}(\delta t)
                  -\cos(2d't)\operatorname{sinc}(2\delta t)] .
$$
Concavity reduces the check to $m'=1,-.36$.

## 5. Rational checks and conclusion

Run the [verifier](experiments/paired_intact_scan_cap.py)
with assertions enabled from the repository root.

    python3 -B experiments/paired_intact_scan_cap.py

For §3 the code generates $\cos(2^j\theta)$ and
$\sin(2^j\theta)/\sin\theta$ as polynomials in $X=\cos\theta$
by doubling. It divides both residual polynomials by $1-X$
and checks that the difference between the proposed upper
bound and the squared norm, after division by $(1-X)^2$ and
clearing denominators, is nonnegative. For a degree $n$
polynomial $P$ it computes $n!$ times the Bernstein coefficients
of $P(2X-1)$ on $[0,1]$, recursively bisecting until all
coefficients are nonnegative. Each midpoint subdivision
multiplies both lists by a common positive factor $2^n$.

For $|t|\ge40$ use $|K|\le.05$ and $|T|\le 2.5h'/(40\delta)<.135$,
so $0<A<.406$ and (6) holds. Otherwise use evenness and a mesh
of width $.01$. The checker tests the limiting determinant above
$.00027$. By integration the first and second derivatives of $T$
have modulus below $.335,.455$, respectively. Since $|T|\le3h'$,
we have $|A|<.68$, $|A'|<.419$, $|A''|<.64$ as functions of $t$.
Together with derivative bounds $(1.5,7/3)$ for $\Re K$ and
$1/6$ for $(|K|^2)''$, this bounds the second derivative in (6)
by $12$. Linear interpolation costs at most $.00015$. The checker
divides by $64$ and truncates sine divided by its argument and
cosine after degree $22$ with errors below $1/24!$. Each of the
six doublings costs at most five times the previous error plus
$10^{-15}$, leaving errors below $10^{-10}$ and determinant errors
below $10^{-7}$.

With $X=.6846,Y=.3154$, the local check is
$$
 Xd+Y F+k w^2-H'(B'|w|-1)_+^2-L_0(x+y-z)^2>.24542.
$$
Parameterize $u=(1-t)r$, $v=1-tr$ for
$0\le t,r\le1$. Separate rotations and the triangle inequality
give $u+v\le\int_0^1|1+e(\theta)|\,d\theta=4/\pi<1.274$
by the Haar ratio. Thus
$r\le .274/\max(.274,1-2b)$ on a mesh interval $[t,b]$.
The coefficients $A,V,C$ in the verifier are lower bounds on the
constant, linear and quadratic coefficients in $r$ after subtracting
$.24542$, before clipping. Split at $r=(B'-1)/B'$, include the
penalty in the first piece, and check endpoints and any interior
minimum. Since $X+Y=1$, (3) and (5) now give $D+\Delta\ge.24542-.11855$.
Hence by (2)
$$
 \mathcal C+p^2H\le J+.0036pq-\tfrac12q^2(.24542-.11855)+o(1).
$$
The right-hand constant increases near $p$ and is below
$.847371982$ even at $.83498888$. The verifier bounds $p$
between $.83498887288$ and $.83498887289$ by using the first
16 terms for $2\operatorname{arctanh}(1/3)=\ln 2$ with
a geometric tail and the alternating exponential series.
This proves (1).

## 6. A single-step obstruction with the true omissions

Take any one legal gap and step at each scale. For these choices
one irrational scalar gives both model means above $.846400$
and $H_0,H_1=o(1)$ in the model along an unbounded sequence of scales.
Keep the true omissions, replacing the scalar sum by an irrational
number $\alpha$ free to choose. The complete unit at site $s$
can then be taken to be
$$
 B_s=e(-2^s(2^G-1)(2^h-1)\alpha),
$$
since the periodic terms cancel. Write $W_s=e(D_L(s)-f(s))$
for the **true** omitted unit. In the modeled comparison the two
units are $W_{s'}B_{s'}$ and $B_s$, up to $O(1/B)$ from the
short reference tail. Both references will use the same prescription.

First specify the short progression laws, supported on a common
unit equal to one on the atom. Off the atom prescribe a pair of
means $a,b$ for the first and second units, respectively. Use
three constant choices,
$$
 (1,0),\qquad (0,1),\qquad ((1+g_0)/2,(1+g_0)/2),
                  \qquad g_0=.0035704 .
$$
The first two are realized by the pairs $(1,\bar W),(W,1)$
for a uniform $W$. For the third, take the stationary split
$x+y$ Haar from [Two angles §2](paired-intact-haar-cap.md#2-a-stationary-binary-splitting-rule),
and the pair $(e(x),e(-y))$. Symmetrize the split by exchange
and simultaneous negation. The common real mean exceeds
$(1+g_0)/2$, so mixing with the equal mixture of the first two
laws gives equality. Every law used has a uniform ratio and
is invariant under simultaneous squaring.

Measure the site location in units $2Nh$ and let
$D=\sqrt{5/2}$ for this section. Use the first choice on $[0,D)$
and the second on $[D,2D)$, periodically. The limiting score for
either reference is
$$
 \int_0^{2D}\int_1^2(p+q a(s+x))(p+q b(s))\,dx\,\frac{ds}{2D}
        = p+\tfrac12q^2(4-\sqrt{10})
$$
as in [Radial §6](paired-intact-radial.md#6-conclusion).
Now make two changes. At each seam $j=0,D$, replace the values
on both sides to distance $\tau_j=(p/q+m_j)g_0$ by the third
choice. Here $m_0=D-1$ and $m_D=2-D$. Both widths are below $.021$.

For the terms linear in the change of $a,b$, the incoming
$b(s-x)$ and outgoing $a(s+x)$ averages are $m_j+t,m_j-t$
respectively at distance $t$ on the first-choice side, and in
reverse order on the second-choice side. This follows by direct
intersection with $1\le x\le2$. Thus the linear contribution at
each such point before averaging in $s$ is
$q^2[(p/q+m_j)g_0-t]$. The quadratic change is nonnegative.
Only opposite seams contribute, every point of either strip sees
the whole other strip under displacement in $[1,2]$, and the
integrals of both changes over a strip are $g_0\tau_j$. Therefore
the new score is at least
$$
 p+\tfrac12 q^2(4-\sqrt{10})+
       \frac{q^2g_0^2}{2D}\sum_{j=0,D}(p/q+m_j)^2
                      > .84640069 .                            \tag{7}
$$

### Realization with the given omissions

Here are details because the independent marks carry arbitrarily
long ordinary-time trajectories. Fix a prime $J_0$ and later
let $J_0\to\infty$. Partition the physical sites into consecutive
blocks of length $J_0$ and extend $I$ at the ends by enough to
include every site used, an extra $O(Nh+J_0)$ sites. The block
start is denoted by $s_0$. For large scales $J_0\mid h$, so each
short progression of $2kh$ shifts stays at the same offset within
its blocks. Its block starts form the same progression based at
$s_0$. Except on a proportion $o(1)$ of base sites, all these
blocks have the same prescribed choice. Indeed the number of
choice boundaries per period is bounded, and $\sqrt N h=o(Nh)$.

At each block start with $b_*(s_0)=1$ prescribe the complete unit
one. Off the selected atom partition the circle into finitely many
half-open arcs of length at most $\varepsilon$. Given the arc
containing $W_{s_0}$ sample a pair from the desired off-atom law
conditioned on its ratio being in that arc, independently across
blocks. Prescribe its second coordinate as the complete unit,
and within each block successively square the prescription.
The sampled ratio differs in turns from $W_{s_0}$ by at most
$\varepsilon$, and on the selected atom $W_{s_0}=1+o(1)$.
The recorded ratio at the remaining sites is the actual $W_s$.
For fixed $J_0$ it differs from the appropriate power of $W_{s_0}$
in mean by $o(1)$, by the entering-slot estimate of Sharp shifts §2.
In restricting to block starts one loses at most a factor $J_0$
in these vanishing mean errors.

For fixed $J_0,\varepsilon$ the atom and each off-atom arc on
almost every short progression have the prescribed limiting
frequencies in mean, by Sharp shifts §2 at block starts.
The averaged means of the sampled pairs at each subsequent
offset therefore attain the targets in mean, since the chosen
law is stationary and the off-atom arc boundaries are Haar null.
Replacing the sampled ratio by the actual one costs at most
$O(2^{J_0}\varepsilon)+o(1)$ in mean. The conditional variance of
each empirical mean is $O(N^{-1/2})$ because the blocks within
a progression are distinct. Averaging the absolute errors over
the base shows that some deterministic choices simultaneously
suffice. This also gives common atom one at all offsets.
The true ratio equals $1+o(1)$ there on the original atom in the
limit, and powers of a Haar ratio give no additional mass at one.
Equivalently the atom submeasures converge by the same argument
as in Sharp shifts §2.

The complete prescription doubles exactly except at block
boundaries. Backwards nearest square roots as in Sharp shifts §6
give an exact doubling orbit with mean error $O(1/J_0)$.
That also suffices for the smoothed means by translation and
hence for the original intact averages, since inserting the two
independent short shifts costs $o(1)$ as there. Now send
$\varepsilon\to0$ and then $J_0\to\infty$ by a diagonal choice.
The limiting scores are those of (7), and $H_i=o(1)$.

For a single $\alpha$ at unbounded scales, each resulting
congruence for the first unit has solutions at a mesh tending
to zero. The two inequalities with bound $.846400$ and any
fixed positive upper bound on $H_i$ persist on a neighborhood
of such a solution by continuity, since the indicators are fixed
by the genuine omissions. Take nested closed intervals with
nonempty interiors, shrinking the upper bound on $H_i$ to zero
and avoiding successively all rationals. This completes the
model construction. It gives no information identifying that
scalar with the true series.
