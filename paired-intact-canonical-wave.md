# A single comparison scalar through every prime transition

At the canonical cutoff and step of each integer scale, keep
the true omitted phases at both references and replace the one
complete scalar by a free scalar. For the genuine family of
strict pairs in [Fixed linear](paired-intact-fixed-linear.md),
one irrational choice makes a fraction of at least $.001$ of
the pairs in **every** sufficiently late cell give both signed
scan means greater than $.8419$, throughout the cell and at
every legal step prime. In particular this exceeds
$J=(1+\rho)^2/4=.84179604089\ldots$, where
$\rho=\exp(-1/(8\ln 2))$. The scalar is common to all these
tests, even through the jumps in the primorial. Section 6
gives a variant above $.84182$ on every individual row
with a smaller fixed fraction of pairs.

This is a limitation of arguments based on a free complete
scalar. The construction makes no assertion of such a lower
bound for the actual totient series.

## 1. Definitions

Use the notation of [Fresh scans §1](paired-intact-fresh.md)
at each integer scale $X$, with its own bit length
$m=\lfloor\log_2 X\rfloor+1$, $P=m/10$, $M=m^3$ and
$H=2\prod_{p\le P}p$ over primes. In particular
$h=H\ell$ for a legal prime in $[M,2M]$, $N=\lfloor X^{.8}\rfloor$,
$N\le r<2N$ and $i=0,1$. Write $G$ for the gap of a retained
pair, $I_X$ for the consecutive scan with endpoints
$2.556X+O(1),2.634X+O(1)$, and
$$
 \begin{gathered}
 B_k(s)=\sum_{j=1}^k 2^{-j} V_P(s+j),\qquad
 D_k=\Delta_h\Delta_G B_k,\qquad
 L=\lfloor\log_2(X/(m\exp(\sqrt{\ln m}/4)))\rfloor,\\
 A_i=D_L(t+2rh)-D_m(t+ih),\qquad
 Y_i=D_\infty(t+2rh)-D_\infty(t+ih).
 \end{gathered}
$$
Here $V_P$ is exactly the proper-divisor sum in Fresh scans.
Thus $A_i-Y_i$ is the true omission. In this note the model
score is
$$
 C_i(\alpha;X,G,\ell)=\mathbb E_{t\in I_X,r}
 \cos\!\left(2\pi\left(A_i-Y_i-
    2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})\alpha\right)\right).
$$
The averages are uniform. The complete replacement has the
original form in [Disjoint (3)](paired-disjoint.md), with
the same odd pairing and all the same shifts. The assertion
above is $C_i>.8419$.

Use the cells and pair occurrences of Fixed linear §§1–6.
We need that $G=O(X/Y)$ with $Y=(\ln\ln X)^a$ for fixed
$a>0$, and the following consequence of (2) there. Under
the uniform law on occurrences, the largest mass on an
interval of length $o(X/Y)$ tends to zero. Otherwise a
subfamily of fixed positive proportion has normalized gaps
$G/Q$ in an interval of length $o(X/(QY))$. So does its
sumset of any fixed order, contrary to (2). The same
nonconcentration holds after restricting to any subfamily
of fixed positive proportion.

## 2. Location and scales of the waves

Write $c_*=\sqrt{2.556\cdot2.634}$. Use $z=\ln(s/c_*)$ for
a site $s$, and $x=\ln X$ for a scale. The union of the
scans of a cell in $z$ has length less than $.031$, and
$|z-x|<.016$ within one scan. Indeed the ratio of scales
in a cell is at most $1.0001$ by Fixed linear. The jumps of
$H$ occur at $x_p=(10p-1)\ln2$ for primes $p$.

For each jump place two adjacent blocks of length $.048$,
one on either side of $x_p$. Divide the remaining intervals
between these blocks into equal blocks of lengths between
$.033$ and $.035$. This is possible since consecutive jumps
are at least $10\ln2$ apart. Each block $b$ has a
representative log scale $x_b$. For the blocks adjacent
to a jump use $x_p-.032$ and $x_p+.032$, and otherwise use
the midpoint. Write $X_b=\exp(x_b)$, using $\lfloor X_b\rfloor$
for its bit length $m_b$ and primorial stride $H_b$.
Give block $b$ the square wave
$$
     \sigma_b(s)=(-1)^{\lfloor s/P_b\rfloor},\quad
     P_b=D_b X_b^{.8}m_b^3 H_b,\qquad D_b=4.57+o(1).
$$
We select the constants $D_b$ below.

Outside the bands $|z-x_p|<.016$ use the wave of the
containing block. Throughout a band use a mixture of the
two adjacent waves. More precisely divide the band in
physical sites into $\lceil(\ln x_p)^{a/2}\rceil$ equal
intervals up to rounding. Use the lower wave for the first
$.82$ fraction of each interval and the upper wave for the
rest. This gives the sign $\sigma(s)$ and color
$c(s)=(1+\sigma(s))/2$ at all sufficiently large sites.

There are at most two waves used anywhere on the scans
of one cell. In fact the unmixed portions of the adjacent
blocks have width $.032$ each in $z$, greater than $.031$.
On the mixed part of any scan the two proportions are
$.82$ and $.18$, up to $o(X)$ errors in the physical lengths.
Every wave on an unmixed part has $H_b=H$. On a mixed part
one wave has $H_b=H$, and the other stride is $p$ times
larger or smaller. In all cases with $H_b=H$ one has
$|x-x_b|\le .034$ by construction. It follows that
$$
             a_b=\frac{N\ell}{X_b^{.8}m_b^3}
                           \in[.972,2.056]                       \tag{1}
$$
at all sufficiently large scales in these cases.

## 3. Alignment for many gaps in every cell

One can select $D_b$ so that in every sufficiently late cell,
a fraction at least $.001$ of the pairs satisfy simultaneously
for every wave used there
$$
            d_b=\operatorname{dist}(G/P_b,2\mathbb Z)
                                               \le .032 .       \tag{2}
$$
Choose parameters in order of the blocks. For the current
block try $1/D_b$ uniformly within $X_b^{-.01}$ of $1/4.57$.
In any relevant cell and on any subfamily of proportion
at least $.03$, the fraction satisfying (2) converges to
$.032$ in probability, uniformly in these choices.

Indeed put $T_b=P_b/D_b=X_b^{.8+.1/\ln2+o(1)}$. For any
fixed nonzero integer $k$, take the mean over this subfamily
of $e(kG/(2P_b))$, with $e(v)=\exp(2\pi\mathrm i v)$.
Its expected squared modulus tends to zero. For independent
$G,G'$ from the subfamily the integral in the parameter
is $O_k(T_b X_b^{.01}/|G-G'|)$ away from the diagonal,
and $|G-G'|\le T_b X_b^{.02}$ has probability $o(1)$ by
§1 since $X\asymp X_b$. Continuous upper and lower
approximations to the interval indicator on the circle,
followed by trigonometric approximation, prove the claim.

Each wave involves a bounded number of cells since it is
used within a bounded log range and there are $10^5$ cells
per bit length. On each such cell include the previous
alignment condition if one has already been imposed.
Choose the current parameter so that the aligned fraction
of each of these subfamilies is at least $.0319$. The
probability of success tends to one by the simultaneous
bound for a bounded list. Starting sufficiently late gives
such choices inductively, and $.0319^2>.001$ proves (2).

## 4. One scalar for the original omitted turns

Write $W_X(s)=B_L(s)-B_\infty(s)$ at scale $X$. Prescribe
$v_s=-c(s)W_s(s)$, using scale $s$ itself, and choose
the finitely many initial values arbitrarily. Set
$$
     z_s=v_s+\sum_{j\ge0} 2^{-j-1}
                      \operatorname{ctr}(v_{s+j+1}-2v_{s+j}),
$$
where $\operatorname{ctr}$ is a centered representative.
Then $z_{s+1}=2z_s\bmod1$, so $z_s=-2^s\alpha\bmod1$
for one scalar $\alpha$. Uniformly on $[2X,4X]$ in the
sense of mean circular distance,
$$
                       z_s=-c(s) W_X(s)+o(1).                  \tag{3}
$$

In fact $W_s(s)$ can be replaced by $W_X(s)$ in mean
distance. Only a bounded number of primes and slots change.
For the primes take the union bound for a hit over the first
$O(\ln m)$ slots after $L$, with negligible geometric tail.
The changed slots each cost $o(1)$ in mean by the one-slot
estimate in [Fresh scans §3](paired-intact-fresh.md).
Explicitly use
$V_P(n)\le n\sum_{q\mid n,\ q>P}1/q$ over primes. For
$Z=X2^{-L}$ the probability of a hit by $P<q\le Z$
is $O(1/\sqrt{\ln m})$ by Mertens. The remaining expected
cost is $O(Z\sum_{Z<q\le 5X}(q^{-2}+1/(qX)))=o(1)$.
The same estimate gives mean doubling defect $o(1)$ for
$W_X(s)$. Color changes have density $o(1)$ by the growth
of all periods and mixing intervals. Thus the mean circular
one-step defect of $v_s$ tends to zero, and geometric
truncation gives (3). Every translated full scan in a trial
is contained in this range and has length $\gg X$.

The eight labels at
$$
          t+\{ih,2rh\}+\{0,h\}+\{0,G\}
$$
are separated by more than $3m$ by legality. At fixed row
split the scan wherever any of their waves or colors
changes. There are $O(X^{.06})$ pieces since
$P_b=X^{.8+.1/\ln2+o(1)}$. Discard pieces shorter than
$X^{.8}$ at total cost $o(X)$. On every remaining interval
the eight units $e(W_X)$ have in the limit the independent
product law with marginals
$\rho^{1/4}\delta_1+(1-\rho^{1/4})\,d\theta$ for unit Haar
measure $d\theta$, uniformly by Fresh scans §3. Indeed
after splitting into residues modulo $h$ there are
$\gg X^{.65}$ progression indices, sufficient for the
same chunks of length $\lfloor X^{.2}\rfloor$. The reference
$m$-tail is $o(1)$ uniformly by Disjoint (5).

All shifts are $O(X/Y)$, so the eight sites use the same
wave except on $o(X)$ starts. The number of mixing
intervals involved is $O(\sqrt Y)$ and their boundaries
can each cost $O(X/Y)$ sites. A single $h$ shift changes
any such color on a vanishing fraction by $h=o(P_b)$.
In (3) the reference sites use the omitted units when
$c=1$, and the remote ones when $c=0$. Put
$$
 \mu=(1+\rho)/2,\quad v=(1-\rho)/2,\quad
 \beta=\sqrt\rho,\quad \kappa=\mu-\beta ,
 \qquad w(s)=\frac{\sigma_b(s)+\sigma_b(s+G)}2,\quad
 f(s)=\beta+\kappa w(s)^2 .
$$
Thus the model score, up to $o(1)$, is the length-weighted
mean for the selected waves of
$$
      \mathbb E_r\ \mathbb E_s
            (f(s)-v w(s))(f(s')+v w(s')), \qquad
                      s'=s+(2r-i)h .                           \tag{4}
$$
The inner average is the continuous period average of the
indicated wave. Indeed the two factors give the product
law contributions at the reference $s=t+ih$ and remote
site $s'=t+2rh$. Each $h$-pair using the omission contributes
$\beta$. Averaging the resulting step functions over
integer starts in the selected intervals costs
$O(1/P_b+\sqrt Y P_b/X)=o(1)$ in the total score, since
there are boundedly many discontinuities per period.

## 5. Computation and the two sides of a jump

For $H_b=H$ set $d=d_b$ and $u=|(2r-i)h/P_b-1|$.
By (1) and (2), $u<.9<1-d$. With the period average
from (4),
$$
 \begin{aligned}
   \mathbb E_s w(s)^2 &=1-d,\\
   \mathbb E_s w(s) w(s') &=-1+2u+(d-u)_+,\\
   \mathbb E_s w(s)^2 w(s')^2 &=1-2d+(d-u)_+ .
 \end{aligned}
$$
For the second identity use the triangular autocorrelation
of the sign at four displacements from the half period
with signed offsets $u,u,u+d,u-d$ in half-period units,
up to a common reflection. For the third, the zero set
of $w$ modulo a half period is an interval of relative
length $d$ whose overlap with its translate has relative
length $(d-u)_+$. Terms linear in $w$ times a function
of the squares cancel under the half-period shift. Thus
(4) equals
$$
          J+v^2(1-2\mathbb E_r u)
                 -2\mu\kappa d-2\beta\kappa\mathbb E_r(d-u)_+ .
$$
Use $u=|a_b U/D-1|$ up to $o(1)$ in these expectations
with $D=4.57$ and $U$ uniform on $[2,4]$. The first
quantity $1-2\mathbb E u$ is concave in $a_b$ and at
the endpoints $a_0=.972,\ a_1=2.056$ equals respectively
$6a_0/D-1$ and $7-10a_1/D-D/a_1$. Both exceed $.275$.
Also $\mathbb E(d-u)_+\le Dd^2/(2a_0)$ by integration.
Consequently (4) is at least
$$
 J+.275v^2-2\mu\kappa\cdot.032
             -\beta\kappa D\cdot.032^2/a_0-o(1)
                          >J+.001637-o(1).                     \tag{5}
$$

On the mixed part below the jump the upper wave has
$H_b=pH$. The remote displacement is $o(P_b)$, so
(4) tends uniformly to $\rho$. Indeed at zero displacement
the product is $\rho$ for each $w=0,1,-1$. Above the jump
the lower wave has $H=pH_b$. Now $Nh/P_b\to\infty$ and
$h/P_b\to0$. The average of the second factor over $r$
is its period mean up to $O(h/P_b+P_b/(Nh))$ by subdivision
into whole periods and a remainder. The result in (4) is
$$
      (\mu-\kappa d_b)^2+o(1)
                   \ge J-2\mu\kappa\cdot.032-o(1)
                    >J-.000219-o(1).
$$
Below the jump the mixture therefore gives at least
$J+.82\cdot.001637-.18v^2-o(1)$. Above the jump it gives
at least $J+.18\cdot.001637-.82\cdot.000219-o(1)$.
Both limits exceed $.84191$, using
$.834988872<\rho<.834988874$. These decimals and (5)
follow already by rounding $\rho$ and its square root
outwards at nine decimals. Together with the unmixed
bound (5) this proves the claim simultaneously at all
legal primes, both references and all scales of every
sufficiently late cell.

Finally rational $\alpha$ would give zero complete turns
modulo one eventually by the gap modulus. The model means
would then be $\rho+o(1)$ by the same product law applied
to the true omission alone. Thus the constructed scalar
is irrational.

## 6. A version for every individual row

One can even require the same lower bound with a different
constant on **every row**, including the rows at the two
ends of the interval. More precisely, for another single
irrational scalar, in every sufficiently late cell there
is a fraction at least $10^{-19}$ of the pairs on which
$$
   \mathbb E_{t\in I_X}\cos\!\left(2\pi\left(A_i-Y_i-
        2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})\alpha\right)\right)
                         >.84182                              \tag{6}
$$
for every scale of the cell, every legal prime, both
references and **each** $N\le r<2N$ simultaneously.

Retain the blocks of §2 but put $D_b=5.084+o(1)$ and
use $.912$ lower wave and $.088$ upper wave in the mixed
part. For each such wave use two frequencies $j/P_b$,
taking $j=1$ for a fraction $.555$ and $j=2$ for $.445$.
The sign at frequency $f$ means $(-1)^{\lfloor sf\rfloor}$.
For the lower wave on a mixed part modify each frequency to
$$
       f=\frac{j}{P_-}+\frac{k}{400 P_+},\qquad
       \Pr(k)=\frac{K-|k|}{K^2}\quad (|k|<K),\qquad K=10^5 ,
$$
where $P_-,P_+$ are the periods on the two sides.
These probabilities are physical proportions, implemented
by subdividing into intervals as in §2. In the unmixed
parts use the same rule of dividing into a growing number
of intervals comparable to $\sqrt Y$ and subdividing each
by the prescribed proportions. All numbers of subdivisions
per interval are fixed. Consequently all boundary losses
in §4 are still $o(1)$. In particular the reduction to
the expression inside the row mean of (4) works uniformly
at each row.

Choose the periods as in §3, now requiring
$$
          \operatorname{dist}(G/(400P_b),2\mathbb Z)
                                           \le 9\cdot10^{-10}.
$$
The same second moment proof works with this fixed
rescaling, retaining at least $8\cdot10^{-10}$ of the
current subfamily at each of at most two choices per
cell. In the second choice apply nonconcentration at
this smaller fixed fraction. This proves the required
mass, and $\operatorname{dist}(G f,2\mathbb Z)\le10^{-4}$
even for the modified frequencies.

For $x=(2r-i)hf$ set
$$
          R(x)=2\operatorname{dist}(x,2\mathbb Z)-1 .
$$
With perfect alignment the contribution at this frequency
is $J+v^2 R(x)$ by the triangular autocorrelation. The
alignment error costs at most
$2(1-\beta)10^{-4}<.0000174$ in this score. Indeed for
either factor of (4) the gap shift changes the color on
a fraction at most $10^{-4}$ of the period, changing its
value from $1$ or $\rho$ to $\beta$ there.

For a matching stride, $(2r-i)h/P_b\in[.382,1.618]$
by (1). The additive frequency correction for the lower
wave in this case changes $x$ by $O(K/p)=o(1)$. On the
whole stated interval the piecewise linear function
$$
                .555 R(x)+.445 R(2x)
$$
is greater than $.1039$, as seen at the endpoints and at
$.5,1,1.5$. Below a jump the unmatched upper wave always
gives $R\ge-1$. Above a jump the unmatched lower wave has
mean $R$ at least $-.0023$ **at each row**, as follows.

Write $x_+=(2r-i)h/P_+\in[.382,1.618]$, so the displaced
arguments of $R$ have the form $z+k x_+/400$. Use the
absolutely convergent triangular series
$$
       R(x)=-\frac{8}{\pi^2}\sum_{n\ge1,\ n\ {\rm odd}}
                                    \frac{\cos(\pi n x)}{n^2}.
$$
For $n\le400$ we have $\|n x_+/800\|>.00047$. The mean
of $e(n k x_+/800)$ in $k$ is the squared modulus of a
uniform geometric mean of length $K$. It is bounded by
$(2K\cdot.00047)^{-2}$. The coefficient sum in absolute
value is one, with the tail above 400 bounded by
$8/(400\pi^2)$. These bounds total less than $.0023$.

Thus every mixed or unmixed part gives a score at least
$$
 J+v^2\min\{.912\cdot.1039-.088,\ .088\cdot.1039-.912\cdot.0023\}
         -.0000174-o(1)>.84182
$$
for large scales. This proves (6), and irrationality
again follows from the rational prediction.
