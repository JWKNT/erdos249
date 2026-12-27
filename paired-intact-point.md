# Comparing the two short-cutoff means at the same start

Use [the original test](paired-disjoint.md#1-the-statistic)
at length $L$, with the length-$m$ reference, both odd
positions and the original signs. No frequency shift or
weight change is made. The comparison below uses an
**individual start**, with the actual and omitted means
taken at exactly that start over the same $N$ rows.

Fix a strict gap $G$ and admissible step $h=3H$. For the
consecutive scan of $t=3n-3+j$, let
$$
 \begin{aligned}
  A_{r,i}(t)&=D_L^t(2r)-D_m^t(i),\\
  U_{r,i}(t)&=A_{r,i}(t)-D_\infty^t(2r)+D_\infty^t(i),\\
  C_i(t)&=\Re\mathbb E_r e(A_{r,i}(t)),\qquad
  C_i^o(t)=\Re\mathbb E_r e(U_{r,i}(t)),\qquad e(y)=\exp(2\pi i y).
 \end{aligned}
$$
Here $N\le r<2N$ and $i=0,1$. Write $R=2N-1$.
By the [omitted-prime estimate](paired-poisson.md#1-statements)
and the [reference tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
         \mathbb E_r e(U_{r,i}(t))=\rho+o(1),\qquad
          \rho=\exp(-1/(8\ln2))=.83498887\ldots
$$
uniformly.

**Theorem.** At every sufficiently large scale, in every
interval $[a,b]$ of $5Nh$ consecutive starts in the scan,
for each reference there is a start with
$$
                      \boxed{C_i(t)\le C_i^o(t).}              \tag{1}
$$
More precisely consider the references for which
$C_i(t)>.31$ throughout that interval. Every excluded
reference already has $C_i^o(t)-C_i(t)>.52$ somewhere.
If at least one reference remains, then on
$$
              J=[a+2h,a+Nh-10h)\cap\mathbb Z,
$$
one of the following holds simultaneously.

* All actual and omitted phases agree in every row on $J$.
* On $(1/2+o(1))|J|$ starts, $C_i(t)<C_i^o(t)$ for every
  remaining reference. The reversed strict inequalities
  also hold simultaneously on $(1/2+o(1))|J|$ starts.

For any remaining reference the differences in the second
case are exponentially small. The comparison uses the actual
omitted sums, with no replacement of either side by its
limiting value. The first case would force rationality by the exact phase
ratio. We do not rule it out unconditionally.

## 1. From high values to small real lifts

Use the [sliding mean](paired-bootstrap.md#2-moving-arcs-and-gaps)
$$
 d(t)=D_\infty^t(0),\qquad M(t)=\mathbb E_r e(D_L^t(2r)).
$$
Then $d(t+1)\equiv2d(t)\bmod1$,
$|M(t+2kh)-M(t)|\le2k/N$ for $k=1,2$, and
$C_i(t)=\Re(M(t)e(-d(t+ih)))+O(1/\ln m)$.
Fix a remaining reference. Since $.31>\cos(2\pi/5)$,
the three points
$$
         d(s),\quad d(s+2h),\quad d(s+4h)\pmod1
$$
lie in one arc of length less than $.4$ for
$a+ih\le s\le b+ih-4h$. Indeed their projections onto
the direction of $M(s-ih)$ exceed $\cos(2\pi/5)$.
For pairs the same holds through $b+ih-2h$.

Put $\delta(s)=\operatorname{ctr}(d(s+2h)-d(s))$.
Through $b+ih-4h-2$ we must have $|\delta(s)|<1/4$.
Otherwise $|\delta(s+1)|=1-2|\delta(s)|>.2$.
If it is at most $1/4$, one more doubling exceeds $.4$,
impossible. Thus it is greater than $1/4$ and the sign
reverses. Iterate through $s+2h$. The two increments
$\delta(s)$ and $\delta(s+2h)$ then have the same sign,
each of magnitude between $1/4$ and $.4$. All three
circular gaps between the displayed points are at most
$1/2$, contradicting the short arc.

Consequently $\delta(s+1)=2\delta(s)$ as real numbers
within $[a+ih,b+ih-4h-2]$. For $t\in J$, $t\le w\le t+h$,
and $N\le r<2N$, this gives
$$
  \operatorname{ctr}(d(w+2rh)-d(w))
          =\frac{2^{2rh}-1}{2^{2h}-1}\,\delta(w)
          =O(2^{-5h}).                                      \tag{2}
$$
Indeed sum the increments at spacing $2h$. Even the last
increment used is at least $5h$ before the end of the
doubling interval, and the previous ones decay geometrically.

For $i=1$ we also need $\theta(w)=\operatorname{ctr}(d(w+h)-d(w))$.
By (2) and the omitted estimate,
$$
 C_1(w)=\rho\cos(2\pi\theta(w))+o(1)
$$
since $A_{r,1}-U_{r,1}\equiv d(w+2rh)-d(w+h)$.
Thus if this reference remains, $|\theta(w)|<1/4$ throughout
$[t,t+h]$. Exact doubling gives
$\delta(t)=\theta(t)+\theta(t+h)=(1+2^h)\theta(t)$, without wrap.

For every remaining reference this proves the exact identities
$$
 x_{r,i}(t):=\operatorname{ctr}(A_{r,i}(t)-U_{r,i}(t))
     =\frac{2^{2rh}-2^{ih}}{2^{2h}-1}\,\delta(t)
                    \qquad(t\in J).                          \tag{3}
$$
They are $O(2^{-5h})$, with one common sign throughout, or
all zero. If all vanish, the
[infinite phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
makes $2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})S$ integral, forcing
rationality.

## 2. The sign of the last omitted row

We claim that for $t$ uniform on $J$ and either sign $\sigma$,
$$
      \Pr_t\{\sigma\sin(2\pi U_{R,i}(t))>m^{-1/2}
                           \text{ for both }i\}=1/2+o(1).       \tag{4}
$$
Write $T=|J|$, $B=\ln m$, $P=m/10$, $\alpha=1/4$ and
$U_{R,i}(t)=W_R(t)+E_i(t)$, where
$W_R=D_L^t(2R)-D_\infty^t(2R)$ and
$E_i=D_\infty^t(i)-D_m^t(i)$.

The expected unsigned reference contribution is
$O(1/m+B/T)$ by the reciprocal-square bound on primes above
$P=m/10$, the counting error $1/T$ and
$V(n)\le n\sum_{p\mid n,\,p>P}1/p$. Take slots through $3m$ and
bound later terms geometrically. Thus $|E_0|+|E_1|\le m^{-2/3}$
outside $o(T)$ starts.

In one remote column $c\in\{0,h,G,G+h\}$ put
$n=t+2Rh+c+L+j$ for $j\ge1$ and give a prime $p>P$ dividing $n$
the cost
$$
 w=(\ln(p/P)+(j-1)\ln2)/\sqrt B.
$$
The four cost processes converge jointly on bounded intervals to
independent Poisson processes of cumulative intensity $u^2/(2\ln2)$
per column. This is [the first-prime proof](paired-intact-prefix.md#3-the-first-prime-in-the-two-sided-sum)
with only nonnegative displacements. Let $u_*$ be the minimum,
and $\mathcal H$ the event $u_*<\alpha$. Then
$\Pr(\mathcal H^c)\to\exp(-2\alpha^2/\ln2)=\rho$.

On $\mathcal H^c$, except for arbitrarily small limiting probability,
$\alpha+\gamma<u_*<C-1$ and other costs through $C$ exceed it by
at least $\gamma$, by first taking $C$ large then $\gamma$ small.
The winner supplies a signed term of absolute size
$$
      \gg B^{-1}\exp((\alpha-u_*)\sqrt B)
$$
using $V(n)\ge\varphi(n/p)\gg n/(pB)$. The expected unsigned
upper bound using only hits of cost above $v$ is
$$
 \ll_C (1+\sqrt B)\exp((\alpha-v)\sqrt B)+m^{1+o(1)}/T
                     \quad(0\le v\le C).
$$
Indeed multiply the one-sided analogue of (6) there by
$X2^{-L}\asymp m e^{\alpha\sqrt B}$. A fixed mesh of spacing
$\gamma/4$ and Markov between first and second costs controls
the other terms relatively, and Markov at $\alpha+\gamma/2$
bounds the entire real sum by $o(1)$. Thus on $\mathcal H^c$ the remote
sum tends to zero in probability and has magnitude
$>m^{-1/3}$ with probability $1-o(1)$ relative to this event.
Its sign is fair by symmetry across the four winning labels.
This gives $\rho/2+o(1)$ in (4) for each sign.

Here $T\asymp Nh$, so the unconditional law of $W_R\bmod1$ converges to
$\rho\delta_0+(1-\rho)\,\mathrm{Haar}$ by splitting $t$ into classes
modulo $2h$. Use the **last** $t_0$ of each class as the base and
write $t=t_0-2lh$, $r=R-l$. Since $T<2Nh$ and each class has $\asymp N$ members,
this lies inside
the stated range of [the omitted-prime estimate](paired-poisson.md#1-statements).

Subtracting the contribution from $\mathcal H^c$ now leaves
$(1-\rho)\,\mathrm{Haar}$ on $\mathcal H$ as a subprobability limit.
The zeros of sine have zero Haar measure. This adds
$(1-\rho)/2+o(1)$ simultaneously for both references, proving (4).

## 3. Comparison of the means

When the lift in (3) is nonzero, each earlier row has
$|x_{r,i}(t)|\le2^{1-2(R-r)h}|x_{R,i}(t)|$. Taylor's formula
in the last row and the mean value bound in every other row
therefore give
$$
 \frac{N(C_i^o(t)-C_i(t))}{2\pi x_{R,i}(t)}
              =\sin(2\pi U_{R,i}(t))+O(2^{-2h}).
$$
This controls the error relative to $|x_{R,i}|/N$ even if
the common lift is arbitrarily small. By (4), both signs occur simultaneously
for the remaining references, each on a fraction $1/2+o(1)$.
At those starts the absolute difference of means is at least
$m^{-1/2}|x_{R,i}(t)|/N$. This proves the theorem.

If some $C_i(t)\le.31$, the claimed fixed gap
follows from $\rho-.31>.52$. In the other case the estimate
does not prove any fixed positive gap.
