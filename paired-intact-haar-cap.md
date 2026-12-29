# Two angles with Haar difference under simultaneous doubling

Let $c(t)=\cos(2\pi t)$ on the circle $\mathbb R/\mathbb Z$.
For a random pair $(x,y)$ invariant in law under
$(x,y)\mapsto(2x,2y)$ with $x-y$ Haar, set
$$
      \varepsilon_* = \sup \mathbb E[c(x)+c(y)]-1 ,
$$
where the supremum is over all such laws. Then
$$
       \boxed{.0035704<\varepsilon_*<.0035997<.0036.}           \tag{1}
$$
In particular the mean of the two cosines is below $.5018$.
For the upper bound one can take any number of additional
variables and any dependence between the angles that preserves
the two stated hypotheses. In [Two primes §3](paired-intact-two-primes.md#3-splitting-the-haar-part-by-the-active-vertex)
this lowers the constant $.00375$ in (5) to $.0036$.
The lower bound concerns the two-angle model alone.

For the proof replace $y$ by $-y$ so $w=x+y$ is Haar. This
leaves the objective unchanged. Run the
[integer verifier](experiments/paired_intact_haar_cap.py)
with NumPy from the repository root using

    python3 -B experiments/paired_intact_haar_cap.py

The verifier checks both constants. It brackets $\pi$ using
Machin's identity and 30 terms of each alternating arctangent
series, with the first omitted term as the upper correction.
Throughout, $\pi_0=3.141592653589793238462643383279$ differs
from $\pi$ by less than $10^{-30}$, and the remainder in
cosine through degree 46 or sine through degree 47 at an
argument of absolute value up to $\pi$ is bounded by
$\pi^{48}/48!<10^{-36}$.

## 1. A variational formula

For $G(w,x)=c(x)+c(w-x)-1-c(w)$ let
$$
    H_n=\int_0^1\max_x\sum_{j=0}^{n-1} G(2^jw,2^jx)\,dw .
$$
Then
$$
      (H_n-4\pi)/n\le\varepsilon_*\le H_n/n,\qquad
             \varepsilon_*=\lim_{n\to\infty}H_n/n .
$$
The maximum over invariant laws exists by compactness, and
the upper estimate follows by invariance. For the other
direction generate $w_t$ from a two-sided sequence of independent
fair bits by taking the forward binary fraction starting at $t$.
Divide the integer line into successive blocks of length $n$
with a uniform independent shift of the partition. At each block
start $t$ choose a maximizing $x$ for $w_t$, using the smallest
maximizer on $[0,1]$. The selection is measurable since the
leftmost maximizer can be tested by maxima on closed initial
intervals. Supply the first $n$ bits of that $x$ to the
corresponding block of a new binary sequence. Its forward
fractions $x_s$ give an invariant joint law. At the $j$th
place of each block the distance to the ideal shifted $x$
is at most $2^{j-n}$. The $4\pi$ Lipschitz bound in $x$
proves the lower estimate. This gives a finite variational
test to any desired precision independently of the certificates.

## 2. A stationary binary splitting rule

Use the same two-sided bits $d_t$ and
$w_t=(d_t+w_{t+1})/2$. At each time make a switch decision
from the six preceding bits $p$ and the nine bits starting
at $t$, denoted by $u$, each word read most significant bit
first. Let $h[p]$ be the 64-entry table in the lower certificate, obtained
by appending the reversal of its first 32 entries. Switch if
$$
 \begin{cases}
       256\le u<256+h[p], &p\text{ even},\\
       256-h[p]\le u<256, &p\text{ odd}.
 \end{cases}
$$
Define real-valued $a_t,b_t$ recursively from the future by
$$
 (a_t,b_t)=
 \begin{cases}
 \tfrac12(a_{t+1},\,b_{t+1}+d_t), &\text{no switch},\\
 \tfrac12(b_{t+1}+d_t-1,\,a_{t+1}+1), &\text{switch}.
 \end{cases}                                                   \tag{2}
$$
These maps preserve the square $[-1,1]^2$ and contract by
$1/2$, giving unique bounded sequences. Their sums are $w_t$.
Doubling modulo one takes the unordered pair to the next
unordered pair. A fair independent choice of order at time
zero gives the required invariant law of $(w,x)$, since
the swapped order remains uniform even conditional on all
bits. The benefit of the switch is to allocate the small
coordinate to the other summand when $w_t$ is near $1/2$.
The exact thresholds need no optimality assertion.

### Integer check

Index by $k=512p+u$. Given $k$, the next state has index
$2k$ or $2k+1$ modulo $2^{15}$ with equal probabilities.
That state contains all the past needed for the next pair
in (2), and the still later bits are independent. Start
the conditional means of $e(a_t/2^{36}),e(b_t/2^{36})$
at one, where $e(z)=\exp(2\pi\mathrm i z)$. At step $j$
use (2) to go from denominator $2^j$ to $2^{j-1}$ by averaging
the next-state means and applying the root of unity for
the indicated signed shift. Real and imaginary parts in the
verifier are scaled by $Q=2^{30}$. The lower certificate checks
that the sum over all states of both final real parts minus
$2^{15}Q$ equals $125637022188$.

Each rational Taylor coefficient for the scaled root has
error below $1.01$ in its real or imaginary component, by the
Taylor remainder and the precision of $\pi$. In complex norm
the initialization has error below one scaled unit, and each
step adds at most five units. Indeed the rounding at the
averages and final division costs at most $\sqrt2$ each,
and the root errors have norm below $1.5$ acting on true
values of modulus at most one. Equivalently use the true
rotation on the previous errors and the rounded root
difference on rounded inputs of modulus at most $1.001$.
Products and sums fit in signed 64 bits. The sum of the two
final errors is below 400 units. Hence
$$
 \varepsilon_*\ge \frac{125637022188}{2^{15}2^{30}}
                       -\frac{400}{2^{30}}>.0035704 .
$$

## 3. A triangular upper certificate

Set $R=256$, $N=2R$, $J=10$, $M=2^J R$, $Q=2^{25}$.
Use $w=2^Ju$ and the second coordinate $z$. Concretely
put $(u,z)=(w_{\rm old},2^Jx_{\rm old})$ in a sample of the
invariant law. This pair is invariant, $u$ is uniform and
$(2^Ju,z)$ has the prescribed original joint distribution.

Write $D=1-c$, and let $D_N$ be its periodic linear interpolant
on the mesh $1/N$. Put
$$
  C_N(w,z)=D_N(z)+D_N(w-z)-D_N(w).
$$
Use a potential $P(u,z)$ defined by an integer $M\times R$
grid divided by $Q$, interpolated on triangles with diagonal
of constant $2^Ju-z$. On the finer grid $2M\times 2R$ with
the same diagonals,
$$
        P(u,z)+C_N(2^Ju,z)-P(2u,2z)                            \tag{3}
$$
is affine on each triangle. Consequently the linear interpolant
in $u$ of its row minima is a pointwise lower bound. The mean
of the lower bound is the arithmetic mean of the row minima.
The two potentials cancel on integration.

The 24 iterations in the verifier construct a candidate table.
The last loop checks it directly. In a pair of columns separated by $R$
on the fine grid the value of $P(2u,2z)$ is the same, so
taking their minimum first is exact. The diagonal midpoint
in the expansion is important in keeping the two equality
lines of the cost aligned with the interpolation.

The last loop gives a total of $-63057339682$ for the sum
of the $2M$ row minima in table units. The cost entries have errors below two scaled units each
for $D_N$ at its knots and the midpoint operation on the
final $P$ costs less than one. The verifier checks $|P|\le12$ before
every iteration and the final pass. Since $|C_N|\le4$,
all intermediate entries have absolute value below $34Q$,
within signed 32-bit range. The sum uses signed 64 bits. Thus, with $c_N=1-D_N$,
invariance and the uniform integral of $D_N(w)$ give
$$
       S_N:=\mathbb E[c_N(x)+c_N(y)]\le
              1+\frac{63057339682}{2MQ}+\frac7Q .             \tag{4}
$$

## 4. Recovering the smooth cosine

Write $S=\mathbb E[c(x)+c(y)]$ and assume $S\ge1$.
For **any** nonzero integer $l$, put $S_l=\mathbb E[c(lx)+c(ly)]$.
One useful consequence of invariance is
$$
                            S_l\ge -16/(5\pi).                 \tag{5}
$$
In fact take real lifts and set $r=\cos(\pi l(x+y))$,
$s=\cos(\pi l(x-y))$. Then $S_l=2\mathbb E rs$,
$\mathbb E|r|=2/\pi$ and $\mathbb E(2r^2-1)=0$.
Since $S_{2l}=S_l$,
$$
 S_l=4\mathbb E[(2r^2-1)(s^2-1)]
            \ge -8\mathbb E[|r|(1-|s|)]\ge -4(4/\pi+S_l).
$$
This proves (5).

The linear interpolant has the absolutely convergent expansion
$$
       c_N(t)=\sum_{k\in\mathbb Z} a_k c((1+kN)t),\quad
       a_k=\frac{a_0}{(1+kN)^2},\quad
       a_0=\left(\frac{\sin(\pi/N)}{\pi/N}\right)^2
                                  \ge1-d,\quad d=\frac{\pi^2}{3N^2}.
$$
Indeed the mesh interpolant is obtained by translating the
linear hat function and weighting by the sampled cosines.
The coefficients sum to one by evaluation at zero.

At $k=1,2,4,\ldots$ the two angles $kNx,kNy$ have the
original joint law. Thus
$$
  \tfrac12(S_{1+kN}+S_{1-kN})
    =\mathbb E[c(x)c(kNx)+c(y)c(kNy)]\ge 2S-2\ge0,
$$
by $ab\ge a+b-1$ on $[-1,1]^2$. These pairs contribute at
least $-2\sum_{k=1,2,4,\ldots}(a_{-k}-a_k)\ge -b$ in all, where
$$
                b=\frac{8(8/7)}{N^3(1-1/N^2)^2}.
$$
Their total coefficient mass is at least
$2a_0\sum_{k=1,2,4,\ldots}(kN)^{-2}=8a_0/(3N^2)$.
The remaining mass excluding $k=0$ is at most
$d-8(1-d)/(3N^2)$. Apply (5) there. Together with (4),
$$
 S\le \frac{1+63057339682/(2MQ)+7/Q+b+
                   (16/(5\pi))(d-8(1-d)/(3N^2))}{1-d}
         <1.0035997 .
$$
This proves (1).
