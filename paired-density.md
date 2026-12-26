# How frequent must low disjoint-list averages be?

Keep the [disjoint proper-divisor lists](paired-disjoint.md#1-the-statistic), including the original strict pair and odd pairing. Write
$$
  b=\ln2,\qquad B=\ln m,\qquad \rho=\exp(-1/(8b))=0.83498887288\ldots,
  \qquad h=3H,\qquad t=3n-3+j.
$$
As $n$ runs over multiples of four in $[.852X,.878X]$ and $0\le j\le11$, $t$ runs through a consecutive interval $I$. Denote the two statistics by $C_i(t)$ and let
$$
    M(t)=\frac1N\sum_{r=N}^{2N-1} e(D_L(2r;n,j)),\qquad
    e(x)=\exp(2\pi i x).
$$
This complex mean uses only the short lists. In particular $C_i(t)\le |M(t)|$.

## 1. A bound for each reference separately

The following assertions are **unconditional** and uniform in the admissible choices of gap and step. Use either $i=0$ or $i=1$ throughout. For every fixed $1/2<\tau<1$ put
$$
 c_0=2,\qquad c_w=2\sin(2^{1-w}\arccos\tau)\quad(w\ge1),
 \qquad K(\tau)=\sum_{w\ge0}c_w .
$$
With $t$ uniform in $I$,
$$
   \mathbb E_t (|M(t)|-\rho)_+
     \le K(\tau)\Pr_t(C_i(t)\le\tau)
              +O_\tau\left(\frac{\ln B}{\sqrt B}\right).          \tag{1}
$$
In particular for every fixed $\epsilon>0$,
$$
 \Pr_t(C_i(t)\le\rho+\epsilon)
                  \ge \frac{\epsilon}{4.26+\epsilon}-o(1).         \tag{2}
$$
This holds for each reference on its own, with no assumption on the other. Indeed $K(\rho)<4.26$ by summing through $w=5$ and using $\sin x\le x$ thereafter. Apply (1) with $\tau=\rho$. The left side dominates $\epsilon\Pr(C_i>\rho+\epsilon)$ and the probability on the right is at most $\Pr(C_i\le\rho+\epsilon)$.

There is a pointwise alternative behind (1). For $W=\lceil\log_2 B\rceil$,
$$
 |M(t)|\le \rho + \sum_{w=0}^{W-1} c_w
       \frac{\#\{N\le r<2N:C_i(t+(2r-i)h+w)\le\tau\}}{N}
       +O_\tau\left(\frac{\ln B}{\sqrt B}\right).                \tag{3}
$$
At the right edge, evaluate the displayed statistics also for the indicated translates just outside $I$. The rule $t=3n-3+j$ still determines $n,j$ uniquely there. All the translated tests and their remote trials remain inside the original scan $[.85X,.88X]$ since $NH=o(X)$. The truncation and omitted-prime estimates apply unchanged there. Their proofs use the bounds $X<a<4X$ on the relevant arguments and the same progression steps and lengths.

Thus even one $|M(t)|>\rho+\epsilon$ forces a positive fraction of low statistics along **one progression** of translated starts. Taking $\tau=.83$, it also forces $\gg \epsilon N$ distinct [forbidden reading](five-weights.md#1-test-on-the-same-two-positions) times. Section 3 gives details.

## 2. Proof of the pointwise estimate

Let $d(t)=D_\infty(0;n,j)$ and $d_L(t)=D_L(0;n,j)$. Translating $t$ by $kh$ simply advances the start index by $k$, since $4\mid H$. In particular
$$
     M(t)=\frac1N\sum_{r=N}^{2N-1} e(d_L(t+2rh)),
     \qquad
     C_i(t)=\Re\left(M(t)e(-d(t+ih))\right)+O(1/B).            \tag{4}
$$
The error is the [uniform truncation bound](paired-disjoint.md#2-disjointness-and-exact-cancellation). For integers $a,a'$ with $h\mid a-a'$,
$$
              d(a+1)-d(a'+1)\equiv 2(d(a)-d(a'))\pmod1.           \tag{5}
$$
Indeed shifting both series by one slot doubles them and subtracts integers. The subtraction uses only integer divisor sums.

Partition $N\le r<2N$ into $m$ consecutive blocks of sizes differing by at most one. Fix one block $J$ and write $u_r=t+2rh$. From the [omitted-prime estimate](paired-poisson.md#1-statements), uniformly in this block,
$$
  \left|\mathbb E_{r\in J} e(d_L(u_r)-d(u_r))\right|
                    \le \rho+ O\left(\frac{\ln B}{\sqrt B}\right).\tag{6}
$$
The block size is $\asymp N/m>\exp(2B^2)$ for large $X$. Using (6) on blocks allows us to compare each phase $d(u_r)$ only to others with nearly the same set of remote starts.

Call $r$ good at step $w$ if $C_i(u_r-ih+w)>\tau$. At a given $w$ the means $M(u_r-ih+w)$ for $r\in J$ differ from one another by $O(1/m)$, since shifting the summation interval by $r-r'$ changes at most $2|r-r'|$ terms. Use one common mean in (4) at this step. Its modulus is at most one, so for two good indices
$$
   \|d(u_r+w)-d(u_{r'}+w)\|\le \alpha,\qquad
   \alpha=\frac{\arccos\tau}{\pi}+O_\tau(1/B)<1/3,
$$
where the norm is distance to an integer. Both phases are within $\alpha/2$ of the argument of the common mean measured in turns.

For $r\in J$ let $v_r$ be its number of initial good steps, capped at $W$. Choose $r_*$ maximizing $v_r$ on $J$. If $v_r\ge1$, then
$$
                \|d(u_r)-d(u_{r_*})\|\le 2^{1-v_r}\alpha.
$$
In fact both are good through step $v_r-1$ and (5) doubles each difference modulo one. If two consecutive norms are at most $\alpha<1/3$, then the second is twice the first because $2\alpha+\alpha<1$. Therefore
$$
 |e(d(u_r))-e(d(u_{r_*}))|
    \le \sum_{w=0}^{W-1} c_w\,\mathbf1_{C_i(u_r-ih+w)\le\tau}
                     + O_\tau(1/B).
$$
For $v_r<W$ just the term at $w=v_r$ suffices, using the trivial bound two at $v_r=0$. For $v_r=W$ the distance is already $O(1/B)$.

In the mean of $e(d_L(u_r))$ over $J$, factor each summand as $e(d_L(u_r)-d(u_r))e(d(u_r))$ and replace the second factor by $e(d(u_{r_*}))$. Apply (6) and the last error estimate, then average over the blocks with their relative sizes as weights. This gives (3). Averaging (3) over $I$ proves (1), since translating the averaging interval costs at most $O((Nh+W)/X)$ per probability, a power saving, and the coefficients are summable.

## 3. Many hits from an excess in modulus

Suppose $|M(t)|>\rho+\epsilon$ for fixed $\epsilon>0$. Take $\tau=.83$ and choose a fixed integer $W_0=O(1+\ln(1/\epsilon))$ so that $\sum_{w\ge W_0} c_w<\epsilon/4$. For all sufficiently large scales the error in (3) is less than $\epsilon/4$. Thus for some $0\le w<W_0$, at least $\epsilon N/(2K(.83))$ indices $r$ have $C_i(t+(2r-i)h+w)\le.83$.

By the [avoidance estimate](paired-poisson.md#1-statements), each such statistic has a hit at one of its two reference starts within eight steps, or at least $.001N$ remote pairs with a hit within eight steps of one of their starts. If the latter occurs even once, these give $.001N$ distinct times. Otherwise use the reference hits. The two reference starts for a given $r$ correspond to $t+2rh+w$ and $t+(2r+1)h+w$. They have the same offset $j$ after decomposing into $3n-3+j$, and all these starts for different indices are separated in $n$ by at least $H$. The nine-time intervals are disjoint, giving the assertion.

The argument controls an excess in the actual mean without assuming independence of its integer phases. It is compatible with $C_i=\rho+o(1)$ throughout the scan, the prediction under rationality. We have no proof of an excess or a fixed deficit at unbounded scales.

## 4. A density estimate at a threshold tending to zero

For either reference separately, let
$$
  f=\Pr_{t\in I}(C_i(t)\le 500/B),\qquad
  H_2(x)=-x\ln x-(1-x)\ln(1-x)
$$
with $0\ln0=0$. Then unconditionally
$$
 \boxed{\displaystyle
  \mathbb E_{t\in I}(|M(t)|-\rho)_+
       \le \sqrt{2(1-\rho)\big(H_2(f)+f\ln2\big)}+o(1).}       \tag{7}
$$
In particular, if the modulus exceeds $\rho+\epsilon$ on a positive proportion of trials, then a positive proportion of trials have $C_i\le500/B$ for each $i$. This complements the [short-period argument](paired-bootstrap.md) by estimating a proportion over the full interval.

### Counting possible reference phases

Fix a positive integer $T$, held fixed as $X$ grows. Use the same $u_r=t+2rh$ and length-$\asymp N/m$ blocks $J$ as in Section 2. For $0\le s<T$, call step $s$ bad at $r$ if $C_i(u_r-ih+s)\le 500/B$. Otherwise $d(u_r+s)$ modulo one lies in a common closed arc $I_s$ of length strictly less than $1/2$, for all $r$ in the block good at that step. Indeed the error in (4) is at most $120\pi/B$ eventually, by [the explicit truncation estimate](paired-bootstrap.md#2-moving-arcs-and-gaps), and replacing all the means at this step by a common one costs $O(1/m)$. Thus each good point has strictly positive projection on the same direction. If there are no good points use any such arc.

For a mask $V\subseteq\{0,\ldots,T-1\}$ of bad steps, consider all $x$ on the circle satisfying $2^s x\bmod1\in I_s$ for $s\notin V$. These points meet at most
$$
                      (4T+2)2^{|V|}
$$
dyadic cells of length $2^{-T}$. To see this, every cell meeting the set has in its closure a point of the set on the cell boundary or mapping to an arc endpoint at some good step. Indeed move within the closed cell until a boundary is met. For the cell boundaries, pull zero back $T$ times under doubling. For an endpoint at step $s$, pull it back $s$ times. At each earlier good step there is at most one preimage in the prescribed arc since doubling is injective there. At each bad step there are at most two preimages. Thus at most $(2T+1)2^{|V|}$ boundary points are needed, each incident with at most two closed cells.

### The cost of matching the omitted phases

Choose complex $a_s$ of modulus at most one so that
$$
        (|M(t+s)|-\rho)_+=\Re(a_s M(t+s))-\rho |a_s|.
$$
Put $L_0=\sum_s |a_s|$. For $r$ uniform on $J$ write $x_r=d(u_r)$, $z_r=d(u_r)-d_L(u_r)$ modulo one. The [joint offset proof](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists) applies for any fixed $T$ and any initial offset. Indeed the same one-slot error there tends to zero in probability at each of the $T-1$ advances, including when $j$ passes from 11 to 0 and $n$ increases by four. Hence $z_r$ tends in law to $\rho\delta_0+(1-\rho)\,dz$ on the circle, with $dz$ uniform probability, and
$$
  d_L(u_r+s)\equiv 2^s(x_r-z_r)+o_{\Pr}(1)\pmod1
                   \qquad(0\le s<T).
$$
Here $d(u_r+s)\equiv 2^s x_r$ by shifting the series. These estimates are uniform in $J,t$.

For each allowed pair of a mask and cell, let $p$ be the left endpoint of the cell and put
$$
  g_p(z)=\sum_{s<T}\Re\big(a_s e(2^s(p-z))\big),\qquad
  w_{V,p}=\frac{q^{|V|}(1-q)^{T-|V|}}{(4T+2)2^{|V|}}
$$
for a fixed $0<q<1$. The weights sum to at most one. Replacing $x_r$ by the left endpoint costs at most $2\pi$ in the sum of the $T$ projections, since $\sum_{s<T} 2^{s-T}<1$.

Fix $\lambda>0$ and define
$$
      F(z)=\max_{V,p}\left(g_p(z)+\frac{\ln w_{V,p}}\lambda\right).
$$
We have $F(0)\le L_0$ and
$$
 \int F(z)\,dz\le \frac1\lambda\ln
       \left(\sum_{V,p} w_{V,p}\int \exp(\lambda g_p(z))\,dz\right)
     \le \lambda T/2 .
$$
For the second inequality, under uniform measure condition the step-zero summand on $2z\bmod1$. Its two possibilities are opposite reals of magnitude at most one, giving a conditional exponential moment at most $\cosh\lambda\le\exp(\lambda^2/2)$. All later summands are fixed by $2z$. Iterating proves the bound.

The family of functions $F$ for fixed $T,q,\lambda$ is uniformly bounded and equicontinuous, so the uniform limiting law for $z_r$ applies by a finite uniform approximation. Thus $\mathbb E_{r\in J} F(z_r)\le\rho L_0+(1-\rho)\lambda T/2+o(1)$. For the actual mask $V_r$ and cell, $g_p(z_r)$ is bounded by $F(z_r)$ plus
$$
 \lambda^{-1}\left(\ln(4T+2)+|V_r|\ln(2/q)
                          +(T-|V_r|)\ln(1/(1-q))\right).
$$
This bound allows arbitrary dependence of the actual reference phases on the omitted phases.

Average over the blocks with their relative sizes and then over $t\in I$. The mean of $|V_r|/T$ is $f+o(1)$ by the translation estimate in Section 2. The mean over $t$ of the $T$ positive parts, divided by $T$, also differs from the left side of (7) by $o(1)$. Subtracting $\rho L_0$ and dividing by $T$ now gives the upper bound
$$
 \frac{2\pi}{T}+\frac{(1-\rho)\lambda}{2}
 +\frac1\lambda\left(\frac{\ln(4T+2)}T+f\ln(2/q)
                              +(1-f)\ln(1/(1-q))\right)+o(1).
$$
Along any subsequence where $f$ has a limit, first let $X$ tend to infinity and then $T$ tend to infinity. Take $q$ tending to the limit of $f$ and optimize over $\lambda>0$. This gives (7), including the endpoint cases by limits.
