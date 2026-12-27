# Linear gains from variation throughout the remote interval

In the [local signed comparison](paired-intact-local-gain.md)
both gains control the spread of the complete turns on the
remote rows at a fixed linear rate. This holds already on
intervals of length $O_\eta(T)$. It also holds for variation
between the rows, after removing one common periodic factor.
We give a bound using only finite proper-divisor sums as well.

## 1. The row comparison

Use the definitions of [Signed Mean §1](paired-intact-signed-mean.md#1-statement).
In particular $h=ph_0$, $M=m^3$, $D=NM$, $T=Dh_0$.
Write $\mathbb E_r$ for the uniform mean over $N\le r<2N$,
and $g_{i,p}(t)$ for the true omitted cosine mean minus the
actual cosine mean, both at frequency one. The discrepancies
$Y_{r,i}$ are the complete turns modulo one, with row means
$H_i,J_i$ of their distances to the nearest integer and the
squares of those distances. Let
$$
   K_p(t)=\mathbb E_{r,r'}\|Y_{r,0}(t)-Y_{r',0}(t)\|
$$
with independent rows. The difference inside the norm is
unchanged on replacing both reference indices by one.

Fix $0<\eta,\epsilon<1$. There are positive $C,c$ depending
only on $\eta,\epsilon$ such that the following holds for
every sufficiently large scale and every legal strict gap.
For any $0<\lambda\le1$, put
$$
  n=(\log_2^*m-\log_2^*(1/\lambda))_+ .
$$
On any interval $I$ of consecutive physical starts in the scan
of length at least $(C+(4-2\eta+\epsilon)n)T$, all but at
most an $\eta$ proportion of legal step primes have a start
$t\in I$ with
$$
 \boxed{\displaystyle
    g_{i,p}(t)\ge c\big(K_p(t)+\lambda H_0(t)+J_i(t)
                            +\Lambda(t)H_i(t)\big)
                             \qquad(i=0,1).}                    \tag{1}
$$
Use $\Lambda$ from (3) of Signed Mean, or the enlarged
coefficient of [Local Gain §6](paired-intact-local-gain.md#6-a-larger-coefficient-for-controlled-gaps)
for controlled gaps. At $\lambda=1/m$ this needs only $CT$
starts. Since $K_p\le2\min_i H_i$, the first term is useful
particularly when $\lambda$ is small.

## 2. A stronger comparison on the intervening sites

Write $Q=2^{h_0}$, $d_*=(Q-1)(Q^2-1)$ and
$$
 U_k(y)=e\left(Z_\infty(y)-2^y k/d_*\right),
       \qquad k\in\mathbb Z/d_*\mathbb Z .
$$
For a nonnegative integer $v$ let
$$
   \mathcal B_p(v)=\{a\in\mathbb Z:-2p\le a,\quad ah_0+v\le h\}.
$$
Use Euclidean diameter on the unit circle, zero for sets of
size at most one. For each residue $z\bmod h_0$ prescribe
any probability distribution $\nu_{p,z}$ on the integers
$0\le v\le3h$. The prescriptions may depend on the prime
and on all the data. Write $\nu_{p,t}$ for the law in the
residue of $t$. Define
$$
 \begin{split}
   G_{p,k}(y,v)&=\operatorname{diam}
           \{U_k(y+ah_0+v):a\in\mathcal B_p(v)\},\\
   \mathcal R_p(t)&=\min_k\mathbb E_r
               \sum_{v=0}^{3h}(\mathbf1_{v=0}+\nu_{p,t}(v))
                                G_{p,k}(t+2rh,v).
 \end{split}                                                    \tag{2}
$$
**Theorem.** One may replace $K_p$ by $\mathcal R_p$ in (1).
For each nonexceptional prime this holds for **every**
such prescription, with a start that may depend on it.
For instance one may choose a single forward displacement
separately for each residue. Only the lower bound uses
extra observations. The gains
keep the original pairing, both lengths and all rows with
their signs.

Indeed $\mathcal R_p\ge 2 K_p$. For any $k$ the factor
$e(2^y (Q^p-1)k/d_*)$ is $2h_0$-periodic in $y$.
Thus in comparing two remote $D_\infty=\Delta_h Z_\infty$
values modulo one this factor cancels. At a remote input
$y=t+2rh$ the chord of $U_k(y+h)/U_k(y)$ from one is at
most $G_{p,k}(y,0)$. Use the triangle inequality and
$|1-e(x)|\ge4\|x\|$ and average. The same bound works
for **any coupling** of two uniform rows, including one
chosen after inspecting the data.

Here is a finite version. In (2) use $Z_m$ in place of
$Z_\infty$, and inside the sum replace the resulting
diameter $G^{(m)}$ by
$$
              (G^{(m)}-C_1/\ln m)_+
$$
for a sufficiently large absolute $C_1$. This gives a
lower bound for $\mathcal R_p$. Indeed the two tails in
$Z_\infty-Z_m$ are uniformly $O(1/\ln m)$ by the
[reference estimate](paired-disjoint.md#2-disjointness-and-exact-cancellation).
This version uses the same integer divisor table throughout.
It still allows the lower bound to vanish, as it must under
rationality.

## 3. A local diameter estimate

Argue by contradiction with $C\to\infty$ and $c\to0$.
At each failing prime first fix one prescription for which
there is no successful start. The new term is bounded
absolutely, so the reduction of
[Local Gain §1](paired-intact-local-gain.md#1-statement)
is unchanged. Retain its prime family and its common
periodic model $k$. Write $U=U_k$, $x_p(y)=U(y+h)/U(y)$,
$l_p=|1-x_p|$ and $d_p=l_p^2/2$. On the working interior
we have
$$
   \min(l_p(y),l_p(y+h))=o(1),\qquad U(y+1)=U(y)^2 .
$$
The first fact is (5) of Signed Mean and the second follows
from the integer departing slot. Set
$$
              G_*(y)=\operatorname{diam}
                   \{U(y+ah_0): |a|\le4M\}.
$$

At fixed $y$ tile the indices $j$ in $y+jh_0$ by blocks
of $M$ consecutive sites. If any site in a block has $G_*\ge .4$,
then on an enlargement by $O_{\eta,\epsilon}(M)$ on each side,
$$
                   \sum_j\mathbb E_p d_p(y+jh_0)
                                    \gg_{\eta,\epsilon} M.      \tag{3}
$$
This is the argument of [Signed Mean (13)](paired-intact-signed-mean.md#5-controlling-short-intervals)
with two arbitrary initial vertices. At each vertex, for
each prime $q$ of the family, one of the moves by $\pm q$
changes $U$ by $o(1)$. Make two moves, each with a fresh
uniform prime. The collision estimate there yields $\gg M$
distinct endpoints within $4M$ sites of each vertex.
The two sets give $\gg M^2$ pairs at chord distance at
least $.2$. All endpoints lie in the original block enlarged
by $8M$ on either side. Apply the same Parseval estimate
there with taper length $A_0M$ and shifts $|v|\le17M$.
Its multiplier comparison holds for this entire range since
$|e(v\xi)-1|^2\ll\min(1,M^2\|\xi\|^2)$. Summing over the
shifts and choosing the constant $A_0$ sufficiently large to
absorb the taper cost proves (3).

## 4. Summing future observations

Use the notation of [Local Gain §3](paired-intact-local-gain.md#3-a-local-improvement-step),
including the source and receiving ranges, the spatial weights
and the parameter $1\le A\le3m$. We choose time weights
at each root $t_0$ to handle all the prescribed observations
in a single estimate. For each ordinary offset $s\ge0$ put
$$
        \nu_s(v)=\mathbb E_p \nu_{p,t_0+s}(v).
$$
This same average applies everywhere on the spatial list
$t_0+jh_0+s$, since the prescriptions depend only on
residues modulo $h_0$. Extend each distribution by zero
and define the nonnegative matrix on nonnegative integers
$$
      P(s,w)=.995\,\mathbf1_{w=s+1}+.0025\,\nu_s(w-s),
   \qquad \omega(w)=\sum_{n\ge0} P^n(0,w).
$$
Its row sum is $.9975$, so $\sum_w\omega(w)=400$ and
$\omega(0)\ge1$. The identity $\omega=\delta_0+\omega P$
gives both
$$
    \omega(s)\le e^{.01}\omega(s+1),\qquad
    \sum_{s\le w}\omega(s)\nu_s(w-s)\le400\omega(w).
$$
Every jump is at most $6Mh_0$. Thus for
$S_0=\lfloor\sigma T/4\rfloor$ the mass above $S_0/2$
is $O(\exp(-c_\sigma N))$, by summing the geometric tail
from $n\ge S_0/(12Mh_0)$. In particular it is $O(T^{-2})$.
Change the ordinary time weights in the brackets to
$$
    [f]=\sum_{j\in\mathcal R}\sum_{s=0}^{S_0}
            V(j)\omega(s)\mathbb E_p f_p(t_0+jh_0+s),
       \qquad S_0=\lfloor\sigma T/4\rfloor,\qquad W=[l].
$$
The centers used in the deletion bound (6) there still fit.
Their rightmost spatial index is at most $a'+2\sigma D$,
with a margin of $\sigma D$ before the edge of $J$, and
$S_0+3m<\sigma T$. All enlargements used in (3) fit as well.
The total weight in $s$ is bounded and
$\omega(s)/\omega(s+1)\le e^{.01}$.
The two estimates (8) of Local Gain now read
$$
    [d]\ge .49 W-O(D/T),\qquad
    [E]\le .32 W+O_{\eta,\epsilon}(D(e^{-A}+1/T)).              \tag{4}
$$
Indeed (14) and (15) of Signed Mean only use this ratio
bound and lose a bounded number of terminal layers in $s$ for each
fixed threshold. Their cost is $O_{\eta,\epsilon,\theta}(D/T^2)$.
The spatial blocking at fixed $s$ is unchanged.

Define the extra cost at a receiving site by
$$
         F_p(y)=\sum_{v=0}^{3h}(\mathbf1_{v=0}+\nu_{p,y}(v))
                                  G_{p,k}(y,v).
$$
We claim
$$
                 [F]\ll_{\eta,\epsilon} W+D(e^{-A}+1/T).        \tag{5}
$$
First $[\mathbf1_{\{G_*\ge .4\}}]\ll W+D e^{-A}$ by
(3), bounded overlap, $d_p\le l_p$ and the end strip
bound of Local Gain. To bound $[G_*]$ advance a pair
realizing the diameter to the first ordinary time at which
its chord reaches $.4$. If the advance takes $u$ steps,
the initial chord was $O(2^{-u})$ by doubling of small
arguments, and the final diameter is at least $.4$.
The cost in the weight is at most $e^{.01u}$. Summing
the geometric series costs only a constant factor.
Pairs that never reach the threshold by $S_0$ cost
$O(D/T^2)$ since $\sum_{s\le S_0}\omega(s)2^{s-S_0}
\ll\omega(S_0)$. Thus
$$
             [G_*]\ll W+D(e^{-A}+1/T^2).
$$

Now $G_{p,k}(y,v)\le G_*(y+v)$. The terms from
$\mathbf1_{v=0}$ thus cost at most $[G_*]$. For the rest,
after taking the prime mean at fixed $j,s$, the weight
of the shift $v$ is exactly $\nu_s(v)$ in this upper
bound. At $w=s+v$ the second inequality for $\omega$
bounds the total incoming weight by $400\omega(w)$.
Consequently $w\le S_0$ costs $O([G_*])$, and the rest
costs $O(D\sum_{w>S_0}\omega(w))=O(D/T^2)$. This proves (5).
Neither (3) nor (5) restricts the additional sites to
shifts by a retained prime.

## 5. The improvement step and iteration

At the reference witnessing failure, $\mathcal R_p(t)$
is bounded above by $\mathcal A_p F_p(t)$, where
$\mathcal A_p$ takes the mean over $t+2rh$. Hence for both
tests the only change to Local Gain (2) is an additional
term $o(1)\mathcal A_p F_p(t)$ on the right. This is
also true for the first application in §5 of that note,
which omits the future chord restrictions and uses local
error $O(m^{-1.96}+\lambda)$.

After summing over the source starts, the new term costs
$o(\kappa)[F]$ by the upper half of Local Gain (7).
The factor $\kappa$ is the density of the test on reverse
rows. The term $o(\kappa W)$ from (5) is absorbed using
$.97\cdot .49>1.01\cdot .32$ in (4). Consequently the
conclusion of Local Gain (4) becomes
$$
          \delta(J')\ll_{\eta,\epsilon}
               e_0+\kappa^{-1}2^{-A}+1/T .                    \tag{6}
$$
Here the error $D/T$ in (4) carries the same multiplier
$\kappa$ as $[d]$ and $[E]$. The absolute end cost in the
incoming weights is still $O(De^{-2A})$ by summability
of $\omega$. The initial step without deletions gives
$\delta(J')\ll m^{-1.96}+\lambda+1/T$.

Since $1/T$ is exponentially small in $m$, §§4–5 of
Local Gain give the same iteration count and the same
length cost. In the last step $A=3m$ and $e_0=0$, so
$$
        D\delta(J')\ll D m^{.2+o(1)}2^{-3m}+1/h_0=o(1).
$$
The remaining interval has length divided by $T$ tending
to infinity. On it $l_p=o(1)$ uniformly for all retained
primes, as in Local Gain.

## 6. The last row controls the extra cost

On the middle half of the remaining interval the centered
arguments of $x_p$ double without wrapping, and so are
exponentially small in the length of that interval. The
same smallness holds on a slightly smaller interval for
$$
                       x_1(y)=U(y+h_0)/U(y).
$$
Indeed two distinct retained primes give a Bézout
representation of one with $O(M)$ signed steps and
total displacement along the path at most $O(M^2h_0)=o(T)$.
Telescope the ratios along this path. Thus the centered
argument $v_1$ of $x_1$ also doubles without wrapping
there. Work on the middle quarter, so that we have room
for all remote inputs and their shifts.

Fix a retained prime. Let $v_p$ be the centered argument
of $x_p$ in turns. Telescoping $p$ successive ratios gives
$$
          v_p(t)=\frac{Q^p-1}{Q-1}v_1(t),\qquad
          \|Y_{r,0}(t)\|=(Q^{2rp}-1)|v_p(t)|.
$$
The first sum has exponentially small total and the second
identity follows by the $2h_0$-periodicity in §2.
For $a<a'$ in $\mathcal B_p(v)$, the two sites in
(2) differ by $(a'-a)h_0$. Telescoping $x_1$ between
them bounds their chord distance by
$$
  2\pi\, 2^v Q^{2rp}\frac{Q^{a'}-Q^a}{Q-1}|v_1(t)|
      \le 2\pi\,\frac{Q^{(2r+1)p}}{Q-1}|v_1(t)|
      \ll\|Y_{r,0}(t)\| .
$$
The endpoint restriction $a'h_0+v\le h$ is important here.
The weights in (2) have sum two, so $\mathcal R_p(t)\ll H_0(t)$
throughout this quarter.

Finally, [Signed Mean §7](paired-intact-signed-mean.md#7-both-gains-at-one-start)
gives a start there at which both gains dominate $H_0$
with a fixed coefficient. If the parity factor is trivial,
$H_1\le H_0$ there. Otherwise the proof chooses a start
where the second gain exceeds $1.25$. Since $J_i\le H_i$
and $\Lambda$ is bounded, either conclusion contradicts
failure of the strengthened (1), including when $H_0=0$.
This completes the proof.
