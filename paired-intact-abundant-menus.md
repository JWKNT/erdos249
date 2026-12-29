# Many starts with simultaneous gains at the true omissions

At each strict gap and almost every step we find at least
$X^{.08}$ distinct successful starts. The statement uses
the original odd pairing at frequency one. At each of these
starts the true gains control both phase errors at their
respective references, and the same comparison has an additional
positive margin through a prescribed list of finite reference
tails. Both actual lists and all rows are unchanged.

Use [Reference Tails](paired-intact-reference-tails.md) with the full consecutive scan at scale $X$.
In particular, with $B=\ln m$, $m=1+\lfloor\log_2 X\rfloor$,
$P=m/10$, $\Pi=\prod_{q\le P}q$ over primes and
$N=\lfloor X^{.8}\rfloor$, write
$$
 \begin{gathered}
  d_0=.2-.1/\ln2=.05573049\ldots,\qquad
  h_0=2\Pi,\quad h=p h_0,\quad M=m^3,\quad D=NM,\\
  T=Dh_0=X^{1-d_0+o(1)},\qquad L=\left\lfloor
         \log_2\frac{X}{m e^{\sqrt B/4}}\right\rfloor,\quad
                   Y=X2^{-L}.
 \end{gathered}
$$
Here $p\in[M,2M]$ is a legal step prime. Use
$D_j(t)=\Delta_h Z_j(t)$ in physical starts,
$\mathbb E_r$ uniform on $N\le r<2N$ and
$$
 \begin{aligned}
  H_i(t)&=\mathbb E_r\|D_\infty(t+2rh)-D_\infty(t+ih)\|,\\
  C_i(t)&=\Re\mathbb E_r e(D_L(t+2rh)-D_m(t+ih)),\\
  w_p(t)&=e(D_L(t)-D_\infty(t)),\quad W_p(t)=\mathbb E_r w_p(t+2rh),\\
  T_{i,d}&=D_{m+d}(t+ih)-D_m(t+ih),\quad T_i=T_{i,\infty},\\
  O_{i,d}(t)&=\Re(e(T_{i,d})W_p(t)),\quad g_i=O_{i,\infty}-C_i .
 \end{aligned}
$$
Use the permitted menus $\mathcal D$ of Reference Tails §1,
decreasing its absolute $c_*$ if needed. These are subsets of
$[0,2m]\cap\mathbb Z$ for which the union of the next
$\lceil20B\rceil$ slots after each $d\in\mathcal D$ has size
$\le m^{.25}$, or $\le c_*m/\sqrt B$ for gaps satisfying
Reference Tails (1).

**Theorem.** Fix $0<\gamma<d_0/2$, $\beta>2\gamma$,
$a>\sqrt{2\ln 2}$ and any positive $\lambda=\lambda_m\to0$.
Write $\mu=B m^{-1} e^{-a\sqrt{\ln B}}$.
At every legal strict gap, for all but $o(1)$ of its legal
step primes and **every** permitted menu, consider the
simultaneous inequalities
$$
     g_i\ge Z_i,\qquad
     O_{i,d}-C_i\ge Z_i+2^{-d}m^{-3}
                     \qquad(i=0,1,\ d\in\mathcal D).           \tag{1}
$$
The genuine inequalities apply also for an empty menu.
At least one of the following holds.

* At least $X^{d_0+\gamma}$ distinct starts satisfy (1)
  with $Z_0=\lambda H_0$ and
  $Z_1=\lambda(H_0+H_1^2)+\mu H_1$.
* At least $X^{1-\beta}$ distinct starts satisfy (1)
  with $Z_i=X^{-\beta}H_i$.

For each fixed exceptional fraction $\eta>0$ one may instead
use a sufficiently small positive constant $\lambda$ by
contradiction along a sequence of shrinking coefficients.
For instance with $\gamma=.0245$, $\beta=.05$ and $\lambda=1/m$
we obtain at least $X^{.08}$ distinct starts with the
second gain bounds. The same starts can give all finite
margins for $0\le d\le .9m^{.25}$. There are only
$X^{d_0+o(1)}$ disjoint intervals of length $T$ on the whole scan.

The two genuine right sides are strictly positive for irrational
$S$ by [Disjoint (3)](paired-disjoint.md#2-disjointness-and-exact-cancellation).
They still allow equality at zero under rationality.

The first part of the proof counts large deviations from
a periodic model when the first set of starts is sparse.
Once these deviations are sparse, a long run of step shifts
keeps a small, nonempty list of significant remote rows
unchanged. A second shift varies the true omission in these
rows. Conditioning on one prime factor in a row of maximal
weight makes their weighted contribution favorable on average.
The signs of the two reference tails can then be prescribed
separately on the long run.

Suppose both alternatives fail for a fixed positive proportion
of steps along a sequence. For each such step fix a failing
menu and write
$\mathcal E_p$ for the successful starts in the first
alternative, so $|\mathcal E_p|\le X^{d_0+\gamma}$.
By uniform convergence $O_{i,d}=\rho+o(1)$ from Reference Tails §2,
outside $\mathcal E_p$,
$$
                     \max_i C_i\ge\rho-o(1),
      \qquad \rho=\exp(-1/(8\ln2)).
$$
Use the $o(1)$ step exclusions of Reference Tails §4 and §7 below.
As in [Simultaneous](paired-intact-simultaneous.md) §§1–3, we may keep
a positive proportion in a band $[P_0,1.01P_0]$ meeting $[M,2M]$, with
$|\Im W_p(t)|=o(\epsilon)$ uniformly,
$\epsilon=m^{-1}\exp(-c\sqrt B)$ for a sufficiently small fixed
$0<c<.1$. Write $\mathcal P$ for this family.

## 1. The periodic model with rare exceptions

We need the uniform remote estimate (2) of
[Model](paired-intact-model.md) on a fixed strict interior.
Here and below interior reductions by fixed fractions are
available as needed. We justify the estimate with the present
exceptions.

The proof of Model through (9) works unchanged. Indeed the
localized proof in [Many §8](paired-intact-many.md) uses
its pointwise hypothesis only to obtain the high-cosine bound
in probability over the initial and translated samples at each
fixed ordinary advance. The root law in that proof has maximal
atom $O(1/D)$, also after translations, so the exceptional
probability at each fixed prime and advance is
$O(X^{d_0+\gamma}/D)=o(1)$. This applies also in every narrow bin
and at every root in the required interior. Thus the same
localized (18) and its difference argument yield Model (4).
All subsequent steps through (9) and the following estimate
on all but $o(q)$ classes of each step $q$ then hold exactly
as written, including a single model $Z^*(t)$, model edges
$F_q(t)$ and their parity ratio $\Xi(t)$.

For Model §3 we need its (10) on most indices of any fixed class
modulo $p$ tested with a different $q\in\mathcal P$. Write
$t_j=t+jh_0$ and $U_j=e(Z_\infty(t_j))/Z^*(t_j)$.
On $|j|\le A D$ use exactly this class of $p$, also allowing
a fixed translate. The omitted $q$-classes discard $o(N)$
indices by equidistribution, on enlarging the segment by
$10D$ first. The exceptional starts discard another $o(N)$.
When $|1-\Xi(t)|\to0$, the proof of (10) thus applies at
all remaining indices. If it stays bounded below,
a failure of the first parity membership
$f_q(t_j)\approx F_q(t_j)$ propagates forward by steps of
$q$ until an exceptional index, by the high cosine and Model (7).
More explicitly, take tolerance tending to zero slowly enough
for each nonexceptional index on a good class to satisfy some
membership in the proof of Model (10). Once the first
membership fails, $|U_{j+q+q}-U_{j+q}|$ is bounded below by
a fixed constant, and the same holds at subsequent steps.
Discard all indices whose next $M$ steps meet $\mathcal E_q$,
costing $\le (M+1)X^{d_0+\gamma}=o(N)$. Every remaining failure then
costs $\gg M$ in the sum of $|U_{k+q}-U_k|^2$ over its
next $M$ indices of stride $q$. These segments overlap
boundedly as $j$ varies in the class modulo $p$, by
$\gcd(p,q)=1$ and $p\ge M$. By Model (8) their total cost
is $o(D)$, allowing only $o(N)$ failures.
The two subsequences cover the assertion by compactness,
since $|1-\Xi|$ is unchanged along $h_0$ shifts.

Thus the two-prime argument of Model §3 proving (11)
works on any class modulo $p$, including its uses at
translated indices. This proves the uniform remote model,
so with the notation of Simultaneous §3,
$$
 M^p(t)\overline{F_p(t)}
        =W_p(t)+\Delta_p(t)=\rho+o(1).
$$
We do not assert the final pointwise parity conclusion of Model.

## 2. Total mass of defects

Write $U(t)=e(Z_\infty(t))/Z^*(t)$, $x_p(t)=U(t+h)/U(t)$,
$l_p=|1-x_p|$. For $\mathcal A_p$ the remote row average, the relevant
identities from Simultaneous §3 are
$$
 \begin{aligned}
 \Delta_p&=\mathcal A_p(w_p(x_p-1)),\qquad
 Q_i=\overline\Xi^{\,i}\overline{x_p(t+ih)},\\
 -g_i&=\Re(e(T_i)\Delta_p Q_i+e(T_i)W_p(Q_i-1)),
          \qquad T_i=D_\infty(t+ih)-D_m(t+ih).
 \end{aligned}                                                 \tag{2}
$$
We will prove
$$
       \sum_{t\ \mathrm{central}} l_p(t)\le X^{d_0+\gamma+o(1)}
                                    \qquad(p\in\mathcal P) .   \tag{3}
$$
Here central means a single fixed interval of length $\gg X$.

Use the stages of Reference Tails §3 in their order
$n_-, n', n_0, n_0+1,\ldots,2m$. For each use the
nonnegative source weights $a_p(t)$ of its §§3–5 with $c_0=c$ and the
chosen menu for each prime. Besides the bounds in its (4),
uniformly $\sup a_p\le X^{o(1)}$. Indeed in regime I the
log cost is $O(S_0/\sqrt B+B)=o(m)$ in the notation there,
and in II it is $O(S_0+B)=o(m)$ since
$S_0\le m^{.25}+\lceil20B\rceil$. Each weight has mean
$1+o(1)$ at $t=y-2rh$ for every interior receiving point
$y$. We shall further restrict these weights after the
first stage while preserving this mean.

Outside the exceptional sets, on the support of the weights,
Reference Tails §6 through (8) gives
$$
    \mathcal A_p R_p\le
      o(1)(\mathcal A_p l_p+l_p(t)+l_p(t+h))+O(E_n),
    \qquad R_p=\Re[w_p(1-x_p)].
$$
Here $E_n$ is $2^{-n}+\mu^2$ for $n_-,n'$, $2^{-n}$ for
$n_0\le n<2m$, and zero for $n=2m$.
Indeed at the failing index $Q_i=1+o(1)$ uniformly
by the remote model, since even a failure at a finite
comparison implies $C_i\ge\rho-o(1)$. The source signs
and the bound $4H_i\le\mathcal A_p l_p+|1-Q_i|$
give the estimate exactly as there, before clipping
and with no discrete term. No pointwise parity conclusion
of Model is used.

Write brackets for weighted sum over starts and average
over $\mathcal P$, and $Q=\langle l_p\rangle$. Use either
of the following weights on starts.

* Globally use one on the central interval, decaying as
  $\exp(-m^2\operatorname{dist}(t,\text{central})/X)$
  elsewhere inside a slightly larger strict interior,
  and zero beyond. Its total size is $O(X)$.
* Locally, about any interior center $y$, use
  $t=y+jh_0+s$, $|j|\le m^2 D$, $0\le s\le m^2$
  with weights $e^{-|j|/(10^6D)}e^{-.01s}$.
  This box requires $O(m^2T)=o(X)$ of physical buffer
  and has weighted size $O(D)$.

Write $F=X,D$ respectively and $\mathcal B=X^{d_0+\gamma+o(1)}$
for an error allowing any fixed polynomial factor in $m$
and the maximum source weight. It covers all exceptions
and polynomially many translates. End strips in the
physical or $j$ coordinate of width $O(T)$ or $O(D)$
respectively have total weight $O(Xe^{-c' m^2})$ for a
fixed $c'>0$ and are harmless. A remote translation by
$2rh$ changes the weights relatively by at most $10^{-5}$
away from these ends.

Average the preceding source inequality with these weights
and $a_p(t)$. The reference terms cost $o(Q)$ for $n_-$
since the sources have bounded weights then. At later stages
restrict both reference chords to $\le\tau_n$, where
$\tau_{n'}=e^{-B^2}$ and $\tau_n=e^{-2m}$ thereafter.
Take $\tau_{n_-}=0$ in error bounds.

Assume provisionally the source means are preserved. Then
the total weighted source mass is $O(F)$, since after
inserting the remote row average and reindexing, the
relative factor at each receiving point is between
$(1-10^{-5})(1+o(1))$ and $(1+10^{-5})(1+o(1))$
up to the end costs. The same comparison applies to
the remote terms. Since $|R_p|\le l_p$, the result is
$$
     \langle R_p\rangle
           \le .0001 Q+O(F(E_n+\tau_n)+\mathcal B).
$$
Use $d_p=l_p^2/2$, $f(z)=z+z^2/2$ and
$u(t)=\min(1,|1-w(t)|)$ from Simultaneous §3.
Without clipping,
$R_p\ge d_p-(u(t)+u(t+h))f(l_p)$ by its (5a) argument.
Consequently
$$
 \langle d_p\rangle
 \le \left\langle u(t)\big(f(l_p(t))+f(l_p(t-h))\big)
                      \right\rangle
       +.0002 Q+O(F(E_n+\tau_n)+\mathcal B).                    \tag{4}
$$

We show the main term on the right is
$$
      \le .154\langle l_p+d_p\rangle+O(\mathcal B).            \tag{5}
$$
We also have $\langle d_p\rangle\ge .185 Q-O(\mathcal B)$.
Indeed sum twice (G) of Simultaneous §6. The potential term
telescopes exactly in the local $s$ coordinate apart from
a negligible terminal cost $O(D e^{-.01m^2})$. For the
global taper the one-step weight ratio tends to one while
the discount is $e^{-.01}<1$, so its sum is nonnegative
apart from negligible ends. This gives the claim even with
$(d_p-1)_+$ in place of $d_p$. Since
$(1-.154)\cdot .185>.154+.0002$, (4) and (5) will give
$Q\ll F(E_n+\tau_n)+\mathcal B$.

## 3. Neighbor estimates in the two parity cases

We prove (5). For any fixed small $\theta$ the contribution
from chords $l_p\le\theta$ to $Q$ is
$O(\theta^{1-.01/\ln2}) Q+O_\theta(\mathcal B)$. Indeed shift each such chord
forward $\lfloor\log_2(1/(4\theta))\rfloor$ ordinary steps.
The chord grows by $\gg 1/\theta$ and the weight ratio is
$1+o(1)$ globally or $O(\theta^{-.01/\ln2})$ locally,
with negligible terminal cost. We may thus discard such terms at this cost,
also after translating an incident edge.

Write $\xi(t)=|1-\Xi(t)|$. Choose a common error $\eta=o(1)$
such that outside the exceptional sets the failed index
has $|1-Q_i|\le\eta$ everywhere. Choose $\delta=o(1)$ with
$\delta\ge1/m$ and $\eta=o(\delta)$. Each of the sets
$\xi\le 3\delta$ and $\xi>3\delta$ is invariant under
translation by $h_0$.

**Active blocks at either parity.** Split each class
modulo $h_0$ into blocks of $M$ consecutive indices.
This applies also to each $s$-slice locally.
Discard any block within $30M$ indices of any exceptional
start of any retained prime, at cost $O(\mathcal B)$,
and incomplete end blocks at the negligible taper cost.

At any vertex $j$ within $15M$ of a remaining block and
each retained prime $q$, one can move to one of
$$
                    j-q,\quad j+q,\quad j+2q
$$
preserving $U_j$ to $o(1)$. Indeed at $j-q$ the high
cosine and remote model imply either $x_q(t_{j-q})=1+o(1)$
or $x_q(t_j)=\Xi(t_j)+o(1)$ by conjugation of the ratio.
The first gives the backward move. In the second case, at
$j$ we have either $x_q(t_j)=1+o(1)$, giving the forward
move by one step, or $x_q(t_{j+q})=\overline{\Xi(t_j)}+o(1)$,
giving the forward move by two steps.

Use two independent prime choices at each end of a chord
of length $>\theta$ incident to the block. The reachable
positions at each end number $\gg M$. To see this, if
$\mathfrak p(z)=\mathbb E_q e(qz)$ over the retained
primes, for fixed $a,b\in\{-1,1,2\}$ the collision
probability for $a q+b r$ is
$$
  \int_0^1 |\mathfrak p(az)\mathfrak p(bz)|^2\,dz
    \le\int_0^1 |\mathfrak p(z)|^4\,dz\ll 1/M
$$
by the prime collision bound of Model §3. Adaptive choices
are dominated by the sum over the nine possibilities.
All endpoints are within $11M$ of the block. The proof
of Simultaneous (8), increasing the fixed enlargement and
range of differences to $O(M)$ as needed, now gives a cost
$\gg_\theta M$ in the sum over that enlargement of $\mathbb E_q d_q$.

All enlargements overlap boundedly and weights change
by a factor $1+o(1)$. Thus the active blocks, those
with an incident chord exceeding $\theta$, have total
weighted size $O_\theta(Q+\mathcal B)$.

**Small parity difference.** On the first set,
$\min(l_p(t-h),l_p(t))\le 3\delta+\eta$ unless
$t-h\in\mathcal E_p$. Apply Simultaneous (6) only on the remaining
active blocks with $f$, replacing
$f(l_p(t))+f(l_p(t-h))$ by
$f(|U(t+h)-U(t-h)|)+o(1)$, then reversing this replacement.
The error after summing is $o_\theta(Q)+O_\theta(\mathcal B)$.
Apart from the small chords already estimated this gives
an upper bound $2\mu_*\omega_*\langle l_p+d_p\rangle$
restricted to the first set, up to the same errors, where
$$
    \mu_*=\frac1{16\ln2},\qquad
    \omega_*=\frac23+\frac4\pi(1-\sqrt3/2),\qquad
                     2\mu_*\omega_*<.151 .
$$

**Separated parity.** The preceding minimum need not hold on
the second set. Put $A_p(t)=\mathbf1_{l_p(t)>\delta}$.
If $A_p(t)=1$ and $t\notin\mathcal E_p$, the failed index
is one, so
$$
         |l_p(t+h)-\xi(t)|\le\eta,\qquad A_p(t+h)=1 .
$$
Use brackets restricted to the separated set in this paragraph.
Thus
$$
 \langle|A_p(t+h)-A_p(t)|\rangle
       \le O(\mathcal B)+O(m^2\max_p h/X+M/D)\langle A_p\rangle .
$$
Indeed the downward transitions occur only at exceptions,
and subtracting the two weighted sums bounds the difference
between the numbers of up and down transitions.
Since $\langle A_p\rangle\le Q/\delta\le mQ$, even after
multiplying by $m^6$ the second error is $o(Q)$.
Outside transitions and exceptions we may therefore
replace the incident expression by
$2A_p(t)f(\xi(t))$ up to $o(Q)+O(\mathcal B)$ and the
small-chord charge. This uses the preceding display also
at $t-h,t-2h$, giving $O(\eta)\langle A_p\rangle=o(Q)$.

By telescoping the transitions, we may average $u(t)$ in
the resulting expression over $t+kh$, $1\le k\le m^6$,
at cost $o(Q)+O(\mathcal B)$. Uniformly on these progressions,
$$
             \mathbb E_{1\le k\le m^6} u(t+kh)
                        \le\mu_*\omega_*+o(1).
$$
This is the elementary majorant and mean estimate in the
first part of Simultaneous §4. In that proof use $m^6$ points of
step $h$ instead of $M$ points of step $h_0$.
The single extra noninvertible prime $p$ has cost
$O(Y/p)=o(1)$, $Y=X2^{-L}$, and is above the active cutoff.
All active primes are invertible, the rounding errors only
decrease, and the linear freezing error is
$O(YB(m^6h+m)/X)=o(1)$. The constant in the mean is unchanged.
Reversing the replacement now gives the same coefficient
$2\mu_*\omega_*$ on the second set. Taking $\theta$ sufficiently
small and then increasing the scale proves (5).

## 4. Restoring the reference restrictions

First use the local estimate
$Q\ll D(E_n+\tau_n)+\mathcal B$ at the first stage $n_-$,
where no restriction is needed. Whenever it holds at
a stage $n$, take the starts $y-2rh+ih$ for either reference
and a fixed retained prime. On the $s=0$ slice their indices
$j=(-2r+i)p$ are spaced by $2p\ge 2M$. Each chord there
larger than $1/2$ outside discarded blocks costs $\gg M$
in an enlarged neighborhood by §3. All these enlargements
overlap boundedly and weights on them are $\gg1$. Thus
$$
  \Pr_r(l_p(y-2rh+ih)>1/2)
     \ll Q/D+\mathcal B/N.
$$
Indeed discarded blocks cost $\mathcal B/N$ directly.
Any chord above $\tau_{n^+}$ at the next stage $n^+$
exceeds $1/2$ within $O(1+|\ln\tau_{n^+}|)$ ordinary
advances by exact doubling. Applying the last bound at
the shifted centers, the normalized weight lost under
the new restriction is at most
$$
  O\left(
  (1+|\ln\tau_{n^+}|)\,\sup a_p^{(n^+)}
       (E_n+\tau_n+X^{d_0+\gamma-.8+o(1)})\right).
$$
For $n^+=n'$ this
vanishes by choosing the constant $A$ of $n_-$ sufficiently
large relative to the $e^{C\sqrt B}$ bound in Reference Tails (4).
For $n^+=n_0$ it vanishes since
$E_{n'}+\tau_{n'}\le m^{-1.9}$ and
$m^{1+.2+o(1)-1.9}=o(1)$. Thereafter use
$me^{.684n^+}2^{-(n^+-1)}=o(1)$ and the simultaneous
bound $\sup a_p\le X^{o(1)}$ on the last error.
All estimates are uniform by the same fixed-tolerance
induction as in Reference Tails §7. The physical buffer
$O(m^3T)=o(X)$ allows all stages.

At $n=2m$ use the global physical taper of §2.
The additional term $E_n$ is zero and
$X\tau_n=X e^{-2m}=o(1)$. Hence $Q\ll\mathcal B$,
proving (3) even after losing $|\mathcal P|\le2M$ for
any one retained prime.

## 5. Keeping the significant rows fixed

Take exponents $u_0,v_0$ satisfying
$$
 \gamma<u_0<v_0,\qquad u_0+v_0<\min(d_0,\beta),\qquad
 u_0+2v_0<.09,\qquad u_0<.028.
$$
They exist by choosing both sufficiently close to $\gamma$
since $3d_0/2<.09$ and $d_0/2<.028$.
Fix one retained prime. Call a time a defect if $l_p>1/2$.
Partition the central interval of (3) into intervals of length
$200T$, ignoring any last partial interval. By (3), all
but $o(1)$ of the full intervals contain at most $X^{u_0}$
defects. Work inside any such interval.
We shall obtain $\ge T X^{-u_0-v_0-o(1)}$ successes for
the second gain bound there.

First suppose there is a defect $z$ in its middle half.
Write $\alpha$ for the centered argument of $x_p$ in turns.
Put $R=\lceil X^{.11}\rceil$. Take disjoint consecutive
subintervals of $R+1$ starts in $[z-h/2,z-h/4]$, leaving
at most one partial interval unused. Discard those whose
left endpoint is within $10R$ modulo $h$ of any defect
in the given $200T$ interval. The total discarded length
is $O(X^{u_0}R)=o(h)$ since $u_0+.11<.1/\ln2$.
Fix one remaining subinterval with left endpoint $t_0$,
and put $d=z-t_0$.
For $-10N\le k\le10N$ put
$$
            a_k=\alpha(t_0+kh)\in[-1/2,1/2).
$$
Throughout this range
$$
       |a_k|\le 2^{-9R},\qquad
       \alpha(t_0+s+kh)=2^s a_k \quad(0\le s\le R).
$$
This follows by the absence of defects in the next $10R$
ordinary times and repeated doubling. Also
$|a_0|\gg 2^{-h/2}$ because $t_0+d=z$ is a defect
and circular distance grows by at most two at each step.

Call $k$ significant when $|a_k|\ge 2^{-3h/4}$. There are
at most $X^{u_0}$ such indices since each requires a defect in
$[t_0+kh,t_0+(k+1)h)$ by the same doubling argument.
Consider starts
$$
             t=t_0+s+2jh,\quad
      -1.9N\le j\le-1.1N,\quad 0\le s\le R .
$$
Every remote list contains $k=0$ among its indices
$k=2(j+r)$. Split the range of $j$ into intervals such that both reference indices
$2j,2j+1$ are insignificant, and the set $\mathcal K$ of
significant remote indices is fixed. Indeed remove the
$O(X^{u_0})$ forbidden reference indices and split at
$O(X^{u_0})$ changes of window membership. Keep all intervals
of length at least $X^{.7}$. The discarded length is
$O(X^{u_0+.7})=o(N)$. Fix one remaining interval
$\mathcal J$. In particular
$1\le|\mathcal K|\le X^{u_0}$.

Write
$$
   a=\max_{k\in\mathcal K}|a_k|,\qquad b_k=a_k/a,\qquad
   A(s)=\sum_{k\in\mathcal K} b_k w_p(t_0+s+kh),\qquad
   \delta_s=2^s a/N .
$$
Uniformly for $j\in\mathcal J$,
$$
 \begin{aligned}
  \Delta_p(t)&=2\pi\mathrm i\,\delta_s A(s)+O(X^{-1}\delta_s),\\
  Q_i(t)&=\overline{\Xi(t_0+s)}^{\,i}+O(X^{-1}\delta_s),\\
  4H_i(t)&\le |1-\overline{\Xi(t_0+s)}^{\,i}|
                                   +O(X^{u_0}\delta_s).
 \end{aligned}                                                \tag{6}
$$
Indeed the ratio of each insignificant $|a_k|$ to $a$ is
$O(2^{-h/4})$, and the Taylor errors are negligible by
$2^s a\le2^{-8R}$. The significant row units themselves
do not depend on $j$.

## 6. Centering the significant rows

There is a complex function $W(s)$, uniform in $j$ up to
$$
               W_p(t)=W(s)+O(X^{-d_0+o(1)}),                       \tag{7}
$$
such that at least $R X^{-u_0-v_0-o(1)}$ shifts $0\le s\le R$ satisfy
$$
                  \Im\big(\overline{W(s)} A(s)\big)
                                    \ge X^{-v_0}.             \tag{8}
$$
The size and sign in (8) matter even when the coefficients
$b_k$ have arbitrary signs.

Truncate all the remote omissions at $3m$ slots past $L$,
drop the $\chi$ term of Disjoint (2), and freeze the linear
factors on a given side $v=0,1$ at $t_0+vG$. The total
error in each unit is
$$
             O(Y2^{-3m}+Y/X+YT/X)=O(X^{-d_0+o(1)}).
$$
For a row $k$ the inputs are
$$
  n_{u,v,l}=t_0+s+(k+u)h+vG+L+l,\quad
         u,v=0,1,\quad 1\le l\le 3m.
$$
A term in the frozen angle has the form
$$
 \sigma_{u,v}2^{-L-l}(t_0+vG)\,F_P(n_{u,v,l})
          \left(1-\prod_{\substack{q>P\\q\mid n_{u,v,l}}}
                    (1-1/q)\right),
           \qquad \sigma_{u,v}=-(-1)^{u+v}.
$$
Use primes through $5X$. At the primes dividing $h$ keep
the actual residues of $s$. At each other prime use an
independent uniform residue of $s$, common to all inputs
of that row. Let $W(s)$ be the expectation of this frozen
unit. It is independent of $k$ by translation of each
free residue. Applying
[Smooth Means (6)](paired-smooth-means.md)
to the row average, with the same freezing errors, gives
(7). In particular $W(s)=\rho+o(1)$ and
$|\Im W(s)|=o(\epsilon)$ uniformly.

Choose $k_*\in\mathcal K$ with $|b_{k_*}|=1$. Take its
first slot $l=1$ at $v=0$, with $u$ chosen so that
$b_{k_*}\sigma_{u,0}=1$. Choose a prime
$$
                  X^{v_0}\le q_*\le 2X^{v_0}
$$
not dividing the difference of this input from any other
input in any row of $\mathcal K$. These differences are
nonzero by legality, evenness and distinctness of the $k$ and $h\gg m$.
Each excludes $O(1)$ primes of this size, and there are
only $O(m X^{u_0})$ differences. Restrict $s$ to the class
at $q_*$ giving this hit, and also to any one class modulo
$$
                p\prod_{q\le m/100} q .
$$
The latter classes are for convenience only. There are
$X^{.11-v_0-.01/\ln2+o(1)}$ values of $s$ left by the
prime number theorem, more than $X^{u_0+v_0+c_1}$ for some
$c_1>0$ since $u_0+2v_0<.09$.

We spell out why one may average the product of the
conjugate model mean and a row unit along this progression
with error $o(X^{-u_0-v_0})$. In the mean $W(s)$ first condition
on all its free residues, unrelated to $s$. In both copies
the residues of $s$ at $m/100<q\le P$ are shared.
Replace these by independent uniform residues prime by prime.
In the actual row unit do the same also at $q>P$ except
$p,q_*$. This gives the comparison experiment. Its accuracy
follows from the finite expansion of Smooth Means §§3–4,
as follows.

The exponent of the product is a sum of constant multiples
of Euler products, with total absolute coefficient $O(Y)$.
Indeed expand the displayed angle into the smooth product
and the full product. All fixed factors may be included in
their coefficients. For each varying prime write its product
factor as $\exp(-\rho_q)$ with
$\rho_q=-\ln(1-1/q)$ at a hit. Each affected product coordinate
determines just one residue of the progression index giving
that hit.

Thus the same translation expansion stopped as soon as
the product of selected primes exceeds the number of progression
terms applies. Completed terms have a counting error at most
one and stopped terms have actual and model masses at most
one before normalization. The derivative estimate (7) there
applies with these coordinates, also for the shared primes.
In its (8) the weight sum at any fixed exponent $\nu>0$ is
$O_\nu(m^{-\nu})$ since the least varying prime exceeds
$m/100$. The completed and stopped costs are
$X^{\nu+o(1)}$ in unnormalized counts, since
$Y=m^{1+o(1)}$. Take $\nu<c_1$ and divide by the progression
size. The freezing and truncation errors are smaller as
well. This proves the claimed uniform accuracy and permits
averaging back over the initially conditioned residues.

Condition now on the shared small residues in the comparison
experiment. Let $W$ denote the model mean with that record.
It always satisfies $W=\rho+o(1)$ since every record is realized
by some shift of size at most $p\Pi=o(T)$ by CRT, and
the same proof of (7) at that shift gives the assertion.
In particular the corresponding uniform Poisson estimate
applies. For every $k$ the mean of the frozen row unit when
$q_*$ is simply removed is
$$
                         W+O(Y/q_*^2),
$$
since at each slot the chance of its hit is $1/q_*$ and
the change is $O(Y2^{-l}/q_*)$. All $k\ne k_*$ have this
very mean under the prescribed hit. At $k_*$ the unit with
$q_*$ removed is multiplied by
$$
 \exp\!\left(2\pi\mathrm i\,\sigma_{u,0}
       \frac{2^{-L-1}t_0 F_P(n_{u,0,1})}{q_*}\,R_*\right),
 \qquad R_*=\prod_{\substack{q>P,\ q\ne q_*\\q\mid n_{u,0,1}}}
                                  (1-1/q).
$$

Here divisibility uses the model residues. We have
$\mathbb E|1-R_*|\le 1/p+\sum_{q>P} q^{-2}=o(1)$.
Thus after multiplication by $\overline W b_{k_*}$ the
extra imaginary part in expectation is
$$
      2\pi\frac{2^{-L-1}t_0 F_P(n_{u,0,1})}{q_*}
                (|W|^2+o(1))\gg \frac{Y}{Bq_*}.
$$
The errors in the other means, including the cost of first
removing $q_*$, total
$O(X^{u_0}(Y/q_*^2+o(X^{-u_0-v_0})))=o(Y/(Bq_*))$.
All remaining unperturbed terms $b_k|W|^2$ are real.


Thus on every such progression the mean in (8) is
$\gg Y/(Bq_*)$. Since $|A|\le X^{u_0}$, a fraction at least
$X^{-u_0-v_0-o(1)}$ of the progression satisfies (8).
At a fixed $q_*$, summing the sizes over all the auxiliary
classes gives $\gg R/q_*$, since only the one hit condition
at $q_*$ remains. There are $\gg X^{v_0}/\ln X$ eligible
primes since $u_0<v_0$. A given $s$ is counted $O_{v_0}(1)$
times at most, since each $q_*$ divides the same positive
input of size $O(X)$ at the fixed maximizing row.
This proves the stated count.

## 7. Independent prescribed signs with the finite margins

For any two prescribed signs $\sigma_i$ we can ensure
simultaneously at all $d\in\mathcal D$
$$
  10\epsilon\le \sigma_i T_i\le m^{-1/2},\qquad
  \sigma_i T_{i,d}\ge-o(\epsilon),\qquad
  \sigma_i (T_i-T_{i,d})\ge2^{-d}m^{-1.3}.
$$
The first bound applies even with an empty menu.
This holds at a fraction at least $X^{-o(1)}$ of
any interval of the $j$ coordinate of §5 with length
$\ge X^{.7}$, for each fixed $s$.

For §9 we will also use a variant at $t=y-2rh$ with
$y$ fixed in the interior. It gives the same fraction
over all $r$, with an extra condition at the last row
$y_*=t+(4N-2)h$. Namely $\Im w_p(y_*)$ has either prescribed
sign and magnitude $\gg1/B$.

Use Reference Tails §§3–5 at $n=2m$ with all six
columns monitored and with **no** group of extra
$k$ marks, which were only needed for the stronger $\mu$.
Use $c_0=c$ for the initial mark band.
Use the same regimes and full slot set $\mathcal S$.
For each regular block prescribe **two** regular marks,
one with $u=0$ and one with $u=2$, choosing the side $v$
at each for the sign of the unique reference concerned.
The collision estimates in both regimes are unchanged.
Each of the two groups still has total available
input-prime mass bounded below by a positive constant.

The initial band at slot one admits a common safe side
$v$ with reciprocal prime mass $\gg1/\sqrt B$ by Reference
Tails §4. Let $D_v=(-1)^v$. Write $a_u$ for the main
terms of the slot on this side before signs, set to zero
if the input is unmarked. Its signed contributions in
$T_0,T_1$ before testing by $\sigma_i$ are
$$
           D_v(a_0-a_1),\qquad D_v(a_1-a_2).
$$
For opposite prescribed signs use the initial marks
as in Reference Tails. For both desired signs $D_v$
use a mark at $u=0$ and a smaller contribution from
a mark at $u=1$. For both desired signs $-D_v$ use
the larger contribution at $u=2$ and the smaller at $u=1$.
To realize the two sizes split the safe prime pool into
a lower and upper portion, each of mass $\gg1/\sqrt B$,
separated in their logarithms by $\gg \sqrt B$. Indeed each
unit log interval has mass $O(1/B)$ by the prime number
theorem, so taking the first and last quarter in
reciprocal mass suffices. Use the lower portion for the
larger term. The smooth factors are identical and the
input sizes have ratio $1+o(1)$, hence the smaller term
is negligible relative to the larger. Even the smaller
term dominates $\epsilon$.

For the variant with the last row the extra mark
at $z=y_*+L+1+uh$ with $u=0$ for negative and $u=1$
for positive sine can be chosen from $[100Y,200Y]$ instead of the narrower
band in Reference Tails. This is independent of the
choice of $y$, and its simultaneous step exclusions
follow by the same proof of §4 there. It gives the
desired last-row sine of magnitude $\gg1/B$ as
$2^{-L-1}z F_P(z)/q$ is between $\gg1/B$ and $5/200$.
The residual error here is $o(1/B)$.

The argument of Reference Tails §5 now applies unchanged
except for absolute constants. The no-hit cost and total
normalized mark cost have logarithm $o(m)$ in either regime.
The number of regular groups is doubled. Choosing $c_*$
small enough keeps the CRT rounding times modulus cost
$\le X^{.4}$, enough also for intervals of length $X^{.7}$.
The high-moment treatment of all unmarked residuals
therefore still gives relative loss $o(1)$. All six
columns are monitored. At slot one both net contributions
have the desired signs and at all regular marks the sign
is favorable at the unique affected reference.
The lower and upper estimates of Reference Tails §5
give exactly the required bounds for $T_i,T_{i,d}$
including $d=0$. The sine comparison of §6 there implies
$O_{i,d}-O_{i,\infty}\ge4\cdot 2^{-d}m^{-3}$.

## 8. The two gains on the selected starts

Fix $s$ from (8), put $\delta=\delta_s$, $W=W(s)$,
$Z=2\pi\mathrm i\,\delta A(s)$ and $Q_i^*=\overline{\Xi(t_0+s)}^{\,i}$.
Then
$$
 -\Re(\overline W Z)\gg \delta X^{-v_0},\qquad
 |Z|\ll \delta X^{u_0},\qquad
                 |W|-|W+Z|\gg\delta X^{-v_0}.               \tag{9}
$$
The last follows by
squaring since $\delta\le2^{-8R}$.

Put $\zeta=W/|W|$ and
$V_i=\overline\zeta\big(W-Q_i^*(W+Z)\big)$.
Then $\Re V_i\ge |W|-|W+Z|$. For each $i$ prescribe $T_i$
with sign opposite to $\Im V_i$ (either choice on zeros) and
$$
                   10\epsilon\le |T_i|\le m^{-1/2}.
$$
By §7 this selection is possible for a fraction at least
$X^{-o(1)}$ of the whole interval $\mathcal J$, together
with all its finite margins.

At every one of these starts, by (6) and (7),
$$
 g_i=\Re(e(T_i)\zeta V_i)
       +O(X^{-d_0+o(1)}|1-Q_i^*|+X^{-1}\delta).
$$
Since $\zeta=1+o(\epsilon)$, the main term is
$\gg\Re V_i+\epsilon|V_i|$ by the prescribed sign.
We have
$$
 |1-Q_i^*|\ll |V_i|+|Z|,\qquad
 H_i\ll |V_i|+X^{u_0}\delta .
$$
Thus (9) absorbs all errors and gives
$$
          g_i\gg\delta X^{-v_0}+\epsilon |V_i|
                      \ge X^{-\beta} H_i
$$
for both $i$ at sufficiently large scales, since $d_0>u_0+v_0$ and $\beta>u_0+v_0$.

Indeed (1) follows by adding the finite margins of §7.
The starts $t_0+s+2jh$ counted this way are all distinct.
Indeed $t_0+s$ belongs to disjoint intervals in a range
of diameter less than $h$ and the $j$-intervals are
disjoint for each fixed initial interval. All starts
lie inside the given $200T$ interval. Multiplying the
counts yields
$$
      hN X^{-u_0-v_0-o(1)}\gg T X^{-u_0-v_0-o(1)}
$$
or more successful starts, as required in §5.

## 9. Intervals with no defect in the middle

In this case the centered arguments $\alpha$ of $x_p$ double
as real numbers throughout the middle half, since $l_p\le1/2$.
Thus $|\alpha(t)|\le 2^{-T}$ on the central interval of
length $50T$, with a fixed sign or identically zero.

Take any $y$ in the central interval of length $10T$ and use
$t=y-2rh$, $N\le r<2N$. Then $\Xi(t)$ is fixed. Use §7 with the sign of $T_1$ opposite
to $\Im\Xi$ and either sign on zeros or at reference zero.
Require the sign of $\Im w_p(y_*)$ to agree with that
of $\alpha$ when nonzero. We have at least $N X^{-o(1)}$
such starts.

Write $\alpha_*=\alpha(y_*)$ and $\delta=|\alpha_*|/N$.
All earlier remote and reference arguments have magnitude
$\le 2^{-2h}|\alpha_*|$. By (2),
$$
 g_i=\Re[e(T_i) W_p(1-\overline\Xi^{\,i})]
      +\frac{2\pi\alpha_*}N\Im(e(T_i)\overline\Xi^{\,i}w_p(y_*))
      +O(|\alpha_*|2^{-2h}+\alpha_*^2/N).
$$
The first term vanishes at zero. At one it is
$\gg\xi^2+\epsilon\xi$, $\xi=|1-\Xi|$, by the sign and
size of $T_1$ and $|\Im W_p|=o(\epsilon)$.
The second term is $\gg\delta/B$ at zero and at one for
$\xi\le B^{-2}$. For $\xi>B^{-2}$ the quadratic term dominates at one.
The errors are $o(1/B)\delta$, including exact vanishing
when $\alpha_*=0$. Since $H_i\ll\delta+i\xi$ both genuine inequalities of (1) hold with
$Z_i=X^{-\beta} H_i$. Add the finite margins of §7.

Varying $y$ gives at least $T X^{-o(1)}$ distinct successful
starts since each resulting start is counted at most $N$ times.
This completes §5 in both cases. Summing over $\gg X/T$
disjoint intervals now gives $X^{1-u_0-v_0-o(1)}$ or more
distinct successes, contradicting failure of the second
alternative.
