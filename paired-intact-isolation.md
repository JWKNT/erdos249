# Simultaneous gains by isolating the two incident reference angles

At **every sufficiently large scale**, for each legal gap and
a proportion $1-o(1)$ of the legal primes, there are more than
$X^{.10381}$ starts on the full scan at which **both** actual
averages are at most their omitted counterparts. The proof
keeps frequency one, all $N$ rows and both original references.
The comparisons are strict for irrational $S$. They allow
exact agreement under rationality.

Here is the stronger local statement, with
$g_p=\min_{i=0,1}(C_i^{o,p}-C_i^p)$. Put
$$
 \gamma=.1/\ln2,\qquad f=.2-\gamma,\qquad
 k=.04808,\qquad d=.0371535,\qquad d_1=.0371536.
$$
Use any interval $I$ of length $m^4T$, with $M=m^3$, $h_0=2\Pi$,
$T=NMh_0$, and the relative thresholds (2) of [the moments proof](paired-intact-moments.md)
with $D_0=h_0$. Define $K_p$ to count $g_p>1/N$, and $B_p(H)$
to count the starts satisfying both thresholds and $g_p<H/N$.

**Theorem.** Both assertions below hold on each such tile.

1. For a proportion $1-o(1)$ of the legal primes, individually,
   $K_p>X^k$ or $B_p(1)>h_0 X^d$.
2. With a common choice for a proportion $1-o(1)$ of primes,
   $K_p>X^k$ or $B_p(X^{.04809})>h_0 X^d$.

The full scan then has exponents **$.10381$ and $.237153$**
respectively, with each counted start using its tile's discrepancies.
For the individual version, average the fractions of primes passing
neither test over disjoint full tiles. Almost every prime passes
one test on at least a third of the tiles. For the common version
keep the more frequent type of tile before averaging. In the second count the gains can be taken positive if $S$
is irrational. This conclusion
leaves open the common version with upper cutoff $1/N$.

## 1. The prime family and an average over offsets

In the first case suppose both counts fail on one positive-density
family. In the second case take a positive-density family for each
failure, possibly disjoint. Use the first failure, [the angular
estimate](paired-intact-angular.md) and propagation as in §1 of [the drift estimate](paired-intact-drift.md) to obtain a
common model and at most $X^{k+o(1)}$ events at **every** legal
prime on the middle $19/20$. Screen the family failing the second
count, retaining positive density in a band of ratio $1.01$.
Denote the retained family by $\mathcal P$, and use it for every
remaining test.

Here are the two forms of the upper bound on the number of
successes that will be needed. A success means both gains meet
the relative thresholds.

* On the tests at the deep backward shifts, including the source
  itself, the gain at reference zero is $o(1/N)$. There are thus
  at most $h_0 X^d$ such successes per prime, since $g_p<1/N$.
* On selected starts in the final compact comparison remove first
  the sources with either incident chord above $X^{-5}$. In case 2
  the remaining reference-zero gains have magnitude at most
  $X^{k+o(1)}/N<X^{.04809}/N$ by the exact formula in §3 of
  [the simultaneous theorem](paired-intact-simultaneous.md).
  Indeed a remote chord above $X^{-5}$ forces an event within
  $10m$ further ordinary times, and all rows at the start are
  distinct. In case 1 discard the strong gains only. The clipped
  comparison in §5 works for every $g_p\le1/N$, including equality.

Write $D=NM$, $h=ph_0$, $B=\ln m$. In the notation of
[the simultaneous proof](paired-intact-simultaneous.md) we have
the common model $Z^*,F_p,\Xi$ and
$$
 \#\{t:\ l_p(t)=|1-x_p(t)|>.1\}\le X^{k+o(1)},\qquad
 |\Im W_p|=o(m^{-1}e^{-c\sqrt B})
$$
on the middle $19/20$, with fixed $c>0$ and
$x_p(t)=U(t+h)/U(t)$, $U=z/Z^*$. This uses $X^k=o(N)$, as in §1 of [the drift theorem](paired-intact-drift.md).
All $x_p$ double exactly under the unit shift.
Call an occurrence $l_p>.1$ an event. If no retained prime has
an event in the middle $9/10$, §5 of the moments proof gives
$\gg Nh_0$ successes. Fix such an event $y$ at a retained prime.

Choose integers $a<0<b$ with $-a,b$ between $100D$ and $101D$.
Count **all** event triples $(p,j,v)$ at
$$
                y+jh_0+v,\quad p\in\mathcal P,\quad
                  |j|\le 120D,\quad |v|\le10h_0 .
$$
There are at most $X^{k+o(1)}$ such triples by bounded overlap.
Choose $a,b$ so no such index $j$ is within $DX^{-.050}$ of
either endpoint, possible by averaging. Use the same padding for
an inner pair $a',b'$ whose magnitudes are between $5D$ and $6D$.
The central event at $y$ is in both arrays.

Choose one ordinary $w\in[-h_0/2,-h_0/4]$ such that, for every
projected event offset $v$ of the triples above,
$$
          w\notin [v-6H_v,v+4H_*],\quad
 H_v=\lfloor X^{\gamma-k-.00001}B_v\rfloor,\quad
 H_*=\lfloor X^{.075}\rfloor,
$$
where $B_v$ counts all triples at offsets in $[v,v+10m]$.
The total excluded length is $o(h_0)$ because
$\sum B_v\le X^{k+o(1)}$ and $k+.075<\gamma$.

For $|n|\le h_0$ let $C(n)$ count pairs
$(p,j)\in\mathcal P\times[-50D,50D]$ for which
$y+jh_0+n$ is a success with $g_p<1/N$. Then
$$
             \sum_n C(n)\le 3|\mathcal P| h_0 X^d
$$
by bounded multiplicity. In addition to avoiding the forbidden
offsets choose $w\in[-h_0/2,-h_0/4]$ such that
$$
           \sum_{|n|\le h_0}\frac{C(n)}{1+|n-w|}
                                      \le X^{d+o(1)}.          \tag{1}
$$
This is possible by averaging over $w$, since the harmonics and
$|\mathcal P|$ cost only powers of $m$ and the forbidden proportion
is $o(1)$.

## 2. Controlling the first event in both arrays

Let $v_*$ and $v_c$ be the first event offsets after $w$ in
$[a,b]$ and $[a',b']$, respectively. In particular
$w+X^{.09}<v_*\le v_c\le0$.

For either array take the prime $p$ and index $j_*$ witnessing
its first event at $v=v_*$ or $v_c$. Use the spatial line
$j=j_*+2pi$ inside that array, with $i=0$ the witnessing index.
Take a block of $N$ consecutive starts of windows of $N$ indices
in this line, all contained in the array, with the witnessing
index present in at least $NX^{-.050}/10$ windows. This is possible
by padding and $p\le2M$. Indeed the inner array already has at
least $2.5N$ such indices on the line up to integer rounding.

Use the lifts of $x_p$ at $y+w+(j_*+2pi)h_0$ and the cutoff
$2^{-.8h_0}$. For all these lifts the maximum is
$O(2^{w-v})$, and the witnessing one is $\gg2^{w-v}$
by exact doubling through $v-1$. Write $A_j,S_j,P_j$ as in
§2 of the drift proof, now with window indices along this
line. We have
$$
 A_j\le X^{k+o(1)}2^{w-v},\qquad
       \sum A_j\gg N X^{-.050}2^{w-v}.
$$
Indeed any retained lift forces an event within $h_0$ further
ordinary times.

For specificity, use packets of $U_0=\lfloor NX^{-.3}\rfloor$
consecutive physical windows. An index is occupied if there is
an event in the offsets $|v|\le 4h_0$ there, and at a source
also check the index $p$ units of $h_0$ later. Set aside
$O(U_0 X^{k+o(1)})$ windows changing occupied membership in
the packet or containing an occupied source in it. This includes
any excursions of the packet beyond the line segment using the
larger occupied list. For the others the backward and advanced
sign tests hold at every shift under consideration. Each violation gives
$\gg U_0$ successes with $g_p<1/N$, impossible since
$U_0\gg X^{.5}$ and $\gamma+d<.19$. Use the common backward interval
$H_*\le s\le 2H_*$ and $e_0=2^{-.65h_0}$. Advance to the
first event at offset $v'>w$ in each window through $w+.7h_0$,
taking $H=\lfloor(v'-w-1)/5\rfloor$. With no event the mass is
$O(N2^{-.7h_0})$. The discarded lifts cost $O(N2^{-.1h_0})$
on advance, and the cap $2^{-h_0}$ has slack in both tests.
For $X^\delta$ retained marks after advance one has
$\log_X H\ge\gamma-k-.00001+\delta-o(1)>3\delta+.00001$,
as each such mark forces an event within $10m$ of $v'$.
This suffices for the bounded weight $v_*=\delta$ in §3 of
the drift proof, with $\epsilon=10^{-9}$. The weight parameter
here is unrelated to the event offset. The Taylor and deletion
costs fit since $k<f$.

More explicitly, with $s_0=X^{-2k-.000001}$ and $e=2^{-.6h_0}$
the two bounds used on regular windows are
$$
 \begin{aligned}
 |S_j|&\le X^{-.045}A_j+C|u|\mathbf1_{A_j\ge|u|/C}+e,\\
 s_0A_j&\le c_* P_j+e,\qquad |c_*|\le X^{-f+o(1)} .
 \end{aligned}
$$
Use the first bound in (3) of the drift proof, and (8) there
divided by $\mathbb E_*\Phi$ before rescaling the coefficient.
The first derivative $c_*$ is independent of the window on
each line. Use a fixed additional error $O(A_j)$ on the
set-aside windows. The parameter $u$ is the common small
value of $N2^s\arg\Xi/(2\pi)$ from the backward test, or
zero if absent, as in §2 there.
The scaled angle $u$ is the same in absolute value on the two
lines because their parity angles $\Xi$ are equal or conjugate,
and the backward interval is common. Summing these bounds and
commuting the two kernels gives
$$
 s_0\sum A_j\ll N X^{-f+o(1)} |u|\,
         \mathbf1_{\exists j:A_j\ge |u|/C}+Ne.                \tag{2}
$$
Indeed $X^{-f-.045+o(1)}=o(s_0)$, while the omitted windows
cost $O(N X^{-.3+2k+o(1)}2^{w-v})=o(s_0\sum A_j)$
by the two bounds on $A_j$. The same error bound covers
their contribution on both sides.

Use (2) on the outer line for the lower bound and the inner
line for the upper bound. Since $v\le0$ and $w\ge-h_0/2$,
the additive term is negligible. We obtain
$$
 X^{f-2k-.000001-.050-o(1)}2^{w-v_*}
                     \ll |u|\ll X^{k+o(1)}2^{w-v_c}.
$$
Thus $v_c-v_*\le(3k-f+.050+.000001+o(1))m<.15m$.
The upper bound and $u\ne0$ give exact doubling from the
backward test to $y+v_*$, with distance there at most
$X^{k-.8+o(1)}$. This proves the timing estimate.

## 3. Power mass in the early part of the comparison

Take the line of the witness of $v_c$ in the inner array, and
one regular length-$N$ window containing that witness. Such a
window exists by the padding in §2 above. The set-aside count
$O(N X^{-.3+k+o(1)})$ is smaller than the
$\gg NX^{-.050}$ available windows. In the advanced test at
$y+v_c-1$ retain only the lifts on this window of magnitude at
least $X^{-.12}$. The number retained is at least $X^{d_1}$.

To see this let the number be $D'=X^{d'}$ and suppose $d'<d_1$.
The witness still has magnitude $\gg1$. The terms from the former
cutoff $X^{-5}$ to the new cutoff cost
$X^{k-.12+o(1)}$ in total absolute mass, negligible against
$X^{-f}$. All omitted original angles below $X^{-5}$ together
cost at most $N X^{-5}$. Use the quadratic test of §3 of
the drift estimate, with
$v_*=d'/2$ there denoting the probe exponent only, and with
$\epsilon=10^{-9}$. Its required length holds since
$$
 \log_X H\ge\gamma-k-.00001+d'-o(1)>3.5d'+.003.
$$
The frozen signal per retained mass is at least
$X^{-1.5d'-\epsilon-o(1)}$, while the entire drift costs
$X^{-f+o(1)}$ per unit mass. We have
$1.5d_1+\epsilon=.055730401<f$. The new cutoff cost is
pointwise and the physical weight has bounded mean. The advance of the first copy and the free spatial freezing can also be
compared directly at pointwise cost $X^{-f+o(1)}$ per unit mass.
Thus the pointwise sign test is violated, a contradiction.

Put $z_*=y+v_*-1$. By doubling each retained lift forces a
chord $>.1$ at its own spatial index between $s=0$ and
$s=.28m$ at $z_*+jh_0+s$, since $.15+.12<.28$.
These indices are all in $|j|\le 6D$. For the compact estimate
of §§5–6 of the simultaneous proof, use temporal weights
$$
       b_s=b^{\max(0,s-\lfloor .30m\rfloor)},\quad
       0\le s\le L_1=\lfloor .60m\rfloor,\qquad b=.96.
$$
Take $R=20$ in §5 there. The receiving brackets sum over
$|j|\le27D$ and these times $s$, with spatial weight $V(j)$,
temporal weight $b_s$ and uniform prime average. In particular
$V(j)=1$ for $|j|\le20D$.
The early mass $\mathcal Q=\langle l_p\rangle$ in the receiving
weights of that proof satisfies
$$
                \mathcal Q\ge X^{d_1-o(1)},                    \tag{3}
$$
using even just the witness prime, since $|\mathcal P|=X^{o(1)}$.

## 4. Few nonisolated sources

For $p\in\mathcal P$, $|j|\le50D$ let
$x_p(z_*+jh_0)=e(a_{p,j})$ in centered turns. At most
$X^{d+o(1)}$ pairs $(p,j)$ satisfy
$$
             \min(|a_{p,j}|,|a_{p,j+p}|)>X^{-.70}.           \tag{4}
$$
To prove this let $H=\lfloor(v_*-1-w)/5\rfloor$ and
$H\le s\le2H$. We have $H\gg X^{.09}$. For a source $t=z_*+jh_0-s$,
both source lifts, all remote lifts and the parity lift are
the lifts at $s=0$ divided by $2^s$. This uses $v_*-w>X^{.09}$,
the definition of the global first event and the timing estimate in §2.
The remote row indices stay within $[a,b]$ since shifts are
at most $8D$. At $s=0$ the sum of absolute remote lifts is
$O(X^{k+o(1)})$ by forward doubling for $10m$ steps and the
event count. Thus with $W=W_p(t)$, $V_i=e(T_i(t))W$,
$$
 C_i^{o,p}(t)-C_i^p(t)=
   \Re\left\{ V_i\big(1-e(-2^{-s}a_{p,j+ip})\big)\right\}
                 +O(2^{-s} X^{k-.8+o(1)}),\qquad i=0,1.       \tag{5}
$$
This is the exact formula in §3 of the simultaneous proof. The model factor cancels remotely, the remote perturbation
costs its mean chord, and the extra parity factor uses §2. Here $T_i(t)=D_\infty^t(i)-D_m^t(i)$.

For each pair in (4), choose signs of $\Im V_i$ opposite the two
respective lifts with magnitudes $\gg m^{-1}e^{-.75c\sqrt B}$.
They occur simultaneously on a positive proportion of these
ordinary $s$. Indeed the two outer-column prescription of
[§2 of the power theorem](paired-intact-power.md) applies
with step one instead of $2h$. All high primes are now
invertible. The same inclusion-exclusion costs
$\exp(O((\ln m)^3))/H$ in CRT rounding. Divisibility
through $P$ need not be prescribed since the products there
are uniformly $\gg1/B$ and the separated costs dominate them.
The tail and coincidence bounds are unchanged and the screen
on $\Im W$ is uniform. Consequently (5) gives both gains
$\gg 2^{-s} X^{-.70} m^{-1}e^{-.75c\sqrt B}>2^{-h_0}$
on $\gg H$ starts. The gain at reference zero is also $o(1/N)$.
Since $|v_*-1-s-w|=O(H)$ for these starts, each pair in (4)
costs $\gg1$ in (1), proving the count.

At every other pair the smaller of the two chords remains
$O(X^{-.09})$ throughout $0\le s\le .60m$ by doubling.
In the compact argument split each spatial line at fixed $s$
into intervals of $M$ indices as in §6 of the simultaneous theorem.
Discard any such block in whose $20M$ enlargement there is an
index of any bad pair (4). The total cost in all bounded chord
or endpoint quantities, summed over $s$ and averaged over
$\mathcal P$, is $X^{d+o(1)}=o(\mathcal Q)$ by (3). This
removes all errors in the two-step walks used for the local
energy bound, and in replacing the incident chord pair by
its two-neighbor chord. The taper estimate on the larger
$O_\theta(M)$ enlargement does not need isolation there.

## 5. A clipped comparison with no loss at equality

Use the selector, spatial weights, receive ramp and compact
comparison of §§5–6 of the simultaneous proof with $R=20$
and temporal weights $b_s$ of §3 above. The boundary cost on
every fixed-width strip at $L_1$ is $o(\mathcal Q)$. Indeed
at any one $s$, $\sum_{|j|\le50D} l_p\le X^{k+o(1)}$ by
doubling the chords exceeding $X^{-5}$ through another $10m$
ordinary steps. Thus the weighted cost is
$$
 X^{k+.30\log_2(.96)+o(1)}=o(X^{d_1-o(1)}).
$$

In case 1 discard only strong successes in addition to the
two source chord exclusions of §1. Every remaining selected source
has $g_p\le1/N$. In case 2 discard the counted successes in addition
to those exclusions. By §1 every remaining selected source has
$g_p\le2^{-h_0}<1/N$. In both cases this deletes at most
$X^{\gamma+d+o(1)}$ out of $N$ preimages of any one receiver
even after the source chord exclusions. The reverse mean (10)
of the simultaneous theorem is therefore unchanged, since this
bound is $o(N/m^7)$ and the partition proof works separately
on each subinterval.

Use the clipped (5a) of that theorem with
$D_p=(l_p^2/2-1)_+$,
$E_p=(u(t)+u(t+h))(D_p+l_p)$, where $u(t)$ is the clipped
single endpoint amplitude there, unrelated to the parity
parameter. The discarded source chord tests ensure the remaining
reference terms cost at most $O(mD X^{-5})=o(\mathcal Q)$.
The usual change of variables gives
$$
             \langle D_p\rangle\le1.01\langle E_p\rangle
                                               +o(\mathcal Q).
$$
By the active-block comparison in §6 there, applied with
the bad blocks of §4 above discarded,
$$
 \langle E_p\rangle\le 2\mu_*\omega
                  (\langle D_p\rangle+\mathcal Q)+o(\mathcal Q).
$$
For inactive blocks the small-chord shift costs
$O(\theta^{1+\log_2 b}\mathcal Q)$ for each fixed activation
threshold $\theta$, since $b_{s+1}\ge b b_s$ and the terminal
strip has negligible cost. The limit $\theta\downarrow0$
is taken last.

The telescoping inequality (G) there holds with $a=.182$,
$b=.96$, $K=a/(2b-1)$. Through $\pi/4$ use
$\sin\phi\le\phi$. From $\pi/4$ to $\pi/3$ the derivative of
the difference is at least
$\sqrt3/2-a-(1+2b)K>.10$. From there to $\pi/2$ it is
strictly concave, with terminal difference
$.5-a-K\pi/2>.007$. Thus doubling and $b_{s+1}\ge b b_s$
give
$$
              \langle D_p\rangle\ge .182\mathcal Q-o(\mathcal Q).
$$
This is impossible since $2.02\mu_*\omega<.153$ and
$.182(1-.153)>.153$.

In case 1 the last comparison uses only the sparse strong count,
whereas the deep source tests in §4 require the weak bound at
those same primes. In case 2 the wider upper threshold ensures
that the compact comparison can use the second family alone.
