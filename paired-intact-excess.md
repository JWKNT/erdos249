# Total positive gains control the row discrepancies at both references

Keep the [original odd pair](paired-disjoint.md) at frequency
one with all $N$ rows and a fixed legal gap. Write
$$
 g_{i,p}=C_i^{o,p}-C_i^p,\quad g_p=\min_{i=0,1} g_{i,p},
 \qquad x_{r,i}^q=A_{r,i}^q-U_{r,i}^q\bmod 1 .
$$
Thus $x_{r,i}^q$ is the actual angle minus the true omitted
angle in turns at prime $q$, for row $r$ and reference $i$.
Take any interval $I$ of at least $m^2T$ starts, including
the full scan, with $M=m^3$, $T=NMh_0$, $h_0=2\Pi$.
Write $J$ for the interior obtained by deleting a fixed
fraction $\alpha\in(0,1/2)$ at each end. Put
$$
 E_p=\sum_{t\in I}(g_p(t)-1/N)_+,\qquad
 D_p=E_p+2^{-\sigma|I|}\max_{t\in I}(g_p(t))_+
$$
for any fixed $0<\sigma<\alpha$.

**Theorem.** Fix $\varepsilon>0$. For all but at most an
$\varepsilon$ proportion of the legal primes $p$, the following
hold for **every** legal prime $q$ and every row $r$.
$$
 \begin{aligned}
  \sum_{t\in J}\|x_{r,0}^q(t)\| &\ll D_p
                 \le \sum_{t\in I}(g_p(t))_+,\\
  \sum_{t\in J}\max_{i=0,1}\|x_{r,i}^q(t)\|
       &\ll \sum_{t\in I}(g_{1,p}(t))_+ .
 \end{aligned}                                                  \tag{1}
$$
For the numerical inequality in the first line, if the maximum
exceeds $1/N$, we have $2^{-\sigma|I|}\max(g_p)_+\le1/N$
for large $X$. Otherwise $E_p=0$. Constants can depend on
$\varepsilon,\alpha,\sigma$. There is no factor of $N$ and
no additive error. After averaging over $r$, the left sides
times $2\pi$ bound the corresponding sums of absolute mean
gaps. Exact agreement is still possible.

## 1. Total excess over one row

Use the notation of [the angular estimate](paired-intact-angular.md),
in particular $Q=2^{h_0}$ and $L_J$ there. In this note $E_p$
always denotes the total excess, distinct from the pointwise
cost in the proof of the angular estimate. Write
$G_p^+=\max_I(g_p)_+$ and define the signed differences
$$
 R(t;d,v)=2^t(2^G-1)(Q^d-1)(Q^v-1)S\bmod1,\qquad B(t)=R(t;1,1).
$$
Thus $L_J$ is the maximum over $1\le d\le2M$ and even
$2\le v\le8NM$ of $\sum_{t\in J}\|R(t;d,v)\|$. We prove
$$
                         L_J\ll D_p .                           \tag{2}
$$
First prove $L_J\ll E_p$ for $L_J\ge X^{-9}$. Otherwise take a
fixed positive fraction of the primes with $E_p=o(L_J)$ uniformly.
Choose $\tau_X\downarrow0$ slowly enough that on this family
$$
 \#\{t\in I:g_p(t)>1/N+\tau_X\}\le E_p/\tau_X=o(L_J).
$$
Use these as the exceptions in §6 of the angular estimate,
taking the plateau decay length $\sqrt m\,T$ as at the end
of §6.4 there.
This suffices for the entire local model through §6.2. In fact the complementary starts still
satisfy the uniform $\max_i C_i^p\ge\rho-o(1)$, which gives all
the same approximate tests. The winning factor $Q_i$ is $1+o(1)$
at each surviving source, by that same bound and the remote model.
On the selected sources use the actual gain in place of $1/N$
in (5) of [the simultaneous proof](paired-intact-simultaneous.md).
Its clipping argument now adds
$$
                  (g_p(t)-1/N)_+
$$
to the right of (5a). Indeed if $\sum_{j=1}^N y_j\le Ng_p+F$
with $F\ge0$, then
$\sum_{j=1}^N\tau(y_j)\le(Ng_p-1)_++F$.
In measure (13) of the angular estimate on any fixed window the
integral of the added term is $O_R(\mathbb E_p E_p)=o(L_J)$,
by translating the physical start for each fixed $j$.
This is absorbed in (15). All exceptions in the state and active
block arguments have the same mass bounds as before. Thus
(16) and the final multiplier step give the same contradiction,
proving the estimate for $L_J\ge X^{-9}$.

For small $L_J$ one can use §6.5 with a minor change. Apply
the preceding bound also to $J''$ obtained by deleting a fraction
less than $\alpha-\sigma'$ at each end, $\sigma<\sigma'<\alpha$.
If $L_{J''}\ge X^{-9}$ then $L_J\le L_{J''}\ll E_p$.
Otherwise $\|R(t;d,v)\|$ doubles without wrap throughout $J''$
for every fixed test with $v$ even, giving
$L_J\le 2^{-\lfloor\sigma'|I|\rfloor}X^{-9}$. This proves
(2) if $G_p^+\ge1/N$. For $G_p^+<1/N$ use the relative theorem
exactly as in §6.5. Finally §7 there uses only the bound on a
slightly larger strict fraction, so it applies directly to (2).

## 2. The odd term at all positions

For $1\le d\le2M$, $1\le v\le8NM$ put $a=d\bmod 2$, $b=v\bmod 2$
in $\{0,1\}$. Then there are nonnegative costs $u(t)$,
independent of $p$, of total mass
$$
 \sum_t u(t)\ll D_p
$$
at all the primes of (2), with the same fractional exception
allowance. At every test starting in $J$ simultaneously,
$$
 \|R(t;d,v)-abB(t)\|
    \le u(t)+u(t+dh_0)+u(t+vh_0)+u(t+(d+v)h_0).              \tag{3}
$$
Indeed with $H$ translation by $h_0$ and $\nabla_j=H^j-1$ we have
$$
 \nabla_d\nabla_v-ab\nabla_1^2
   =H^b\nabla_d\nabla_{v-b}+bH^a\nabla_{d-a}\nabla_1 .
$$
Both products on the right have one short step and the other
even. Use the endpoint bound for even tests with costs $b_0(s)$
on a slightly larger fraction, and take
$u(s)=2\sum_{i=0}^2 b_0(s+ih_0)$. Each of the first product's
four positions belongs to one of the four specified sets of three,
one per position. The second product, when present, has positions
$t+ah_0,t+(a+1)h_0,t+dh_0,t+(d+1)h_0$, so the stated factor
two suffices even counting repetitions.

In particular for every fixed legal step $q$ and remote row $r$,
the full residuals $A^q_{r,i}-U^q_{r,i}$ are within summed distance
$O(L_{J'})$ of $iB(t)$ for $t\in J$ and a slightly larger $J'$.
Indeed they equal $-R(t;q,2rq)+iR(t;q,q)$, using
[the full phase formula](paired-disjoint.md). The sign of
the common term is positive. This conclusion uses the same bound
$O(L_{J'})$ for every such $q$, regardless of which prime supplies
the right side of (2), since the costs just constructed have
total mass $O(L_{J'})$. Write
$W_{i,q}(t)=\mathbb E_r e(U_{r,i}^q(t))$ for the complex
omitted means, where $e(x)=\exp(2\pi\mathrm i x)$.
Averaging the last bounds in $r$ and using
$|1-e(x)|\le 2\pi\|x\|$ gives
$$
 \sum_{t\in J}\Big(
   |g_{0,q}(t)|+
   |g_{1,q}(t)-\Re[W_{1,q}(t)(1-e(B(t)))]|
                  \Big)\ll L_{J'} .                          \tag{4}
$$
The same conclusions apply with $J$ enlarged a little, taking
$J'$ still larger. Choose all these fractions with more than
$\sigma|I|$ starts deleted at each end, and use (2) on the
largest one. The first line of (1) follows already from (2).

## 3. Charging the common term

Fix $0<c<3\rho/2$ and $\eta>0$, for example $c=1.25$
and $\eta=.01$. Put
$$
 H_q=\#\{t\in I:g_{1,q}(t)>c,\ |g_{0,q}(t)|\le\eta\}.
$$
We claim, with constants also depending on $c,\eta$, that
for the indicated primes $p$ and every legal $q$
$$
                  \sum_{t\in J}\|B(t)\|\ll D_p+H_q .           \tag{5}
$$
Take a strict fraction $J_1$ slightly larger than $J$, so
(4) applies there with right side $O(D_p)$. Choose
$d\in(1/4,1/3)$ such that $\rho(1-\cos(2\pi d))>c$.
Since $W_{1,q}=\rho+o(1)$ uniformly by the
[omitted law](paired-poisson.md), every start in $J_1$ with
$\|B(t)\|\ge d$ is counted by $H_q$ apart from $O(D_p)$
exceptions by (4).

For each $t\in J$ follow $B$ through $t+h_0$ inside $J_1$.
If a distance reaches $d$ charge $\|B(t)\|$ to the first
such time. At distances below $d$ the next distance is at
least $\min(2,(1-2d)/d)>1$ times the current one, by
doubling. Thus a given time receives $O_d(1)$ in total.

Otherwise all distances before the last are below $1/4$,
since one in $[1/4,d)$ would put the next above $d$.
The centered turns then double as real numbers throughout.
Consequently
$$
 \|R(t;1,2)\|=\|(Q+1)B(t)\|=(Q+1)\|B(t)\|,
$$
since the right side is at most $(1+1/Q)d<1/2$.
This part costs at most $L_J/(Q+1)$. Together the two
cases prove (5).

Finally take $q=p$ in (5), so that
$cH_p\le\sum_{t\in I}(g_{1,p}(t))_+$. The same sum
dominates $D_p$ by (1)'s numerical inequality and
$g_p\le g_{1,p}$. Apply (3) to the two differences
representing each row to finish (1), simultaneously for all
$q$ and $r$. Adding $\mathbf1_J(t)\|B(t)\|$ to the position
cost in (3) also gives a bound for both parities without the
subtraction, with total cost bounded by a constant times
$\sum_{t\in I}(g_{1,p}(t))_+$. As in §7 of the angular
estimate this allows variable tests of bounded position
multiplicity.

For variable original rows one can use exactly their four
positions, even at reference one. Use (3) and (5) first
on a slightly larger interior and then the identity
$$
 x_{r,i}^q(t)=-R(t+iqh_0;q,(2r-i)q).
$$
The four positions are the endpoints of the two original
edges, with the gap $G$ retained at each. The slightly
larger interior accommodates the shift $iqh_0=O(Mh_0)$
and still permits the same $\sigma$.
