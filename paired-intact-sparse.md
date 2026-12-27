# Sparse simultaneous gains force sparse phase errors

Use the notation of [the simultaneous comparison](paired-intact-simultaneous.md).
In particular $M=m^3$, $h_0=2\Pi$, $T=NMh_0$ and the step
is $h=ph_0$. Fix a legal strict gap and any interval $I$ of
$m^4T$ consecutive starts in the scan. Fix any family of
admissible primes of positive relative density. Suppose
there are $K\le X^{.04}$ exceptional pairs $(t,p)$ in this
interval and family. On every other pair assume
$$
     g_p(t)=\min_i(C_i^{o,p}(t)-C_i^p(t))\le 1/N.          \tag{1}
$$
This allows the full margin of one row at every other pair.

**Proposition.** The conclusion (2) of
[the periodic model](paired-intact-model.md) holds for
**all** admissible primes throughout the middle half of $I$.
In particular there is a common $Z^*$ as in that result.
There is a subfamily $\mathcal P$ still of positive relative
density with the following two properties.

* For some fixed $c>0$, $|\Im W_p(t)|=o(m^{-1}e^{-c\sqrt B})$
  uniformly in $t$ and $p\in\mathcal P$, where $W_p$ is the
  remote omitted mean before the reference is inserted.
* Write $U=z/Z^*$, $x_p(t)=U(t+h)/U(t)$ and
  $l_p(t)=|1-x_p(t)|$. On the middle quarter $I_0$ of $I$,
  for each fixed $\eta>0$,
  $$
      \sum_{p\in\mathcal P}\#\{t\in I_0:l_p(t)>\eta\}
                                  \ll_\eta m^{O(1)}(K+1).    \tag{2}
  $$

The second property counts errors even at sites that have
switched to using reference one. The middle quarter may be
replaced by any fixed strict concentric fraction. In that case
use a larger fixed fraction for the middle half and place the
centers in §2 in an intermediate fraction, leaving fixed
positive margins in both inclusions.

## 1. Filling a class with sparse exceptions

Outside the exceptions, $\max_i C_i^p\ge\rho-o(1)$ uniformly.
Every use of this bound in
[the localization proof](paired-intact-many.md#8-localization-to-one-initial-residue-modulo-the-full-primorial)
is in a bounded test over the random initial or remote
block and its finitely many translates. With all sampling
indices except the exponential translate fixed, every
particular physical start has probability $O(1/(NM))$. The
lost mass is at most $O(K/(NM))=o(1)$, even on any narrow
prime bin. Consequently the proof through (9) of the periodic
model is unchanged, including the construction of $Z^*$.
We do not invoke its pointwise assertion on the two parities.

Here is the required modification at (10) there. For a
prime $q$ in the given family use $t_j=t+jh_0$ and
$U_j=U(t_j)$. On the nonexceptional classes from the
sliding argument for (9), whenever the tests for $q$ at
$j-q,j$ both avoid our $K$ exceptions, we have
$$
              \min_{d\in\{-1,1,2\}}|U_{j+dq}-U_j|=o(1).
$$
Indeed the two tests imply respectively
$$
 \begin{array}{ll}
    x_q(t_{j-q})\simeq1 &\text{or }\Xi(t_{j-q})x_q(t_j)\simeq1,\\
    x_q(t_j)\simeq1     &\text{or }\Xi(t_j)x_q(t_{j+q})\simeq1,
 \end{array}
$$
where $\simeq$ allows a uniform $o(1)$. If both second
options are used, multiply them and use the opposite parity
factors. This gives the displacement $2q$.

Apply §3 of the periodic model proof to any one class modulo
any legal $p$, using two other prime choices $q,r$. Conditional
on the primes, each index where a test is needed is an
injective function of the $\asymp N$ choices for $j$, so
avoiding the exceptions costs $O(K/N)=o(1)$. Use the three
possible displacements above at both steps and the interval
$[j-10M,j+10M]$. This needs (8) there only through $20M$.
For independent uniform $q,r$ from the remaining family and
fixed $d,e\in\{-1,1,2\}$ the collision probability for
$dq+er$ is $O(1/M)$. Indeed the distributions of
$d(q-q')$ and $e(r'-r)$ each have squared probability sum
$O(1/M)$ by the same prime-pair bound. Apply Cauchy at
their common values. Taking the union over nine choices
still permits the argument there with adaptive displacements.
Thus (11) there holds for the prescribed class and gives
$M^p(t)=\rho F_p(t)+o(1)$ everywhere on the middle half,
as claimed.

## 2. Weighted inequality

Thin the family as in
[§1 of the simultaneous proof](paired-intact-simultaneous.md#1-a-nearly-real-remote-omission-on-most-steps)
with $c$ sufficiently small. This gives the first property.
Use brackets for the unnormalized sum over the middle half
with weight $a(t)=\exp(-|t-t_c|/(mT))$, averaged over
$p\in\mathcal P$, where $t_c$ is any start in the middle third.
Endpoint errors from all shifts below are $O(X^{-10})$,
since $|I|/(mT)=m^3$. Weight ratios are $1+o(1)$ for
translations by $O(T)$. Put
$$
    E=[l_p],\quad d_p=l_p^2/2,\quad D_p=(d_p-1)_+,\qquad
    f(x)=x+(x^2/2-1)_+,\quad u(t)=\min(1,|1-w(t)|).
$$
We may suppose $E\ge1$, since otherwise the desired weighted
count is immediate. Doubling gives for each small fixed $s>0$
$$
    [D_p]\ge .185 E-o(E),\qquad
    [l_p\mathbf1_{l_p\le s}]\ll s E+o_s(E).                  \tag{3}
$$
Use (G) in §6 of the simultaneous proof with $b=1$ and
$K_0=.185$, which satisfies the same derivative and endpoint
checks. The difference of the potential terms now costs
$o(E)$ by the weight ratios for unit shifts since
$\arcsin(l_p/2)\ll l_p$. For the second inequality shift
forward by $\lfloor\log_2(1/(4s))\rfloor$ ordinary times,
increasing each such chord by a factor $\gg1/s$.

We claim
$$
  [D_p]\le [u(t)(f(l_p(t))+f(l_p(t-h)))]+o(E).                \tag{4}
$$
Use the signed selection from §§2–3 of the simultaneous proof,
deleting the exceptional pairs. Its density on each reverse
list $y-2rh$ changes by at most $K/N=o(1)$, so remains
$\kappa+o(1)$. At selected starts apply (5a) there. For clarity the estimate
only uses $Q_i=1+o(1)$ at the chosen reference, which follows
from the uniform remote mean and (1). It does not require
the separated-parity conclusion of the periodic model.
Sum with weights $a(t)$ and change variable to $y=t+2rh$
in both remote averages. Since $D_p,E_p\ll l_p$ in that
notation, they become $\kappa[D_p]$ and $\kappa[E_p]$ up to
$o(E)$ by the bounded weight ratios tending to one.
All other terms together cost $o(E)$ by (3) and
$m^{-1/2}=o(1)$. Divide by $\kappa$ and translate the second
endpoint in $E_p$. This gives (4).

## 3. Counting short patches and parity switches

Take $s>0$ small and fixed. Outside the $K$ exceptions,
the uniform model and (1) give
$$
      l_p(t)\le\tau\quad\text{or}\quad
      |1-\Xi(t)x_p(t+h)|\le\tau ,                          \tag{5}
$$
where $\tau$ can be arbitrarily small fixed depending on $s$,
by increasing $X$.

First take times with $|1-\Xi(t)|\le\sqrt\tau$. This condition
is unchanged throughout each $h_0$ progression. Away from
exceptions, apply (5) one step earlier to see that the
minimum of the two incident chords is at most $2\sqrt\tau$.
We exclude blocks meeting any needed exception below. Repeat the active-block argument of
[§6 of the simultaneous proof](paired-intact-simultaneous.md#6-the-matching-lower-bound)
with activation threshold $s$. Discard any block whose fixed
enlargement contains an exceptional pair at any of our primes.
The discarded cost is $O_s(M K)$, even using all the vertices
of such a block. On a remaining active block the signed walks
of two prime steps each preserve the value to $4\sqrt\tau$.
Thus for $\sqrt\tau<s/100$ the same pair lower bound and
tapered Parseval estimate work with constants depending on
$s$ only. The total weight of active sites is $O_s(E)$ by
bounded overlap. Replacing the sum of $f$ on the incident
chords by $f$ of the outer chord costs $O(\sqrt\tau)$ per
site by the Lipschitz bound and $f(0)=0$.
The [local bound of §4 there](paired-intact-simultaneous.md#4-a-local-bound-against-arbitrary-neighbors)
allows the same prime subfamily, since only the lower bound
for its size occurs after the Cauchy inequality. Its
coefficient on the sum of the two incident values of $f$ is
$\mu_*\omega+o(1)$ as in (6) there. As there, we reverse
the replacement in the main term at the same cost.
Use the estimate on complete $M$-term blocks in the $h_0$
index. Partial end blocks and fixed boundary enlargements
are negligible by the weight.
Inactive blocks cost $O(sE)+o_s(E)$ by (3) since $f(x)\le2x$.

For the remaining times take a fixed prime $p$ and each line
of step $h=ph_0$. On it $a_*=|1-\Xi|>\sqrt\tau$ is constant.
With $L_j=l_p(t+jh)$ along this line, a nonexceptional
vertex with $L_j>\tau$ forces
$$
                      |L_{j+1}-a_*|\le\tau
$$
by (5). In particular $L_{j+1}>\tau$. The state
$L_j>\tau$ can terminate only at an exceptional point.
This proves that on any line the **weighted** number of
changes of state is at most
$$
   2\sum_{j\ \mathrm{exceptional}}a(t+jh)
      +O(h/(mT))\sum_{L_j>\tau}a(t+jh)
      +\text{endpoint weights}.
$$
Indeed the difference between the two directed change counts
is the weighted sum of the first difference of the state
indicator. Summation by parts gives the bound.

Partition each line into blocks of $M$ sites. Discard blocks
meeting an exceptional point or a change of state, including
two extra sites at each end. The discarded weight summed over
lines and averaged in $p$ is $O(MK)+o_\tau(E)$ since
$[\mathbf1_{l_p>\tau}]\le E/\tau$.
On the remaining blocks either both incident chords are at most
$\tau$ everywhere or both are within $\tau$ of $a_*$ everywhere.
The first case costs $O(sE)+o_s(E)$ by (3) for $\tau<s$.
In the second case, $u$ has mean at most $\mu_*\omega+o(1)$
on each block. Apply the weighted hit count in §4 of the
simultaneous proof with step $h$ in place of $h_0$.
Removing the fixed prime $p$ costs $O(Y/p)=o(1)$ since
$Y=X2^{-L}=m^{1+o(1)}$. All other primes above $P$ are
invertible. The same reciprocal-square, linearization and
rounding bounds apply. The freezing error here is bounded by
$O(YB(Mh+m)/X)=o(1)$. The two incident values of $f$ are
$f(a_*)+O(\tau)$, with $f(a_*)\ge a_*>\sqrt\tau$, so this
part costs at most $\mu_*\omega+O(\sqrt\tau)+o(1)$ times
the sum of the two values. The weight varies by a relative
$o(1)$ over all these blocks.

Combining the two parity ranges and (4) gives
$$
 [D_p]\le 2\mu_*\omega([D_p]+E)
   +\big(O(s)+O_s(\sqrt\tau)+o_{s,\tau}(1)\big)E+O_s(MK).
$$
Since $2\mu_*\omega<.153$ and $.847\cdot.185>.156$,
we may first take $s$ and then $\tau$ small enough to
deduce $E\ll 1+MK$ from (3). Use $O(m^3)$ centers spaced at most
$mT$ apart to cover the middle quarter. Each point has
weight bounded below at one of them. Summing, then multiplying
by $|\mathcal P|$ and using Markov’s inequality gives (2).
