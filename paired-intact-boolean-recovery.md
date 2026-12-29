# Almost full row entropy from whole-input deletions

Keep the original odd pairing, step, gap, rows and cutoff
lengths. We mark $\lfloor\ln m\rfloor$ inputs, allowing a
vanishing fraction of missing marks. At each of $W$ consecutive
starts use any **basis of deletion masks over $\mathbb F_2$**.
One bit of each resulting finite first harmonic gives an array
of $(.8-o(1))m$ bits. Its conditional entropy is within $o(m)$
of this size, even given the positions, cofactors and $o(m)$
additional bits. In particular only $o(m)$ further bits of
information are missing about the row.

There is also a first-harmonic bound with **$.47m$ bits**
of additional information. The modified signed gain is still
positive. Each mask can be implemented up to exponentially
small error by adding primes to the complementary restriction
throughout both lists. This gives no gain estimate for the
unchanged trial.

## 1. Trial and marks

Use [Many Density](paired-intact-many-density.md) at any
legal gap $G$ and step $h=2p_*\Pi$. Thus
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{p\le P}p,\quad H=2h=X^{\gamma+o(1)},\\
 \gamma=.1/\ln2,\qquad N=\lfloor X^{.8}\rfloor,\qquad
 L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor .
 \end{gathered}
$$
Products over $p$ are over primes. Write
$$
 V(n)=\sum_{\substack{d\mid n,\ 1<d<n\\(n/d,\Pi)=1}}\varphi(d),
 \qquad
 D_k(x)=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(x+j)
$$
where $\Delta_b f(x)=f(x+b)-f(x)$. Put
$$
 \begin{gathered}
 K=\lfloor B\rfloor,\quad w=\lfloor m^{.7}\rfloor,\quad
 E=\lceil m^{.8}\rceil,\quad W=\lfloor(\log_2 N)/K\rfloor-12E,\\
 j_*=\lfloor\log_2(HN)\rfloor-2E,\qquad
                  J_a=j_*-a(W+8E)\qquad(0\le a<K).
 \end{gathered}
$$
Take $t$ uniform in the scan shortened by $W$ positions at
the right and $r$ independently uniform in $[N,2N)$.
At advances $0\le s<W$ and either reference $i=0,1$ use
$$
  A_i(s)=D_L(t+s+Hr)-D_m(t+s+ih).
$$
Write $U_i(s)$ for this turn minus its version with both
lengths infinite, the genuine omission.

For each $a$ prescribe any remote column $c_a=uh+vG$,
$u,v\in\{0,1\}$, of sign $\varepsilon_a=(-1)^{u+v}$. Seek
one slot $J_a\le j_a<J_a+5w$ with
$$
 z_a=t+Hr+c_a+j_a=b_a p'_a,\qquad
 p'_a\text{ prime},\qquad 2^w\le b_a\le 2^{2w},
$$
subject to the following conditions.

* Each prime factor of $b_a$ is at most $P$ or exceeds
  $m^4$, and one lies in $(m^4,m^6)$.
* Each prime factor of $z_a$ exceeding $m^4$ divides no
  other input at anchor depths $1$ through $3m$ among
  the four remote columns or the columns of either reference.

Use any selection where possible, fixed through the advances,
and leave the mark missing in an empty range. The windows
are disjoint inside $[W+1,L]$ for large $X$ since
$j_*/m\to\gamma+.8<1$, $KW/m\to .8$ and $KE=o(m)$.
The **expected number of missing marks is $o(K)$** by §3.
Write $T_a=\varepsilon_a2^{-j_a}V(z_a)$ for a mark and
zero otherwise.

## 2. Reports and conclusions

Use entropy in bits and let $\mathcal R$ give $t$, the
positions, cofactors $b_a$ and failures. Extend it to
$\mathcal D$ by any message of conditional entropy $I$
given $\mathcal R$. For example, all four trajectories
$A_i(s),U_i(s)$ modulo one to precision $1/B$ cost
$O(W\ln B)=o(m)$ bits. The message can use the entire row.

At every advance select any invertible binary $K\times K$
matrix $M_s$ over $\mathbb F_2$ given $\mathcal D$.
For each row $u$ of the matrix test
$$
     R_{u,s}=A_i(s)-2^s\sum_a(M_s)_{ua}T_a .
$$
This deletes each indicated input in full at its current
slot $j_a-s$. For instance the identity matrix tests the
individual deletions. For even $K$ one may test deletion
of everything marked except one index at a time.

**Theorem.** For $I=o(m)$ and arbitrary rotations $\theta_{u,s}$
from $\mathcal D$, the binary readings
$C_{u,s}=\lfloor2\{\theta_{u,s}+R_{u,s}\}\rfloor$ satisfy
$$
 \boxed{\displaystyle
  \operatorname{Ent}((C_{u,s})_{u,s}\mid\mathcal D)
                          \ge KW-o(m)=.8m-o(m).}                \tag{1}
$$
Thus even for the one-bit signs of the first harmonics the
remaining conditional entropy of $r$ given these readings
and $\mathcal D$ is $o(m)$, since the readings are determined
by the row and the record.

For any $I$ let $x_{a,b}$ be bit $b$ of $\{-T_a\}$, beginning
at $b=1$ and taking terminating representations at dyadics.
Extend $\mathcal D$ at advance $s$ to $\mathcal D_s$ by
revealing every $x_{a,b}$ with $s+2\le b\le W$.
With $e(x)=\exp(2\pi\mathrm i x)$ and $h_2$ binary entropy,
$$
 b_*=\frac1{KW}\sum_{u,s}
     \mathbb E|\mathbb E(e(R_{u,s})\mid\mathcal D_s)|,
 \qquad
 \boxed{\displaystyle 1-h_2((1+b_*)/2)
     \ \le\ I/(KW)+o(1).}                                    \tag{2}
$$
In particular $b_*=o(1)$ with $o(m)$ extra bits. With
$I\le.47m$, $b_*<.8344$ eventually, since
$.8(1-h_2((1+.8344)/2))>.4704$. Thus at either reference
$$
  \frac1{KW}\sum_{u,s}
     \mathbb E\Re\big(e(U_i(s))-e(R_{u,s})\big)>.0005           \tag{3}
$$
eventually by [Poisson](paired-poisson.md), whose omission
mean is $\rho+o(1)$ with $\rho=\exp(-1/(8\ln 2))>.83498$.
The estimates concern the average over the masks. They
allow exceptions among individual masks.

## 3. Supply and arithmetic implementation

At each fixed row and in each window, all but $o(X)$ anchors
admit the first condition of §1. Apply the short-interval
proof of [Many Density §§2–7](paired-intact-many-density.md)
at base $t+Hr+c_a+J_a-1$ in $[2X,2.9X]$ with $R=5w$.
We detail the changes.

* In Many Density §3 take the sieve primes of the remaining
  multiplier to be all primes through $m^4$, including the
  step prime. Still $\delta_0\asymp1/B$. Use band zero
  $(m^4,m^6)$. At each auxiliary band discard dyadic intervals
  meeting $[P,m^6]$, keeping the side of larger reciprocal
  prime mass when both survive. The discard costs at most
  $\ln6+o(1)$ by Mertens. Thus the auxiliary masses are still
  $\gg1+i^2$ and at least one, and band zero has mass
  $\asymp1$. A positive weight forces the required cofactor
  and size range.
* In the Euler products of §4 distinguish inside and outside
  the sieve at $m^4$. Each inside band lies below $P$ and
  each outside band above $m^4$. Thus the local factors,
  multiplicity bounds and moment estimates apply unchanged.
  The extracted dyads of §5 and the giant-prime estimate of
  §6 require only these estimates and the previous upper
  bounds on band sizes. In §7 the inclusion-exclusion
  support bound $(m^4)^{r_0+1}\le e^{.05w}$ already uses
  this upper limit, and the reciprocal sum of sieve primes
  stays $O(\ln B)$. Hence the same short-window conclusion
  applies.

For the second condition fix $r$. Take all nonzero differences
between a remote base $Hr+c$ and a remote or reference base,
including differences of depths of magnitude at most $3m$.
Distinct addresses involving a remote base never coincide
by the usual legality condition and step size. There are
$O(m)$ possible differences with logarithms $O(m)$, so
at most $O(m^2/B)$ primes above $m^4$ divide their product.
For uniform $t$ the probability any of those primes hits
any of the $O(m)$ possible remote labels is
$O((m^2/B)m(m^{-4}+X^{-1}))=o(1)$. This proves the supply
claim by averaging over the windows.

For a given mask insert all prime factors exceeding $m^4$
of the **selected cofactors** into the complementary
restriction in $V$ throughout the trial, keeping the same
physical step. The only surviving complementary divisor
greater than one at each selected label is $p'_a$, so the
remaining value is exactly $\varphi(b_a)$. No other label
through depth $2m$ at any advance is affected. Thus the
known difference from full deletion has magnitude at most
$K2^{2w+W-\min_a J_a}\le X^{-\gamma+o(1)}$.
The genuine omission changes by $O(X2^{-2m})$ from the
geometric tails alone. All the results hold for this
implementation too, absorbing the known difference into
the rotations in (1). Alternatively include $p'_a$ itself
to remove the entire label exactly. These giant primes
remain undisclosed in the entropy bounds since each would
identify the row given its cofactor.

## 4. Counting preimages

At each mark the [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives
$$
 V(z_a)=z_a\beta_a+\varphi(b_a)-\chi_P(b_a),\qquad
 \beta_a=F_P(b_a)-\varphi(b_a)/b_a,
$$
where $F_P(n)=\prod_{p\mid n,\ p\le P}(1-1/p)$ and
$\chi_P(n)=\mathbf1_{(n,\Pi)=1}$. Indeed $p'_a>b_a$.
We have $1\ge\beta_a\gg1/(m^6 B)$ by the prime factor
in $(m^4,m^6)$ and Mertens.

At fixed $t$ and list extend $-T_a$ by the displayed
affine formula on **all** rows, without enforcing any
divisibility or primality conditions. In this count only,
use an auxiliary affine turn $rH2^{-J_a}$ for an empty range.
The absolute strides $v_a$ in $r$ satisfy
$$
  Nv_0=2^{2E+o(E)},\qquad
  v_{a+1}/v_a=2^{W+8E+o(E)},\qquad 2^W v_{K-1}\le 2^{-3KE}.
$$
The last bound follows directly by substituting $J_{K-1}$.

Fix the first $W$ bits of all these turns modulo one.
The number of consistent integer rows is at most
$$
 (Nv_0+2)\prod_{a=1}^{K-1}
    \left(2^{-W}v_a/v_{a-1}+2\right)
       \left(1+2^{-W}/v_{K-1}\right)
                  \le N2^{-KW+O(K)} .                          \tag{4}
$$
Indeed on the continuous row interval the first condition
leaves at most $Nv_0+2$ pieces of length at most $2^{-W}/v_0$.
For each next condition count the revolutions on each piece
and keep the subintervals of length at most $2^{-W}/v_a$.
The last factor converts lengths to integer counts.

Given the actual bits $x=(x_{a,b})$ and $\mathcal R$, one
can give the missing auxiliary words at mean cost $o(KW)$,
then identify the row at cost $\log_2 N-KW+O(K)$ by (4).
The list given $t$ costs $O(K(w+B))=o(m)$ bits. As the row
has entropy $\log_2 N$ given $t$, we obtain
$$
             \operatorname{Ent}(x\mid\mathcal D)
                            \ge KW-I-o(m).                    \tag{5}
$$

## 5. From marked words to first harmonics

Add the trajectory $A_i(s)$ modulo one rounded to accuracy
$1/B$ to the record, at cost $o(m)$. This only increases
the mean conditional modulus in (2). Write $x_b$ for the
column vector of bits with second index $b$.
Given the enlarged $\mathcal D_s$ we have
$$
     e(R_{u,s})=(-1)^{(M_s x_{s+1})_u}\zeta_{u,s}
                       +O(K2^{s-W}+1/B)
$$
with known units $\zeta_{u,s}$. Indeed the earlier bits
disappear on doubling $s$ times and all later bits through
$W$ are given. The errors have mean $o(1)$.
By invertibility and the entropy chain rule in decreasing
order of $s$, the sum of the conditional entropies of the
sign **vectors** is at least $KW-I-o(m)$ by (5).
It is at most the sum of the marginal conditional entropies.
A sign of mean $v$ has entropy $h_2((1+|v|)/2)$.
Concavity and continuity prove (2).

### The exceptional masks lie in a small subspace

This proof of (2) even allows $M_s$ to depend on
$\mathcal D_s$, since the transform is still invertible
given the conditioning at that time. Suppose $I=o(m)$ and
fix $\epsilon>0$. For each $s$ form the set of **all**
$v\in\mathbb F_2^K$ with
$$
 \left|\mathbb E\left(
     e\left(A_i(s)-2^s\sum_a v_a T_a\right)
                      \mid\mathcal D_s\right)\right|>\epsilon .
$$
Choose a maximal independent subset and extend it to the
rows of $M_s$. Its size averaged over $s$ and the record
is at most $K b_*/\epsilon=o(K)$ by (2). Thus with probability
$1-o(1)$ for uniform $s$ and the trial law, every exceptional
mask lies in one subspace of dimension $o(K)$. The subspace
can depend on the record and the time.

## 6. Binary readings

Take $I=o(m)$. Continue giving the rounded trajectory.
If all bits at indices $s+2,\ldots,W$ are known, the two
possibilities for each transformed bit at $s+1$ give angles
differing by half a turn. Using the prescribed rotations,
rounded trajectory and bits through $W$, exactly one choice
matches $C_{u,s}$. It is correct unless the resulting
truncated angle is within $O(K2^{s-W}+1/B)$ of a boundary.

To bound these exceptions fix an integer $d\ge2$ and take
$s\le W-d$. Consider the $K$ windows of $d$ digits each
beginning at $s+1$ given the enlarged $\mathcal D$ and all
digits at indices $s+d+1,\ldots,W$. Their joint entropy
deficit from $Kd$ averages $o(K)$ over $s$, by (5) and the
chain rule, since each time occurs in at most $d$ windows.
The matrix $M_s$ acts bijectively on these words as residues
modulo $2^d$ by odd determinant. Hence the individual
transformed words are $o(1)$ from uniform in mean total
variation over $u,s$ and the conditioning, by subadditivity
and Pinsker's inequality. The rest of the truncated angle is
known in this conditioning. Omitting the last
$d+\lceil2\log_2 K\rceil$ times, the expected fraction
near the boundaries is therefore $O(2^{-d})+o(1)$.

Give the true digit vectors at the omitted times. Then
decode backwards from the readings, correcting mistakes
in the predicted **transformed** bits before applying
$M_s^{-1}$. The error indicators, defined using the true
later digits, cost $o(KW)$ bits in entropy by taking
$d\to\infty$ last. This recovers $x$, proving (1) by (5).

Only the small cost of disclosing the common trajectory
was used. Replacing it by the genuine omission would leave
the proof of (1)–(2) unchanged. Thus these estimates do not
separate the intact turn from its omission.

## 7. A deterministic version with three symbols

If the readings use $\lfloor3\{\theta_{u,s}+R_{u,s}\}\rfloor$,
there is also a bound on the number of possible rows for
**every** fixed record $\mathcal D$ and output array. With
$k_0$ missing marks this number is at most
$$
           N2^{-KW+k_0W+O(W+K\log K)}.
$$
Indeed enumerate the common trajectory rounded to accuracy
$1/100$, and the last $\lceil\log_2(100K)\rceil$ digits of
every word. This costs $O(W+K\log K)$ bits. In the backwards
decoding each remaining truncated angle is accurate to within
$.02$ turn. Enlarging a reported third of the circle by $.02$
at each end gives length below half a turn, so at most one
of the two candidates is possible. Thus all the digit vectors
are determined for each consistent guess. Enumerate the
$k_0$ auxiliary words and apply (4). In particular if
$k_0=o(K)$, every such array leaves only $2^{o(m)}$ possible
rows. This last statement uses the masks and rotations fixed
by $\mathcal D$ as in (1).
