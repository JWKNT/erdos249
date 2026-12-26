# Deleting a sparse set of interior offsets

Keep the [original disjoint lists](paired-disjoint.md#1-the-statistic),
the two signs and the odd pairing. There is an unconditional
cancellation estimate for **most** ways of deleting subsets of a
short interior block from the actual lists. All the unknown earlier
terms remain in this estimate. There is also cancellation on the block
itself, jointly across many distinct shifted arguments.

The undeleted list can still be exceptional. In particular this does
not prove irrationality or refute the predicted agreement of the
intact and omitted phases.

## 1. Statement

Write $h=3H$, $t=3n-3+j$, $e(x)=\exp(2\pi i x)$ and
$$
 x_{uvi}=t+2hr+uh+vG+i,\qquad
 Z_i(r)=2^{-i}\sum_{u,v=0}^1(-1)^{u+v}V(x_{uvi}).
$$
Thus $D_L(2r)=\sum_{i=1}^L Z_i(r)$. Take $r$ uniform on any arithmetic
progression $\mathcal R\subset[N,2N)$ with at least $X^{.4}$ terms.
The positive step is unrestricted. Let
$$
 (\ln m)^2\le d\le m/(\ln m)^2,\qquad
 s=\lfloor c_0\min(d,m/d)\rfloor,\qquad Y=2^{5d}
$$
with $d$ integral and $c_0>0$ a sufficiently small absolute constant.
Choose any $s$ offsets $I$ in $[m-2d,m-d]$. They lie strictly inside
$[1,L]$ eventually. For $J\subset I$ put
$$
 B_J(r)=\sum_{i\in J}Z_i(r),\qquad
 A_J(r)=D_L(2r)-B_J(r),\qquad
 U(r)=D_L(2r)-D_\infty(2r).
$$
We use real arguments of the phases, so that $e(A_\varnothing)$ and
$e(U)$ give the actual and omitted first harmonics respectively.

There are absolute $c,C>0$ such that for all sufficiently large $X$
the following estimates hold uniformly in the original test, the
progression and $I$.

* For every $J\subset I$, every real $\xi$ and all integers
  $1\le |k|\le 2^{d/20}$, $|l|\le 2^{s/2}$,
  $$
      \left|\mathbb E_{r\in\mathcal R}
                  e(kB_J(r)+lU(r)+\xi r)\right|
                    \le C\exp(-c|J|).                           \tag{1}
  $$
  The same bound holds with independent nonzero integer multipliers
  $k_i$ through $2^{d/20}$ on the summands $Z_i$ for $i\in J$.
* Apart from a fraction at most $\exp(-cs)$ of the $2^s$ choices
  of $J$, simultaneously for every real $\xi$ and all integers
  $1\le|k|\le\exp(cs)$, $|l|\le 2^{s/2}$,
  $$
      \left|\mathbb E_{r\in\mathcal R}
                  e(kA_J(r)+lU(r)+\xi r)\right|
                      \le \exp(-cs).                            \tag{2}
  $$
  For instance one can take $d=\lfloor\sqrt m\rfloor$ and
  $s\asymp\sqrt m$, or $d=\lfloor m^{.96}\rfloor$ and
  $s\asymp m^{.04}$. With $l=-k$ and $\xi=0$, rationality would
  give modulus one for $J=\varnothing$.

Both estimates allow a further factor $W$ of modulus at most one in
the expectation. The following data determine the allowed weights.

* For each $i\in I$ let
  $$
                 Q_i=[2^{.75(m-i)},2^{.80(m-i)}].
  $$
  At every $x_{uvi}$ with $i\in I$ record divisibility by every
  prime through $Y$ **outside** $Q_i$.
* At all $x_{uvi}$ with $L<i\le m+s$, record divisibility by
  every prime through $Y$. One may also choose up to $s$ further
  offsets in $[1,m+s]\setminus I$ and include the same data there.

Take $W$ to be any function of the joint record, with the indicated
modulus bound. For (2) fix the further offsets before counting $J$.
The exceptional fraction allows the full supremum over $W$, including
separate choices for every $J,k,l,\xi$.

## 2. The finite prime model

Use the labels $a=(u,v,i)$ from the two lists of recorded data,
including the primes in $Q_i$ for the moment. There are at most $20s$
labels since $m-L=O(\ln m)=o(s)$. Their arguments are distinct by
[disjointness](paired-disjoint.md#2-disjointness-and-exact-cancellation),
which also works up to $m+s<2m$ since $p_*$ excludes shifts through
$3m$.

Here is the approximation we need for the joint record. On a
progression $r=r_0+qn$ in $[N,2N)$ with $R\ge X^{.06}$ terms,
keep the fixed data at every prime dividing $2hq$. These include
every prime through $P=m/10$. At each other prime $p\le Y$ use a
uniform residue of $n\bmod p$, independently across primes. Record
all hits $p\mid x_a$ at that prime. For any function of this record
of modulus at most one the actual and model averages differ by
$O(\exp(-s))$.

In detail, group the variable primes by
$$
       Y_{j+1}<p\le Y_j,\qquad Y_j=Y^{2^{-j}},\qquad j\ge0
$$
down to $P$. There are $O(\ln m)$ nonempty groups. The state of a
prime is zero for no hit and otherwise one of at most $20s$ nonzero
states, each determined by a single residue. Group $j$ has expected
number of nonzero states at most $C_1s$ by Mertens' estimate.

For a realized group with $b$ nonzero states, expand its point mass
as a tensor product using
$\delta_v=\delta_0+(\delta_v-\delta_0)$ at these states.
Keep terms with at most $R_0=\lceil C_2s\rceil$ differences, with
$C_2$ large absolute. The error in total absolute mass is at most
$$
                 E_j=3^{R_0+1}\binom b{R_0+1}.
$$
Indeed for $b\ge R_0+1$ the bound follows by adding one to the sum
of $2^i\binom bi$ through $R_0$ and using
$\binom bi\le\binom b{R_0+1}\binom{R_0+1}i$.
The product of the truncated tensors differs from the joint point
mass by at most $\prod_j(1+E_j)-1$ in this norm. The model expectation
of this error bound is $O(\exp(-2s))$ since
$\mathbb E E_j\le(3eC_1s/(R_0+1))^{R_0+1}$ and the groups are
independent.

Both the error bound and the truncated tensor tested on a bounded
function expand into single-residue prescriptions with sum of
absolute coefficients at most
$$
        \prod_j (1+100sY_j)^{R_0+1}
              \le \exp(O(C_2 s(d+(\ln m)^2)))\le X^{.005}.     \tag{3}
$$
Indeed each selected prime specifies one of at most $20s$ states
and the mass of a difference is at most two. The choice of $c_0$
comes after $C_2$, and $sd\le c_0m$. The modulus of any prescription
is also at most $X^{.005}$. By the Chinese remainder theorem its
frequency differs from the model by at most $1/R$. This proves the
approximation including the asserted error.

## 3. The phase on the chosen slots

Write $F_Z(x)=\prod_{p\mid x,\ p\le Z}(1-1/p)$ and
$\chi(x)=\mathbf1_{(x,\Pi)=1}$ with $\Pi=\prod_{p\le P}p$.
Use the [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$$
                 V(x)=xF_P(x)-\chi(x)-\varphi(x).
$$
For $i\in I$ or $L<i\le m+s$, replace $V(x_{uvi})$ by
$$
       (t+vG)\big(F_P(x_{uvi})-F_Y(x_{uvi})\big)-\chi(x_{uvi}).   \tag{4}
$$
The pointwise error is $O(Nh+m+Xm/Y)$ since the number of prime
divisors is $O(m)$ and $x_{uvi}<4X$. Hence the error in the
weighted phase in (1), even with separate $k_i$, is
$$
    O\big(s\,2^{2d+d/20}((Nh+m)/X+m/Y)+2^{-s/2}\big)
                         \ll 2^{-s/2}.
$$
Here $Nh/X=X^{-.2+.1/\ln2+o(1)}$ and the terms after $m+s$
in $U$ cost $O(2^{-s})$ before multiplication by $l$.
Thus $e(lU)$ can be absorbed into the record weight to this accuracy.
No linearization of products at the active labels is needed.

First omit the twist $\xi r$ and work on any progression of the
length allowed in Section 2. Remove the following primes from the
intervals $Q_i$, leaving their data available when conditioning:

* primes dividing $2hq$,
* primes dividing a difference between arguments of distinct labels.

These products have total logarithm $O(ms^2)$, so the removed primes
have reciprocal sum $O(ms^2 2^{-.75d})$ in the intervals. For every
other prime in the union of the $Q_i$, each label has probability
$1/p$ of a hit and the events at that prime are mutually exclusive.
We may replace these hits by independent Bernoulli variables across
labels, at total error
$$
                   O\left(s^2\sum_{p\ge 2^{.75d}}p^{-2}\right)
                       \ll s^2 2^{-.75d}
$$
for any bounded test. Indeed at each prime both the probability of
two or more independent hits and the total discrepancy at zero or
one hit are $O(s^2/p^2)$.

In this last model, condition on everything except the hits at each
active label $a=(u,v,i)$, $i\in J$, from the retained primes of its
own interval $Q_i$. The allowed weight is now fixed. The remaining
variables are independent across labels. Up to a constant phase
the contribution of one label is
$$
          e\left(\pm A\prod_{p\text{ hit}}(1-1/p)\right),
    \qquad
          2^{m-i}/(C_3 d)\le A\le C_3\,2^{1.05(m-i)}.           \tag{5}
$$
Indeed $A=|k_i|2^{-i}(t+vG)$ times the product of the already
specified factors of $F_Y$, which is at least a constant times
$1/\ln Y$ by Mertens' theorem.

The retained reciprocal sum in $Q_i$ is
$\ln(.80/.75)+o(1)$. Thus the probability of exactly one hit is
bounded below by a positive absolute constant. On this event its
prime has weights proportional to $1/(p-1)$ and (5) varies, up to
a constant, as $e(\pm A/p)$. We check that its mean has modulus
bounded away from one.

Divide $Q_i$ into dyadic intervals $[D,2D)$ with a possible short
last interval. Put $T=A/D$. By (5) we have
$D^{.15}\le T\le D^{.5}$ eventually. For any fixed small $\eta>0$,
the primes with $A/p$ in any specified circle arc of length $\eta$
belong to $O(T)$ intervals of length at most $4\eta D/T$, by
monotonicity and the derivative bound for $A/x$. Each such interval
contains $O(\eta D/(T\ln D))$ primes with an absolute constant.
For this use the [elementary upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
on an interval enlarged to length $4\eta D/T\gg_\eta D^{1/2}$
with sieve level its length to the power $1/6$. The proof there
uses just the length in counting multiples, and all primes being
counted exceed the sieve level.
Thus the total $1/(p-1)$ weight in the arc is $O(\eta)$ after
summing over dyadic intervals. Choose $\eta$ fixed so that no arc
carries more than half the conditional mass. Projecting onto the
direction of the mean gives the claimed saving. Removing the
conditioning on one hit, the modulus is still at most $1-c_1$
with $c_1>0$ absolute.

Multiplying these bounds over the $4|J|$ labels and restoring the
errors proves (1) without the twist on any progression with at
least $X^{.06}$ terms.

## 4. Arbitrary linear twists

Return to $\mathcal R$ of length $R\ge X^{.4}$, writing
$\xi r=\xi_0+\alpha n$ for $0\le n<R$. After (4) the rest of
the summand is a bounded function of the joint record. If
$\|a\alpha\|\ge X^{-.1}$ for every positive integer
$a\le X^{.005}$, use the truncated tensor expansion of Section 2.
The error is bounded there before applying the twist. Each residue
prescription in (3) now gives a geometric sum of size $O(X^{.1})$.
After division by $R$ the total is $O(X^{-.295})$, besides the
truncation error.

Otherwise choose $a$ in that range with
$\alpha=b/a+\epsilon$, $b$ integral and $|\epsilon|<X^{-.1}/a$.
Partition $[0,R)$ into intervals of lengths between $X^{.08}$
and $2X^{.08}$ up to rounding. In each, restrict further to the
classes modulo $a$. Each resulting progression has at least
$X^{.06}$ terms. The twist is constant there up to $O(X^{-.02})$.
Apply Section 3 and average to obtain (1) in full.

## 5. Returning to the full earlier arithmetic

Fix $k$ with $1\le|k|\le 2^{d/20}$. For each $J\subset I$ separately
choose an allowed record weight $W_J$ and a real $\xi_J$.
Allow a unit constant in $W_J$ to make
$$
         \mathbb E_{\mathcal R}
             e(kD_L(2r)) W_J e(-kB_J+\xi_J r)
$$
nonnegative real. By Cauchy–Schwarz the square of the average of
these quantities over $J$ is at most
$$
 \mathbb E_{J,J'}\left|\mathbb E_{\mathcal R}
        W_J\overline{W_{J'}} e(k(B_{J'}-B_J)+(\xi_J-\xi_{J'})r)
                     \right|
    \le C\left(\frac{1+\exp(-c)}2\right)^s .
$$
Indeed the differing terms have coefficients $\pm k$ on
$J\mathbin{\triangle}J'$, and each of the $s$ indices belongs to
that set with independent probability $1/2$. Apply (1) with $l=0$.
This bounds the mean of the suprema over the weights and twists.
The additional factor $e(lU)$ is also allowed to error $O(2^{-s/2})$
uniformly by Section 3. Taking $c$ sufficiently small, Markov's
inequality followed by a union bound over $1\le |k|\le\exp(cs)$
proves (2).

The last step allows any common unit factor in place of $e(kD_L)$.
The estimate controls individual deleted sums except on a small
fraction of masks, without selecting the particular mask relevant
to irrationality.
