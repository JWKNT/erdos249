# An obstruction with the true coarse real tails and low binary labels

This strengthens the [three-label model](edge-obstruction.md).
The synthetic quantities here satisfy the *real*, unwrapped recurrences
at almost all the centers from the subpower multiplier construction.
One can also keep a prescribed coarse bin of the actual real tail and
all prescribed low binary digits at **every** position. Distinct model
tails can nevertheless have gaps almost as large as $\sqrt X$.

## Statement

Let $X$ be a large integer, $I=(2.4X,2.7X)\cap\mathbb Z$,
$a_i=\varphi(i)/2$,
$P_i=\sum_{v=3}^i2^{i-v}a_v$ and $s_i=\sum_{v\ge1}2^{-v}a_{i+v}$.
Thus $2s_{i-1}-s_i=a_i$. There is a choice $Y=X^{o(1)}$ such that
the set
$$
 S=\{n\in I:n=mp,\ n+1=m'p',\quad p,p'\text{ prime},\quad
                            m,m'\le Y\}
$$
has size $X^{1-o(1)}$ and $o(X)$.

Fix $\epsilon>0$. Choose any dyadic integer $Q\ge1$ and real
$R\ge1$ with $QR\le X^{1/2-\epsilon}$, and set $Z=X/R$.
There are positive integers $T_i$ for $i\in I$ with the following
simultaneous properties.

1. At every position,
   $$
      T_i\equiv-P_i\pmod Q,\qquad
      \lfloor T_i/Z\rfloor=\lfloor s_i/Z\rfloor,\qquad
      |T_i-s_i|=o(Z).
   $$
2. At all but $o(|S|)$ centers $n\in S$,
   $$
       2T_{n-1}-T_n=a_n,\qquad 2T_n-T_{n+1}=a_{n+1}.
   $$
   The first equality also holds for all but $o(X)$ odd $n\in I$
   and all but $o(X/\ln X)$ primes in $I$.
3. Any two distinct **values** of $T$ have distance exceeding
   $$
                          W=\frac{X^{1/2-o(1)}}{QR}.
   $$
   Hence there are at most $QR\,X^{1/2+o(1)}$ distinct values.

One can alternatively omit the floor equality and keep the first
recurrence at **every** prime with $n-1,n\in I$. The other conclusions
stay in force. All $o(1)$ terms can be taken uniform in $Q,R$ for
fixed $\epsilon$.

For example, if $QR=X^{o(1)}$, the model respects the true distribution
of even the joint coarse bins and low bits conditional on **any**
external information about the indices, including their prime factors.
The model labels $-T_i$ have the true low digits modulo $Q$, and obey
the full prefix recurrence at the retained edges. For every $m\ge1$,
a midpoint split
$$
                   T_i-T_j\equiv2^{m-1}\pmod{2^m}
$$
requires $|T_i-T_j|>W$ and $|T_i-T_j|/2^m\ge1/2$. Both statements
still hold with any odd current pairing restriction. Thus these data
alone cannot force a power saving below $\sqrt X$, or a vanishing
normalized error. This leaves out the exact recurrence across gaps,
the exceptional small multiplier classes and information on finer
digits or real scales. In particular the construction says nothing
against the [bounded-height argument](affine-entropy.md).

## 1. Disjoint windows without losing a positive fraction of the sample

Write $Y=X^\eta$ with $\eta\downarrow0$ sufficiently slowly.
We may require $\eta\ge(\ln X)^{-1/4}$ and $|S|\gg\eta^2 X$.
Indeed, for fixed small $\eta$ the
[joint Dickman law as used here](joint-edges.md#1-a-dense-graph-at-every-scale)
gives the lower bound by demanding largest prime factors above the
$(1-\eta/2)$ powers of both arguments. The limiting density is
$\ln^2(1/(1-\eta/2))\gg\eta^2$. Take a diagonal sequence.

For any two or three distinct fixed offsets in $[-2,3]$, the count
where all the shifted integers are prime times a multiplier at most
$Y$ is $O(X\eta^r)$, where $r$ is the number of offsets. Indeed
each shifted integer has no prime divisor in $(Y,X^c]$ for a small
fixed $c>0$. Use the
[Selberg upper estimate](odd-valuations.md#11-a-sieve-in-one-progression)
with progression modulus one and just these sieving primes, each
forbidding $r$ classes. The displayed proof works unchanged for
$r=3$ by decreasing $c$, as the primes exceed $3$ and
$\sum_{p\le X^c}3\ln p/p\ll c\ln X$. Mertens' product estimate
bounds the main term by $O(X\eta^r)$, and the power-saving error
is smaller. Thus $|S|\asymp X\eta^2$, and deleting all centers with
another center at distance one or two costs only $O(X\eta^3)$.

Keep only windows $[n-1,n+1]\subset I$. Discard windows meeting
$[p-1,p]$ for a prime $p\in I$, at cost $O(X/\ln X)$.
As in [the height estimate](edge-obstruction.md#1-discarding-low-heights)
write $f(m)=\varphi(m)/m$, set $r/s=f(m')/f(m)$ in lowest terms,
and discard classes with $H=\max(r,s)<\ln X$. This costs
$O(X\ln\ln X/\ln X)=o(|S|)$. On each remaining class
$\min(r,s)\gg H/\ln(2H)$ and $H\le Y^2$. Add all windows
$[n-1,n]\subset I$ with $n$ odd that do not meet any retained
three-position window. These are disjoint from each other and
include the prime windows.

## 2. Room to perturb the first coordinate

On all but $o(X/\ln X)$ indices in $I$ the values $a_i$ have
multiplicity at most some $V=X^{o(1)}$ among the remaining indices.
This follows from the [ordered factorization estimate](joint-edges.md#1-a-dense-graph-at-every-scale),
whose exceptional count is $O(X(\ln X)^{3/2-20\ln(3/2)})$.
Take
$$
               J=\lceil (V+Y^2)(\ln X)^4\rceil,\qquad
               \Delta=Z/(100J).
$$

We seek an interval of length $\Delta$ adjacent to $s_{n-1}$
on which replacing $s_{n-1}$ by $x$ changes none of the bins
of the coordinates in the window. These coordinates then have
the form
$$
         x_i=2^i x-b_i,\qquad
         b_0=0,\quad b_1=a_n,\quad b_2=2a_n+a_{n+1},
$$
using only $i=0,1$ in a two-position window. If neither direction
works, two different coordinates must be within $4\Delta$ of
bin boundaries. Consequently one of the positive differences
$b_j-2^{j-i}b_i$ for $i<j$ lies within $20\Delta$ of a multiple
of $Z$. These differences are among $a_n,a_{n+1},2a_n+a_{n+1}$.
The number of candidate integers in $[0,6X]$ near these multiples
is $O(R(1+\Delta))=O(X/J)$.

In a three-position window each of the three expressions increases
strictly with $n$ within a multiplier class, so at most $O(Y^2 X/J)$
windows fail. For two positions the multiplicity estimate gives
$O(VX/J)+o(X/\ln X)$ failures. Delete these windows. For the variant
without bin matching, skip all these deletions and always perturb
upward. In either case there is a set $U_n$ of
$\asymp\Delta/Q$ positive integers $x\equiv-P_{n-1}\pmod Q$
in the chosen open interval, since $\Delta/Q\gg X^{1/2+\epsilon}/J$.
The coordinates $x_i$ are positive and less than $3X$ for large $X$.
Here $s_i\le(i+2)/2$ and, for example, the first term gives
$s_i\gg X/\ln X$ by Mertens' product bound. They automatically
have the required residues.

## 3. Sparse sets of possible coordinates

We use arithmetic modulo an auxiliary prime $100X<\ell<200X$.
Each trial for a fixed multiplier class uses two independent uniform
residues $h,t_0$ modulo $\ell$ and a fixed nonzero multiplier $t$
chosen below. All two-position windows can be treated together in
one further class.

For three positions use the [digit set](edge-obstruction.md#2-a-digit-construction-for-an-entire-class)
$$
 C=2s+r,\quad B=16H^2,\quad d=\lfloor\log_B X\rfloor,
 \quad L=\lfloor r/8\rfloor,\quad
 E=\Big\{\sum_{i=0}^{d-1}e_iB^i:0\le e_i<L,\ e_i\in\mathbb Z\Big\}.
$$
The set $D=\{2rf-2Ce:e,f\in E\}$ has size
$L^{2d}=X^{1-o(1)}$ uniformly. Indeed the digit differences have
size below $B$, and $\gcd(r,C)\le2$ gives injectivity at each
digit. The values have magnitude below $X$, so reduction modulo
$\ell$ preserves injectivity. The size follows from
$\ln L=\ln H+O(\ln\ln H)$ and $\ln H=o(\ln X)$.

In this class $s a_{n+1}=r a_n+c$ for a fixed integer $c$, by
multiplicativity. If $a_n=t_0+t(2rf-2Ce)$ modulo $\ell$, the
candidate coordinates modulo $\ell$ are
$$
 h-tCe,\qquad
 2h-t_0-2rtf,\qquad
 4h-(Ct_0+c)/s-(2rC/s)t(f-e).
$$
They give both required recurrences modulo $\ell$. For two positions
use $B'=\lceil\sqrt X\rceil$,
$D=\{2B'e-f:1\le e\le B',\ 0\le f<2B'\}$ with integral digits,
and coordinates $h+tB'e,\ 2h-t_0+tf$ when
$a_n=t_0+t(2B'e-f)$ modulo $\ell$. Again the representation is unique.

In each slot the set of all possible coordinates in a trial,
as the digits vary, has size $O(\sqrt X)$. Before multiplication
by $t$, its difference set has size $O(\sqrt X)$ too. In the
third slot use $|E-E-E+E|\le(4L)^d\le\sqrt X$.
We call the union of the slot sets the candidate set of the trial.
A hit at $n$ means that the representation for $a_n$ exists
and the first coordinate belongs to $U_n$. Then the ordinary
positive representatives of the other coordinates are exactly
$x_i$ from Section 2, since those are in $(0,\ell)$. In particular
the recurrences hold as integer equalities. The hit probability is
$$
                          \frac{|D|}{\ell}\frac{|U_n|}{\ell}.
$$

## 4. Spacing all the values

Let $D_*$ be the minimum size of the nonempty-class sets $D$.
Use
$$
 N_0=\left\lceil (\ell/D_*)JQR(\ln X)^2\right\rceil
$$
independent trials for each class, with $N$ trials altogether.
Thus $JQR\le N=QR\,X^{o(1)}$. Put
$$
                W=\left\lfloor\frac{\sqrt X}{N(\ln X)^6}\right\rfloor .
$$
For each class first choose $t$ so that within a slot any two
distinct candidate residues have circular distance greater than
$W$ in every trial. A uniform nonzero multiplier sends any nonzero
difference to a uniform nonzero residue. The union bound over the
slot difference sets costs $O(\sqrt X W/\ell)=o(1)$.

Reserve an initial set for filling unused positions. Divide each
bin $[jZ,(j+1)Z)$ meeting $[0,2X]$ into $J$ equal subintervals.
In the middle half of each place one integer of every residue
modulo $Q$, with all placed values separated by more than $W$.
Take $Q$ terms in arithmetic progression with step equal to
the smallest odd integer exceeding $W$. They represent
all residues and fit since $Q(W+2)=o(Z/J)$. The total reserved
size is $O(JQR)=o(\sqrt X)$.

Process the trials in a fixed order. Retain a candidate residue
only if its distance from every candidate of all previous trials
and every reserved value exceeds $W$, and also from all candidates
in the other slots of its trial. A hit survives when all its
coordinates are retained. The reserved and retained distinct values
have the required spacing. We show that with positive probability
every window has a surviving hit.

For a fixed window, call $x\in U_n$ blocked by a previous trial
if some $2^i x-b_i$ lies within $W$ of its candidate set. The
fraction blocked by any one trial is deterministically
$$
 \ll \frac{\sqrt X W}{|U_n|}\ll (\ln X)^{-6},
$$
by injectivity in $x$ modulo $\ell$. The same estimate covers
the entire reserved set. For the previous trials, the expected
sum of blocked fractions is
$O(N\sqrt X W/\ell)=O((\ln X)^{-6})$, since each candidate
has uniform marginal from $h$. These fractions are independent
across trials because we count all candidates before retention.
The probability that their sum exceeds $1/4$ is
$\exp(-\Omega((\ln X)^6))$. Indeed divide by the common upper
bound $C(\ln X)^{-6}$, apply $e^x\le1+(e-1)x$ on $[0,1]$
and use Markov's inequality on the exponential of the sum.
By the union bound this exceptional event never occurs for any
window and trial with probability $1-o(1)$.

At any step with good past for this window, conditional on a hit
and on $t_0$, the first coordinate is uniform in $U_n$ via $h$.
The past and reserved values therefore block less than half the
choices. A clash with a different slot in the same trial costs
$O(\sqrt X W/|U_n|)=o(1)$ more, since the two coefficients of
$h$ differ among $1,2,4$ and their difference is invertible
modulo $\ell$. Thus the conditional chance of a surviving hit
is at least a third of the hit probability in Section 3.
The probability of missing in every trial of this class **and**
having good past at each step is at most
$\exp(-\Omega((\ln X)^2))$ by sequential conditioning. This
argument does not condition on the future good events. A final
union bound over the windows proves the claim.

Choose one surviving hit for each disjoint window and use the
reserved values in the correct subinterval and residue for every
other position. The resulting model has all the asserted properties.
