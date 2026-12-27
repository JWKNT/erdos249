# A simultaneous lower bound relative to the actual row discrepancies

Use the [simultaneous theorem](paired-intact-simultaneous.md)
on any interval $I$ of consecutive starts of length $\omega(T)$,
$T=Nm^3h_0$, with fixed legal gap $G$. Put
$$
     h_0=2\Pi,\quad Q=2^{h_0},\quad
     Z=(2^G-1)(Q-1)(Q^2-1),\qquad
     g_p(t)=\min_{i=0,1}(C_i^{o,p}(t)-C_i^p(t)).
$$
Fix $0<\alpha<1/2$. Let $J$ consist of the starts left after
deleting $\lceil\alpha |I|\rceil$ starts at either end. Write
$\|\cdot\|$ for distance to the nearest integer and put
$$
  D_J=\max_{t\in J}\max\left(
       \|2^t Z S\|,\quad
       \max_{\substack{q\ {\rm legal}\\N\le r<2N}}
       \|A_{r,0}^q(t)-U_{r,0}^q(t)\|
                         \right).
$$
The superscript $q$ uses the step $qh_0$. These are the
actual and omitted angles in turns on the original odd pairing.

**Theorem.** For every fixed $0<\sigma<\alpha$, a proportion
$1-o(1)$ of the individual legal primes $p$ satisfy
$$
 \boxed{\displaystyle
        \max_{t\in I}g_p(t)
        \ \ge\ \min\left(\frac1N,\,2^{\sigma|I|} D_J\right).}       \tag{1}
$$
In particular the discrepancy being tested may occur at a
different prime from the one supplying the gains. The factor
$1/N$ here is a **cap** on the lower bound. Exact agreement
across the scan still gives zero on both sides.

## 1. The common scalar

Argue on a contrary sequence with a fixed positive fraction
failing (1). Then hypothesis (H) of the simultaneous theorem
holds on this fraction. The end of [its proof](paired-intact-simultaneous.md#7-a-second-selection-and-propagation-to-every-prime)
gives, on every fixed strict interior of $I$,
$$
       x_1(t)=\frac{z(t+h_0)}{z(t)F_1(t)}
                    =1+O(2^{-c|I|})
$$
for some $c>0$ depending on that interior. Here the subscript
one refers to the unit displacement on the common progression.
Indeed the Bézout argument there uses any two distinct retained
primes. For $e(u)=\exp(2\pi i u)$, write $e(v(t))=x_1(t)$
with $v(t)$ centered in $[-1/2,1/2)$. Then $v(t+1)=2v(t)$
as real numbers on this interior. Put $y(t)=(Q^2-1)v(t)$.
This too is exponentially small since $h_0=o(|I|)$, and
$$
                    y(t)\equiv-2^t Z S\pmod1.                 \tag{2}
$$
To see this, divide $x_1(t+2h_0)$ by $x_1(t)$.
The model factor $F_1$ has period $2h_0$. In the ratio of
the $z$ factors the affine term cancels by
[the full phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation),
valid for this algebraic identity at every multiple of $\Pi$.
This gives (2) directly.

For $h=ph_0$ put
$$
      H_{p,r}=\frac{2^h-1}{Q-1}\,\frac{2^{2rh}-1}{Q^2-1}.
$$
These are positive integers bounded by $2^{8T}$.
For either reference we have the exact identity
$$
 e(A_{r,i}^p(t)-U_{r,i}^p(t))
   =\overline{\Xi(t)}^{\,i}
     e\left(\frac{2^h-1}{Q-1}(2^{2rh}-2^{ih})v(t)\right),    \tag{3}
$$
where $\Xi(t)=e(2^t K/(Q+1))$ is the parity factor of
[the model](paired-intact-model.md). Indeed $x_p(t)$ is
a product of $p$ successive translates of $x_1(t)$ by $h_0$,
and all these arguments double exactly through the remote
displacements after allowing a slightly larger interior.
Also $F_p(t+2rh)=F_p(t)$ and $F_p(t+h)=\Xi(t)F_p(t)$.

Thus for $i=0$ the real term in (3) is $H_{p,r} y(t)$.
For $i=1$ the real term is between half and one times
this, with the same sign when nonzero. Write $b=\max J$.
It follows that
$$
             |y(b)|\le D_J\le 2^{8T}|y(b)| .                 \tag{4}
$$
If $y(b)=0$, (2) implies rationality, hence exact agreement
everywhere at all sufficiently large scales by the strict
gap condition. We may assume $y(b)\ne0$.

## 2. Two gains late in the interval

Fix $\tau$ with $\sigma<\tau<\alpha$.
Take starts $t$ in an interval beginning at
$b+\lceil\tau |I|\rceil$ of length $\lfloor(\alpha-\tau)|I|/2\rfloor$.
All previous estimates apply here and on enlargements by
$O(T)$. In particular
$$
             |y(t)|\ge 2^{\tau|I|-8T} D_J.                   \tag{5}
$$
For each prime take blocks of $5Nh$ consecutive starts inside
this later interval with left endpoints spaced by $Nh$.
We use the quantitative comparisons in
[the joint proof](paired-intact-joint.md#4-the-simultaneous-inequality).
Write $R=2N-1$, and let $a_{r,i}$ denote the small real term
in (3), excluding the parity factor. Its sign is constant and
$|a_{r,i}|\le 2^{1-2(R-r)h}|a_{R,i}|$. At reference zero the
last-row expansion on each block gives
$$
       C_0^{o,p}-C_0^p
        \ \ge\ \frac{|a_{R,0}|}{N\sqrt m}
        \ \ge\ \frac{|y(t)|}{N\sqrt m}
$$
on the event that the last omitted sine in the indicated sign
exceeds $m^{-1/2}$. If $\Xi=1$, the same event for both sines
has probability $1/2+o(1)$ on the counted interval of that
block by [the joint sine estimate](paired-intact-point.md#2-the-sign-of-the-last-omitted-row).
Then the gain at reference one is at least $|y(t)|/(2N\sqrt m)$.

If $\Xi\ne1$, its centered argument has magnitude between
$1/(Q+1)$ and $1/2$ and changes sign on shifting by $h$.
Apply the coupling of opposite classes modulo $2h$ in
[§§3–4 of the joint proof](paired-intact-joint.md#3-coupling-the-last-row-and-reference-tails).
It gives the indicated sine event for reference zero at both
members with probability $1/2+o(1)$ and a reference-one
gain $\gg m^{-3}/(Q+1)$ at one member outside probability
$o(1)$. Its error from replacing the reference-one phase
by the parity factor is $O(2^{-c'|I|})$ here by (3), negligible
even on this scale. This gain also exceeds $|y(t)|/(2N\sqrt m)$.

In either case, at least $1/4-o(1)$ of the starts on this
later interval have
$$
      g_p(t)\ge\frac{2^{\tau|I|-8T}}{2N\sqrt m}D_J
                      \ge 2^{\sigma|I|}D_J .
$$
Indeed the counted intervals of the blocks are disjoint
and cover all but a vanishing fraction, and
$T+\ln(Nm)=o(|I|)$. This holds for **every** admissible
prime on the contrary sequence, proving (1).

## 3. A separate lower bound for each reference at the same start

For $i=0,1$ let $\Delta_i$ be the maximum of
$\|A_{r,i}^q(t)-U_{r,i}^q(t)\|$ over all legal $q$, all rows
and all $t\in J$. In (1) the same start can be chosen to
satisfy **both** bounds
$$
 \begin{aligned}
 C_0^{o,p}(t)-C_0^p(t)&\ge\min(1/N,2^{\sigma|I|}D_J),\\
 C_1^{o,p}(t)-C_1^p(t)&\ge\min(1/N,2^{\sigma|I|}\max(D_J,\Delta_1)).
 \end{aligned}                                                 \tag{6}
$$
In particular each reference can use its own $\Delta_i$.
Again this holds for $1-o(1)$ of the individual primes.

Indeed a failure of (6) on a fixed positive proportion of
primes implies (H) on that proportion too. If $\Xi=1$,
equation (3) gives $\Delta_1\le\Delta_0\le D_J$ and §2 applies.
If $\Xi\ne1$, choose a class modulo $2h_0$ where the magnitude
$d$ of its centered argument in turns is maximal. We have
$d\ge1/3$, since otherwise the nearest integers in the
doubling orbit double exactly through a period, which would
force the zero orbit. At every start of this class in the
later interval, (3) and the uniform mean of the omissions give
$$
       C_1^{o,p}-C_1^p=\rho(1-\cos(2\pi d))+o(1)>1.25
$$
for large scales. For each $p$ take any class modulo $2h$
above this one. The [last-row sign law on that class](paired-intact-joint.md#3-coupling-the-last-row-and-reference-tails)
gives the reference-zero sine event of §2 at a proportion
$1/2+o(1)$ of its starts in the counted part of a late block.
This proves (6) at a common start.
