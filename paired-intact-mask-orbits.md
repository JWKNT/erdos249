# Signed averages over global deletions and an orbit bound

Keep the intact finite unit as the target, with all four
remote columns, both original references and frequency one.
A fixed set of divisors may be removed from the remote sum
at every occurrence. We bound the mean **signed reading**
over any sufficiently large family of these deletions.

The bound uses all consecutive advances. It is sharp among
targets whose phases double up to vanishing mean error along
the starting scan. It gives a smaller upper bound for the
exceptional family than the general complex estimate of
[Mask Entropy](paired-intact-mask-entropy.md). It still
permits the original intact unit to agree exactly with the
true omission.

## 1. Setup and theorem

Use the notation of Mask Entropy §1 with $B=\ln m$,
$\sqrt B=o(f)$, $f=o(B)$, $D=m e^f$ and
$a=4e^{-\gamma_E}/\ln2$. Thus $\mathcal D$ consists of
divisors through $D$ which are neither $P$-smooth nor
prime powers. For a subset $A\subseteq\mathcal D$ write
$Z_A$ for the removed turn at the remote pair and put
$$
      S_F(A)=\Re\mathbb E_{t,r} F(t,r)e(-Z_A(t,r)).
$$
The start and row averages here are uniform and the target
$F$ is common to the family. Assume
$$
       |F|=1,\qquad
       \mathbb E_{t,r}|F(t+1,r)-F(t,r)^2|=o(1),                \tag{1}
$$
omitting the last start in the second condition.

This includes $F=e(A_i)$, $e(U_i)$ and $e(Y_i)$ at either
reference with $Y_i=A_i-U_i$. Indeed $e(Y_i)$ satisfies
the squaring relation exactly by integrality. For $e(A_i)$
see [Fixed Prefix §6](paired-intact-fixed-prefix.md#6-adjacent-cuts-and-the-intact-reading).
The entering remote term has mean chord $o(1)$, and the
reference contribution to the error is uniformly $o(1)$.
For $e(-Z_A)$ the relation holds with error
$O(2^{-L}D^2)$ uniformly in all masks.

For $k\ge0$ let $X_1,\ldots,X_k$ be independent uniform
complex units. Define
$$
 \begin{aligned}
 C_{k,n}&=\mathbb E\max_{|z|=1}\frac1n
    \sum_{j=0}^{n-1}\Re\left[
          z^{2^j}\prod_{l=1}^k\frac{1+X_l^{2^j}}{2}\right],\\
 C_k&=\lim_{n\to\infty}C_{k,n},\qquad
 \Phi(\lambda)=e^{-\lambda}\sum_{k=0}^\infty
                        \frac{\lambda^k}{k!}C_k .
 \end{aligned}                                                    \tag{2}
$$
All limits exist and $0\le C_{k,n}-C_k\le2\pi/n$.
For $h_0>0$ fixed put $D_0=D\exp(-h_0 B/f)$ and
$\lambda=a h_0$.

**Theorem.** For every family $\mathcal H$ with
$|\mathcal D|\ln2-\ln|\mathcal H|=o(D_0)$, one has
$$
  \boxed{\displaystyle
        \mathbb E_{A\in\mathcal H} S_F(A)
                                \le \Phi(\lambda)+o(1).}          \tag{3}
$$
For the family of **all** subsets of
$E=\mathcal D\cap(D_0,D]$, the same upper bound holds
and is attained up to $o(1)$ by a sequence of targets
satisfying (1), in fact with exact squaring.
These targets need not arise from the actual totient table.

In particular consider the exceptional probability
$p_F=\Pr(S_F(A)>\delta)$ for all masks equally likely,
$0<\delta<1$. The function $\Phi$ is continuous and strictly
decreasing from one to zero. Set $c=\Phi^{-1}(\delta)/a$.
For each fixed $\eta>0$, every sequence of targets in (1)
satisfies
$$
        -\ln p_F\gg D\exp(-(c+\eta)B/f).                       \tag{4}
$$
For $0<\eta<c$ some such sequence achieves
$-\ln p_F\ll D\exp(-(c-\eta)B/f)$. Indeed apply (3) to the
exceptional family with $h_0=c+\eta$ and argue by
subsequences. In the other direction use the extremizing
targets on $E$ with $h_0=c-\eta$, where the mean exceeds
$\delta$ by fixed slack. A fixed positive fraction of this
family then works and forcing $A\subseteq E$ costs at most
$D_0\ln2$ nats.

## 2. The orbit constants

Subadditivity of $nC_{k,n}$ follows by splitting the
interval and using invariance of the $k$ uniform directions
under simultaneous squaring. Thus $C_k=\inf_n C_{k,n}$.
For the reverse approximation, in each of $l$ consecutive
blocks of length $n$ choose the maximizing direction at the
block start. Concatenate the initial $n$ binary digits of
their arguments in turns. At position $j$ in a block,
starting at $j=0$, the resulting orbit is within $2^{j-n}$
in turns of that block's optimizer. Hence
$C_{k,ln}\ge C_{k,n}-2\pi/n$. Let $l$ tend to infinity.

The constant $C_k$ is equivalently the supremum of
$2^{-k}\Re\mathbb E[z\prod_l(1+X_l)]$
over invariant joint laws for $(z,X_1,\ldots,X_k)$
under simultaneous squaring,
with the prescribed product marginal on the $X_l$.
Indeed any such law gives an upper bound on its own
objective by $C_{k,n}$. Conversely take a maximizing $z$
for each sample in (2) and average the laws of the first
$n$ iterates. Any weak limit along a subsequence is
invariant, has the required marginal and attains $C_k$.
One may use measurable approximate maximizers on a
$2^{-2n}$ grid of turns at cost $o(1)$.

In particular $C_0=1$ and
$$
    .5017852<C_1<.5018
$$
by [Haar Cap (1)](paired-intact-haar-cap.md) applied to
$z,zX_1$. The converse takes $X_1$ to be the quotient.
Also
$$
       2^{-k}\le C_k\le (2/\pi)^k,\qquad C_{k+1}\le C_k .
$$
The lower bound takes $z=1$, and the upper uses the
triangle inequality. For monotonicity split the last
factor. Both choices $z,zX_{k+1}$ in the resulting two
expectations have admissible joint laws with the first
$k$ directions. These inequalities give the stated
properties of $\Phi$, with strict decrease from
$C_1<C_0$ by differentiating the Poisson series.
In fact for $\lambda>0$,
$$
  e^{-\lambda/2}<\Phi(\lambda)
    <e^{-(1-2/\pi)\lambda}
          -\lambda e^{-\lambda}(2/\pi-.5018).
$$
The loss from one in (3) is
$(1-C_1)\lambda+O(\lambda^2)$ at small $\lambda$.
Thus even the best signed estimate from (1) and the jump
law alone leaves a strict gap from the rate $1/2$.

## 3. Joint transfer through a block

For fixed $n$ form
$$
        M_j(t,r)=\mathbb E_{A\in\mathcal H}
                e(-2^j Z_A(t,r))\quad(0\le j<n),\qquad
        L_n(M)=\max_{|z|=1}\frac1n
                      \sum_{j<n}\Re(z^{2^j} M_j).
$$
By (1), the same relation for the removed turns, and
translation of the starting scan by each $j<n$,
$$
    \mathbb E_{A\in\mathcal H}S_F(A)
     =\mathbb E_{t,r}\frac1n\sum_{j<n}
                 \Re(F(t,r)^{2^j}M_j(t,r))+o(1)
     \le\mathbb E_{t,r} L_n(M)+o(1).                            \tag{5}
$$
We claim
$$
 \mathbb E L_n(M)\le
           e^{-\lambda}\sum_{k\ge0}\frac{\lambda^k}{k!}C_{k,n}
              +o(1),                                             \tag{6}
$$
with equality up to $o(1)$ for all subsets of $E$.

As in [Mask Entropy §§3–4](paired-intact-mask-entropy.md),
replace the phases of the divisors by independent Poisson
sums of uniform turns of respective means $a/d$ for the
numbers of jumps. This gives (up to $o(1)$) the same
expectation of $L_n$, by polynomial approximation on the
$n$ unit disks. Each mixed moment needs only a fixed
number of masks with fixed integer multipliers, so the
comparison there applies. Freeze the model outside $E$.
For each mask let $u_A$ be its unit with negative sign
from this frozen part.

Now sample a Poisson number $k$ of indices in $E$, with
mean $a R(E)=\lambda+o(1)$ and probabilities proportional to
$1/d$. For fixed $k$ the incidence bits of a uniform member
of $\mathcal H$ at these indices have joint law within
$o(1)$ of independent fair bits, in mean total variation
over the indices, even jointly with $2n$ signs encoding
the real and imaginary parts of the weights $u_A^{2^j}$
as conditional expectations. Indeed the entropy calculation
of Mask Entropy §4 costs at most $2n\ln2$ extra nats.
For $\mathcal H$ all subsets of $E$ use exact independence
on distinct indices and $u_A=1$ instead. Repeats cost $o(1)$.

The resulting model in (6) therefore has, to mean error $o(1)$,
$$
          M_j=2^{-k}\left(\mathbb E_{A\in\mathcal H}u_A^{2^j}\right)
                   \prod_{l=1}^k(1+X_l^{2^j}).
$$
Pull the average over $A$ outside the maximum for an upper
bound. Now $u_A$ can be absorbed into $z$ **at every time
with one rotation**. This gives exactly the expected bound
$C_{k,n}$, with no loss in this step for all subsets of $E$.
Truncating the Poisson law and then sending the truncation
to infinity proves (6). Take $n$ arbitrarily large in (5)
to prove (3).

## 4. Attaining the bound

Use all subsets of $E$. For each fixed $n$ partition the
scan into blocks of length $n$ with at most two end pieces.
Pick the origin modulo $n$ so the average of $L_n(M)$ at
block starts (over all rows) is at least the full mean
minus $o(1)$. This follows by averaging over the origins.
At each block start choose an optimizer for each row and
supply its first $n$ binary digits in turns to that row's
sequence as in §2. Give arbitrary bits in partial blocks
and complete the sequence with zeros. At any scan point
let $F(t,r)$ be the unit with argument in turns specified
by the forward sequence of bits there. This target squares
exactly along the row.

For fixed $n$ the deleted units at advance $j<n$ are their
$2^j$-th powers at the block start up to uniform $o(1)$.
Thus the mean signed reading for this target is at least
$$
       e^{-\lambda}\sum_{k\ge0}\frac{\lambda^k}{k!}C_{k,n}
                  -2\pi/n-o(1)
$$
by (6) and the concatenation error of §2. A diagonal
choice $n\to\infty$ sufficiently slowly proves attainment.

## 5. What the original comparison would require

For any one mask, uniformly over its choice,
$$
    S_{e(U_i)}(A)=\rho e^{-aR(A)}+o(1),\qquad
    S_1(A)=e^{-aR(A)}+o(1)
$$
by Small Divisor Masks §9 and [Poisson](paired-poisson.md).
In particular for all subsets of $E$, the mean of the
latter is $e^{-\lambda/2}+o(1)$, since $R(A)$ has variance
$o(1)$ and mean $h_0/2+o(1)$ by Mask Entropy §2.

Consequently under exact agreement of $e(A_i)$ and $e(U_i)$
the exceptional probabilities in (4) must instead have
the sharp asymptotic of [Mask Entropy (1)](paired-intact-mask-entropy.md)
with
$$
   c=\frac{2}{a}\ln(\rho/\delta)\quad\text{for }F=e(A_i),
             \quad 0<\delta<\rho,
   \qquad
   c=\frac{2}{a}\ln(1/\delta)\quad\text{for }F=e(Y_i),
             \quad 0<\delta<1.
$$
This follows by the same weighted Bernoulli concentration
used there. The gap for $e(Y_i)$ between this last constant
and (4) is strict at every fixed threshold. The orbit
optimization alone cannot show that the original
arithmetic realizes any of that gap.
