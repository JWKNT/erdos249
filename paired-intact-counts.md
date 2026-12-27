# Counting gains at two different sizes

Fix the legal gap $G$ and the [original test](paired-disjoint.md)
at frequency one. Keep $M=m^3$, $h_0=2\Pi$, $T=NMh_0$,
$h=ph_0$ as in [the power count](paired-intact-power.md).
Write $g_p(t)=\min_i(C_i^{o,p}(t)-C_i^p(t))$.

**Theorem.** On the full scan, one of the following holds for
a proportion $1-o(1)$ of the individual legal primes.

* More than $X^{.0835}$ starts have $g_p(t)>1/N$.
* More than $X^{.944}$ starts have $0\le g_p(t)<1/N$. These
  comparisons can be taken strict if $S$ is irrational.

The choice of alternative is common to that proportion. More
precisely, the maximum of the two prime proportions tends to
one. The starts may depend on the prime. In the second case there
is a relative lower bound on the two gains given below. It
can vanish under exact agreement, which remains possible.

More generally set $\lambda=.2-.1/\ln2$. For every fixed
$0<d<\lambda/2$ and $\nu>0$ the exponents in the two counts
can be taken to be
$$
                  \lambda+d-\nu,\qquad 1-2d-\nu .              \tag{1}
$$
In particular, for any fixed $\nu>0$ one can use $\lambda$
and $1-\nu$ respectively by taking $d$ sufficiently small and
using a smaller loss in (1).

## 1. Local statement and setup

Take any interval $I$ of $m^4T$ starts. As in the power
count, let $\Delta_i$ be the largest circular discrepancy
for reference $i$ on the middle half of $I$, over every
row and every admissible prime. Call a start successful
at $p$ if $g_p(t)<1/N$ and it satisfies both inequalities
$$
          C_i^{o,p}(t)-C_i^p(t)
           \ge\min(2^{-h},2^{|I|/8}\Delta_i),\quad i=0,1.      \tag{2}
$$
On this $I$, one of the two counts holds for a proportion
$1-o(1)$ of legal primes.
$$
       \#\{t:g_p(t)>1/N\}\ge X^d
   \quad\text{or}\quad
       \#\{t:\text{successful at }p\}\ge T X^{-2d-\nu/2}.             \tag{3}
$$

Suppose along a sequence that a fixed positive proportion of
primes fail the first test and a possibly different positive
proportion fail the second. On the first family, call pairs
with $g_p>1/N$ exceptional. Their total number is at most $2M X^d$. Choose
a fixed $\delta>0$ small enough that
$$
    6\delta<\nu/2,\qquad 2d+8\delta<\lambda,\qquad
    d+5\delta<.028.
$$
Apply [the sparse estimate](paired-intact-sparse.md) on the
middle $39/40$ of $I$, using the first family. It gives
the common model and two distinct primes $q_1,q_2$ with at
most $X^d m^{O(1)}$ times when $|1-x_{q_i}|>.1$.

This count extends to every legal $p$ on the middle $19/20$.
Indeed write $p=a q_1+b q_2$ with $|a|+|b|\le C M$ by
Bézout and reduction modulo $q_2$. Telescope $x_p(t)$ into
that many translated factors $x_{q_i}$ or their inverses.
All translations have size $O(M^2 h_0)=o(T)$. If $|1-x_p(t)|>.1$
then some factor has chord greater than $.1/(CM)$, hence
chord above $.1$ within $O(\ln M)$ further unit shifts by
exact doubling. Taking the union over the factors and shifts
gives at most $X^{d+\delta}$ such times.

On the **second** family use the [imaginary-part estimate](paired-intact-simultaneous.md#1-a-nearly-real-remote-omission-on-most-steps)
with a sufficiently small fixed $c>0$. We retain a positive
proportion of primes failing the second test, now with
(1)–(2) of the power count holding with $X^{d+\delta}$
in place of $X^{.02781}$.

If none of the retained primes has such a large error in
the middle $9/10$, §5 of the power count applies. It gives
exponentially small residuals for all steps and (2) on
$\gg T$ starts for each prime. Here the reference-zero gain
is exponentially small in $|I|$, so $g_p<1/N$. To see the count explicitly,
use just one of the indicated late blocks. For trivial
parity, the joint sine event there gives $\gg Nh$ starts
and $Nh\ge T$. For nontrivial parity
use the opposite-class coupling in
[§2 of the relative proof](paired-intact-relative.md#2-two-gains-late-in-the-interval)
on **all** its classes. The second gain there is
$\gg m^{-3}/(2^{h_0}+1)>2^{-h}$, enough for (2).
The first gain satisfies the relative bound from the same
late block since $.15>1/8$ and $T=o(|I|)$. This contradicts
failure of (3), including when the common error vanishes.

## 2. Disjoint ranges of starts from a large error

We can thus fix a retained $p$ and $y$ in the middle $9/10$
with $|1-x_p(y)|>.1$. Use the construction of §§1–2 of the
power count, now with $D_0=\lfloor h/4\rfloor$ and the same
$H=\lfloor X^{.11}\rfloor$. We keep many intervals at both stages.

Take $z=y-4kH$ for $0\le k\le D_0/(4H)$ integral.
Discard a choice if some $z+ih-s$, $i\in\mathbb Z$,
$0\le s\le3H$, is an error counted in the middle $19/20$.
The intervals of excluded residues for different $k$ are
disjoint modulo $h$, since $D_0+3H<h$. Thus at most
$X^{d+\delta}=o(h/H)$ choices are lost. For each remaining
$z$ use exactly the angles and marking threshold
$2^{-D_0}X^{-5}$ of the power count. We have
$$
       |\alpha_0|\gg 2^{-D_0},\qquad
       \#\{\text{marks in both lists}\}\le X^{d+2\delta},
$$
since the forward intervals of length $D_0+10m$ have
bounded overlap and the scale is sufficiently large.

As $j$ runs through $[N,2N)$, remove marked sources and
split at changes of the marked remote list. Partition each
remaining segment into full $\mathcal J$ intervals of length
$\lfloor N X^{-.06}\rfloor$. The total number of removed
indices and leftover indices is
$O(X^{d+2\delta}(1+NX^{-.06}))=o(N)$. Use every full interval.
On each, keep the symbols $F(s),W(s)$ of the power count
and put
$$
                   V(s)=\Im(F(s)\overline{W(s)}).
$$
If an integer $s\in[H,2H]$ satisfies
$$
                      V(s)>X^{-d-4\delta},                    \tag{4}
$$
then for $\gg|\mathcal J|$ choices of $j$ in this interval,
$t=z-2jh-s$ satisfies $2^{-h}<g_p(t)<1/N$. This is the argument
for (4)–(5) in the power count, with $X^{-d-4\delta}$ as
the tolerance. Indeed the normalized sliding error is
$O(X^{-.06+d+2\delta})=o(X^{-d-4\delta})$. The two sign
prescriptions give gains
$$
      \gg \frac{2^{-D_0-2H}}N X^{-d-4\delta}>2^{-h}.
$$
Here $2H=o(h)$ and $h/\ln X\to\infty$. For reference zero
the parity factor is one, so (5) of the power count bounds
that gain in modulus by $O(2^{-H}X^{d+2\delta}/N)<1/N$. No scarcity assumption
on the number of gains at this smaller threshold is used
to get this implication.

## 3. Counting offsets by the conditional mean

Apply the signed prime choice in §4 of the power count
with $Q=X^{d+3\delta}$ and $q\in[Q,2Q]$ prime. The same
chosen first slot and sign work throughout the band for the
given $z,\mathcal J$. After the exclusions
$O(m X^{d+2\delta})$ there are $\gg Q/\ln X$ primes left.
For **each** of them the conditional mean of $V$ on the
prescribed class of $s$ modulo $q$ is at least $c_0Y/(BQ)$
for some fixed $c_0>0$, where $Y=X2^{-L}$.

To check uniformity, keep the slot and prime cutoffs and
stopping exponent of §3 there. The estimates (7)–(9) there
give a replacement error $X^{-\lambda+o(1)}$ per summand.
Indeed the rounding cost after summation is at most
$X^{.028-.11+.0125+o(1)}$, the stopped terms cost
$X^{-.0585+o(1)}$ apart from rounding, and freezing costs
$X^{-\lambda+o(1)}$. Thus the total error in the signed
conditional mean, including the terms unaffected by the
prescription, is
$$
       \ll X^{d+2\delta}(Y/Q^2+X^{-\lambda+o(1)})
                        =o(Y/(BQ)).
$$

Since $|V|\le X^{d+2\delta}$ and the right side of (4)
is $o(Y/(BQ))$, on each prescribed class at least
$$
      \gg\frac Hq\,\frac{Y}{BQ X^{d+2\delta}}
$$
offsets satisfy (4). Each $s$ is in a bounded number of
these classes. In fact each such prime divides the same
positive integer $z_{i_*}-s+u_*h+L+1\ll X$, with the indices
from the signed prime choice fixed before varying the prime.
This bounds the multiplicity by $O_d(1)$. Summing over the
primes yields at least
$$
      \gg_d \frac{H Y}{B(\ln X)Q X^{d+2\delta}}
                   \gg H X^{-2d-5\delta}
$$
distinct offsets, using $Y\asymp m\exp(\sqrt B/4)$.

The resulting starts $z-2jh-s$ are distinct across the
choices of $z,s,j$. Indeed $z-s$ determines $z,s$ and
varies over a range shorter than $h$. Each $j$ belongs to
only one selected interval for that $z$. Summing the count
over all the intervals $\mathcal J$ and all retained choices
of $z$ gives
$$
           \gg (h/H)\,N H X^{-2d-5\delta}
                \ge T X^{-2d-\nu/2}
$$
successes for all sufficiently large scales. This contradicts
the assumed failure at that prime and proves (3).

## 4. The whole scan

There are $X^{\lambda+o(1)}$ disjoint full intervals of
length $m^4T$ in the scan, up to a last fragment. Classify
each by which count in (3) has the larger prime proportion,
breaking ties arbitrarily. Keep a most frequent class. By
uniformity in (3), averaging failures on these intervals
shows that a proportion $1-o(1)$ of primes satisfy the chosen
count on at least a third of all full intervals. Adding it
gives (1), using $T=X^{1-\lambda+o(1)}$. The discrepancy
in (2) is computed separately on each contributing interval.
For the numerical exponents take $d=.0278$ and $\nu=.00002$.
Since $\lambda=.05573049\ldots$, both claimed exponents
are strictly below the respective exponents in (1).
