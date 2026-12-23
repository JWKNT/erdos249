# Placing the prime in the short interval

In the [three-position criterion](three-growth.md) one can require
the growth estimate at **all but** $O_B(X/(\ln X)^B)$ depths
$K\in[X,1.05X]$ along the unbounded sequence of scales, for every
fixed $B>0$. Here are the exponents for this version. The first
sign is the prime, all other current entries are even, and
$D(K)=\lceil K^\alpha\rceil+\lceil\log_2(K\ln\ln K)\rceil$.

| Signs | Condition | Lower bound on the number of outputs for all $D(K)\le m\le K$ under irrationality |
|---|---|---|
| $+,+,-$ | $\alpha>6/25$ | $K^{1+(25\alpha-6)/13-o(1)}$ |
| $+,+,+$ | $\alpha>8/33$ | $K^{1+(33\alpha-8)/17-o(1)}$ |
| $+,-,-$ | $\alpha>8/33$ | $K^{1+(33\alpha-8)/17-o(1)}$ |

As before take $\alpha<1$. For $+,-,-$ the
[earlier bound](three-growth.md) still has the better threshold
$6/25$ on a smaller set of depths. The rational upper bound
$O_S(K)$ is unchanged, so each row is an equivalent test.

## 1. The short interval

At a separated scale $X$ take $H=\lceil X^\alpha\rceil$,
$I=[\lfloor2.2X\rfloor,\lfloor2.2X\rfloor+H-1]$ and $J=[2.4X,2.7X]$
as in [the expansion argument](three-growth.md#1-expansion-by-the-separated-positions).
Use the first half of $I$ for the positive prime. At all but the
claimed number of depths there are $\gg H/\ln X$ endpoints $i$
in this half with $i-K$ prime $3\bmod4$. Indeed apply
[Koukoulopoulos, *Primes in short arithmetic progressions*, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3)
with $x=2X$, $Q=4$, $h=\lfloor H/2\rfloor$ and initial point
$\lfloor2.2X\rfloor-K-1$. These initial points are distinct
integers between $1$ and $x$. The required inequality
$16\le h/x^{1/15+\epsilon}$ holds for any fixed sufficiently
small $\epsilon>0$. The weighted prime lower bound for modulus
four gives the count by division by $\ln(3X)$.

If a second term in $I$ is needed, take it from the other half
with $4\mid i-K$. This gives $\gg H$ choices with even half-totient
since $\varphi(4m)$ is divisible by four for $m>1$.
For these restricted choices the [expansion estimate](three-growth.md#1-expansion-by-the-separated-positions)
still gives, for $j=1,2$ slots in $I$,
$$
                   |T+U_j|\ge |T|H^jX^{-o(1)}
$$
whenever $1\le |T|\le X^2$. Indeed with
$l=\lfloor\sqrt{\ln\ln X}\rfloor$ there are at least
$(c H/(l\ln X))^{jl}$ distinct outputs in $lU_j$, by the same
binary uniqueness and tail bound. The logarithmic factor is
absorbed after taking $l$th roots.

## 2. Both long-interval terms can be even

At the given depth discard every $i\in J$ with $a_{i-K}$ odd.
There are only $O(X/\ln X)$ such endpoints since they require
a prime power or twice a prime power. Let $A$ be the remaining
set of labels at precision $D(X)$ and put $R=|A|$.
The [weighted graph estimate](neighbor-energy.md#4-what-this-gives-for-the-columns)
allows these deletions, even though they depend on $K$.

Write $c=12$ if the two auxiliary signs differ and $c=16$ if
they agree. Using both auxiliary positions in $J$ gives at least
$X^{1+c/2-o(1)}/R^c$ distinct pair outputs, by applying the
difference estimate or the sum estimate respectively. Negating
the entire sumset does not change its size. Distinct positions
cost at most a constant factor as in
[the original pair argument](joint-edges.md#4-sums-and-the-odd-pairing).
Adding the short prime gives at least
$H X^{1+c/2-o(1)}/R^c$ outputs. Using just one auxiliary position
in $J$ and the other in $I$ gives at least $RH^2X^{-o(1)}$.
Taking the geometric mean with weights $1/(c+1)$ and $c/(c+1)$
proves the table. Within a scale the exceptional set depends only
on the supply of short-interval primes. Higher precision keeps
all of the distinct outputs.

## 3. Two positions and the Liouville alternative

For $t=1$ in [the targeted-scale alternative](targeted-scales.md),
the first outcome can likewise require all but $O_B(X/(\ln X)^B)$
depths, with the same parameters in both outcomes. Here the
prime is in $I$ and the sole auxiliary entry in $J$ can have
either sign. Apply Section 1 with $H=\lfloor X^{1/2-\eta}\rfloor$.

One extra check is needed since the prime tuple in the long
interval might supply fewer than $X/\ln X$ centers. At the scale
selected by that argument, fix the $P\gg X/(\ln X)^k$ centers
before choosing $K$. For each of the offsets $-1,0,1$, at all
but $O_B(X/(\ln X)^B)$ depths, fewer than $P/6$ of the shifted
current entries are odd. Indeed higher prime powers and their
doubles cost $O(\sqrt X\ln X)$ deterministically. For primes
and twice primes use [the simultaneous sieve, equation (2)](exceptional-depths.md#1-simultaneous-marks)
with $N=P$, $T=P/7$. Its base is $O((\ln\ln X)^4/\ln X)$.
The underlying primes are at least $X/10$ in this range.
Consequently at least half the centers retain all three labels
on even positions. The projection proof of the label bound still
gives $X^{1/2+\kappa}$ values with the same slack in $\kappa$,
since a fixed factor in the sample size is harmless.

At the separated scales of that proof use its fixed $s$ and
the marked positions in $I$. The $s$-fold sumset contains
$\gg_s(H/\ln X)^s$ outputs, because the separation there tests
all differences of such binary patterns. The lower bound becomes
$$
      \gg_s (X^{1/2+\kappa})^{1-1/s} H/\ln X
           \ \ge\ K^{1+\eta}
$$
by $\eta=\kappa/8$, $s\ge8/\kappa$. This proves the strengthened
first outcome. It leaves the possible Liouville approximations
in the second outcome untouched.
