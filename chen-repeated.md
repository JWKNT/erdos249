# Shorter prescribed intervals and repeated gaps

Replace the classical zero-free region for small conductors by
Vinogradov–Korobov in [the interval proof](chen-interval.md).
This lets us use the smaller slot count of
[the short-gap construction](chen-short.md#1-a-larger-pool-of-primes)
in **every** interval on the corresponding scale. We keep
arbitrary fixed logarithmic savings in both the real and binary
coordinates. A count of the lines at fixed gap gives many
translates with the same gap.

## 1. Result

Use $L=\ln X$, $B=\ln L$, $S_0=\sqrt{B\ln B}$ and
$P,A,T,W,m,r$ of [the rounding proof](chen-rounding.md#1-one-pair).
Fix positive $\gamma,\alpha,\beta,u,w$ with
$\gamma+\alpha+\beta<2$. Put
$$
 R_0=\lfloor2B-B^{4/5}\rfloor,\qquad
 R=R_0+\lceil u B/\ln2\rceil,\qquad h=\lfloor\alpha B\rfloor.
$$
There are fixed $c,\rho>0$. For all sufficiently large $X$,
each interval $I\subset[2.4X,2.7X]$ of length
$$
                     H=\lfloor X e^{-cL/S_0}\rfloor
$$
contains a collection of at least $H\exp(-O(B\ln B))$
disjoint pairs $n>v$ with
$$
 \begin{gathered}
 W(n)=W(v),\quad A\ne0,\quad m>R,\quad r\le R-\gamma B,\\
 v_2(P_{n-1})=v_2(P_{v-1})=(2+o(1))B,\quad
   4\mid n-v,\qquad
 \max(n-v,|A|,m+2)\ll X e^{-3cL/S_0},\\
 \tfrac14 X L^{-u-w-4}<|T|\le X L^{-w},\qquad
     |T-J|\le 2^{-\beta B}\quad\text{for some }
                          J\in 2^h\mathbb Z\setminus\{0\}.
 \end{gathered}
$$
Thus the levels are visible and equal to $m,r,m+2$, and
each pair has odd current pairing at $\gg X/L$ legal depths.

There are at least $X^\rho$ distinct gaps in the collection,
**each** attained by at least $\exp(cL/S_0)$ pairs. In
particular they are literal translates of a single two-site
pattern per gap. The interval and the gaps may depend on $X$.
The conclusion does not assert any violation of the rational
prediction for $J$.

## 2. The small-conductor input

Take $\delta_0=H/X$, so $\delta_0^{-1}=X^{o(1)}$.
Use the same box (1), bad conductors and exclusions as in
[Section 2 of the interval proof](chen-interval.md#2-a-prime-estimate-at-the-shorter-length).
The only change needed in that section is the exclusion of
bad $f\le L^{500}$. In fact we can exclude all their
nonexceptional zeros in the stipulated strip up to height
$X^{.01}$. For $2\le f\le L^{500}$,
[Thorner–Zaman, equation (2.4)](https://arxiv.org/pdf/2108.10878#page=5)
gives at that height, apart from the possible exceptional real
zero,
$$
  1-\Re\rho\gg\frac1{\ln f+L^{2/3}B^{1/3}}\gg L^{-2/3}B^{-1/3}
                                        >1000B/L
$$
eventually, with the final inequality holding also after
multiplication by the fixed zero-free constant. Use the zeta
factor at modulus two for conductor one. An exceptional zero
is excluded by the same Siegel bound $1-\Re\rho\gg L^{-1/2}$.
The box height $\delta_0^{-1}L^{1000}$ is below $X^{.01}$
eventually. The density estimate still gives only $L^{O(1)}$
bad conductors. The remainder of (2)–(3), including the factor
$\delta_0$ in the Mellin bound, uses only that the inverse
relative length costs $X^{o(1)}$ against fixed power savings.

Consequently [the short interval Chen estimate](chen-interval.md#3-the-short-interval-chen-count)
applies with this $H$. In particular the small-conductor sum
is taken after fixing the product of the first two prime
factors in the switched terms. The number of interior boxes
of relative mesh $\delta_0 L^{-25}$ for the large-conductor
terms is still $X^{o(1)}$. The same fixed small upper bounds
on the two multiplier exponents and the same positive margin
in the linear sieve suffice.

## 3. Supply and collisions

Choose $\nu$ sufficiently large that
$$
       \zeta(2)\nu^2> 2+u+w+(\alpha+\beta)\ln2 .
$$
Set $s=\lfloor\nu S_0\rfloor$ and
$R_*=X^{\epsilon_0/s}$. Use exactly the second choice of
[the slot-prime construction](chen-short.md#1-a-larger-pool-of-primes)
with the prime exclusions from Section 2. After fixing that
hierarchy of constants take $0<c<\epsilon_0/(5\nu)$.
In particular $Xs/R_*\ll Xe^{-4cL/S_0}=o(H)$.
With $G$ and $\mathfrak P$ the common divisor and reciprocal
mass of that construction, its (2) gives
$$
 \mathfrak P\ge\exp(-O(B\ln B)),\qquad
 \ln(G\mathfrak P/L^2)\ge(\zeta(2)\nu^2-2-o(1))B .
$$
Indeed $2\ln s\sim\ln B$, and
$s\ln^2 s+s\ln B+s^2/\ln^2 s=o(B)$.

[The shortened count](chen-interval.md#4-the-shortened-collision-count)
therefore gives $\gg M=H\mathfrak P/L^2$ centers of one
type in $I$ with the same individual valuation band, and
the same bound (5) for collisions. To check uniformity,
$R_*>X^{1/B^6}$ still holds, the image of $W$ has length
$O(H)$ by $Xs/R_*=o(H)$, and all short progression and
short line deletions have the original fixed exponent margins
since $H=X^{1-o(1)}$. The determinant and exceptional-line
arguments in [Sections 3–5 of the short-gap proof](chen-short.md#3-the-length-and-determinant-estimates)
already include this exact choice of $s$. In particular we
may exclude the lines with identical fixed tuples and those
with $t=t'$ at negligible cost. Here $t$ is the third
auxiliary prime in the prime type, or the smaller remaining
prime factor in the semiprime type. Both exceptional costs
have fixed power savings, also relative to the off-diagonal
lower bound below.

As in [Section 5 of the interval proof](chen-interval.md#5-matching-and-visibility),
group by the center residue modulo four and the
[four-coordinate key](chen-rounding.md#3-adding-the-fractional-condition-to-the-match),
using $L^w$ for the real scale factor. The number of keys is
$O(N)$ with
$$
       N=(H/G)2^{R-R_0}L^w2^{h+\beta B}.
$$
We have $M/N\to\infty$ by the choice of $\nu$. Thus every fixed
positive fraction of the sample supplies $\gg M^2/N$
off-diagonal matches. The two deletions with
$(k,\lambda)=(\lfloor R-\gamma B-s\rfloor,wB)$ and
$(0,(u+w+4)B)$ respectively cost, relative to this bound,
$$
  \ll 2^{R-R_0+h+\beta B}\exp(O(\sqrt B))
       \big(2^{-k}+\exp(-(u+4)B)\big)=o(1).
$$
The exponent in base two of the first contribution is
$(\gamma+\alpha+\beta-2+o(1))B$ since $s=o(B)$.
Take a maximal matching, giving $\gg M$ disjoint pairs.
Equality of individual prefix valuations follows because
$R>2B+B^{4/5}$ eventually. The approximations for $W(n)/n$
and $a_n/W(n)$ give $n-v,|A|\ll Xs/R_*$.
The [visibility argument](chen-precision.md#4-visibility-and-odd-pairing)
on intervals of length $Xe^{-3cL/S_0}$ costs $O(B)$
deletions per interval from the logarithm of the ratio
of real bounds. This is $o(M)$ in total. It also gives
the odd pairing as before.

## 4. Counting at a fixed gap

In the [progression notation](chen-variable.md#2-a-uniform-collision-bound)
write $u_*=dZ_*$, $b_*=D\prod_{i\le j}(z_i-1)$,
$H_*=(2Cu_*+cb_*)t-cb_*$ for the coefficients on a line,
and use primes on symbols for the other side. In the common
variable $2W/G$ the slope of $n$ is $cu_*t/H_*$, with reciprocal
$$
           2C/c+(b_*/u_*)(1-1/t).
$$
Its reduced denominator contains $t$ because this prime
exceeds $c,u_*,b_*$. The other reciprocal has denominator
dividing $c'u_*'t'$, coprime to $t$ because $t\ne t'$
and $t$ exceeds the earlier factors on both sides.
Thus $n-v$ is nonconstant on the line. A specified gap has
at most one point on any retained line.

The number of lines is at most $X^{1-2\delta+O(\epsilon_3)}$
as in [the original line count](chen-short.md#3-the-length-and-determinant-estimates),
where $\delta>0$ is the fixed saving from the nearly balanced
semiprime deletion. Take $\epsilon_3$ sufficiently small to
bound this by $X^{1-\delta}$. Discard all gaps represented
fewer than $e^{cL/S_0}$ times. Their total number of pairs is
$O(Xe^{-3cL/S_0})=o(M)$ by the gap bound $O(Xs/R_*)$.
Each remaining gap occurs at most $X^{1-\delta}$ times, so
at least $X^{\delta/2}$ gaps remain for large $X$. This
proves the last assertion.

The same counting allows an extra choice from
$\exp(o(L/S_0))$ colors per pair, retaining a single color
at each gap and still obtaining the stated multiplicities
and number of gaps, using the spare factor $e^{cL/S_0}$
in the light-gap deletion.

For example, use $b=\lfloor cL/(10S_0)\rfloor$ and color an
edge by $P\bmod2^b$ and $\lfloor2^b(T\bmod 2^b)\rfloor$,
taking real remainders in $[0,2^b)$. The $2^{3b}$ possible
colors also fit the same argument since $3b\ln2<cL/S_0$.
Thus for at least $X^\rho$ gaps we may choose
$\ge e^{cL/S_0}$ disjoint translates such that **every
difference of two of them** has $W=0$, prefix divisible by
$2^b$ and real tail within $2^{-b}$ of $2^b\mathbb Z$.
These four-site comparisons do not assert a nonzero increment,
a strict drop or a nonzero rounding discrepancy. The two
constituent edges are individually strict.
