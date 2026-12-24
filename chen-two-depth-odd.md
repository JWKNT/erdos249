# An odd rounding at two depths with the same unit signs

For one strict return, observe the tail difference at two translated
depths. We can require the prefix differences to have the **same
parity** and a sum or difference of the observations to approach an
odd integer. Existence at unbounded scales is equivalent to
irrationality. The parity of the individual prefixes may be odd.
This does not prove the single-depth test at the end of
[the common-depth experiment](chen-one-depth.md#the-full-sample-at-the-same-depth).

The point of the second observation is to handle the case in which
all near-half-integer differences occur precisely at a change of the
half-totient parity. Such a change can cancel a sought odd rounding
in a single observation, as in the
[marker example](chen-markers.md#2-a-genuine-obstruction-for-the-translation-argument).

## 1. Pairs and anchors

Use the [bracket construction](chen-bracket.md#1-pairs-with-a-second-rounding-condition)
and its notation
$$
 L=\ln X,\quad B=\ln L,\quad D=\sqrt{B\ln B},\quad
 H=\lfloor X\exp(-cL/D)\rfloor,\qquad b_X=\lceil 2.5X\rceil .
$$
For $a_i=\varphi(i)/2$, define $P_2=0$, $P_i=2P_{i-1}+a_i$ for
$i\ge3$ and $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$. For one pair
$b_X\le v<n\le b_X+H$, write
$$
 g=n-v,\qquad
 P(t)=P_{n+t-1}-P_{v+t-1},\quad T(t)=T_{n+t}-T_{v+t},
 \quad Z(t)=P(t)+T(t).
$$
Then $Z(t+1)=2Z(t)$ exactly.

Fix $0<\tau<2/3$ and $\epsilon=2^{-\tau B}$. At every sufficiently
large integer scale we can choose $X^{1-o(1)}$ disjoint strict
pairs with the full conclusions of the bracket construction at
$\beta=\tau$ and with three anchors
$$
          \|T(t)\|\le\epsilon\qquad (t=0,4H,8H).              \tag{1}
$$
Here $\|\cdot\|$ denotes distance to an integer. The strict return
is at $t=0$, with $2a_n+a_{n+1}=2a_v+a_{v+1}$, $a_n\ne a_v$,
and three visible levels $m,r,m+2$ with $r<m$. Each pair has even
gap, $P(0)$ even and $T(0)$ within $\epsilon$ of an even integer.

Indeed take fixed $\alpha,\gamma>0$ so small that
$\gamma+\alpha+3\tau<2$. Use the matching argument for (2) there
with its parameter $\lambda=2\tau$. Instead of one extra coordinate,
use the two coordinates
$$
       \lfloor 4\epsilon^{-1}\{T_{i+4H}\}\rfloor,\qquad
       \lfloor 4\epsilon^{-1}\{T_{i+8H}\}\rfloor
$$
at each center $i$. Their combined cost is $O(2^{2\tau B})$,
which is all that enters the key and bad-pair comparisons there.
The two new roundings have accuracy $\epsilon$ each. This is the
only change to that construction. We can truncate the coordinates
as there, keeping a margin in (1).

## 2. Test

Choose two distinct shifts $-7H\le t<t'\le8H$ and a sign
$\sigma\in\{-1,1\}$. Ask for
$$
     P(t)\equiv P(t')\pmod2,\qquad
     \operatorname{dist}\big(T(t)+\sigma T(t'),2\mathbb Z+1\big)
                                        \le 4\epsilon .          \tag{2}
$$
Only the single half-totient preceding each tail is needed for
the parity check. For each pair the fixed positions
$+(n-1-K),-(v-1-K)$ have odd current pairing at $\gg X/\ln X$
choices of $K$ and are legal at all the compared depths $K+t$,
by the bracket construction. We use unit coefficients at both
depths. The combination in (2) is a comparison between observations.
It need not be an odd current pairing if interpreted as the sum
of two rows at a common depth.

If $S=\sum_{i\ge1}\varphi(i)2^{-i}$ is irrational then, at
unbounded $X$, **every** pair just constructed passes (2)
at **every** integer scale in $[X,X+H_X]$, with the parameters
of that scale. Conversely one success at each of unbounded
scales forces irrationality. Indeed, under rationality with
odd denominator part $q$,
$$
       qZ(t)=q(2^{n+t-2}-2^{v+t-2})(S-3/4)\in 2\mathbb Z
$$
throughout these windows eventually. Equal prefix parities
give $q(T(t)+\sigma T(t'))\in2\mathbb Z$, excluding (2).

## 3. Handling an isolated peak

Call a shift $j\in[-7H,8H-1]$ a peak if
$$
                   \operatorname{dist}(T(j),\mathbb Z+1/2)
                                                   \le\epsilon .
$$
We show that even one peak suffices for (2) on any of our pairs.
Under irrationality, the
[earlier half-integer test](chen-bracket.md#2-the-exact-tests)
supplies one for every pair on the asserted runs of scales.
Its proof uses only the original rounding condition, the size
of the gap and the common interval of centers.

If there are at least three peaks, choose two with equal prefix
parities. For any two half-integers, exactly one of their sum
and difference is odd. Using this sign gives (2) with error at
most $2\epsilon$.

Now suppose there are only one or two peaks. Among the three
disjoint integer intervals
$$
              [b-H,b-1]\quad (b=0,4H,8H)
$$
some interval has none. Starting at its anchor $b$, we have
$\|Z(b)\|\le\epsilon$. Whenever $Z(j+1)$ is within $\epsilon$
of an integer, that integer must be even if $j$ in the interval
is not a peak. Otherwise $Z(j)=Z(j+1)/2$ is within
$\epsilon/2$ of a half-integer. Iterating gives
$$
          \operatorname{dist}(Z(j),2\mathbb Z)\le\epsilon
                               \qquad(b-H<j\le b).              \tag{3}
$$

Both parities of $P(j)$ occur many times in (3), uniformly in
the gap. For even parity, the odd half-totients above four
occur only at $p^a$ or $2p^a$ with $p=3\bmod4$, so the upper
sieve and the elementary count of higher powers leave
$H-O(H/L)$ choices. For odd parity choose $v+j-1=p$ prime
$3\bmod4$. This gives $\gg H/L$ choices by the
[short-interval prime count](short-prime-groups.md#1-result),
partitioning into intervals of length $\asymp X^{3/4}$.
Since $g$ is positive and even, $p+g$ is odd. The two-prime
upper sieve on $p,p+g$ costs
$$
        O\left(\frac{H}{L^2}
                \prod_{\ell\mid 2g,\ \ell\ {\rm prime}}
                         (1-1/\ell)^{-1}\right)
                  \ll HB/L^2=o(H/L)
$$
by Mertens and $g\ll X$. This is the same
[translated-prime estimate](pair-split.md#4-obtaining-the-odd-pairing)
on an interval of length $H=X^{1-o(1)}$. The higher powers
cost $O(\sqrt X\ln X)=o(H/L)$. Thus we can make $a_{p+g}$
even, as required.

Finally take any peak $i$. Then $Z(i+1)$ is within $2\epsilon$
of an odd integer. In (3) choose $j\ne i+1$ with
$P(j)\equiv P(i+1)\bmod2$. Subtracting the two measurements
cancels the prefix parity and leaves $T(i+1)-T(j)$ within
$3\epsilon$ of an odd integer. This proves (2), even if the
marker at the peak made the single later rounding even.

All measurements can use the first
$\lceil\log_2 X\rceil+\lceil\tau B\rceil+10$ terms per tail.
The total error in a signed combination is below $\epsilon$
by the omitted-tail bound $(i+d+1)2^{-d-1}$ after $d$ terms at
site $i$. The slack between $3\epsilon$ and $4\epsilon$ suffices.

## 4. Applying the correction to a physical cycle

One can also require a successful comparison (2) on a link of
[the cycle of strict returns](chen-odd-chain.md) whenever
its integer $D$ is nonzero. Use $\epsilon=1/F$ here, with
$F=\lfloor B^{1/4}\rfloor$. The two depths are between the
closing depth $K_0$ and the depth $K_i$ of the chosen later
link. The physical positions and odd pairing are unchanged.

Indeed put $H_1=\lfloor.015X\rfloor$. In the full collision
key of the [signed gap estimate](chen-gap-residues.md)
adjoin the two coordinates
$$
             \lfloor4F\{T_{n-jH_1}\}\rfloor,\qquad j=1,2.
$$
This compares the same physical link at its own depth minus
$jH_1$. Keep the original coordinate for rounding at the
strict depth to a nonzero even integer. These keys still
depend on the individual center alone. Their total count
is $O(F^3 X/G)$ with $F^3\le B$. All of Sections 1–5
of the cycle proof apply with the counting parameter $F^3$
and approximation tolerance $1/F$. To spell this out,
Cauchy–Schwarz leaves $\gg E_0/F^3$ ordered matches.
Use the close-prime deletion with separation
$\delta_2Y/(F^3)^2$ and the same sieve majorant before
all tail tests, now dominating the probability after a
factor $O(F^3)$. The moment and residue estimates are
unchanged at that counting parameter. The positive matrix
argument still uses independent uniform draws within
one key. The closing group of Section 6 has more than
enough members and its own tolerance is smaller than $1/F$.

By (7) of that proof, if $D\ne0$ then some later edge
has a peak in $[K_0,K_i-1]$ at tolerance $1/F$.
Each of the three consecutive length-$H_1$ intervals ending
just before $K_i,K_i-H_1,K_i-2H_1$ lies in this range,
because $K_i-K_0\ge .07X$. At their anchors the distance
to an integer is at most $1/F$. The proof of Section 3,
using $H_1$ in the counts of prime translates, gives (2)
on that edge. The test by the cycle integer remains
equivalent to irrationality since the only needed change
in (7)–(8) there is that the individual errors are bounded
by $1/F\to0$. This is a statement about two observations
of the same link. A single odd rounding with even prefix
difference at unbounded scales has yet to be proved.
