# A common odd position through the successive divisions

In the [descent through powers of three](chen-vertical.md#1-an-array-of-visible-drops),
the top return and all the lower drops can use **exactly scaled
physical positions**. In fact the positive position can be fixed
in advance for every pair in the sample. There is no need to find
simultaneous prime values at several translates.

## 1. Choosing the positions

Retain the notation there. Thus $n+1=3^A b$, $v+1=3^A b'$,
$b\equiv b'\not\equiv0\bmod3$ and $g=n-v>0$. Put
$$
 X=2\cdot3^{s-1},\qquad U=3^s,\qquad V=U-g.
$$
We are using an unbounded sequence of scales. For any
$1\le A\le\tau B^2/\ln B$ as in that proof, $s>A+1$ eventually.
Use $+1$ at $U$ and $-1$ at $V$ at depth $K_*=n-1-U$.
For the lower rows $0\le i<A$ set
$$
 q_i=3^{A-i},\qquad U_i=U/q_i,\quad V_i=V/q_i,\qquad
 K_i=(K_*+2)/q_i-1.
$$
Then $U_i+K_i+1=x_i=3^i b$ and $V_i+K_i+1=y_i=3^i b'$.
Both positions are integers divisible by three, even at $i=0$.
They are odd because $g$ is even in the construction.

In particular $a_{U_i}=3^{s-A+i-1}$ is odd. As $g=o(X)$,
$U_i/3<V_i<U_i$, so $V_i$ has a prime factor other than
three. Thus $a_{V_i}$ is even by multiplicativity.
The same argument works at $U,V$ and proves the odd current
pairing throughout. Both physical half-totients increase by
the exact factor three from one row to the next, including the
last step to the original positions.

For $X_i=X/q_i$ both positions are $(1.5+o(1))X_i$ and the
depth is in $[.98X_i,1.02X_i]$. The analogous bounds hold at
the top scale. Thus at every required depth $D$, both positions
are in $[D+3,2D+2]$, with room for $O(B)$ further steps
in either direction. Each level asserted in the descent is
$o(X_i)$ on its own scale, so the
[finite prefix identity](two-unit-return.md#6-returning-to-the-two-columns)
makes the levels visible. The exact recovery after two steps
is at the top. On the lower rows the proof gives a strict
drop followed by one-bit increases.

## 2. Simultaneous rounding and a test on a single row

This part works at every large integer scale using the individual
odd positions from the descent, and also with the positions of
Section 1 at its indicated scales. Let $F=\lfloor B\rfloor$.
Choose any set $\mathcal I$ of at most $cB/\ln B$ rows from
$*,0,\ldots,A-1$, for a sufficiently small constant $c>0$.
We can require at the same time
$$
  \lfloor\sqrt B\rfloor!\mid b-b',\qquad
  |E_i-J_i|\le1/F,\quad J_i\in 2\mathbb Z\setminus\{0\}
                                        \quad(i\in\mathcal I). \tag{1}
$$
Indeed use a tag consisting of the residue of $b$ modulo
$\lfloor\sqrt B\rfloor!$ and a bin of width $1/(2F)$ for each
$T_{x_i}$ modulo two. For finite tags one may use just
$\lceil2\log_2 X\rceil$ terms of each tail. The discarded part is
$O(1/X)$, so equal bins give (1), and the real lower bound of
the descent excludes zero. The number of tags has logarithm at most
$O(\sqrt B\ln B)+|\mathcal I|\ln(4F)$, within the allowance in
[the matching proof](chen-vertical.md#5-simultaneous-matching-and-visibility).
In particular one can use **all** the indicated rows when
$A+1\le cB/\ln B$.

Here is a sufficient condition for irrationality. At unbounded
scales obtain even one of these rounded rows with
$$
                         t=v_2(J_i)<R_0.                         \tag{2}
$$
Indeed the entering prefix difference $P=P_{x_i-1}-P_{y_i-1}$
is a multiple of $2^{R_0}$. The identity
$$
       P+E_i=(2^{x_i-2}-2^{y_i-2})(S-3/4)
$$
would put $P+E_i$ in $2^{R_0}\mathbb Z$ eventually under
rationality. To see this, the period of two modulo the odd part
of the denominator divides the factorial in (1) eventually.
The earlier power of two absorbs the entire dyadic denominator
and $2^{R_0}$. Thus $E_i=J_i$ and (2) is impossible.

Concretely, at depth $K_i-t$ on the same two positions the
earlier prefix difference is even. This follows because the
[individual predecessor conditions](chen-vertical.md#2-modifying-the-supply)
include the half-totients at offsets $-1$ through $-R_0$.
The earlier sum of prefix and tail is $(P+E_i)/2^t$, within
$2^{-t}/F$ of an odd integer. Subtracting the even prefix
leaves an odd rounding for the earlier tail itself.
We have no proof of (2) at unbounded scales.

## 3. Two finite checks

Use $n=213044417$, $v=212755733$, $U=3^{17}$ and $A=7$.
Then $b=97414$, $b'=97282$, $g=132\cdot3^7$.
The two primes at the top give first increment $144342$.
The bottom increment is $-198$, so $-3^6(-198)=144342$.

| Row | Larger center | Smaller center | Depth | Increment | Levels |
|---:|---:|---:|---:|---:|:---|
| Top | 213044417 | 212755733 | 83904253 | 144342 | 10, 2, 12 |
| 6 | 71014806 | 70918578 | 27968084 | −96228 | 4, 3 |
| 5 | 23671602 | 23639526 | 9322694 | −32076 | 4, 3 |
| 4 | 7890534 | 7879842 | 3107564 | −10692 | 4, 3 |
| 3 | 2630178 | 2626614 | 1035854 | −3564 | 4, 3 |
| 2 | 876726 | 875538 | 345284 | −1188 | 6, 3 |
| 1 | 292242 | 291846 | 115094 | −396 | 4, 3 |
| 0 | 97414 | 97282 | 38364 | −198 | 7, 2 |

A separate pair $n=77962913$, $v=72527543$, $U=3^{16}$
and $A=2$ gives three even roundings within $1/19$.
In each row $v_2(J_i)$ falls below the observed prefix valuation.
The earlier measurements have even prefix differences and
the following odd roundings.

| Row | Levels | $J_i$ | Steps back | Earlier rounding | Error below |
|---:|:---|---:|---:|---:|---:|
| Top | 6, 3, 8 | 606852 | 2 | 1650401 | $1/379$ |
| 1 | 5, 4 | 522758 | 1 | 703063 | $1/772$ |
| 0 | 4, 3 | 272324 | 2 | 69429 | $1/76$ |

These examples illustrate the exact relations at finite indices.
They were selected by search. The
[verifier](experiments/adjacent/returns/vertical.py) uses trial
division, the last 64 bits of each prefix and 112 terms of each
tail with an explicit remainder bound. Run
`python3 -B experiments/adjacent/returns/vertical.py` from the repository root.
