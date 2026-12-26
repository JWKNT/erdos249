# A low digit of the actual divisor sums across an exact zero block

Use the [reciprocal block](paired-reciprocal-block.md) on the original
odd pair. Its zeros hold separately for the actual proper-divisor
function $V$ and the totient $\varphi$. Here we show that **the
current sums have different valuations** at many starts. The
argument only uses divisors and congruences, with no primality
requirement on the large inputs.

## 1. Result

Write $m$ for the bit length of $X$, $B=\ln m$, $P_0=m/10$, and
take $C=\lfloor c m/(1000 B^{3/2}\sqrt{\ln B})\rfloor$ with a
sufficiently small fixed $c>0$. At every sufficiently large $X$
there is a strict pair with the original odd pairing,
$$
 m^3<G\le X\exp(-c m/\sqrt{B\ln B}),\qquad
 \#\{q\in(m/20,m/10]: q\mid G,\ q\text{ prime}\}\ll B^{10}.
$$
This follows by the [prime exclusions on short gaps](paired-block-constant.md#1-choices-of-gap-and-translations)
and [the short gap supply](paired-reciprocal.md#2-geometry-and-short-strict-gaps).
The exclusions are made before matching. The same count of
distinct gaps after matching allows the removal of $G\le m^3$.

There are weights $z_{i,l}$ of absolute value at most $C^2$,
positive integer slopes $s_i$, an integer $a\in[1,\log_2(5C^4)]$
and $d\gg C$ with the following properties. For $f=\varphi,V$ set
$$
 A^f_j(n)=\sum_{i,l}z_{i,l}f(s_i n+l+j),\qquad
 F^f_j(n)=A^f_j(n+G)-A^f_j(n).
$$
For every positive integer $n$ one has
$$
 A^\varphi_j(n)=A^V_j(n)=0\quad(1\le j\le d),
 \qquad 2^{a+1}\mid A^\varphi_0(n),\qquad 2^a\mid A^V_0(n).
                                                               \tag{1}
$$
On an interval of $X^{1-o(1)}$ parameters, a proportion at least
$\exp(-O(C/\ln B))$ satisfies
$$
                   F^V_0(n)\equiv 2^a\bmod 2^{a+1}.             \tag{2}
$$
The shifts of $s_iG$ telescope into copies of the original gap,
with the original signs at each comparison and every start in
$[2.58X,2.60X]$. A second construction gives $a=1$ and ternary
coefficients with $d\gg C/(\ln C)^2$.

These statements concern the gap difference before the extra
progression differences. The extra differences in the intact
cosine test remove precisely the part used here.

## 2. A common coefficient vector

Use $M,I,U$ and the integer weights from
[Sections 2–5 of the block construction](paired-reciprocal-block.md#2-a-small-product-set),
after shifting to the left endpoint of the zero block. Temporarily
allow an arbitrary additional positive integer factor $w$ and put
$s_i=wM/i$. Multiplying the parameter by $w$ preserves the
identities. For the current row put
$$
    b_v=\sum_{il=v}z_{i,l}\varphi(l),\qquad
    u_v(n)=(wM/v)n+1 .
$$
All $l$ are in $[C,3C]$. Every $v$ used divides $M$, with $M/v$
divisible by all primes through $5C$. By construction the vector
$b$ is nonzero, has even entries and has height at most $5C^4$.
Take $a$ to be the minimum two-adic valuation of its nonzero entries.
By multiplicativity and [the proper-divisor identity](paired-reciprocal-block.md#64-the-actual-proper-divisor-sums),
$$
 A^\varphi_0(n)=\sum_v b_v\varphi(u_v(n)),\qquad
 A^V_0(n)=\sum_v b_v\big(u_v(n)F_{P_0}(u_v(n))-\varphi(u_v(n))\big),
$$
where $F_{P_0}(u)=\prod_{q\le P_0,\ q\mid u}(1-1/q)$ over primes.
Each $u_v(n)>2$ is odd. Its totient is even, and
$u_v(n)F_{P_0}(u_v(n))$ is odd precisely if no prime through
$P_0$ divides $u_v(n)$. This proves (1). With
$E=\{v:b_v/2^a\text{ odd}\}$ the digit in (2) is
$$
 \frac{F^V_0(n)}{2^a}
 \equiv
 \sum_{\sigma=0,1}\sum_{v\in E}
    \prod_{5C<q\le P_0}\mathbf1_{q\nmid u_v(n+\sigma G)}
                    \pmod 2,                                  \tag{3}
$$
again with $q$ prime. We have $1\le|E|\le\exp(O(C/\ln C))$ and
$\max E\le 5Ce^{100C}$.

## 3. Isolating a single label

Choose $v_*\in E$. Take a set $\mathcal Q$ of
$k=\lceil K C/(B\ln B)\rceil$ primes in $(m/20,m/10]$ not
dividing $G$, where $K$ is a sufficiently large constant.
Their product $Q$ can be made to satisfy
$$
        v\not\equiv v_*\pmod Q\quad(v\in E\setminus\{v_*\}).
$$
Indeed the pool has $\gg m/B$ primes. At most $O(C/B)$ of them
divide any given nonzero $v-v_*$ by its size. Sampling without
replacement, the probability of a collision is at most
$(O(C/m))^k\le B^{-k}$ for each such $v$, so the union bound
suffices. We have $\ln Q\asymp K C/\ln B$.

All selected primes exceed $5C$, hence are coprime to $M$ and
every $v$ in use. Choose $1\le w\le Q$ coprime to $Q$ so that
for each $v\in E$ at least one $q\in\mathcal Q$ satisfies
$$
                v+wMG\not\equiv 0,v_*\pmod q.                  \tag{4}
$$
Indeed for $w$ uniform among units, a given $v$ fails with
probability at most $\prod_{q\in\mathcal Q}2/(q-1)=Q^{-1+o(1)}$.
The union bound again suffices.

At each selected $q$ give $n$ the two possible residues
$0,-v_*/(wM)$. Fix all the residues at the remaining primes in (3)
so that $u_{v_*}(n)$ is coprime to them. Sum the right hand side
of (3) over the $2^k$ choices, modulo two. Each
product over the selected primes factors in this sum. Its factor
at $q$ is one exactly when the unique forbidden residue is one
of the two choices. For $\sigma=1$ the forbidden residue is
$-(v+wMG)/(wM)$, so (4) kills every such product. For $\sigma=0$
the forbidden residue is $-v/(wM)$ and cannot vanish. Thus a
surviving term must have $v\equiv v_*\bmod Q$, forcing $v=v_*$
by construction. The sum over choices is therefore one. At
least one residue modulo $Q$ gives (2) for each permitted choice
of the remaining residues.

Over the remaining primes at most $o(1)$ of residue tuples
are excluded, since $\sum_{5C<q\le P_0}1/q=o(1)$ by Mertens'
theorem and $\ln C\sim\ln m$. A prime dividing $w$ excludes
nothing. Use the interval
$$
               2.588 UX\le wMn\le2.592 UX .
$$
Its length is $X^{1-o(1)}$ since $\ln(wM)=O(C\ln C)=o(m)$.
The product of all primes used in (3) is at most
$X^{.1/\ln2+o(1)}$, so complete periods give a proportion at least
$(1-o(1))/Q$ satisfying (2). Also $\ln w=O(C/\ln B)$ is absorbed
in the [location estimates](paired-reciprocal-block.md#6-locations-and-current-values),
since $wMG=o(X)$ with the same exponential margin up to constants.
The same argument with $\mathcal Q$ and (4) fixes no residue at
the other primes until after $w$ has been chosen.

## 4. Prescribing the first digit after division by two

Keep $M,I$ as in Section 2. Restrict $l$ to primes congruent to
three modulo four in $(2C,3C)$. There are $\sim C/(2\ln C)$ such
primes. As in [the integer equations](paired-reciprocal-block.md#3-integer-equations-for-every-product)
record for every binary coefficient array the values
$$
          \sum_{i(l+j)=v} z_{i,l}\varphi(l+j)
                       \qquad (1\le j\le d)
$$
at every product $v$, with $d=\lfloor c' C/(\ln C)^2\rfloor$.
There are $O(d|I|)$ coordinates of size at most $5C^2$, so for
small enough $c'>0$ the number of records is smaller than the
number of arrays. Subtract two with the same record.

Let $p$ be the least occupied starting prime of this nonzero
ternary difference. Then $p<l+j<2p$ at every occupied column
and every $1\le j\le d$. Thus the zero equations separate according
to $v_p(i)=v_p(v)$. Retain one level $v_p(i)=e$ at which some
coefficient at $p$ is nonzero, setting all other coefficients to
zero. At the current offset the product $ip$ of such a term has
valuation $e+1$ at $p$ and cannot equal any $i'l$ from a different
starting prime. Its coefficient is therefore $\pm(p-1)$, of
valuation one at two. This gives $a=1$, with the previous proof
applying unchanged. In particular $M$ retains its full $p$-part.

## 5. Scope of the digit

In the ternary construction one can keep the geometric-weighted
finite labels ending anywhere in the zero block. For $0\le j\le d$ put
$$
       L^f_j(n)=\sum_{h=0}^{m-1}2^h F^f_{j-h}(n).
$$
At negative offsets use the original input formula, whose
arguments are still large. For $f=\varphi$ every entry is even.
For $f=V$ all entries are even except for a possible summand
$\varphi(2)=1$ when the argument is twice an integer with no
prime factor through $P_0$. At offset $-1$ the arguments are
$2\bmod4$, and $l-1>2$ has an odd prime factor through $P_0$
which divides every such argument for this $l$ because $M/i$
contains that prime. Consequently $F^V_{-1}(n)$ is even.
From (1) and (2) with $a=1$ we get
$$
                  v_2(L^V_j(n))=j+1,\qquad
                  2^{j+2}\mid L^\varphi_j(n)
                  \quad(0\le j\le d).
$$
This holds also modulo $2^m$.

The sum $L^V_j+L^\varphi_j$, which is also their difference
modulo $2^{j+2}$, comes entirely from $V(x)+\varphi(x)=xF_{P_0}(x)-\chi(x)$, affine on each
progression modulo the product of the primes through $P_0$.
The extra two progression differences in the
[intact comparison](paired-block-interpolation.md#1-statements)
annihilate it. In particular these digit estimates do not give
a separation of the intact comparison from its omitted phase.

## 6. Finite verification

The [integer check](experiments/paired_reciprocal_digit.py) uses
$l=7,11$ with $i=12,8$ respectively and signs $+1,-1$. There
is one zero offset since $12\cdot8=8\cdot12$ and
$\varphi(8)=\varphi(12)$. With $G=12$ and $P_0=19$ the digit
in (2) is present at 1,790 of 4,199 residues. The check enumerates
proper divisors directly, tests all 12 admissible residue squares
for (3) and verifies the full length-190 labels at 13 starts.
These parameters test the identities separately from the asymptotic
gap and location requirements.
