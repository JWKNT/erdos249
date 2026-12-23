# A triple count for many depths without a progression theorem

Use the notation and minimal growth inequality of [Counts](counts.md).
This alternative argument uses only the sign pattern $(+,-,-)$.

For all large real $X$, there are $\gg X$ integers $K\in[X,1.1X]$
for which, simultaneously at every dyadic $M$ with $4K\le M\le2^K$,
$$
                         D_3\gg K/(\ln K)^{5/4}.               \tag{5}
$$
Only the sign pattern $(+,-,-)$ is needed. We use a common lower
precision $M_0=2^{\lfloor\log_2(4X)\rfloor}$. The key is to group
the endpoint differences before varying $K$, then use repeated
right labels to increase the number of eligible prime positions.

Take $K$ divisible by four. Fix all primes $e\equiv3\pmod4$ in
$(2.4X,2.6X]$ and let $P\asymp X/\ln X$ be their count.
Write $R_e=W_{e-K}$ and $L_e=W_{e-K-1}$ modulo $M_0$. These lie
at valid positions and are independent of $K$ since the modulus
only sees the last $\log_2 M_0$ entries of each column. Set
$$
     d_e=R_e-L_e,\qquad d_e-L_e=(e-1)/2\pmod{M_0}.
$$
The latter are distinct. Let $R,L$ be the label sets and
$t=\lfloor(\ln X)^{1/4}\rfloor$.

Here are the sieve estimates we use. Put
$G(u)=\prod_{p\mid u,\ p>2}(1-2/p)^{-1}$ for nonzero $u$,
with the product over primes. As in
[Seven signed terms, Sections 1 and 2](../../seven.md),
$G(u)\ll(\ln\ln X)^2$ for $1\le |u|\le 4X$ and
$\sum_{1\le u\le 4X}G(u)^2\ll X$. Uniformly in $K$ at most
$O(X(\ln\ln X)^2/(\ln X)^2)=o(P/t)$ endpoints have $a_{e-K}$
or $a_{e-K-1}$ odd, by the prime-pair upper sieve there. The
same proof applies to this interval of primes.

For $K$ uniform among the specified multiples of four, mark $g$
when $g-K$ is prime, which also makes it $3\bmod4$. Each $g$
has marking probability $\gg1/\ln X$ by the prime number theorem
in fixed progressions. Any distinct $g,g'$ are jointly marked with
probability $O((\ln\ln X)^2/(\ln X)^2)$. The same bound holds
for the joint event that $g$ is marked and $a_{f-K-1}$ is odd,
even when $f=g$. Indeed in the second case $f-K-1$ is even,
and except for $O(\sqrt X\ln X)$ prime-power exceptions it must
be twice a prime. Apply the same prime-pair upper sieve to
$u=(f-K-1)/2$ and $2u+g-f+1$, with $g-f+1\ne0$. For two
marks the shift is $g-g'\ne0$. Finally the total mark count
$Z$ has $\mathbb E Z^2\ll (P/\ln X)^2$, by the pointwise
upper bound $Z\ll XG(K)/(\ln X)^2$ and the sum of squares above.

Fix a sufficiently small absolute $c>0$. If at **every** $K$
at least $c P/t$ differences $R_e-L_f$ occur on pairs of even
current entries, adjoining an arbitrary positive odd prime anchor
already gives (5). Otherwise fix one exceptional $K_0$ and discard
from the endpoint set every $e$ with either current entry odd at
$K_0$. Retain $P-o(P/t)$ endpoints and use $R,L$ from this
retained set henceforth. Then
$$
                       |R-L|<c P/t.                           \tag{6}
$$
All labels still exist when varying $K$, and the marking
estimates above continue to apply to individual endpoints.
The mixed pairs at the first branch use different positions
since $e-K$ and $f-K-1$ have opposite parity.

Group the retained endpoints by equal $R_e$. The number lying
in groups of size less than $t^2$ is at most $2|R-L|t$.
Indeed order the distinct right labels by decreasing multiplicity.
The $j$-th multiplicity is at most $|R-L|^2/j^2$ by the
minimal growth argument of [Counts, Section 1](counts.md#1-a-graph-estimate), now using $R_e-2L_e$
and $C=-L$. Sum the minimum of this bound and $t^2$.
By (6), choosing $c$ sufficiently small leaves at least $P/2$
endpoints in large groups. Split each large group into blocks of
size $t^2$, discarding the remainder. At least $P/4$ endpoints
remain. Write $U_f$ for the block of $f$.

Group these endpoints afresh by equal $d_f$, splitting each group
into sets $F$ of size $t$ and dropping the remainder.
There are at most $|R-L|$ original difference classes, so at
least $P/4-t|R-L|\gg P$ endpoints are used. The blocks $U_f$
are left intact, including any positions dropped in this last
step. Within $F$ the $R_f$ are distinct, since equality of both
$d_f$ and $R_f$ would give equal $L_f$ and equal $(f-1)/2$.
Thus $V_F=\bigcup_{f\in F} U_f$ has exactly $t^3$ endpoints.
Each endpoint occurs in at most $t^2$ sets $V_F$, since its
original block contains only $t^2$ possible indices $f$.

Count marked incidences $(F,g)$ with $g\in V_F$ and write $Y$
for their number. The marking bounds imply
$$
         \mathbb E Y\gg P t^2/\ln X,\qquad
         \mathbb E Y^2\le t^4\mathbb E Z^2
                     \ll(P t^2/\ln X)^2 .
$$
Hence $Y\gg Pt^2/\ln X$ for a positive proportion of $K$ by
Cauchy–Schwarz. The expected number of unordered pairs of marks
in a common $V_F$ is
$$
      \ll (P/t)t^6(\ln\ln X)^2/(\ln X)^2
         =o(Pt^2/\ln X).
$$
For each marked incidence let $f\in F$ be the unique member
with $g\in U_f$. The expected number where $a_{f-K-1}$ is odd
is $O(Pt^2(\ln\ln X)^2/(\ln X)^2)=o(Pt^2/\ln X)$.
By Markov's inequality a positive proportion of $K$ therefore
have $\gg Pt^2/\ln X$ distinct $F$ with a mark $g$ and
$a_{f-K-1}$ even.

For all $e\in F\setminus\{f\}$ with $a_{e-K-1}$ even, use
$$
           R_g-L_f-L_e=d_f-L_e=(e-1)/2\pmod{M_0}.
$$
The positive position is an odd prime and the two negative
positions are distinct even integers. Across all these $F$ one
loses at most $o(P/t)$ endpoints to the last evenness condition.
The number of distinct residues is consequently
$\gg Pt^3/\ln X\asymp P/t$, proving (5) because $M_0\mid M$.
