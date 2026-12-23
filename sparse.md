# A complete modular packing from a sparse set of columns

Let $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
 W(n)=\sum_{l=1}^K 2^{K-l}a_{n+l}.
$$
Fix $0<a<b$ and take columns $W(n)$ with $aK\le n\le bK$.
A signed group and its initial value are
$$
 G=\sum_{n\in E}\epsilon_n W(n),\qquad
 F_0(G)=\sum_{n\in E}\epsilon_n a_n,\qquad \epsilon_n\in\{-1,1\}.
$$
We use groups with pairwise disjoint supports $E$. Their binary
subset sums become ordinary subset sums of the underlying
columns after one common translation. Indeed, add the sum of
all columns with negative signs, so that for each group we
take either its positive or its negative positions.

**Theorem.** For any fixed $A>0$, put
$h=\lceil\log_2(AK)\rceil$, $M=2^h$.
For all sufficiently large $K$ there are $h$ disjoint signed
groups $G_0,\ldots,G_{h-1}$, each using a bounded number of
columns, with
$$
 G_i\equiv 2^i\pmod M .
 \tag{1}
$$
Consequently their binary sums cover each residue modulo $M$
exactly once, and are distinct modulo $2^K$. In fact **any**
prescribed list of $o(K/\ln K)$ residues can be realized by
disjoint groups of bounded size, even after forbidding any
$o(K/\ln K)$ column positions in advance. For each target one can
independently prescribe the parity of $F_0(G)$ as well. Constants
may depend on $a,b,A$.

With at most **three** columns per group, one still has
$\log_2 K-2\log_2\log_2 K-O(1)$ groups with distinct binary
sums modulo $M$. Some of the groups may be single columns.
With **only single columns**, one has at least
$\tfrac12\log_2 K-\tfrac32\log_2\log_2 K-O(1)$ columns
with distinct binary sums modulo $M$.

If $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational, then the number
$m$ of disjoint signed groups of any fixed bounded size whose
binary sums are distinct modulo $2^K$ satisfies
$$
 m\le \log_2 K+\tfrac12\log_2\log_2 K+O(1).
 \tag{2}
$$
The result therefore reaches the leading logarithmic scale in
this sparse version of [the packing problem](packing.md).
It does not establish injectivity beyond the rational bound.

## 1. Prime endpoints and a pivot

Choose $I_K=[uK,(u+c)K]$ with $1+a<u<u+c<1+b$ and
$0<c<\min(A,1)$. Use primes $p\in I_K$ for which both column
indices $p-K-1,p-K$ are allowed. The pairs are disjoint since
these primes are odd. There are $\asymp K/\ln K$ such primes by
the [prime number theorem in fixed progressions, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html),
even after removing pairs that meet a forbidden position.
Set $L_p=W(p-K-1)$ and $R_p=W(p-K)$. Subtracting consecutive
windows gives
$$
 R_p-2L_p=a_p-2^K a_{p-K}\equiv (p-1)/2\pmod{2^K}.
 \tag{3}
$$
It also holds modulo $M$ for large $K$. The $a_p$ are distinct
modulo $M$ by the length of the interval.

We adapt the [binary pivot argument for Erdős problem 963](https://erdosproblems.ai/wiki/theory/number_theory/L22_near_logarithmic_dissociated_subset)
to residues. Among $s\ge4$ distinct residues modulo $2^h$ we
can select at least $\log_2 s-\log_2\log_2 s-O(1)$ whose binary
sums are distinct modulo $2^h$.

To see this, split by successive bits from least significant upward,
keeping the larger class whenever a split is nontrivial. After $r$
nontrivial splits at least $s/2^r$ residues remain, so there are
at least $m=\lfloor\log_2 s\rfloor$ splits before reaching a
singleton $p_*$. Pick a companion $b_i$ from the discarded side
at each of the first $m$ splits. Each $b_i$ first differs from
$p_*$ at the bit used for its split. Thus the $v_2(b_i-p_*)$ are
distinct and smaller than $h$.

Use representatives in $[0,2^h)$. If $p_*\ne0$, discard the
companions with $v_2(b_i-p_*)$ between $v_2(p_*)$ and
$v_2(p_*)+\lfloor\log_2 m\rfloor$ inclusive. This loses at most
$1+\lfloor\log_2 m\rfloor$ companions. A collision of binary
sums on the remaining companions would give
$$
 \sum_i\epsilon_i(b_i-p_*)\equiv-p_*\sum_i\epsilon_i\pmod{2^h}
$$
with $\epsilon_i\in\{-1,0,1\}$ not all zero. The left side has
valuation equal to the smallest active valuation, hence below $h$.
The right side is either zero modulo $2^h$ or has valuation in
the discarded range since $|\sum_i\epsilon_i|\le m$. Neither
case is possible. If $p_*=0$, discard nothing and apply the
same argument with zero right side.

If the number of distinct residues $L_p\bmod M$ is at least
half the number of primes, apply the pivot method directly.
Otherwise pair up primes within each class of equal $L_p$
values, leaving at most one
unused per class. This gives $\gg K/\ln K$ disjoint pairs
$(p,p')$. Each furnishes the signed triple
$$
 R_p-L_p-L_{p'}\equiv a_p\pmod M.
$$
Now apply the pivot method to these distinct residues. This proves
the three-column version. For the single-column bound, (3)
forces at least $\gg\sqrt{K/\ln K}$ distinct residues among
all the $L_p,R_p$, since an ordered pair determines $a_p$.
The pivot method gives the assertion.

## 2. Replacing the repeated column by distinct columns

Partition all but $O(\sqrt M)$ primes of Section 1 into blocks
of size two or four as follows. Remove two with equal $L_p$
modulo $M$ whenever possible. Once the remaining $L_p$ are
distinct, two different unordered pairs with the same sum
must be disjoint. Remove all four primes whenever such a
collision exists. When this stops the number $s$ left
satisfies $\binom s2\le M$.

Every prime $p$ in a removed block now has an expression for
$a_p\bmod M$ using at most five signed columns of its block.
For size two use the triple above. For size four orient the
equality as $L_p+L_q=L_r+L_s\bmod M$ and take
$$
 R_p-L_p+L_q-L_r-L_s .
$$
This is (3) with only one copy of each column. Expressions
using different blocks have disjoint supports.

## 3. A bounded sum of prime differences

Let $\mathcal P$ be the available primes from the removed blocks,
possibly omitting $o(K/\ln K)$ more primes by deleting entire
blocks. We show that each residue modulo $M$ is a sum of
$k$ differences $a_p-a_{p'}$ using $2k$ different blocks, for a
fixed sufficiently large integer $k$. This avoids any assumption
on the distribution of primes in progressions with modulus $M$.

Let $\mu$ be the probability distribution of $a_p\bmod M$ for
uniform $p\in\mathcal P$ and define
$$
 \widehat\mu(t)=\mathbb E_{p\in\mathcal P}
     \exp(2\pi i t a_p/M),\qquad t\in\mathbb Z/M\mathbb Z .
$$
We first prove the bounded fourth moment
$$
 \sum_{t\bmod M}|\widehat\mu(t)|^4\ll1.
 \tag{4}
$$
For any $0<|d|\ll K$, we have
$$
 \#\{p,p'\in I_K\text{ prime}:p-p'=2d\}
 \ll \frac K{(\ln K)^2} F(d),\qquad
 F(d)=\prod_{\ell\mid d,\ \ell>2}(1-2/\ell)^{-1},
 \tag{5}
$$
where the product is over primes. To see this use
[the elementary sieve proof](odd-valuations.md#11-a-sieve-in-one-progression)
with $Q=1$, sieving $p'$ against the two classes $0,-2d$ at each odd prime
$\ell\le K^\alpha$ not dividing $d$, for a sufficiently small fixed
$\alpha>0$. Its mean-logarithm bound uses only
$\sum_{\ell\le K^\alpha}2\ln\ell/\ell\ll\alpha\ln K$
for large $K$. Counting residues in $I_K$ instead of $(K,2K]$
only reduces the interval length in the main term and leaves
the same $O(1)$ error per residue class.
The resulting product over all odd primes up to $K^\alpha$ is
$O(1/\ln^2 K)$ by $1-2/\ell\le(1-1/\ell)^2$ and the harmonic
series lower bound on the inverse Euler product. Omitting
divisors of $d$ costs at most $F(d)$. The sieve error $O(K^{0.06})$
is negligible.

Since
$\sum_{1\le d\le CK}F(d)^2\ll_C K$
by expansion over squarefree divisors with convergent majorant
$\prod_{\ell>2}(1+((1-2/\ell)^{-2}-1)/\ell)$, the sum over
$d\ne0$ of squared pair counts is $O(K^3/(\ln K)^4)$.
The zero difference adds at most $O(K^2)$.
The differences $a_p-a_{p'}$ lie in an interval of length at most
$cK<M$, so no distinct differences merge on reduction.
Dividing by $|\mathcal P|^4$ and multiplying by $M$ proves (4)
by orthogonality.

There exists $\rho<1$ independent of $K$ such that
$$
 \max_{t\ne0}|\widehat\mu(t)|\le\rho.
 \tag{6}
$$
Indeed for the distribution $\nu$ of $a_p-a_{p'}$ using independent
primes in $\mathcal P$, (4) gives $\sum_z\nu(z)^2\le C_0/M$.
Write $\|x\|$ for the distance to the nearest integer. If the
character $t$ has order $D$, then for $0<\eta<1/2$
$$
 \Pr_{z\sim\nu}(\|tz/M\|\le\eta)
    \le\sqrt{C_0(2\eta+1/D)}
$$
by Cauchy–Schwarz and counting residues. Choose first $\eta$
sufficiently small, then $D_0$ large enough that the bound is
below $1/2$ for $D\ge D_0$. Since
$|\widehat\mu(t)|^2=\mathbb E_{z\sim\nu}\cos(2\pi tz/M)$,
this gives a fixed gap from one. For $1<D<D_0$, $D$ is a
fixed power of two among finitely many choices. All residues of
$a_p\bmod D$ are asymptotically equidistributed by the prime
number theorem modulo $2D$, as the odd classes are all reduced.
The discarded $o(K/\ln K)$ primes do not affect this.
This proves (6).

Choose $k\ge3$ large enough that the sum of
$|\widehat\mu(t)|^{2k}$ for $t\ne0$ is below $1/2$, using
(4) and (6). For independent choices of $2k$ primes the sum
of $k$ differences hits each target with probability at least
$1/(2M)$ by Fourier inversion. Two specified choices belong to
the same block with probability at most $4/|\mathcal P|$.
Conditional on both choices, the remaining $2k-2$ terms hit the
required residual with probability $O(1/M)$ by (4) and Fourier
inversion, regardless of the signs. A union bound over the
pairs therefore loses $o(1/M)$. This proves the claim with
distinct blocks. Delete the used blocks and repeat for each new
target. The estimates are uniform while only $o(K/\ln K)$ primes
have been lost, so each group uses at most $10k$ positions.
This proves (1).

## 4. Prescribing the initial parity

We can require both $a_{p-K-1}$ and $a_{p-K}$ to be even at a
cost of $o(K/\ln K)$ prime endpoints. In fact the Euler product
shows that for $n\ge3$, $a_n$ is odd precisely when $n=4$ or
$n=r^e,2r^e$ with $r$ a prime congruent to $3\bmod 4$ and
$e\ge1$. Powers with $e\ge2$ cost $O(\sqrt K\ln K)$ endpoints.
For $D=K$ or $K+1$, the number of primes $p\in I_K$ with
$p-D$ prime or twice a prime is
$$
 \ll K F(D)/(\ln K)^2 .
$$
Indeed, use the sieve from (5) excluding $0,D$ at odd primes
$\ell\le K^\alpha$ with $\ell\nmid D$. Both $p$ and the prime
factor of $p-D$ under consideration are $\gg K$.
For the divisors $\ell\le\ln K$,
the product in $F(D)$ is $O((\ln\ln K)^2)$ by the prime number
theorem with partial summation. The larger prime divisors have
reciprocal sum $O(1/\ln\ln K)$ since there are at most
$\ln D/\ln\ln K$ of them. Thus $F(D)=o(\ln K)$ as needed.

After these deletions all the groups from Sections 1–3 have
even $F_0$. To prescribe parities for the list of residues in
the theorem, first reserve one distinct allowed prime column
$n\equiv3\bmod4$ for each odd target parity. There are enough by
the prime number theorem in fixed progressions. Forbid the
reserved positions in the construction, subtract $W(n)$ from
each corresponding target, then add the reserved column back
to its group with positive sign. This costs at most one extra
column per group.

## 5. The rational obstruction and the remaining gap

Write $s_n=\sum_{r\ge1}2^{-r}a_{n+r}$, so
$W(n)=2^K s_n-s_{n+K}$. If $S$ is rational with odd denominator
part $q$, then $q s_n$ is integral for all large $n$, by
subtracting the finite prefix from $2^{n-1}qS$. Thus
$$
 qW(n)\equiv-q s_{n+K}\pmod{2^K},\qquad
 0<q s_{n+K}\le q(n+K+2)/2 .
$$
Each bounded-size signed group gives an integer representative
of magnitude $O_q(K)$ after multiplication by $q$. A uniform
random subset of $m$ groups has an ordinary integer sum of
variance $O_q(mK^2)$ in these representatives. If all binary
sums are distinct modulo $2^K$, the ordinary sums are distinct
since $q$ is odd. At least half lie in an interval of length
$O_q(K\sqrt m)$ by Chebyshev's inequality. Hence
$2^m\ll_q K\sqrt m$, which gives $m=O(\ln K)$ and then (2).

The construction proves injectivity already modulo a quantity
of order $K$. It uses the recurrence (3) and prime values of
the totient. It does not show that further binary choices can be
distinguished using the higher bits of the same columns.
