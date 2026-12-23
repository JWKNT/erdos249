# All three lifts in bounded clusters of totient transitions

Put $a_j=\varphi(j)/2$ for $j\ge3$. For fixed integers $q\ge1$
odd and $s\ge0$, consider integer states satisfying
$$
 C_j=2C_{j-1}+\epsilon q a_j\pmod{q3^{s+1}},
 \qquad \epsilon\in\{-1,1\}.
 \tag{1}
$$
The initial state is arbitrary. We use clusters of prime values
to force all three lifts of one lower residue. In particular
the result allows $3\mid q$.

**Theorem.** Fix $q,s$ as above, a positive integer $r$ and a
prescribed positive spacing multiple $g$. Choose $c=2$ for $s=0$
or $c=3^{s+1}$ for $s>0$. At $s=0$ one can also take $c=1$ or
$c=3$. Write $u=3^{-s}\varphi(c)/2\bmod3$, a unit, with division
by two interpreted modulo three. There are fixed constants
$D,k$ such that, for all sufficiently large $X$, at least
$\gg X/(\ln X)^k$ disjoint intervals of length $D$ in $[2X,4X]$
have these properties.

* There is a list of active positions $m_1<\cdots<m_b$, $b\ge3r$,
  each of the form $m_i=cQ_i$ with $Q_i$ odd, squarefree and
  $Q_i\equiv-1\pmod3$. The gaps are multiples of $g$ and
  $a_{m_i}\equiv u3^s\pmod{3^{s+1}}$. At least $3r$ of the
  $Q_i$ are prime. All positions between successive active
  positions have $3^{s+1}\mid a_j$.
* Every trajectory (1) has the exact progression
  $$
       C_{m_{i+1}}-C_{m_i}
           \equiv \epsilon q u3^s\pmod{q3^{s+1}} .
       \tag{2}
  $$
  Thus a common class modulo $q3^s$ occurs in all three lifts
  modulo $q3^{s+1}$, each at least $r$ times at active positions.
  Equivalently $\lfloor C_{m_i}/q\rfloor$ attains all three
  lifts modulo $3^{s+1}$ of a common class modulo $3^s$.
  For $c>1$ all these positions are composite.

For $s=0$, $c=2$, $q=1$ this forces each specified value
$0,1,2\bmod3$ at positions of the same current value
$a_{m_i}\equiv2\bmod3$. In particular this holds for the
integer binary prefix $\sum_{j=3}^m2^{m-j}a_j$. Section 3 gives
the same conclusion for a fixed moving window, uniformly over
its length from a sufficiently large constant through $X$.

For $c=1$ some active positions in the list might be composite.
The proof guarantees many prime positions and does not prescribe
which of the three lifts occurs there. At least one lift occurs
at least $r$ times on primes.

## 1. Construction

We use the rough-tuple consequence of
[Maynard's theorem as in the prime-cluster estimate](prime-clusters.md#1-rough-tuples-with-many-prime-values).
Take $k$ sufficiently large in terms of $r$. Choose $L$ a fixed
multiple of
$$
  6cg\,\operatorname{ord}_{q3^{s+1}}(2)\prod_{p\le k}p
$$
and let $D=c(k-1)L$. Write $N=An+B$, with $A,B$ to be specified.
Use the $k$ forms $Q_i=N+iL$ for $0\le i<k$ and candidate
positions $cQ_i$ in $[cN,cN+D]$. Here the indices $i$ enumerate
all candidates, before selecting the active subsequence.

Require $N\equiv-1\pmod L$. For every
$0\le b\le D$ other than the candidate offsets $ciL$, choose a
distinct fixed prime $p_b>D+c$ with
$p_b\equiv1\bmod 2\cdot3^{s+1}$, not dividing $L$, and impose
$cN+b\equiv0\pmod{p_b}$. This is possible by Dirichlet's
theorem and the Chinese remainder theorem. Take $A=L\prod_b p_b$
and a fixed positive representative $B$ of the resulting class.
Every noncandidate position $j$ now has $3^{s+1}\mid a_j$.
The forms $Q_i$ are admissible. At primes dividing $A$ none
vanishes, since at $p_b$ we have
$cQ_i\equiv ciL-b\ne0\pmod{p_b}$. Each other prime exceeds $k$.

The cited rough-tuple result gives $\gg X/(\ln X)^k$ choices
with $[cN,cN+D]\subset[2X,4X]$ at which at least $3r$ forms
are prime and every prime factor of every $Q_i$ exceeds $X^\eta$
for a fixed $\eta>0$. Indeed take $x=\lfloor2X/(cA)\rfloor$,
$x\le n<2x$, trimming $O(1)$ boundary positions. The proof in
the linked section applies verbatim to the fixed slope $A$ in
place of 12. The normalizer is $\varphi(Aq')/\varphi(A)$ for
the progression modulus $q'$, and Bombieri–Vinogradov applies
to $Aq'$ for $q'\le x^{1/3}$. The constants may depend on the
fixed forms.

Discard nonsquarefree values. Their total count is
$O_k(\sum_{p>X^\eta,\ p\le2\sqrt X}(X/p^2+1))
=o(X/(\ln X)^k)$, since each $Q_i$ takes distinct values $\le4X$.
At any retained position, $Q_i$ is coprime to $c$.
If any prime divisor of $Q_i$ is $1\bmod3$, then
$3^{s+1}\mid a_{cQ_i}$. Otherwise all its prime divisors
are $2\bmod3$ and $\varphi(Q_i)\equiv1\pmod3$ by squarefreeness.
Thus the only other possibility is
$$
 a_{cQ_i}=\varphi(c)\varphi(Q_i)/2
       \equiv u3^s\pmod{3^{s+1}} .
$$
Declare exactly these positions active. They include every
prime hit $Q_i$. Any two successive active positions now have
$2^{m_{i+1}-m_i}\equiv1\bmod q3^{s+1}$ and no intermediate
nonzero increment in (1). This proves (2). The floor formulation
follows from the common residue modulo $q$. Intervals can be
taken disjoint by losing at most a fixed factor.

## 2. Actual tails and low residues under rationality

Write $t_m=\sum_{j\ge1}2^{-j}a_{m+j}$. If
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ is rational and $q$ the odd
part of its reduced denominator, $C_m=qt_m$ is eventually
integral and satisfies (1) with the minus sign. Thus at each
triple of successive active positions, all three pairwise tail
differences are integers of exact $3$-adic valuation $s$.
The positions have a common fractional part of the tail.
At $s=0$ each specified residue of $\lfloor t_m\rfloor\bmod3$
occurs at least $r$ times.

One can read these values in finite data. Let
$A_m(v)=\sum_{j=0}^{v-1}2^j a_{m-j}\bmod2^v$ and take
$v=\lceil\log_2(X\ln X)\rceil$. At these positions
$$
 -q A_m(v)\equiv q t_m\pmod{2^v},
 \qquad 0<qt_m<2^v
$$
for large $X$ by the tail bound $t_m\le(m+2)/2$.
Consequently the least nonnegative representatives of
$-q A_m(v)$ must obey (2) at every such cluster under rationality.
The argument does not establish a violation.

## 3. Integer sums with both endpoints moving

Fix any $D<d\le X$ during sampling and take the **unreduced**
integer
$$
 A_m^*(d)=\sum_{j=0}^{d-1}2^j a_{m-j}.
$$
At the same order of magnitude of clusters the theorem holds
for $C_m=q A_m^*(d)$ with plus sign. Indeed
$$
 C_m=2C_{m-1}+q a_m-q2^d a_{m-d}.
$$
We need only discard clusters for which $3^{s+1}\nmid a_{cN+b-d}$
for some $1\le b\le D$. We show the number discarded is
$o(X/(\ln X)^k)$ uniformly in $d$.

Fix $b$. For every prime $p\equiv1\bmod 2\cdot3^{s+1}$ dividing
$cN+b-d$, its totient contribution supplies the needed power.
Sieve the variable $n$ by all primes $p\le X^\sigma$ above a
fixed large constant, for sufficiently small $\sigma<\eta$.
Forbid the $k$ residues where some $Q_i$ vanishes, which are
distinct at such primes. In the progression just specified
for $p$, also forbid the residue of $cN+b-d$ except at the prime
divisors of
$$
  \prod_{i=0}^{k-1}(b-d-ciL) .
$$
This is a nonzero integer of magnitude $O(X^k)$ since $d>D$.
The omitted primes have reciprocal sum $O(\ln\ln\ln X)$,
by splitting at $\ln X$ and counting prime divisors above it.

The [Selberg upper bound](odd-valuations.md#11-a-sieve-in-one-progression)
with $k$ or $k+1$ forbidden residues per prime gives
$$
 \ll \frac{X}{(\ln X)^k}
 \exp\left(-\frac{\ln\ln X}{\varphi(2\cdot3^{s+1})}
               +O(\ln\ln\ln X)\right)+O(X^{6/100}).
$$
As in [the cluster sieve](prime-clusters.md#2-separating-the-local-totients),
choose $\sigma$ small enough that the mean logarithm in the
Selberg proof is at most $(\ln X)/200$. The extra product
factor is $1-1/(p-k)$ at each additional exclusion, and its
bound follows by partial summation of the prime number theorem
in the fixed progression. The implied constants are independent
of $d$. Summing over the fixed offsets proves the assertion.
