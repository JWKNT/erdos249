# Prime tracks with no cofactor queries, and a test using only internal consistency

The [prime track decoder](prime-tracks.md) can omit **all**
multiples of the hidden arguments from its input, even for blocks
in which every selected prime divides some hidden argument.
Its leading observation cost stays the same. Moreover, one can
test the output using only agreement of two predictions or the
totient law between two predictions at a single prime dilation.
The prime can be bounded by any prescribed increasing function
tending to infinity.

This gives an irrationality criterion. We have not proved that the
actual interleaved data force a violation.

## 1. Observations and conclusions

Use the notation and parameters of [prime tracks, §1](prime-tracks.md#1-parameters-and-claim).
In particular $a_j=\varphi(j)/2$, $s_j=\sum_{h\ge1}2^{-h}a_{j+h}$,
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ and
$$
\begin{gathered}
 Z=\log_2 X,\quad b=\ln Z,\quad w=\ln b,\quad Q=\lceil Z\rceil,\\
 D=\lceil\sqrt Z\,b w^2\rceil,\quad H=\lfloor\sqrt Z/w\rfloor,
 \quad m=\lceil(1+1/w)Z/D\rceil,\quad L=\lceil Zw/D\rceil .
\end{gathered}
$$
Let $X$ be a large integer and $X/(2D)\le n\le 2X/D$.
A row for a prime $p\in[D,D+H]$ on a subinterval $I$ of
$[0,L-1]$ consists solely of
$$
 a_{p(n+i-1)+j}\qquad(i\in I,\ 1\le j<p).
 \tag{1}
$$
There are no other inputs from the sequence. In particular we
do not use the cofactor queries at the marked positions of
[prime tracks](prime-tracks.md). Every observation lies strictly
above the base block. For any $z\in[n,n+L-1]$, the only possible
multiple of $z$ on the entire range of a row is $pz$, since
$p(L+1)=o(n)$. That multiple is omitted.

Set
$$
 A=8m,\qquad C=(\lfloor L/m\rfloor-8)m-1 .
$$
There is a decoder using $(1+o(1))LZ$ observations that either
rejects or predicts positive integers $y_i\le(n+i)/2$ for
$A\le i\le C$. One can also supply the input compressed into
$(1+o(1))LZ$ bits. With the full input one may in addition
recover the exact $s_{p(n+i)}$ on all full rows at
$A-1\le i\le C-m$ under rationality.

* If $S$ is rational, all sufficiently large trials succeed
  with all answers correct.
* If $S$ is irrational, on unbounded scales the trials specified
  in §4 all reject or give at least one incorrect integer.
* Section 5 removes any comparison with a true answer, at the
  cost of using more trials. Its tests each involve just one
  trial or two trials, and no observation in such a test is
  a multiple of either argument being compared.

## 2. Recovering tails on short unmarked intervals

Put $B_p=2^p$, $y_i=a_{n+i}$ in the proof, and let
$$
 G_{p,i}=\sum_{j=1}^{p-1}2^{p-j}a_{p(n+i-1)+j}.
$$
In the compressed version, for a row on $I=[a,d]$ use just the
$|I|p$ bits of $\sum_{i=a}^d B_p^{d-i}G_{p,i}\bmod B_p^{|I|}$.
Let $G'_{p,i}$ be the resulting base-$B_p$ digits in decreasing
order of significance. As in [prime tracks, §5](prime-tracks.md#5-one-residue-per-prime),
there are integers $0\le c_{p,i}\le 6X$ such that
$$
 G_{p,i}=G'_{p,i}+B_p c_{p,i-1}-c_{p,i},\qquad c_{p,d}=0.
$$
Indeed carry from the right starting at $d$, using
$G_{p,i}\le 3X B_p$. In the full version take $G'=G$ and $c=0$.
Thus the adjusted tails $t_{p,i}=s_{p(n+i)}-c_{p,i}$ satisfy
$$
 t_{p,i}=B_p t_{p,i-1}-
 (p-1+1_{p\mid n+i})y_i-G'_{p,i}.
 \tag{2}
$$
They lie in $[-6X,3X]$. Under rationality they have the same
available odd denominator, the odd part of the denominator of $S$,
which is at most $Q$ for large $X$ by
$s_h\equiv 2^{h-1} S\pmod1$ for $h\ge3$. Use the same row digits throughout
each invocation of (2), including when solving on a subinterval.
If a prime is queried on several separate rows, each row can
have its own carries.

Suppose $m$ rows have no marks $p\mid n+i$ on $[a,a+2m-1]$.
The decoder of [prime tracks, §§2–3](prime-tracks.md#2-small-weights-for-the-common-input)
then recovers all their $t_{p,a+m-1}$ under rationality.
To recall why, put $M=\prod_p(p-1)$ and choose nonzero integer
weights $u_p$ annihilating $B_p^j$ for $0\le j\le m-2$,
with $\log_2\max|u_p|=O(H^2)$ as in that proof.
The sums $V_i=\sum_p u_p M t_{p,i}/(p-1)$ are determined modulo
$2^{D(m-1)}$ by iterating (2) through $m-1$ clean slots.
The common inputs $y$ cancel. Because
$$
 12XMQ^2\sum_p|u_p|<2^{D(m-1)},
$$
a representative of absolute value at most $6XM\sum|u_p|$
with odd denominator at most $Q$ is unique.
This applies at $i=a+m-1,\ldots,a+2m-2$.
Forward iteration of (2) expresses these $m$ sums, after
subtracting known terms, as an invertible Vandermonde system
in the adjusted tails at $a+m-1$, since the same moments
annihilate the $y$ terms. The argument works on any longer
clean interval, at every central index having room for these
iterations. It also recovers $y_i$ by (2) at consecutive
reconstructed tails. Reject on failed reconstruction, an
out-of-range answer or a failed consistency check. When more
than $m$ clean rows are available, use subsets of $m$ covering
the rows needed.

## 3. Exceptional chunks and a nonsingular interpolation

Partition $[A,C]$ into chunks $[a,a+m-1]$ of length $m$.
Take $m+e$ fixed full rows, where $e=\lceil m/\sqrt w\rceil$,
including the smallest prime $p_0$ in $[D,D+H]$.
For each chunk use $m$ of those rows clean throughout
$[a-2m,a+3m-1]$ if available. Section 2 gives the entire
chunk on those rows. Each full row has at most one mark in
$[0,L-1]$, since $L<D$. Each mark affects at most five such
intervals. Consequently at most $5(m+e)/(e+1)=O(\sqrt w)$
chunks need a different rule.

For each exceptional chunk use $80m$ extra rows on
$[a-8m,a+9m-1]$ with prime gaps at least four. They may
be reused for different chunks. There are enough primes, since
$H/\ln D\asymp wm$ and $w\to\infty$, by the same prime number
theorem as in [prime tracks](prime-tracks.md). Greedy spacing
loses at most a constant factor.

On each side of the chunk divide the $8m$ slots into four
intervals of length $2m$. Pick one interval on the left with
at most $20m$ marked rows, and one on the right with at most
$20m$. At least $40m$ rows are clean on both. Use §2 to recover
their adjusted tails at $l,r$, respectively the left and right
chosen starting indices plus $m-1$. The chunk lies inside
$[l+1,r]$, and $s=r-l\le 17m$. Select $s$ of the surviving
rows. The equations
$$
 \sum_{i=l+1}^{r}B_p^{r-i}(p-1+1_{p\mid n+i})y_i
 = B_p^s t_{p,l}-t_{p,r}-\sum_{i=l+1}^r B_p^{r-i}G'_{p,i}
 \tag{3}
$$
determine all the $y_i$ between the recovered tails, even
when there are marks inside.

Indeed order the primes $p_h$ increasingly, $0\le h<s$,
and index columns by $j=r-i$. After dividing rows by $p_h-1$
the entries are $2^{p_h j}$ times factors in $[1,1+1/(D-1)]$.
Multiply column $j$ by
$$
 d_j=2^{-\sum_{v=0}^{j-1}(p_v+p_{v+1})/2},
$$
and row $h$ by $(2^{p_h h}d_h)^{-1}$. The diagonal is at
least one. The entry in column $j\ne h$ is at most
$(1+1/(D-1))2^{-2(j-h)^2}$, by summing the prime gaps
of at least four in the exponent. The off-diagonal row sum
is at most $2(1+1/(D-1))\sum_{t\ge1}4^{-t}<1$.
Strict diagonal dominance gives nonsingularity.
Reject on nonintegrality, failure of the prescribed bounds,
or disagreement with any previously recovered base entry.

The full rows use $(1+o(1))LZ$ observations or bits.
The extra rows cost $O(\sqrt w\,m^2D)=o(LZ)$, since
$L\sim wm$ and $mD\sim Z$. All row choices depend only
on the indices and primes, never on an input totient.

## 4. A tail check and the converse

For each full row and $A-1\le i\le C-m$, use the predicted
integers to form
$$
 R_{p,i}=\sum_{v=i+1}^C B_p^{i-v}
 \left((p-1+1_{p\mid n+v})y_v+G'_{p,v}\right).
$$
Require a rational $t$ in $[-6X,3X]$ with odd denominator
at most $Q$ and $|t-R_{p,i}|\le 6X B_p^{i-C}$. It is unique
since $12XQ^2<2^{mD}$. Under rationality the true adjusted
tail works by (2). This supplies the claimed tails in the
full version.

Suppose $S$ is irrational. Take the unbounded integer scales
given by [prime tracks, §4](prime-tracks.md#4-the-converse),
where $J=\lfloor Zw/3\rfloor$ and
$$
 \|u2^X S\|\ge 1/(16\cdot 2^J)\qquad (1\le u<2^J).
$$
Use the trials
$$
 n=\lceil(X+1)/p_0\rceil-(A-1)+t,
 \qquad 0\le t\le\lfloor L/8\rfloor .
$$
If a trial succeeds and all its integers are correct, then at
$l=p_0(n+A-1)$ we have an approximation to $s_l$ with odd
denominator $q\le Q$ and error at most
$12X2^{-p_0(C-A+1)}$. In the compressed case add the true
integer carry back for this inference. Since
$s_l\equiv 2^{l-1}S\pmod1$, this contradicts separation
with $u=q2^{l-1-X}$. Indeed the shift is between $0$ and
$p_0(1+L/8)$ and $p_0(C-A+1)\sim Zw$.

## 5. A consistency test with no comparisons to actual targets

Choose any nondecreasing integer function $F(z)\to\infty$
with $2\le F(z)\le\max(2,\ln\ln z)$ for large $z$.
There is a specified prime $r(z)\le F(z)$ for each large
integer $z$ such that the graph of
$$
                       z\longrightarrow z r(z)
$$
is connected on every sufficiently late tail of the integers
when edge directions are ignored.

For the construction extend $F$ to all positive integers with
values at least two. List primes $r_1,r_2,\ldots$ so that every
prime recurs infinitely often and $r_j\le F(2^{j-1})$.
For example, schedule successive finite lists of all primes
up to $2,3,4,\ldots$, inserting as many twos as needed before
each list. Let $N_0=1$, $N_j=\prod_{h=1}^j r_h$. For a given
$z$ take the first $j$ with $N_j\nmid z$ and put $r(z)=r_j$.
Then $z\ge N_{j-1}\ge2^{j-1}$ and the bound follows.
Iterating fills in exactly the missing prime factors along
the chain. More precisely, after processing the first $j$
factors and skipping the already supplied ones the current
integer is $\operatorname{lcm}(z,N_j)$, by induction.
Eventually $z\mid N_j$, so the path reaches the common chain
of $N_j$ and then follows it. No vertex on the path is below $z$.

Fix one canonical trial for each large $z$, with
$X_z=zD(z)$ where $D(z)$ denotes the parameter $D$ evaluated
at scale $z$, and $n=z-A(X_z)$. This is admissible since
$D(X_z)\sim D(z)$. Fix deterministic choices in the decoder.
Call its first prediction $f(z)$. Use the following tests.

1. Reject on any decoder rejection.
2. Compare any trial's prediction at a base argument $z$
   to the canonical prediction $f(z)$ and reject on disagreement.
3. Compare the two canonical predictions at $z$ and $r(z)z$,
   rejecting unless
   $$
       f(r(z)z)=(r(z)-1+1_{r(z)\mid z})f(z).
   $$

Each test uses at most two trials. In test 2 all observations
avoid multiples of $z$ by §1. In test 3 the trial at $r(z)z$
has observations within $O(D(X_{r(z)z})L(X_{r(z)z}))=o(z)$
of the omitted multiples $p r(z)z$, so no multiple of $z$
is read there either. The trial at $z$ already avoids all such multiples.

**Claim.** $S$ is irrational if and only if these tests fail
at arbitrarily large scales. For a paired test one may take
the smaller of the two scales.

Under rationality every sufficiently large test succeeds.
Conversely, if there are no late failures, the positive ratio
$f(z)/a_z$ is constant on the connected tail by test 3.
The constant must be an integer, since among the true $a_z$
on the tail are $2^{u-2}$ and $3^{v-1}$ at $z=2^u,3^v$
for arbitrarily large $u,v$. It must equal one, since
$f(z)\le z/2$ and $a_z=(z-1)/2$ at large primes.
Thus every sufficiently late prediction is correct by test 2,
contradicting §4 if $S$ is irrational. In using test 2,
$z\asymp X/D$ guarantees $X_z\to\infty$ with $X$.

The leading input count in §1 is for a single block.
The consistency criterion does not claim the same total cost
if one compares every predicted integer with a separate trial.
