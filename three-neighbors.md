# Three neighbors reduce the height at one bit

Write $S=\sum_{n\ge1}2^{-n}\varphi(n)$, $a_i=\varphi(i)/2$ and
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. We test two endpoints $p,i$
with coprime positive integer weights $+A,-B$, asking for
$$
           A\ \text{odd},\quad a_p\ \text{odd},\quad
              a_i\ \text{even},\qquad |A s_p-B s_i|<E.         \tag{1}
$$
This gives the exact one-bit midpoint. For distinct endpoints
in $[2.4X,2.7X]$, the [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg X/\ln X$ legal depths
$K\in[X,1.05X]$, with $p-K$ prime $3\bmod4$ and $a_{i-K}$
even. The order of the two endpoints does not matter.

The [prime construction](three-neighbor-primes.md) provides
the local arithmetic input. Put $L=\ln X$, $V=\ln L$ and choose
$$
             \exp(4L/V)\le Y\le X^{1/32},\quad
             H=\lceil Y^{2.2}\exp(3L/V)\rceil,\qquad T=\lceil X^2/Y\rceil .
$$
All conclusions are for sufficiently large $X$.

**Absolute error one.** At every such scale there are a prime
$p=3\bmod 8$ and $i$ in $[2.46X,2.51X]$ with
$0<|p-i|\le H$ giving the parity conditions in (1) and
$$
                 |A s_p-B s_i|\le1,\qquad \max(A,B)\le T.       \tag{2}
$$
The inequality on the error is strict if $S$ is nondyadic.

* At $Y=X^{1/32}$ this gives height $\lceil X^{2-1/32}\rceil$
  with gap at most $\lceil X^{11/160}\exp(3L/V)\rceil$.
* At $Y=X^{1/160}$ the gap is $X^{11/800+o(1)}$.
* At $Y=\exp(4L/V)$ the gap is $X^{o(1)}$ and the height saves
  $\exp(4L/V)$ over the quadratic scale. The [older gap estimate](rough-anchors.md)
  and its [fixed-bit improvement](rough-neighbors.md#4-a-consequence-for-absolute-error-at-fixed-bits)
  use a much shorter gap with quadratic height.

**Irrationality criterion.** Take $Y=X^{1/32}$ and $E=X^{-1/512}$.
Irrationality is equivalent to (1) at unbounded integer scales
with $\max(A,B)\le T$, $0<|p-i|\le2 X^{39/40}$ and both
endpoints in $[2.4X,2.7X]$.
In the irrational case one may prescribe **any** of the primes
constructed in $(N+J,N+2J]$ at those scales, with
$N=\lceil2.5X\rceil$ and $J=X^{39/40}$. This part uses
a longer interval of possible partners. It saves a fixed power
over the height in [the one-bit test](two-heights.md).
Neither result proves strict improvement on one unconditionally.

**What would force a smaller error at the short gap?**
[Section 3](#3-absolute-error-at-every-scale) gives a finite
test involving only the last $\lceil2\log_2 X\rceil$ half-totients
at the end of a cluster. Missing error $<E$ forces one particular
reduced fraction with odd denominator at most $1/E$ to pass that
test. It then has to agree with the longer block as well.

## 1. The three integers

Let $p=3\bmod8$ be prime in the working interval with
$a_{p-1},a_{p-2},a_{p+1}$ even. Write
$$
 a=a_p=(p-1)/2,\qquad W_1=a,\qquad
 W_2=a+2a_{p-1}=a+\varphi(a),\qquad
 W_f=a_{p+1}=\varphi(a+1).
$$
Here $a$ is odd and $a+1$ even, giving the last two identities
by multiplicativity. We use primes such that
$$
 \gcd(W_1,W_2,W_f)\ge Y^{1.1},\qquad
 \operatorname{lcm}(W_1,W_2,W_f)\gg X^2Y^{2.2}.                \tag{3}
$$
The first bound forces three rational approximations to agree.
The second ensures that at least one becomes much more accurate
on reducing the fraction.

Let $Y^{-1/16}\le E\le1$. Suppose (1) fails at height $T$ for all
three partners $p-1,p-2,p+1$. For each partner $i$ the
[two-coordinate alternative](two-heights.md#1-a-two-coordinate-alternative)
gives coprime positive $u_i,v_i\le\lceil16X/E\rceil$ with
$u_i$ even, $v_i$ odd and
$$
                        |u_i s_p-v_i s_i|\le 8X/T.             \tag{4}
$$
Subscript these pairs by $j=1,2,f$ in the indicated order.
Put $d_j=2^j u_j-v_j$ for $j=1,2$ and $d_f=2v_f-u_f$.
By $s_i=2s_{i-1}-a_i$,
$$
                   |d_j s_p-v_j W_j|\le32X/T .
$$
Each $d_j$ is positive since $W_j\gg\sqrt X$ and $s_p>0$.
The integers $d_j v_k W_k-d_k v_j W_j$ are multiples of
the common divisor in (3), yet each has magnitude
$O(X^2/(TE))=O(Y^{1.0625})$. They vanish.

Write the common rational number $v_j W_j/d_j=h_p/D$ in
lowest terms. Then $D$ is odd since $d_1$ is odd. Put
$t_j=d_j/D$ and $t=\max_j t_j$. We have
$$
 t_j h_p=v_j W_j,\qquad Dt\ll X/E,\qquad h_p\ll DX.
$$
The least common multiple in (3) divides $h_p t_1t_2t_f$, so
$$
                X^2Y^{2.2}\ll DX t^3\ll X^2 t^2/E .
$$
In particular $t\gg Y^{1.1}\sqrt E$. Dividing the approximation
with largest $t_j$ by that integer gives both bounds
$$
       D\ll \frac{X}{Y^{1.1}E^{3/2}},\qquad
         |D s_p-h_p|\ll\frac{1}{XY^{0.1}\sqrt E}.             \tag{5}
$$

## 2. Extending the same fraction backwards

Suppose (1) also fails for every multiple of four in $[N,p)$,
where $N\ge2.4X$ and $p-N\ge4$. These partners have even
half-totient. Continue $h_i=(h_{i+1}+D a_{i+1})/2$ backwards
to the first tested multiple of four $N_0$. Then
$$
       D s_i-h_i=2^{i-p}(D s_p-h_p),\qquad
                       h_i\in\mathbb Z,\qquad (h_i,D)=1.       \tag{6}
$$
Indeed the error formula follows at once. For integrality use
descending induction on tested positions, starting from $p$.
At the next tested $i$ the denominator of $h_i$ divides $16$
since the gap is at most four. By (4) for this pair and (5),
$$
 |u_i h_p-v_i h_i|\ll D X/T+(X/E)|D s_p-h_p|
           \ll Y^{-0.1} E^{-3/2}=o(1).
$$
The difference vanishes. The odd coefficient $v_i$ then
forces $h_i$ integral. The forward recurrence gives integrality
at intervening indices too. Coprimality propagates because
$D$ is odd. All coordinates are positive and at most $2DX$
by (5) and elementary bounds on the tails.

## 3. Absolute error at every scale

Use the [cluster of primes](three-neighbor-primes.md#4-selecting-a-cluster)
inside $(2.47X,2.50X]$ in a piece of at most $H$ consecutive
integers. There are at least $\exp(2.9L/V)$ of them satisfying (3),
with the $a_p$ pairwise coprime. Let $p_0$ be the last selected
prime. Fix any $Y^{-1/16}\le E\le1$. Suppose there is no pair
satisfying (1) at height $T$ and gap at most $H$ in
$[2.46X,2.51X]$. Apply Sections 1–2 at $p_0$ with $N=p_0-H$.
Indeed all three immediate tests and all backward tests are
allowed, since $H=o(X)$. Here $N\le N_0\le N+3$.

Discard the primes in $[N,N+7]$ and all primes within
$20\log_2 X$ of $p_0$. At each remaining prime put
$$
        b_p=h_p,\qquad c_p=h_{p-1},\qquad g_p=(b_p,c_p).
$$
Here $b_p$ is odd, $c_p$ even by the recurrence since the
two corresponding half-totients have those parities.
Also $2c_p-b_p=D a_p$ and $g_p\mid a_p$ by (6).
Thus the $g_p$ are pairwise coprime.

We show there are $p\ge r$ among these primes with
$\gcd(b_p,c_r)=1$. If any $g_p=1$ we are done. Otherwise
join two primes if some prime factor of one $g_p$ divides
either coordinate at the other. Each product $b_p c_p\ll X^4$
meets only $O(L)$ of the disjoint supports. Thus each induced
subgraph has average degree $O(L)$, and greedy deletion gives
an independent set of size $\gg \exp(2.9L/V)/L$. At distinct indices of
this set, factors of the $g_p$ cannot contribute to cross gcds.

Ignore only the supports of the $g_p$ for vertices **in this
independent set**. Give every other prime an independent fair
red or blue color. At one index keep it if all remaining prime
divisors of $b_p$ are red and those of $c_p$ blue. These
requirements are compatible and concern at most $(4+o(1))L/V$
primes, since the product of $k$ distinct primes exceeds $k!$.
The expected number kept is
$\gg(\exp(2.9L/V)/L)\exp(-(4\ln 2+o(1))L/V)$, which tends to infinity.
Two kept indices in decreasing order give the desired gcd.
This is the simpler coloring from [the cross-gcd method](rough-anchors.md#2-a-small-cross-gcd).

Put $i=r-1$. For both signs choose positive $A,B$ with
$A b_p-B c_r=\pm1$ and $A\le c_r,\ B\le b_p$ by Bézout.
Both coordinates $b_p,c_r$ exceed one for large $X$.
The weights are coprime and $A$ is odd. By (5) their height
is $O(DX)=o(T)$, since $Y^{-0.1}E^{-3/2}\le Y^{-1/160}$.
Now
$$
    D(A s_p-B s_i)=\pm1+(A-2^{i-p}B)(D s_p-h_p).
$$
The perturbation has magnitude $o(1)$ by the discarded buffer
and (6). Its coefficient is positive for both signs. In fact
$$
  (2^{p-i}A-B)c_r=A D\sum_{j=i+1}^p 2^{p-j}a_j\ \pm1>0
$$
by the recurrence. Choose the sign opposite to the perturbation,
either if it vanishes. The absolute error is at most $1/D$.
For $E=1$ this proves (2), since equality with one requires
$D=1$ and $s_p=h_p$, which implies $S$ is dyadic by
$s_p-2^{p-1}S\in\mathbb Z$.

### A finite obstruction at the short gap

For general $E$ our failure hypothesis gives $E\le1/D$ by
the same pair. Thus the denominator in (5)–(6) must actually
satisfy $D\le1/E$. For each $k\le H-3$ put
$$
             R_k=\sum_{j=0}^{k-1}2^j a_{p_0-j}.
$$
Iterating the recurrence for $h_i$ gives
$h_{p_0}+D R_k=2^k h_{p_0-k}$. In particular **the same**
coprime positive integers $D,h$ with $h=h_{p_0}$ must satisfy
$$
   D\ \text{odd},\qquad D\le1/E,\qquad h\le2DX,\qquad
              -D R_k\equiv h\pmod{2^k}\quad(1\le k\le H-3).    \tag{7}
$$
They also satisfy $|D s_{p_0}-h|\ll1/(XY^{0.1}\sqrt E)$.

Already $k_0=\lceil2\log_2 X\rceil$ allows at most one
reduced fraction $h/D$. Indeed two candidates would have
$2^{k_0}\mid hD'-h'D$ and
$|hD'-h'D|\le2X/E^2\le2X^{1+1/256}<2^{k_0}$.
Thus we can use the least nonnegative residue of $-D R_{k_0}$
for each odd $D\le1/E$, checking the size and gcd in (7).
If none passes, or if the unique candidate fails at any
longer length through $H-3$, a pair with error $<E$ exists
at the **short** gap. The test is sufficient. Passing (7)
alone gives no conclusion about success or failure.

For example at $Y=X^{1/32}$, eliminating all candidates
through $D\le X^{1/512}$ on an unbounded sequence would
prove irrationality. Even eliminating just $D=1$ on such
a sequence would exclude dyadic $S$. We have not proved
either exclusion.

The [exact finite experiment](experiments/adjacent/three_neighbors.md)
tested 225 individual primes using larger denominator ranges.
Of 46 initial candidates, all failed within five more steps.
The experiment checks the actual minimum heights separately.

## 4. Vanishing error at unbounded scales

With $Y=X^{1/32}$ we have $E=X^{-1/512}=Y^{-1/16}$
and $J=X^{39/40}=XY^{-0.8}$. Take $N=\lceil 2.5X\rceil$.
Call a scale failing if some constructed
$p\in(N+J,N+2J]$ fails against every permitted partner.
At a failing scale use (5)–(6) at that prime. The short interval for $p$ satisfies
the prime construction and every required partner is within $2J$.
Since $N_0=N+O(1)$ and $s_{N_0}-2^{N_0-1}S$ is integral,
there is a rational $F_X$ with denominator dividing $2^{N_0-1}D$
and
$$
                         |S-F_X|\ll2^{-p}.
$$
In fact two failing scales $X<X'\le X+J/3$ have the same
approximant for large $X$. The least common denominator
is $\le 2^{2.5X+5J/6+O(\ln X)}$ and both errors are
$O(2^{-2.5X-J})$. Thus if all sufficiently large scales fail,
$S$ is rational. More generally the same follows if successive
failing scales always eventually have gaps at most $J/3$,
provided there are infinitely many failures. Consequently
under irrationality there are arbitrarily large $X$ with
simultaneous success at every integer scale in $[X,X+J/4]$.

Conversely, under rationality with odd denominator part $q$, eventually $q s_i$
is integral and has the parity of $a_i$ by the recurrence.
Thus (1) requires $q|A s_p-B s_i|\ge1$, impossible for
$E=X^{-1/512}$ at unbounded scales.
