# Prescribing the exact bit for consecutive odd weights

The [consecutive odd pair construction](consecutive-odd.md) can use
**one prescribed precision** for all the pairs. The issue is to
force an exact valuation of a backward label. Divisibility alone
can put the first nonzero bit too high.

Write $a_n=\varphi(n)/2$, $s_i=\sum_{u\ge1}2^{-u}a_{i+u}$,
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$ and
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. For integers $X$ put
$$
 \begin{gathered}
 B=\ln\ln X,\quad k=\lfloor2B\rfloor,\qquad m=k+2,\qquad
 \kappa=-\sqrt6\int_0^\infty\ln\Phi(t)\,dt,\\
 H=\lceil X2^{-2B}e^{\kappa\sqrt B}B^{5000}\rceil,\qquad
 N=\lceil2.4X\rceil,\qquad I=[N,N+H)\cap\mathbb Z ,
 \end{gathered}
$$
where $\Phi$ is the standard normal distribution function.
The large fixed power of $B$ keeps the estimates simple.
In particular
$\ln(H/X)=-2(\ln2)B+\kappa\sqrt B+O(\ln B)$.

**Result.** At every sufficiently large scale there are
$\gg XB^5/2^k$ disjoint pairs $i,j\in I$ with
$$
  A_m(i)=A_m(j)\in\{2^k,3\cdot2^k\},
  \qquad |s_i-s_j|<2^k/B .                                    \tag{1}
$$
Every pair gives the exact midpoint
$$
       nA_m(i)-(n-2)A_m(j)\equiv2^{m-1}\pmod{2^m}              \tag{2}
$$
for **all** odd $n\ge3$ and supports odd current pairing.

Irrationality is equivalent to obtaining, at unbounded scales,
one of these pairs with an ordering and an odd
$3\le n\le256 X2^{H-k}$ such that
$$
                      |n s_i-(n-2)s_j|\le 2^k/B.              \tag{3}
$$
In fact if $S$ is irrational all the pairs work simultaneously
at unbounded scales, with different weights allowed. For any
smaller budget $T\ge3$, a sufficient extra condition for a pair
to work at height $T$ is $|s_i-s_j|>4X/(T-1)$.
Under rationality, eventually every pair in (1) has identical
tails. This is the outstanding obstruction.

All these implications follow from (1) by
[rounding and separating the phases](consecutive-odd.md#1-turning-a-real-spacing-into-a-midpoint).
The same argument applies to this $H$ since its increment is
eventually zero or one. In particular the weights are coprime,
the normalized error in (3) is at most $1/(4B)$ and
$\gg X/\ln X$ legal depths give odd current pairing for each pair.
Below we prove the extra arithmetic input for (1).

## 1. Making a valuation rise to the prescribed level

Put $r=\lceil6000\ln B\rceil$. Use $n$ temporarily as an index
in $[N,N+H-r)$, and impose
$$
 \begin{aligned}
 &2^{k-t}\mid a_{n-1-t} &&(0\le t<k),\\
 &2^{k+1}\mid a_{n+j}   &&(1\le j\le r),\\
 &k-r\le v_2(a_n)\le k .&
 \end{aligned}                                                 \tag{4}
$$
The first line makes $A_k(n-1)=0$. Consequently
$v_2(A_m(n))=v_2(a_n)=v$. The second line and the recurrence
$A_m(i+1)=2A_m(i)+a_{i+1}\bmod 2^m$ make the valuation increase
by exactly one at each step until $i=n+k-v$ has valuation $k$.
Each resulting endpoint arises from at most $r+1$ starting indices.

We will prove that (4) holds at
$\gg He^{-\kappa\sqrt B}B^{-4500}$ indices.
This gives $\gg XB^5/2^k$ endpoints even after the
duplication loss. Group them by their two possible labels and
bins of length $2^k/B$ for $s_i$. There are $O(XB/2^k)$ classes
since $s_i<2X$. Pair within each class, leaving at most one
endpoint per class, to obtain (1).

## 2. Independent records and the cost of the neighborhood

Use the [rare endpoint model](rare-pairs.md#1-selecting-endpoints).
Set
$$
 Z=e^{B^2},\qquad W=X^{1/B^4},\qquad b=\lfloor\log_2 B\rfloor,
 \qquad T(u)=\sum_{\substack{Z<p\le W\\p\mid u}}\min(v_2(p-1),b).
$$
Let $\mathcal E$ be the event defined by the first two lines of
(4), replacing each requirement $2^l\mid a_u$ by $T(u)\ge l+1$.
It implies those two lines by multiplicativity. Let $P$ be its
probability in the model which uses independent Poisson counts
of mean $1/p$ for each recorded prime at each shift. By
[the normal approximation and product estimate](rare-pairs.md#12-the-product-of-the-tail-probabilities)
$$
 P=\exp(-\kappa\sqrt B)B^{-12\ln2+o(1)}\, (1/2+o(1))^r
     \ge \exp(-\kappa\sqrt B)B^{-4200} .                       \tag{5}
$$
Here the extra $r$ coordinates all require weight at least $k+2$.
In the same model the independent central coordinate satisfies
$$
            k+1-r\le T(n)\le k+1-r/2                           \tag{6}
$$
with probability $\gg(\ln B)/\sqrt B$. Indeed its mean is
$2B-12\ln B+O(1)$, its variance is $6B+O(\ln B)$, and the
normal approximation has uniform error $O(B^{-1/2})$.

We recall the record comparison in enough detail to specify
its uniformity below. For a parameter on any interval of at
least $X^{1/20}$ consecutive integers, record at each prime
through $W$ the residue if it hits one of the tested classes,
and a blank otherwise. Allow at most $k+r+2$ residue classes
per prime. The joint law differs by $O(e^{-B^2})$ in total
variation from the model of independent uniform residues.
Indeed the sum of local hit probabilities is at most $4B^2$.
Use inclusion-exclusion through total order $l-1$ with
$l=\lceil200B^2\rceil$ for each prescribed hit set of size
below $l$. Counting a prescription of $l$ hits at most $2^l$
times bounds the model tail and remainder by
$O(2^l(4eB^2/l)^l)$. By the Chinese remainder theorem all
rounding errors together cost
$O(2^l(l+1)((k+r+2)W)^l X^{-1/20})$, also negligible.
This is the [whole-record argument](rare-pairs.md#11-comparing-all-the-small-prime-records).

For the recorded band $Z<p\le W$, distinct shifts are distinct
residues. Switching the independent residues to independent
Poisson counts costs $O((k+r+2)^2/Z)$ in total variation by
summing the probabilities of multiple hits and the single-hit
errors. In particular the actual proportion satisfying
$\mathcal E$ and (6) is $\gg P(\ln B)/\sqrt B$.

## 3. Bounding the unrecorded part at the center

We show that
$$
 \Pr\big(\mathcal E,\ v_2(\varphi(n))-T(n)>r/2\big)
                                  =o(P/\sqrt B) .             \tag{7}
$$
All probabilities here use the actual interval of $H-r$ indices.
Omitting the factor $P$ on the right would lose the assertion
because the neighborhood is rare.

First, for every $g\le X^{1/5}$,
$$
                  \Pr(\mathcal E,\ g\mid n)\ll P/g .           \tag{8}
$$
After writing $n=gu$, primes in the recorded band dividing
$g$ cannot hit any tested shift of $\mathcal E$, since they
exceed the absolute values of those nonzero shifts. Removing
them only lowers the Poisson probability of the increasing
event. All other primes retain the same distinct classes.
The parameter interval is long enough for Section 2 and the
error there is $o(P)$. This proves (8). In particular
$v_2(n)>r/8$ together with $\mathcal E$ costs $O(P2^{-r/8})$.

For odd primes put $w_p=v_2(p-1)$, and let $c_p=w_p$ outside
the record band and $c_p=(w_p-b)_+$ inside it. At $z=2^{1/4}$
we have
$$
    \sum_{2<p\le X^{1/10}}\frac{z^{c_p}-1}{p}
                                  \le 5\ln B+O(1).            \tag{9}
$$
Indeed use the [prime sum over powers of two](prime-poisson.md#1-weighted-prime-sums)
with $1/p$ in place of $1/(p-1)$, an admissible change since
the difference summed over $p\equiv1\bmod 2^t$ is $O(2^{-t})$.
The intervals below $Z$ and above $W$ contribute
$2(z-1)(6\ln B+O(1))/(2-z)+O(1)$ by summing with weights
$z^t-z^{t-1}$. The part within the band uses the levels
$b+t$ with these same weights and contributes $O(B2^{-b}+1)$.
This gives (9).

Partition the distinct odd prime divisors of $n$ through
$X^{1/10}$ into at most twelve groups with product at most
$X^{1/5}$ each. Greedy packing works since each completed
group except perhaps the last has product above $X^{1/10}$,
and $n\le3X$. If their total omitted weight exceeds $r/8$,
one group has weight above $r/96$. Expanding the product
of $z^{c_p}=1+(z^{c_p}-1)$ over that group gives
$$
       \sum_{\substack{g\mid n,\ g\le X^{1/5}\\
               g\ {\rm squarefree},\ 2<p\le X^{1/10}\ (p\mid g)}}
                      \prod_{p\mid g}(z^{c_p}-1)>z^{r/96}.
$$
Here the prime range applies to every prime dividing $g$.
Using (8) and (9), the probability of this event together with
$\mathcal E$ is $O(P B^5 z^{-r/96})=o(P/\sqrt B)$.

There are at most eleven prime divisors above $X^{1/10}$.
If their weight exceeds $r/8$, one such prime satisfies
$p\equiv1\bmod 2^u$, with $u=\lfloor r/88\rfloor$.
Write $n=vp$ with $v\le3X^{9/10}$. For each $v$, count the
possible $p=1+2^u t$ using **all** integers $t$ in the interval
specified by $n\in[N,N+H-r)$. Its length is
$\asymp H/(v2^u)\ge X^{1/20}$ eventually. We only ask that
$p$ be free of odd prime divisors through $W$, in addition
to the event $\mathcal E$ at $n$.

Apply the comparison of Section 2 including the extra class
$p\equiv0\bmod q$ at each odd prime $q\le W$. In the independent
residue model the extra sieve passes with probability
$O(1/\ln W)=O(B^4/\ln X)$ by Mertens' theorem.
Conditional on passing, for $Z<q\le W$ with $q\nmid v$ the
classes of the tested shifts remain distinct and nonzero in
$p\bmod q$. Thus each has probability $1/(q-1)$. If $q\mid v$
they are all impossible. Replacing $1/(q-1)$ by $1/q$ and using
the Poisson comparison costs $O((k+r+2)^2/Z)=o(P)$.
The conditional model probability of $\mathcal E$ is therefore
at most $P+o(P)$. The initial record error $O(e^{-B^2})$ is
$o(PB^4/\ln X)$ as well. Summing over $v$ gives a proportion
$$
    \ll \sum_{v\le3X^{9/10}} \frac{P B^4}{v2^u\ln X}
    \ll P B^4 2^{-u}=o(P/\sqrt B).
$$

These estimates prove (7), since the contribution at two is at
most $v_2(n)$ and every odd prime contributes just $w_p$ once.
Combining (5), (6) and (7) gives the asserted count in (4).
