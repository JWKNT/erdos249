# A modular separation test with two nearby positions of a prime

We shorten the interval containing the two families in the
[short marker comparison](short-marker-collisions.md) to just
$(\ln\ln X)^{1+o(1)}$ consecutive integers. This permits a converse.
If the totient series is irrational, at unbounded scales **all**
comparisons between the two families separate modulo one, to the
precision specified below. The test uses the original cuts, with
no search over later shifts.

Here the prime and the guaranteed prefix divisibility grow more
slowly. We do not require equal incoming totients or prescribe
the exact first split.

## 1. The test

Write $S=\sum_{j\ge1}2^{-j}\varphi(j)$,
$a_j=\varphi(j)/2$ for $j\ge3$, $P_2=0$, $P_j=2P_{j-1}+a_j$
and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. For integer $X$ put
$$
 B=\ln\ln X,\qquad H=\lceil B R\rceil,\qquad
 Y=\lfloor\sqrt{\ln R}\rfloor,\qquad
 m=\lfloor(\ln\ln B)/2\rfloor .
$$
One may take $R=\ln B$, or any $R=R(X)\to\infty$ bounded above
by $\ln B$ with $R(X+1)/R(X)\to1$.

For every sufficiently large $X$ we construct integers $D,d,u$
and a prime $p$, all tending to infinity, with
$$
 \sqrt Y<p<2\sqrt Y,\qquad D=\lfloor\ln p\rfloor,\qquad
 d,u=R^{o(1)} .
$$
Every fixed positive integer eventually divides $d$.
There are $H^{1-o(1)}$ disjoint groups of four centers
$$
        n,\ n+d,\quad w=n+u,\ w+d
          \quad\text{in } [2.5X,2.5X+H/3].
$$
Call the $n$'s the first family and the $w$'s the second.
For every center $v$ we have
$$
       2^m\mid P_{v-1},\qquad
       2^{m+D+1}\mid a_{v+j}\quad(0\le j\le D).
                                                               \tag{1}
$$
At each such $j$ the prime divisors of $v+j$ through $Y$
are identical for all centers. Thus with
$$
 V_D(b)=\sum_{j=0}^D2^{-j-1}(a_{b+j}-a_{b+d+j}),\qquad
 H_D(b)=s_{b+D}-s_{b+d+D}
$$
the earlier fractions $\{-V_D(b)/2^m\}$ are all zero.
The prime $p$ misses the earlier blocks. For **any** $n,w$
from the first and second families, respectively,
$$
 \begin{aligned}
  p&\mid n+d+D+1, & p&\mid w+d+D+2,\\
  H_D(n)-H_D(w)&\sim \frac{5X}{12p},&
  (s_{n-1}-s_{n+d-1})-(s_{w-1}-s_{w+d-1})
       &\sim 2^{-D-1}\frac{5X}{12p}.
 \end{aligned}                                                  \tag{2}
$$
For each matched group $w=n+u$ the two signed pairs can be
tested at a common depth with odd current pairing on both,
as detailed in Section 4.

**Criterion.** If $S$ is rational, eventually for every such $n,w$
$$
          \frac{H_D(n)-H_D(w)}{2^{m+D+1}}\in\mathbb Z .
                                                               \tag{3}
$$
If $S$ is irrational, at unbounded integer scales $X$ every such
$n,w$ satisfies
$$
       \left\|\frac{H_D(n)-H_D(w)}{2^{m+D+1}}\right\|
                                  \ge 2^{-H},                   \tag{4}
$$
where $\|\cdot\|$ denotes distance to the nearest integer.
The real separation in (2) alone does not establish (4).

In fact at the same unbounded scales in the irrational case,
**all binary subset sums** of $H_D(b)/2^{m+D+1}$ over the union
of the two families are separated modulo one by at least $2^{-H}$.
Under rationality each summand is eventually an integer.

## 2. Placing the prime and forcing divisibility

Take any prime $p$ in the indicated interval and put
$Q=\operatorname{lcm}(1,\ldots,Y)$. We have $p^2>Y$,
$\ln Q=O(Y)$ and $Q=R^{o(1)}$. Take $0<d<Q$ with
$$
        d\equiv1\pmod p,\qquad d\equiv0\pmod{Q/p}.
$$
Take $u=tQ-d$ where $1\le t<k$ for an absolute fixed $k$.
Section 4 chooses $k,t$ for odd pairing. Everything else works
for every such $t$. Both $d$ and $u$ are at least $Q/p$,
and $u\ne d$ by reduction modulo $p$.

Take $n\in[2.5X,2.5X+H/4]$ with
$$
        n+D\equiv0\pmod{Q/p},\qquad
        n+D\equiv-2\pmod p .
$$
Choose a single lift of this class modulo $(k+1)Q$. This keeps
the groups disjoint. Their span $tQ$ is $o(H)$.
There are $N\asymp H/Q$ trials, in particular $N\gg B$
and $N=H^{1-o(1)}$. All centers satisfy $v+D\equiv0\bmod Q/p$.
The residues of $v+D$ at $p$ in the displayed order of the four
centers are $-2,-1,-3,-2$. This proves the assertions about small
divisors on the earlier blocks and both placements in (2).

To prove (1) we keep trials on which every $v+j$ for
$-m\le j\le D$ has many prime factors. Put $r=\ln\ln B$.
For any one of these arguments count its distinct prime factors
in $(Y,B^{1/5}]$. No prime in the list divides the progression
step since $Y>k+1$. For a uniform choice among the $N$ trials
the expected count in the independent residue model is
$$
       \mu=\sum_{Y<q\le B^{1/5}}1/q=r+o(r),
$$
by Mertens' theorem and $Y\le\sqrt r$. Here $q$ denotes a prime.
The fourth moment about $\mu$ in this model is $O(\mu+\mu^2)$
by independence, since terms having any singleton index vanish.
The actual fourth moment has additional error at most
$O(B^{4/5}/N)=o(1)$. Indeed expand four centered indicators,
allowing repeated primes. Each of their at most sixteen terms
uses one class modulo a product of distinct primes, with
probability error at most $1/N$. This estimate is uniform in
the location of the argument.

Since $D=O(\ln r)$, the fraction of trials where the count is
below $m+D+2$ is $O(r^{-2})$ for any argument. The union over
$O(r)$ arguments costs $o(1)$. Each prime counted gives at least
one factor of two in the totient. This proves the second part
of (1) and the same divisibility on the preceding $m$ terms.
The recurrence proves the first part.

## 3. The real difference

Take $J=\lceil4\log_2 p\rceil$. For any one argument $v+j$,
$0\le j\le D+J$, the mean over the original trials of
$\sum_{q>Y,\ q\mid v+j}1/q$ is at most
$$
        \sum_{q>Y}q^{-2}+N^{-1}\sum_{q\le 3X}1/q
            \ll Y^{-1}+B/N\ll p^{-2}.
$$
Indeed $B/N\ll Q/R=R^{-1+o(1)}$. No estimate for primes in
short intervals is needed. Exclude trials for which the sum of
these errors over all $O(\ln p)$ arguments exceeds $p^{-1.8}$.
This costs $o(N)$ by Markov's inequality. Keep all surviving
trials satisfying Section 2.

At each remaining argument replace $a_{v+j}$ by $5X/4$ times
its Euler product through $Y$. The error per term is
$O(H+Xp^{-1.8})$. On the earlier blocks the replacements are
identical, so $V_D(b)=O(H+Xp^{-1.8})$ for both families.
At $v+D+l$ for $1\le l\le J$ the product without $p$ is
$F_l=\varphi(l)/l$ since $J<p$. The factor $1-1/p$ occurs
at exactly one $l$ per center, respectively $2,1,3,2$.
Truncating the tails at $J$ costs $O(Xp^{-4})$. Therefore
$$
  H_D(n)-H_D(w)=\frac{5X}{4p}
       \left(\frac{F_1}{2}-\frac{2F_2}{4}+\frac{F_3}{8}\right)
             +O(H+Xp^{-1.8}).
$$
The bracket is $1/3$. The second asymptotic in (2) follows
from $s_{b-1}-s_{b+d-1}=V_D(b)+2^{-D-1}H_D(b)$ since
$2^D\le p^{\ln2}$.

## 4. Odd pairing in a matched group

Take $k$ from [Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
with two prime hits and $\epsilon=1/100$. We arrange primes
$P,P+tQ$ congruent to $3\bmod4$ in $[1.48X,1.49X]$ such
that $P+d$ and $P+tQ-d$ each have at least two distinct odd
prime divisors.

Use the forms $b+iQ$, $0\le i<k$. For each $i$ and each sign
choose a distinct auxiliary prime $\ell_{i,\pm}\in[Y^2,2Y^2]$
avoiding every nonzero $(j-i)Q\mp d$ with $0\le j<k$.
All these differences are nonzero since $0<d<Q$, and their
product has logarithm $O_k(Y)$, so the prime number theorem
suffices. Impose
$$
   b\equiv3\pmod4,\qquad b\equiv1\pmod q
                      \quad(q\text{ odd prime dividing }Q),
   \qquad b+iQ\pm d\equiv\ell_{i,\pm}\pmod{\ell_{i,\pm}^2}.
$$
Use one lift $b=b_0+Av$ with
$A=Q\prod_{i,\pm}\ell_{i,\pm}^2$ and $0\le b_0<A$.
Each form is a unit modulo each prime of $A$ by construction.
Every other prime exceeds $k$ and has at most $k$ forbidden
residues, proving admissibility. The slope $A=R^{o(1)}$
and intercepts $O_k(A)$ meet the theorem's bounds. Use a
subinterval for $v$ of length $0.004X/A$ at $1.482X/A$,
rounded inward. This gives $\gg X/(A(\ln X)^k)$ parameters
with two prime forms. The specified neighbors are odd, have
one auxiliary prime to exact exponent one and exceed that
prime, as required.

Fix two hitting indices on a positive fraction of these
parameters and let $t$ be their positive index difference.
For each matched group take $K=n-1-P\in[X,1.03X]$. Its
four current positions are $P,P+d,P+tQ-d,P+tQ$.
They are legal ($K+3\le v-1-K\le2K+2$), with half-totient
parities odd, even, even, odd. This gives the stated common
odd pairing within each group. The depths can depend on the
group.

## 5. Propagation across scales

For $j\ge3$, $s_j\equiv2^{j-1}S\pmod1$. By (1) also
$2^{m+D+1}\mid P_{v+D}$ for each center. Therefore
$$
    \frac{s_{v+D}}{2^{m+D+1}}\equiv
              s_{v-m-1}\equiv 2^{v-m-2}S\pmod1 .
$$
For any nonzero vector $(c_b)$ with coefficients in $\{-1,0,1\}$
indexed by both families of starts, put $b_0=\min\{b:c_b\ne0\}$.
We have
$$
 \left\|\sum_b c_b\frac{H_D(b)}{2^{m+D+1}}\right\|
    =\|2^a W S\|,\qquad a=b_0-m-2,\qquad
 W=(2^d-1)\left|\sum_b c_b2^{b-b_0}\right|.
$$
The sum inside the absolute value is odd because the starts
are distinct. Hence $W>0$, and $\log_2 W\le d+H/3+1$ by the
geometric series. Rationality proves the assertion for every vector
since $d$ eventually contains the order of two modulo the odd
denominator part and $a\to\infty$.

Suppose every large scale admits a vector with norm below $2^{-H}$.
At each scale take one such vector. There is an integer $z$
with
$$
       |S-z/(2^a W)|<2^{-a-H}/W .
$$
At successive scales write primes for the new parameters.
Since $H'/H\to1$, $|a-a'|\le H/3+o(H)$ and
$\log_2 W,\log_2 W'\le H/3+o(H)$. Distinct successive
fractions would be separated by at least
$2^{-\max(a,a')}/(WW')$. The ratio of either error to this
separation is at most $2^{-H/3+o(H)}$. Thus the fractions
eventually coincide, forcing rationality. Since the difference
of two distinct subset masks is such a nonzero vector, this proves
the subset assertion and in particular (4).

For a finite test truncate each of the four tails defining (4)
after $\lceil\log_2 X\rceil+H+6$ terms. Since $s_j\le(j+2)/2$,
the resulting norm changes by less than $2^{-H}/4$ at large
scales. The threshold $2^{-H}/2$ then distinguishes (3) and
(4). This supplies an equivalent test on unbounded scales.
There is no unconditional proof here that this threshold is met.
