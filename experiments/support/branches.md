# Many precision levels at one positive prime anchor

Use the notation of [the prefix result](prefix.md), and put
$D=\lceil\log_2(2X)\rceil$, $V=\ln L$, $s=\log_2 X$, $L=\ln X$.
We prove two unconditional statements. In each one the same prime
anchor has positive sign at every stated precision and every further
term is at an even current entry. The depth $K$ is fixed throughout a
list and all terms in each representation are physically distinct.

1. At $\gg X/V^2$ depths in $[X,1.05X]$, each with at least
   $X^{1/2-o(1)}$ possible anchors, one further signed term suffices
   for all midpoints through $d=\lfloor c_0\sqrt s\rfloor$,
   $0<c_0<0.64066$, **and** for at least
   $$
     \frac{s}{2}+\biggl(1-\frac1{2\ln 2}-o(1)\biggr)V
   $$
   different precisions in $[1,D]$ in total.
2. Prescribe any one high precision
   $$
         s/2\le h\le s/2+c\sqrt s,\qquad
           0<c<\frac{\sqrt{\frac12\ln(30/17)}}{\ln2}.
   $$
   At $\gg X/V^2$ depths, each with $X^{1/4-o(1)}$ or more possible
   anchors, two further terms suffice for the midpoint at $h$.
   **The same anchor** works with just one further term at all
   precisions through $d$ above and on at least $s/4-o(s)$ other
   levels in $[1,D]$ outside $[1,d]\cup\{h\}$.

The high precision in the second assertion is chosen before the
depth and anchor. Neither assertion proves coverage of a full
initial interval growing proportionally to $\log X$.

## 1. Counting usable bits

Take $B$ endpoints with distinct labels modulo $2^D$ and a common
residue modulo $2^k$, $0\le k<D$. Form the binary tree by reading
bits from least significant upward, starting after bit $k-1$.
For a given leaf, a split at level $m$ means the sibling subtree
contains labels agreeing through $m-1$ and differing at $m$,
so the label difference is the desired midpoint modulo $2^m$.
Score the level 1 if there are at least two such alternatives,
$1/2$ if there is only one, and zero otherwise.

In any such tree at most $4\cdot 2^w$ leaves have total score
at most $w\ge0$. This follows by induction. Ignore single-child
steps. If both children have at least two leaves, the two bounds
$4\cdot 2^{w-1}$ suffice, interpreting negative thresholds as
giving no leaves. If one child is a singleton, use the bound
$1+4\cdot 2^{w-1/2}\le4\cdot2^w$. The single leaf case is clear.
Thus at least half the leaves have score at least $\log_2 B-3$.

For each such endpoint $e$, take $e-K$ prime $3\bmod4$, giving
$\gg X/L$ possible depths by the prime number theorem in the
fixed progression. For each split select either one or two
alternatives in advance, according to the score. Exclude depths
where every alternative at that level has odd current term.
For a single alternative the proportion lost among prime depths
is $O(V^2/L)$, and for two it is $O(V^3/L^2)$, uniformly.
Indeed the other indices are the prime plus distinct nonzero
offsets $g_i=O(X)$. Outside $O(\sqrt X L)$ higher powers or doubles,
each odd current index must be a prime or twice a prime in
the sense of [the parity criterion](../../seven.md#1-prime-endpoints-with-even-current-entries).
Use [the progression sieve](../../odd-valuations.md#11-a-sieve-in-one-progression)
on the anchor prime variable with two or three forbidden residues
at primes greater than three, omitting divisors of $g_1$ or of
$g_1g_2(g_1-g_2)$ respectively. Its proof applies to three residues
as in [the even prime-pair estimate](../../even-nine.md#1-prime-pairs-with-four-even-current-entries).
The omitted primes contribute $O(V^2)$ or $O(V^3)$ to the sieve
bound, by splitting at $L$.

A union bound loses $o(1)$ of the prime depths on all levels with
two alternatives. For the singleton levels, by Markov all but
$o(1)$ of the prime depths lose at most half of those levels,
and no loss is needed if there are none. Thus the number of
successful levels $m>k$ is at least the score. We may also require
any bounded number of other preselected positions distinct from
$e$ to be even by the one-offset bound.

If $B\ge X^{1/5}$, at $\gg X/V^2$ depths at least $\gg B/L$
of these endpoints work. In fact, writing $N_K$ for the number
that work, the first moment is $\gg BX/L$. The second moment is
$O(BX/L+B^2 XV^2/L^2)$ by the same two-prime sieve on distinct
anchor endpoints. Discard depths with $N_K$ below a small fixed
multiple of $B/L$ and apply Cauchy–Schwarz. In all applications
the [every-residue result](prefix.md#1-every-residue) supplies
every $m\le d$ for every surviving prime anchor.

## 2. About half the levels

Use primes $p\in(2.3X,2.7X)$ such that $A_{p-1}(D)$ is a
multiple of $2^k$, where
$k=\lfloor2V-20\sqrt{2V\ln V}\rfloor-1$.
There are $\gg X/L$ choices by
[the common divisor lemma at prime centers](../../prime-collisions.md#1-a-common-divisor-on-a-short-block),
applied with the ambient scale $2X$ on its dyadic interval.
The harmless decrease by one accounts for dividing by two.
Write $B_R,B_L$ for the numbers of distinct labels at $p,p-1$
respectively. The ordered pairs are distinct since
$$
               A_p(D)-2A_{p-1}(D)\equiv(p-1)/2\pmod{2^D}.
$$
Consequently
$$
 \max(\log_2 B_R,\,k+\log_2 B_L)
     \ge (s-\log_2 L+k)/2-O(1).
$$
Use the winning family, one representative per distinct label,
with root length zero for $R$ and $k$ for $L$. Its size is at
least $X^{1/2-o(1)}$. In the second case the first $k$ levels
are all provided by Section 1 since $k\le d$. Adding the score
to this root length proves the first assertion.

## 3. Including a prescribed high precision

Use [the center construction, Sections 1–2](../../centers.md#1-products-giving-many-centers-of-exact-valuation)
with $m=h$, making the following thinning of its prime pools.
For binned primes $p$ and the last prime $r$ keep only those with
$$
       \Omega((p-1)/2^j)\le 20\ln s,\qquad
       \Omega((r-1)/2)\le20\ln s
$$
respectively. Here $\Omega$ counts prime factors with multiplicity.
This leaves all the asymptotic estimates of Section 1 there unchanged.
Indeed on $1\le u\le U$ one has
$$
         \sum 2^{\Omega(u)/2}
            \le U\prod_{\ell\le U}(1-\sqrt2/\ell)^{-1}
             \ll U(\ln(2U))^{\sqrt2},
$$
where the product is over primes, by the reciprocal prime estimate.
In each relevant bin $U$ can be taken at a constant times $2^{i-j}$
or $Y_D$ in the notation there. Since $\ln U=O(s)$, the loss
is $o(U/s)$ even counting all integers. This is negligible
compared with the prime counts, uniformly. Thus there are still
$\gg 2^h\exp(\eta\sqrt s)$ centers and after matching as in
that proof the same lower bound holds for paired centers $E$.

Each fixed $a_E$ has at most $\exp(O(\sqrt s(\ln s)^2))$ such
representations. Indeed the odd part of $\varphi(E)$ is a
product of $O(\sqrt s)$ odd parts of $p-1$ and $r-1$, with at
most $O(\sqrt s\ln s)$ prime factors with multiplicity in total.
Assign each prime occurrence to one of the ordered factors.
The number of choices has the stated bound even with a choice
of the number of slots. Choosing each exponent $j\le s$ and
the initial power $2^T$ also fits the bound, and these data
recover all the primes. Hence the paired centers have at least
$X^{1/2-o(1)}$ distinct $a_E$. Since $a_E<2^D$ and
$A_E(D)-2A_{E-1}(D)\equiv a_E\bmod 2^D$, either the right or
left endpoints have at least $X^{1/4-o(1)}$ distinct labels.

Choose this family with one representative per label. Each
endpoint already belongs to a fixed triple $E,E-1,F-1$ giving
the midpoint at $h$, with $F$ its matched partner. If the
chosen endpoint is $E-1$, reverse all signs to make it positive,
which preserves the midpoint. Apply Section 1 at root length
zero, requiring the two other members of the triple even.
Deleting the levels through $d$ and the one level $h$ from the
score loses $o(s)$. This proves the second assertion.


## 4. Why a full set of single-shift corrections is insufficient

There is an abstract obstruction to deducing a shared anchor
solely from availability of $R-2L$ corrections. Take the symmetric set
$$
        B=\{0,\pm1,\pm2,\pm10,\pm11,\pm13,\pm14,\pm22,\pm25,\pm30\}.
$$
Then $B-2B$ fills $\mathbb Z/128\mathbb Z$. Yet every $a\in B$
has a bit $j$ for which $a+2^j$ is absent from $B+B$ modulo
$2^{j+1}$. Both finite statements can be checked directly.

~~~python
B = {0, 1, 2, 10, 11, 13, 14, 22, 25, 30}
B |= {-a for a in B}
assert len({(a - 2*b) % 128 for a in B for b in B}) == 128
for a in B:
    j = 5 if abs(a) in (14, 25) else 6
    assert (a + 2**j) % (2 << j) not in {(b+c) % (2 << j) for b in B for c in B}
~~~

Scale by $T=2^\ell$, $\ell\ge2$, and use the integer set
$B_T=TB+[-T/4,T/4]$ modulo $128T$. Then $B_T-2B_T$ still
covers the whole group since the perturbations range through
$[-3T/4,3T/4]$. Each $Ta+r$ still misses the bit $j+\ell$
for a signed triple with anchor $Ta+r$, since the three
perturbations sum to magnitude at most $3T/4<T$. Thus one cannot
obtain full simultaneous coverage even with arbitrary repetitions
and signs, all original labels available through $\ell-1$ bits,
and every individual correction realized at the top by $R-2L$.
This example does not have the arithmetic constraints of totients.
