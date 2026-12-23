# First-bit pairs after sparse multiplicative changes

Let $a_n=\varphi(n)/2$ for $n\ge3$. Fix $\eta,\beta\ge0$ with
$$
                    \eta+\beta<2\ln 2-1 .
$$
Use natural logarithms unless indicated, and set
$$
 L=\ln X,\quad B=\ln L,\quad r=\lceil\log_2(XB)\rceil,
 \quad J=[2.4X,2.7X].
$$
The precision here is exactly $r+1$, as in
[the first-bit experiment](experiments/adjacent/first_bit.md).
We give a deterministic consequence of failure for the original
totients, followed by a result for multiplicative variants.
The latter does **not** settle the case of $\varphi$.

## 1. The changes and the statements

For primes $p\ge100$ with
$$
             p\equiv3\pmod{2^{j(p)}},\qquad
 j(p)=\max(2,\lfloor\eta\log_2\ln p\rfloor),
$$
take four bits $\xi_{p,h}$, $1\le h\le4$. Form a multiplicative
function $f$ by setting
$$
 f(p^t)=p^{t-1}\left(p-1-\sum_{h=1}^4 2^{h+1}\xi_{p,h}\right)
                       \qquad(t\ge1)
$$
at these primes, keeping $\varphi$ at all other prime powers.
Thus $0<f(n)\le\varphi(n)$ and
$v_2(f(n))=v_2(\varphi(n))$ **at every integer**, since the
altered prime factor has exact valuation one before and after the
change. In particular the current pairing is unchanged for every
vector. The number of eligible primes below $X$ is
$O(X/L^{1+\eta})$, by applying the prime number theorem in
progressions modulo powers of two on dyadic intervals and summing.
For $\eta>0$ their reciprocal sum converges. The lower cutoff 100
can be increased to any fixed value, so the upper density of
integers at which $f$ differs from $\varphi$ can be made arbitrarily
small for $\eta>0$.

Write $a_i^f=f(i)/2$ and
$$
 A_i^f(d)=\sum_{j=0}^{d-1}2^j a_{i-j}^f\pmod{2^d},\qquad
 W_K^f(n)=\sum_{t=1}^K2^{K-t}a_{n+t}^f.
$$
A split means two distinct endpoints in $J$ with equal labels at
$r$ and different labels at $r+1$.

* **Deterministic.** At every large integer $X$, for any assignment,
  including $f=\varphi$, one of the following holds. Either there is
  a split with gap $O(X/L^\beta)$, or toggling just one bit at
  **any** of $\gg X/L^{1+\eta}$ different primes produces such
  a split. In the second case all but a logarithmically small
  fraction of the tested bits are individually forced by later bits
  and a common table, in the precise sense of Section 3. Every split
  gives odd-pairing midpoints for $\gg X/L$ depths in $[X,1.05X]$.
* **Independent fair bits.** Almost surely, at **every sufficiently
  large integer** $X$, for every fixed $A>0$, all but
  $O_A(X/L^A)$ integer depths $K\in[X,1.05X]$ have
  $\gg X/L^{2+\eta}$ pairwise disjoint pairs $u,v\in[K+3,2K+2]$
  satisfying
  $$
    K+u,K+v\in J,\quad 0<|u-v|\ll X/L^\beta,
    \quad W_K^f(u)-W_K^f(v)\equiv2^r\pmod{2^{r+1}}.
  $$
  Here $u$ is prime $3\bmod4$ and $a_v$ is even.
  The threshold may depend on the assignment and on $A$.

In particular almost surely $\sum_{n\ge1}f(n)2^{-n}$ is
irrational. Indeed rationality with odd denominator part $q$ would
make
$q s_i^f$ integral eventually, where
$s_i^f=\sum_{t\ge1}2^{-t}a^f_{i+t}\le(i+2)/2$.
The identity $W_K^f(n)=2^K s_n^f-s_{K+n}^f$ would then give
$2^r=O_q(X)$ from a midpoint, contradicting $2^r\ge XB$.

## 2. Many prime positions with few low labels

Set
$$
 I=[2.45X,2.65X],\qquad d=2^{j(3X)},\qquad
 \mathcal P=\{p\in I:p\text{ prime},\ p\equiv3\bmod d\},
 \qquad P=|\mathcal P|\asymp X/L^{1+\eta}.
$$
Here the formula for $j$ is applied to a real argument. Every such
prime is eligible, and the size assertion follows from
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html).
For a fixed $h\in\{1,2,3,4\}$ assign endpoint
$$
                         i(p)=p+r-h\in J .
$$
Take a fixed $s<2$ with $s\ln2>1+\eta+\beta$, and put
$k=\lfloor sB\rfloor$. For all but $O(P L^{-c})$ primes of
$\mathcal P$, with $c>0$ fixed, we have
$$
          2^{k+1}\mid\varphi(i(p)-j)\qquad(0\le j<k).       \tag{1}
$$
In fact use the [weighted sieve bound (7)](experiments/support/anchor-tails.md#1-a-weighted-sieve-estimate)
for the prime sample in one reduced class modulo $d$ and the
single form $p+r-h-j$. Its constant term is positive for all
these shifts, and the modulus is at most a fixed power of $L$.
For each shift the exceptional proportion is at most
$B^{O(1)}\exp(-B I(s))$, where $I(s)>0$ is the rate function
there. The union over $k$ shifts still gives (1), for instance
with $c=I(s)/2$. This step uses the shifted estimate with prime conditioning.

Call this set of good primes $G_h$. For every assignment,
$2^k\mid A^f_{i(p)}(r)$ on $G_h$, by exact valuation preservation.
Divide $I$ into $b=\lceil L^\beta\rceil$ equal consecutive
subintervals, with any consistent convention for endpoints.
Group the primes of $G_h$ by their subinterval and their label at
$r$. The number of possible keys is bounded by
$$
              T=b 2^{r-k}\ll X B L^{\beta-s\ln2}
                          \ll P L^{-c'}                     \tag{2}
$$
for some $c'>0$ independent of $X$. All differences within a group
have magnitude $O(X/L^\beta)$.

## 3. Reading the extra bit from right to left

Fix all bits except $\xi_{p,h}$ for $p\in G_h$ and this one
value of $h$. Process the primes of $G_h$ in **decreasing** order.
Before revealing the bit at $p$, the key of $p$ is known, and the
extra bit of $A^f_{i(p)}(r+1)$ is
$$
                             C_p\oplus\xi_{p,h},               \tag{3}
$$
where $\oplus$ denotes addition modulo two and $C_p$ is known.
Indeed the contribution from this edit at $p$ is
$-2^{r-h}2^h\xi_{p,h}$. At an earlier prime $p'<p$ its edit,
if present in this label, is multiplied by $2^{r-h+p-p'}$ and
vanishes modulo $2^{r+1}$. No higher multiple of any prime in
$I$ lies in a sampled window, so there is no further dependence
through multiplicativity.

If no group splits, the extra bit is prescribed by a single
binary table on the $T$ possible keys. By (3) each table gives
at most one assignment of the $|G_h|$ free bits. Thus among all
$2^{|G_h|}$ assignments at most $2^T$ can have no such split,
uniformly in every bit held fixed. Equivalently one may read
the extra bit of the first occurrence of a key and use that value
for every later occurrence. This needs at most $T$ exceptions to
prediction. In particular for a losing assignment, toggling the
bit at any prime other than the largest member of each group
produces a split with that largest member. The larger endpoint
and the key of the toggled prime are unaffected. The number of
such primes is at least $|G_h|-T$.

A split at any two fixed endpoints of $J$ gives the required
midpoint at all depths after translation by $-K$, since
$r+1\le K$ and the positions are legal. For $\gg X/L$ depths
one translated position is prime $3\bmod4$ and the other has
even current entry, by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
This uses only the original current parity, unchanged by all edits.

## 4. Almost complete disjoint matchings

Now use the product law of the fair bits, still conditioning as
in Section 3. For any fixed binary table on the keys, the number
of extra bits agreeing with it is binomial with parameters
$|G_h|,1/2$. Indeed conditional on everything already exposed, the
key is known and the extra bit is fair. Choose a fixed $u>0$ with
$2u<c'$ and $u<c$. By the binomial tail inequality and a union
bound over the $2^T$ tables, except with probability
$$
                \le 2^T\exp(-2|G_h| L^{-2u})
                    \le\exp(-\Omega(P L^{-2u})),               \tag{4}
$$
no table agrees on more than $(1/2+L^{-u})|G_h|$ primes.
Take the majority table in each group. Pair the minority with
the majority injectively, obtaining disjoint split pairs. The
total number of unmatched primes of $\mathcal P$, including
those outside $G_h$, is $O(P L^{-u})$.

The conditional estimate is uniform. Sum (4) over the four
values of $h$ and all integer $X$. By Borel–Cantelli, almost
surely every sufficiently large $X$ has these matchings for all
four $h$ simultaneously. No independence across scales is needed.

## 5. Putting the prime at the current depth

For a depth $K$ choose the unique $1\le h\le4$ with
$h\equiv r-K\bmod4$. A prime $p\in\mathcal P$ is marked if
$$
             p-z\text{ is prime},\qquad z=K+h-r .
$$
The mark is $i(p)-K$, automatically $3\bmod4$.
For each fixed $A>0$, except for $O_A(X/L^A)$ depths, at least
$\gg P/L$ primes are marked. We detail the small variation of the
[prime-translate argument](typical-four.md#3-prime-translates-at-almost-every-depth)
because the modulus $d$ here can grow.

Put $W=1/\varphi(d)\asymp L^{-\eta}$,
$Q=L^{2A+100}$ and use $F(\alpha)=\sum_{p\in\mathcal P}
(\ln p)e(p\alpha)$, where $e(x)=\exp(2\pi i x)$.
Use the same sum over unrestricted primes in $[1.3X,1.8X]$
for the second factor as in the linked argument. On the arcs
$\alpha=a/q+t$, $q\le Q$, $(a,q)=1$, $|t|\le Q/X$, for
squarefree $q$ the first main term is
$$
       W\frac{\mu(q)}{\varphi(q)}\int_I e(ut)\,du
$$
with error $O(WX Q^{-10})$. Indeed apply Siegel–Walfisz and
partial summation with modulus $[q,d]$, the least common multiple.
The odd part of $q$ sees uniform units and the factor at two
sees only odd numbers. For nonsquarefree $q$ the unrestricted
second main term vanishes, so the trivial bound $O(WX)$ for
$F$ suffices. The minor-arc argument uses only
$\int_0^1|F|^2\ll WXL$. Consequently the same Bessel and
singular-series bounds as in the
[logarithmic saving](exceptional-depths.md#2-marks-surviving-the-deletions)
give error $O(WX/L)$ outside $O_A(X/L^A)$ shifts $z$.
The overlap length is $|I|$, and the main term is $\gg WX$
because $z$ is even. Removing both logarithmic weights proves
the claim. Each $z$ comes from at most four depths.

For each $h$ the unmatched set has size $O(P L^{-u})$,
independent of $K$. By the
[simultaneous mark estimate (2)](exceptional-depths.md#1-simultaneous-marks)
with threshold $P/(LB)$, the unmatched primes cost fewer than
this many marks outside $O_A(X/L^A)$ depths. Indeed the base
in that estimate is $O(B^5 L^{-u})$.

It remains to exclude pairs with both current entries odd.
As the entries are $3\bmod4$, oddness of $a_n$ requires an
odd prime power. Higher powers cost $O(\sqrt X L)$ marks
deterministically by disjointness. For the double-prime count
$Y$ on the matching, expand $\mathbb E_K Y^j$ for a fixed
integer $j>A+2$, averaging in the appropriate depth class.
A list with $l$ distinct pairs has $2l$ distinct shifts.
By the [simultaneous mark estimate (1)](exceptional-depths.md#1-simultaneous-marks),
$$
           \mathbb E_K Y^j
                \ll_j \sum_{l=1}^j P^l (C B^4/L)^{2l}.
$$
Markov's inequality at $P/(LB)$ gives an exceptional fraction
$O_A(L^{-A})$, since the term $l=j$ contributes
$O_j((B^9/L)^j)$ and the others gain an inverse power of $P$.
Thus $\gg P/L$ marked positions have an even partner at all
remaining depths. This completes the proof.

## 6. A single construction with only logarithmically many edits per scale

In fact for each fixed $0\le\beta<2\ln2-1$ there is **one**
multiplicative $f$ of Section 1, with $\eta=0$ and
$$
    \#\{p\le X:f(p)\ne p-1\}\ll (\ln X)^2(\ln\ln X)^2,      \tag{5}
$$
giving $\gg(\ln\ln X)^2$ disjoint first-bit pairs with the same
gap, prime and parity requirements at all but $O_A(X/L^A)$
depths, for every fixed $A>0$ and every sufficiently large
integer $X$. This need not be a typical sample of the fair bits.
The changed primes have convergent reciprocal-power sum
$\sum p^{-\epsilon}$ for every $\epsilon>0$.

Take the consecutive geometric scales $Y=\lfloor1.01^j\rfloor$
starting sufficiently late. For $Y\le X<Y'$ with $Y'$ the next
scale, $r(X)$ has at most the two values $r(Y),r(Y)+1$. Assign
them respectively the two prime intervals
$$
               [2.470Y,2.475Y],\qquad [2.480Y,2.485Y].
$$
The intervals at all successive scales are disjoint with gaps
$\gg Y$, since $Y'/Y\to1.01$. In either interval use all primes
$p\equiv3\bmod4$ and endpoints $p+r-h$ for its assigned $r$.
For every such $X$, these endpoints are in $J$ and
$[X,1.05X]\subset[Y,1.062Y]$ eventually.

Process these intervals in increasing order. Initially all bits
are zero. In each interval start with the labels resulting from
the edits already made. For each $h$ use the good primes and keys
of Section 2, with $Y$ in place of $X$, this interval in place
of $I$, and the assigned $r$. The same proof applies. **Ignore**
the extra bit and simply match primes in each key in disjoint
pairs, leaving at most one unmatched prime per key. Each of the
four matchings omits only $O(P(\ln Y)^{-c''})$ primes for some
$c''>0$, where now $P\asymp Y/\ln Y$ is the prime count in
this interval.

Section 5 applies to these matchings, since it only used
disjointness and the bound on the number left out. The overlap condition in the prime-translate estimate
still holds for $K\in[Y,1.062Y]$, since
$p+r-h-K\in[1.3Y,1.8Y]$. Thus except at
$O_A(Y/(\ln Y)^A)$ depths in that range, the matching for
$h\equiv r-K\bmod4$ has $\gg P/\ln Y$ pairs with one current
prime and one even current entry.

Put $B_Y=\ln\ln Y$. Sample $m=\lceil(\ln Y)B_Y^2\rceil$ pairs
uniformly and independently with replacement from each matching.
With probability $1-o(1)$ no prime in one draw lies within $r+4$
of a prime in any other draw, across all four matchings.
In fact their disjointness **within** each matching gives an
upper bound $O(m^2(r+4)/P)=o(1)$ for a conflict by a union bound.
At each depth with the preceding mark count the number of suitable
draws has expectation $\gg B_Y^2$. By the binomial tail bound,
for a sufficiently small fixed $c_0>0$ the probability of fewer
than $c_0 B_Y^2$ is $\le\exp(-\Omega(B_Y^2))$. Thus some
conflict-free sample falls below this target on only
$O(Y\exp(-\Omega(B_Y^2)))$ of those depths, by expectation and
Markov's inequality. Select such a sample once, independently
of the eventual choice of $X$. The set of depths with the
preceding mark count uses only a fixed absolute lower bound,
so the choice works for every fixed $A$.

For each selected pair with equal extra bits toggle the bit
$\xi_{p,h}$ of its smaller prime. This makes the extra bits
opposite by (3). The change cannot touch a sampled label of any
other draw. Its window of length $r+1$ is contained between
the associated prime minus four and that prime plus $r$, and
multiples are out of range. All current parities remain unchanged.
Edits in future intervals leave these labels unchanged, because
their primes already exceed all the arguments in the windows.
Consequently the fixed assignments obtained successively work
at all the asserted scales. There are at most $4m$ edits per
interval, which yields (5) on summing over geometric scales.

If only one split for each $X$ is desired, it suffices to take
one equal-key pair for $h=1$ in each assigned interval and
toggle its smaller prime if needed. This costs only $O(\ln X)$
prime edits up to $X$ and still supplies $\gg X/\ln X$ depths
with odd pairing at every sufficiently large integer scale.
