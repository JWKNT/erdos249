# Learning the missing entries from disjoint weighted blocks

Put $B=\ln\ln X$, $a_i=\varphi(i)/2$ for $i\ge3$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ and $W_n=2a_n+a_{n+1}$.
Take **disjoint** blocks $n,n+1$ with starts $n$ of either
one fixed parity in $[2.4X,2.7X]$.

Suppose no two of these blocks have $W_n=W_v$ and
$$
                       v_2(a_n-a_v)<v_2(P_{n-1}-P_{v-1}).       \tag{1}
$$
This is the no-strict-drop condition. Then one can predict the
individual entries modulo a large power of two using just
the stream of weighted sums and a very sparse set of queries.
There is no prefix input, no access to sums at overlapping
starts, and no primality or factorization data required of
the predictor. The starting labels in the
[one-block prediction](return-criterion.md#4-a-quantitative-prediction-under-no-drops)
are recovered from a short context of earlier sums alone.

## 1. Prediction on whole runs

For each $0<\gamma<1$ there is $c>0$ such that, with
$$
     d=\lfloor c B\log_2 B\rfloor,\qquad R=\lfloor(\ln X)^\gamma\rfloor ,
$$
one can do the following.

* Read the stream $W_n$ in order. Request the low $d$ bits of
  $a_n$ at no more than $X\exp(-c B\ln B)$ starts. At every
  other start either abstain or predict the low $d$ bits of
  **both** entries, using no later keys or answers.
* At all but $o(X)$ starts, the next $R$ blocks, including
  the current one, use only predictions. No requests and no
  abstentions occur in such a run. These guarantees hold
  unconditionally and the decision whether to ask or abstain
  uses only the sums.
* Under the no-drop hypothesis every prediction is correct.
  Any wrong prediction supplies a pair of actual returning
  blocks satisfying (1), with interior level at most $d$.

The final assertion does not need any estimate on the size of
$P_i$. Indeed $P_{n+1}=4P_{n-1}+W_n$. After the first
$\lceil d/2\rceil$ blocks the starting label modulo $2^d$ is
known from the preceding $\lceil d/2\rceil$ sums by this recurrence.
Abstain on those initial blocks. For the remaining starts the
key is
$$
                    (W_n,P_{n-1}\bmod 2^d).
$$
Below we give a test on $W_n$ for using this key. Abstain on
rejection. On acceptance ask at the first occurrence of the
key, and predict the same answer at every later occurrence.
Use $a_{n+1}=W_n-2a_n$ for the second entry.

If two answers in a key disagree, then the earlier and later
starts give a pair with $2^d\mid P_{n-1}-P_{v-1}$ and
$2^d\nmid a_n-a_v$. The difference of the next prefixes has
valuation exactly $v_2(a_n-a_v)$, giving the strict drop,
and equality of sums gives exact recovery by a factor of four
for both prefix and tail differences. The interior split has
odd current pairing on $\gg X/\ln X$ legal depth choices by
[the prime translate argument](pair-split.md#4-obtaining-the-odd-pairing).
The two outer levels can be hidden. If the two entering prefixes
differ modulo $2^{64}$, for example, the outer levels are at
most 64 and 66 and both are visible at large scales.

There is a simpler version that never abstains after the initial
context. Use **every** key, asking the first time and predicting
thereafter. Section 3 bounds the number of queries in this version
by $O(Xe^{-\gamma'B})$ for some $\gamma'>\gamma$, since each
previously rejected start adds at most one query. The same
conclusion on whole runs follows. This version does not need to
know any primes.

In fact the version using all keys gives an exact finite test if
run over all precisions. After a common initialization, a wrong
prediction at precision $h$ occurs if and only if there are
two starts with the same $W$, the same entering prefix modulo
$2^h$ and different first entries modulo $2^h$. If any key
contains two different answers, at least one answer differs
from the first. A strict return is detected at some precision
$1\le h\le\lceil\log_2(2X)\rceil$ by taking
$h=1+v_2(a_n-a_v)$. One can initialize using the disjoint
weighted sums just before the interval, so this finite test
includes its very first block.

## 2. An exponential lower-tail estimate for the common divisor

For $0<\gamma<\gamma'<1$, there are constants $\theta,c>0$
such that, putting
$$
     \mathcal P=\{p\text{ prime}: B^\theta<p\le\sqrt B\},
     \quad Q=\prod_{p\in\mathcal P}p^{\lceil 3B\rceil},
$$
we have
$$
  \#\{n\in[2.4X,2.7X]:\ln\gcd(a_n,a_{n+1},Q)<4c B\ln B\}
                              \ll X e^{-\gamma' B}.              \tag{2}
$$
This is for an adaptive divisor. Testing the same required
exponent at every prime separately would give worse tails.

Use [the record comparison](common-profile.md#1-a-large-set-of-prime-factors-with-independent-records)
for just the two shifts $0,1$, at primes
$\exp(B^4)<q\le X^{1/B^{10}}$. Each prime records the shift
$i$ with $q\mid n+i$, if any. The comparison upper bounds the
count for any event by $O(X)$ times its probability for
independent records with probabilities $1/q$ per shift, plus
$o(Xe^{-2B})$. For this quantitative error, the large-product
loss in that proof is $O(X\exp(-\Omega(B^{10})))$ and the
summed rounding error is $O(X^{.56})$. Replacing the records
by independent Poisson counts with means $1/q$ at the two
shifts costs $O(\sum_{q>\exp(B^4)}q^{-2})=o(e^{-2B})$
in probability. The same proof works on this interval by
translation or by taking an upper bound on the enclosing
dyadic interval. Its prime reciprocal estimate is
$$
      \sum_{q\equiv1\bmod m}\frac1q
        =\frac{B-14\ln B}{\varphi(m)}+O(B^{-10})
                      \qquad (2\le m\le B),                    \tag{3}
$$
with $q$ in the recording range and $\varphi$ Euler's totient.

For each $p\in\mathcal P$ count the recorded hits at each
shift $i$ from primes $q\equiv1\bmod p$. This count is at
most $v_p(a_{n+i})$, since these $p$ are odd. In bounding the
lower tail, assign $p$ to the shift with fewer such hits.
There are at most $2^{\sqrt B}=\exp(o(B))$ assignments.
For a fixed assignment take the side $\mathcal U\subseteq
\mathcal P$ with the larger reciprocal mass
$$
             A=\sum_{p\in\mathcal U}\frac1{p-1}
                \ge \tfrac12\ln(1/(2\theta))+o(1).
$$
Here Mertens' theorem is used, with $0<\theta<1/2$.
Let $N(q)$ be the number of primes from $\mathcal U$ dividing
$q-1$. From (3), including the pair moduli $pp'\le B$,
$$
   \sum_q N(q)/q=(A+o(1)) B,\qquad
   \sum_q N(q)^2/q\le(A+A^2+o(1)) B.
$$
Thus by Cauchy–Schwarz the Poisson number of hits at that
shift with $N(q)>0$ has mean at least
$(A/(1+A)+o(1))B$, uniformly in the assignment.

Choose a constant $\lambda$ with $\gamma'<\lambda<1$ and
then $\theta$ sufficiently small so the mean is at least
$\lambda B$. If any selected minimum count reaches
$\lceil3B\rceil$, the truncated divisor already contributes
at least $3\theta B\ln B$ to its logarithm. Otherwise every
hit counted on the chosen side contributes at least
$\theta\ln B$ to the lower bound on that logarithm.
Consequently the event in (2), for $4c<3\theta$, requires at
most $tB$ such hits with $t=4c/\theta$. This implication is
for the assignment realizing the minima. We bound the union
over assignments without imposing that last restriction.

Take $c$ so small that $t<\lambda$ and
$\lambda-t+t\ln(t/\lambda)>\gamma'$. The exponential Markov
bound for the Poisson lower tail is then
$\exp(-B(\lambda-t+t\ln(t/\lambda)))$. The union and the
comparison errors prove (2).

## 3. Counting the queries and the runs

Use the key precisely when $\gcd(W_n,Q)\ge\exp(4cB\ln B)$.
By (2) the number of rejections is $O(Xe^{-\gamma' B})$.
Since $Q$ has at most $(3B+2)^{\sqrt B}=\exp(o(B))$
divisors, and $0<W_n<5X$, the number of qualifying sums is
at most $5X\exp(-4cB\ln B+o(B))$ by counting multiples
of those divisors. Multiplying by $2^d$ proves the query
bound. Each query, rejection or boundary can spoil at most
$R$ runs, and $R e^{-\gamma' B}=o(1)$. This proves Section 1.

The argument gives no unconditional failure on the actual
sequence. In particular a prediction method using only weighted sums
can exploit information already encoded in their exact integer
values. The statement concerns how much additional information
would suffice under (1) being absent.

## 4. A comparison with the same weighted sums

Return to the version with the divisor test. The common divisor is small enough to allow a
comparison that also preserves **every** tested sum. Suppose
(1) is absent. Independently at each accepted block after the
initial context, either do nothing or make the change
$$
     (a_n,a_{n+1})\longmapsto (a_n+b_n,a_{n+1}-2b_n),
              \qquad b_n=\pm 2^{d-1}Q .
$$
Choose the sign so the coefficient at the even index increases.
It has room since $a_i\le i/4$ for even $i$. The decreased
entry stays positive by $\varphi(i)=i^{1-o(1)}$ and
$\ln Q=O(B^{3/2}\ln B)=o(\ln X)$. Thus every coefficient
remains in $[1,i/2]$. The edits preserve every tested $W_n$, all
entering prefixes exactly, all coefficient residues modulo
$2^{d-1}Q$, and every real tail at the starts $n-1$ exactly
by two-term cancellation. They change the totient law inside
edited blocks.

The original answers at each key agree. Changing a block flips
precisely the highest queried bit of its answer. If two blocks
in that key have different edit decisions, they now give a
strict drop to level **exactly $d$**, with exact recovery.
There are $N\asymp X$ editable blocks and $o(N)$ keys.
Hence among the $2^N$ choices at most $2^{o(N)}$ avoid
all strict drops. In fact partition every key arbitrarily into
disjoint pairs leaving at most one unused block per key.
For independent fair decisions, each pair has probability
$1/2$ of differing, independently. By the binomial lower-tail
bound all but an exponentially small fraction of choices give
$\gg X$ disjoint strict drops at this same level.

This comparison isolates the specific information that the
totient law would need to preserve under no drops. It does
not justify independent edits as a probabilistic model for
the true entries.

## 5. What happens on actual totients

The [finite scan](experiments/adjacent/returns/predict.py)
uses every key, without the divisor test, at $1\le d\le12$.
It processes the two parities separately and sums the counts.
At each parity it first reads the preceding 32 disjoint sums
to initialize the entering prefix modulo $2^{64}$. The
[full table](experiments/adjacent/returns/predict.tsv)
includes the following results at precision $d=3$.

| $X$ | Predictions | Wrong | Disjoint strict pairs with visible levels and odd pairing |
|---:|---:|---:|---:|
| 1,000 | 15 | 8 | 8 |
| 10,000 | 175 | 88 | 81 |
| 100,000 | 2,306 | 968 | 868 |
| 1,000,000 | 31,045 | 10,122 | 8,943 |

The first two counts compare each repeat with the first answer.
For the last column, separately pair successive occurrences of a
key, first with second, third with fourth and so on. Count pairs
with different answers, entering prefixes distinct modulo $2^{64}$
and a legal $X\le K\le1.03X$ giving odd pairing with signs $+1,-1$.
All mismatches in this pairing passed those checks at every tested
precision. Centers are disjoint within a row. The depth can vary
between pairs and the blocks from different parities can overlap.
Reproduce the table with
~~~sh
cd experiments/adjacent/returns
python3 -B predict.py | cmp - predict.tsv
~~~

These small scales test the implication of a failed prediction.
They give no lower bound for the asymptotic frequency of failures.
In particular, at fixed precision three, even a typical individual
entry eventually vanishes modulo eight, by the usual lower bound on
the number of distinct odd prime factors. The growing precision in
Section 1 avoids relying on a fixed low bit.
