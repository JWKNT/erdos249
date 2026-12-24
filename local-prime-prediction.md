# How much of the earlier arithmetic can reveal the later prime?

The [prime beyond the blocks](prime-from-block.md) would be
recoverable under rationality by rounding a short word of the
earlier weighted sum. Here we show **unconditionally** that
even adaptive access to many of the actual prime divisors of
those earlier arguments gives a very small success probability.
We also shorten the word to within $O(\ln\ln X)$ bits of the
information bound.

## 1. The sample and the observations

Fix $0<\epsilon<1/2$ and $C>0$. Use the construction of
[the prime test](prime-from-block.md#2-insert-one-prime), with
$L=\ln X$, $T=c\sqrt L$, $G=\ln L$, $Y=e^{8T}$ and
$B=X/2^{A+M_0}=\exp(T/2+O(G))$. Take $c$ sufficiently small
also in terms of $\epsilon,C$. The margin in the level bounds
of that construction can be fixed at $1/2$ throughout.

Choose one interval for $N_k$ of length $H=X^{1-\epsilon/4}$.
We may fix two original indices $2\le i<j\le k$, a common gap
and levels, and a set $\mathcal P$ of $\gg B/\ln B$ primes in
$[B,2B]$ as in Section 3 of the prime test. The only change is
the longer bin. For each prime take a sample of
$\gg\mathcal N_p H/X$ parameters in that interval as there.
The constants in these lower bounds are uniform. This follows
by the same bin upper bound and incidence count since
$\mathcal N_p H/X=H X^{-o(1)}$.

Pick $p$ uniformly from $\mathcal P$, then pick one parameter
uniformly from its sample. Thus $p\mid N_k+A+1$, outside both
blocks. The positions have the equal totients and first splits
of the construction. Every pair admits odd pairing at $\gg X/L$
legal depths. We use the sample before picking a common depth.

Write $W,t_0$ for the progression **before** inserting the
prime and put
$$
             s=(t-t_0)/W,\qquad N_l=U(Qt+h_l).
$$
All construction data common to the sample are public, including
the bin, the two indices and the set $\mathcal P$. A predictor
may mix the following two kinds of query in any order.

* Ask for $s\bmod d$, for an arbitrary positive integer $d$.
  The least common multiple of all moduli queried along each path
  must be at most $X^{1-\epsilon}$.
* For any prime $\ell\le Y$ ask whether $\ell$ divides
  $N_i+a$ for an offset $0\le a\le N_j-N_i+A$. At most $CT$
  distinct offsets may be tested **per prime** along each path.
  The offsets may differ between primes.

The next query can depend on all previous answers. Computation
between queries is unrestricted. The second kind of query can
read, for example, all prime factors through $Y$ at any $CT$
earlier positions, without multiplicities. The first kind alone
can read the residue of $N_i$ at every prime through
$(1-2\epsilon)\ln X$, by the prime number theorem.

**Theorem.** For every such predictor the probability of correctly
identifying $p$ is at most
$$
                 O_{\epsilon,C}\left(\frac{L}{B}\right).        \tag{1}
$$
All tuple constants are fixed. If there are no first-kind queries,
or all their moduli are coprime to every member of $\mathcal P$,
the bound improves to $O_{\epsilon,C}((\ln B)/B)$.
Allowing an arbitrary extra string of $a$ bits multiplies the
bounds by at most $2^a$. In particular even a fixed positive
fraction below $\log_2 B$ extra bits gives vanishing success.
The theorem holds for randomized predictors by fixing their coins.
It is a statement about the actual integers in the sample.

## 2. A common model for answer paths

For each prime $\ell$ start with a uniform residue of $s$,
with independent uniform lifts to prime powers as needed.
Use independent choices at different primes. At the model
primes $\ell\le Y$, $\ell\nmid W$, condition on avoiding
the original form roots and the original forward exclusions,
**including** the root for $N_k+A+1$. Call the remaining set
$R_\ell$ and its size $r_\ell$. These primes all exceed
$Z_1=L^{.56}$, and $r_\ell=\ell-O_k(T)$. At the other primes
there is no conditioning. Only finitely many primes and prime
powers are used on any finite query tree. Moduli determine their
residues by the Chinese remainder theorem.

This model does not depend on $p$. The actual inserted class
at $p$ is outside $R_p$. However, if no first-kind query has
yet used a multiple of $p$, then all the second-kind answers
at $p$ are negative on the actual sample. They exclude at
most $CT$ residues under the common model since $p>UQ$.
Their model probability jointly is at least
$1-CT/r_p=1-o(1)$. This comparison holds for a **specified
path**, which is what the proof uses.

The size of each modulus in the sieve below must remain controlled.
In each band
$$
           8T/2^{l+1}<\ln \ell\le 8T/2^l,\qquad l\ge0,
$$
of model primes count distinct positive second-kind hits obtained
**before** a first-kind query reveals that prime's residue.
Count at most one hit per prime. Stop the tree as soon as the
count in any band reaches $m=\lceil C_1T\rceil$. In the common
model the total probability of stopping this way is $O(e^{-3T})$
for large enough fixed $C_1$.

Indeed before the first hit or full revelation, the conditional
probability of a hit at a query to $\ell$ is at most
$1/(r_\ell-CT)\le2/\ell$. Answers at other primes impose no
further condition once the path is specified. Within one band
the sum of these upper bounds along every path is at most
$2CT\sum 1/\ell=O_C(T)$ by Mertens. Exponentiating the hit
count and compensating at each step by $\exp(-(\mathrm e-1)2/\ell)$
gives a nonnegative supermartingale for the counted trials.
Markov's inequality gives a bound $\exp(O_C(T)-m)$ per band.
Sum over $O(\ln L)$ bands. The tree can be assumed finite by
omitting repeated or determined queries, since at fixed $X$
the offered information is finite.

## 3. A uniform upper bound for a path

For an ordinary or stopped path $E$ let $D$ be the least common
multiple of its first-kind moduli. We claim that for every
$p\in\mathcal P$ with $p\nmid D$,
$$
             \Pr(E\mid p)\ll_{\epsilon,C}\Pr_*(E),             \tag{2}
$$
where the star denotes the common model. This also holds for any
initial segment of a path before stopping.

Ignore inconsistent paths. Remove the negative tests at $p$ at a
factor of at most two in model probability, as in Section 2.
A positive test there makes the actual path impossible. At primes
of $W$ all second-kind answers are deterministic. The first-kind
answers give one class modulo $D$. Include in its modulus every
model prime with a positive test and not already in $D$, obtaining
a modulus $D'$ and one class modulo it. Such a test determines
a unique class since $UQ<Z_1$. By the band caps
$$
               D'\le D\exp(16mT)\le X^{1-7\epsilon/8}           \tag{3}
$$
after decreasing $c$. All conditions on primes in $D'$ must
be consistent with this class and their original allowed sets.
Else the actual path has zero mass. At remaining model primes
other than $p$, the extra negative tests remove $b_\ell\le CT$
classes of $R_\ell$. Thus, up to the omitted factor at $p$, the
model probability is exactly
$$
    \frac1{D'}\prod_{\substack{\ell\mid D'\\\ell\ \mathrm{model}}}
               \frac{\ell}{r_\ell}
             \prod_{\substack{\ell\ \mathrm{model}\\\ell\nmid pD'}}
               \left(1-\frac{b_\ell}{r_\ell}\right).            \tag{4}
$$

In the actual sample write $s=s_p+pv$ using the inserted class.
Since $p\nmid D'$, the required class gives one progression
in $v\bmod D'$. The interval in $v$ for the bin has length
at most $H/(UQpW)+1\asymp x_p H/X$, with $x_p$ as in the prime
test. Use the whole bin for the upper bound, even if the sample
was taken in a subinterval. The progression length in its own
parameter is at least $X^{5\epsilon/8-o(1)}$ by (3).

Apply the [upper sieve with a relative approximation](avoidance-transfer.md#5-bounded-valuations)
on this progression. At the model primes not dividing $pD'$
use the remaining $r_\ell-b_\ell$ classes. At $Y<\ell\le X^\kappa$
outside $pWD'$ sieve out the $k$ roots of the candidate forms.
The resulting upper bound for the number on the path is
$$
 \ll \frac{x_p H}{XD'}
   \prod_{\substack{\ell\ \mathrm{model}\\\ell\nmid pD'}}
      \frac{r_\ell-b_\ell}{\ell}
   \prod_{\substack{Y<\ell\le X^\kappa\\\ell\nmid pWD'}}
      (1-k/\ell).                                              \tag{5}
$$
Here $\kappa>0$ is fixed, smaller than the roughness exponent and
sufficiently small in terms of $k,\epsilon$. For clarity, use
Selberg weights through $X^{\epsilon/1000}$, choosing $\kappa$
so that the mean log divisor is below $(\epsilon/3000)L$.
Take the relative upper polynomial from
[Section 3 of the lemma](avoidance-transfer.md#3-relative-polynomial-estimates)
for the enlarged avoidance event. Its moduli are at most
$X^{\epsilon/1000}$ on decreasing $c$, since the exclusions are
still $O_{k,C}(T)$ per prime. The uniform measure for its constant
coefficient is unchanged by the progression substitution at the
remaining primes. Multiplying the upper polynomial by the
nonnegative sieve square keeps the same constant coefficient
in every class. As in the lemma, the total error is at most
$O(X^{10\epsilon/1000})$ by complete periods and rounding.
This is absorbed even on this one path, since the products
in (5) are $\ge\exp(-O_{k,C}(T\ln L))$.

Skipping the primes of $D'$ above $Y$ costs $1+o(1)$, since
$\omega(D')=O(L)$. With no extra restrictions the two products
in (5) together are $\ll \mathcal N_p/x_p$ by Mertens, exactly
as in the avoidance lemma. Removing the model primes in $D'$
and adding the negative tests introduces precisely the two
products of (4). Divide (5) by the sample lower bound
$\gg\mathcal N_p H/X$ to prove (2). No sum of absolute
rounding errors over different paths is needed.

## 4. Accounting for a first query that reveals the prime

Fix the predictor. If a first-kind query ever uses a multiple of
the inserted prime, stop just **before** the first such query.
Apply (2) at that node, when the previous modulus is still
coprime to $p$. Sum this estimate over primes with weight
$1/|\mathcal P|$. Along each common-model path the number of
distinct possible first encounters is at most
$\ln(X^{1-\epsilon})/\ln B$, since all such primes divide
the final least common multiple. Thus the probability of any
encounter is
$$
              \ll \frac{L}{|\mathcal P|\ln B}.
$$
Before any encounter the probability of reaching a band cap
is $O(e^{-3T})$ by (2) and Section 2. At all remaining leaves,
sum (2) only for the prime output at that leaf. The model
probabilities of these leaves sum to at most one, so the
success contribution is $O(1/|\mathcal P|)$. Together these
give (1). If an additional string is supplied, run the
argument separately for every possible string and take a
union bound, even if the string is chosen using the whole input.

## 5. A shorter word and a sufficient test

Keep $u,C_X,g_j$ from the [rounding argument](prime-from-block.md#4-recovering-the-prime-under-rationality),
using the left endpoint of the longer bin for $C_X$.
Conditional on rationality, its estimate becomes
$$
       |u-C_X/p|\ll_k Be^{-2T}+G2^{-A-M_0}+X^{-\epsilon/4}.
$$
The right side is $o(2^{-g_j}/B)$ since $g_j=O_k(G)$,
$G=o(T)$ and $B=\exp(T/2+O(G))$. By (4) of that argument
$C_X/p\ge2^{-g_j}/32$ and $C_X/p<0.35$ for large $X$.
Consequently it suffices to use
$$
 b=\lceil\log_2 B\rceil+g_j+12,\qquad u_b=2^{-b}\lfloor2^b u\rfloor .
$$
Indeed $u_b>2^{-g_j}/40$ and
$$
 |C_X/u_b-p|\le 2B\frac{2^{-b}+o(2^{-g_j}/B)}{u_b}<1/4 .
$$
This word uses just $\log_2 B+O_k(\ln L)$ bits. By (1) any
additional string giving success probability at least $1/2$,
even with the adaptive queries, must have length at least
$\log_2 B-\log_2 L-O_{\epsilon,C}(1)$.

More generally suppose $v$ is **any** circle-valued output of
the permitted queries, without extra bits. Under rationality,
for every $R\ge1$ we must have
$$
         \Pr\big(\|u-v\|\le R 2^{-g_j}/B\big)
                      \ll_{\epsilon,C} RL/B .                  \tag{6}
$$
In fact the points $C_X/p$ for primes in $\mathcal P$ are
separated by at least $2^{-g_j}/(64 B)$ by subtraction, so on
this event one can list $O(R)$ possibilities and (1) applies
to each list position. For example a success probability
$B^{-1/3}$ within $2^{-g_j}/\sqrt B$ at unbounded scales would
prove irrationality. A constant output is allowed.

This compares two types of information about the same earlier
arguments. The actual weighted sum uses middle and low digits of
their half-totients. The queries alone do not give those digits.
We have no approximation to that sum contradicting (6).
