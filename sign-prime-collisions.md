# A signed difference caused by a prime in adjacent slots

We strengthen the sign control in the
[adjacent prime construction](adjacent-prime-collisions.md) while
keeping both prime predecessors. The price is a slower growing level.
A pair of primes encodes a four-letter symbol at each possible cut.
At the first prime on which two symbols differ, its effect dominates
all other changes in the later tails.

## 1. Statement

Put $L=\ln X$, $h=\lfloor L^{1/5}\rfloor$, $A=2^h$,
$\sigma=10^{-6}$ and $R=e^{\sigma h}$. Use
$a_v=\varphi(v)/2$, $P_2=0$, $P_v=2P_{v-1}+a_v$ for $v\ge3$,
and $s_v=\sum_{j\ge1}2^{-j}a_{v+j}$.
For every sufficiently large $X$ there are a prime $R\le p\le17R$,
a delay
$$
 \lceil\log_2(8X)\rceil\le D<\lceil\log_2(8X)\rceil+16h
$$
and at least $X^{.05}$ disjoint ordered pairs $(n,n')$ in
$[2.4X,2.7X]$ such that
$$
 \begin{gathered}
 \varphi(n)=\varphi(n'),\qquad n-1,\ n'-1\text{ prime},\qquad
 |n-n'|,\ |s_n-s_{n'}|\le Xe^{-2\sigma h},\\
 p\mid n+D+1,\qquad p\mid n'+D+2,\qquad
             s_{n'+D}-s_{n+D}\asymp X/p .
 \end{gathered}
$$
The gaps are divisible by every fixed integer eventually.
The two early labels $P_{n-1},P_{n'-1}\bmod A$ are fixed throughout
and have first differing bit $m=v_2(n-n')$ with
$\sigma h<m\le h$. The signed late residue
$$
        r=P_{n+D}-P_{n'+D}\bmod 2^{D+1+h}
$$
is common, in centered representatives. At each of $\gg X/L$
common depths $K\in[X,1.03X]$ at least $X^{.05}$ pairs still
work with $a_{n-1-K}$ odd and $a_{n'-1-K}$ even.

As in the [logarithmic comparison](power-block-collisions.md#1-the-theorem),
rationality would give $r=s_{n'+D}-s_{n+D}$ exactly, hence in
particular $r>0$. We have no proof of an incompatible residue
on unbounded scales.

## 2. Preparing the products and the markers

Use the two independent product chains of
[the adjacent argument](adjacent-prime-collisions.md#2-a-set-of-multipliers-with-a-uniform-sieve-bound)
with final budgets $.20L$, but initial budget $w_0=\sigma h/10$.
As there, omit one odd prime from each of the boundedly many
exceptional moduli for the progression bound at exponent $.41$.
Denote these omitted primes by $\mathcal B$.
Take $D_0$ the least even integer at least $\lceil\log_2(8X)\rceil$.
In the pools omit also the prime divisors of every $D_0+l$ with
$1\le l\le20h$. There are $O(h\ln L)$ of these, negligible since
the smallest pool has size $L^{.65-o(1)}$. Thus the same proof gives
a common-totient set $C$ of $N\ge X^{.259}$ odd numbers through
$X^{.4}$. Every prime factor exceeds $z=L^{.64}$ and is
$L^{O(1)}$, and $\sum_{q\mid c}1/q\ll h^{-2.25}$.
The two-prefix estimate there gives, with $\psi$ any character
modulo $A$,
$$
 S(\chi,\psi)=N^{-1}\sum_{c\in C}\chi(c)\psi(c),\qquad
 \sum_{d\le Q}^{\rm sf}\sum_{\chi\bmod d}^*|S(\chi,\psi)|
             \ll Q^{.672}\qquad(R\le Q\le X^{.08}).             \tag{1}
$$
Indeed the first prefix reaching $2\ln Q$ has budget at most
$2.10\ln Q$. The largest prefix of one chain with budget
at most $\ln A$ has at least $A^{.64}$ products at most $A$.
Fixing all other factors shows that each class modulo $A$
has mass at most $A^{-.64}$ on $C$. Thus by orthogonality
and Cauchy–Schwarz for every $\chi$,
$$
             \frac1{\varphi(A)}\sum_{\psi\bmod A}
                         |S(\chi,\psi)|\le A^{-.32}.           \tag{2}
$$

As in the adjacent argument take $M$ the product of $h$ primes
$\ell_j\equiv1\bmod 2A$ in $[e^{10h},2e^{10h}]$, indexed by
$2\le j\le h+1$. For each slot $0\le j<h$ take two more primes
$$
     p_{j,1}\in[R,1.01R],\qquad p_{j,2}\in[16R,17R].
$$
Denote their product over all slots by $B$. Choose uniformly
without replacement within each pool, avoiding $\mathcal B$.
By the prime supply there and the ordinary prime number theorem,
for each squarefree $s$ we have
$\Pr(s\mid MB)\le s^{-.91}$. Moreover $MB=X^{o(1)}$.

Let $W$ be the product of odd primes through $z$ outside
$\mathcal B$. Use $u\equiv0\bmod W$, $u\equiv2\bmod4$,
$u\equiv j\bmod\ell_j$ and $(u,B)=1$. Require
$c\equiv1\bmod M$. For a word $\omega\in(\{0,1\}^2)^h$
require at every slot
$$
       cu+D_j+1+\omega_{j,b}\equiv0\pmod{p_{j,b}},
         \qquad b=1,2.                                         \tag{3}
$$
Here $D_j=D_0+16j$. Each word specifies a distinct unit class
for $c$ modulo $MB$ at fixed $u$. Call $N_0=N/\varphi(MB)$.

## 3. Recording the other prime factors

Put $Y=R^4$. At fixed $u$ record the hits on
$cu+D_0+l$, $1\le l\le20h$, by all primes $z<q\le Y$
outside $B$. Primes dividing $u$ are predetermined. For the
others the hits are distinct classes of $c$ at each prime.
If a root is zero, it requires $q\mid D_0+l$, and no $c$
is divisible by that prime by construction. Omit such roots.
Thus we have at most $20h$ nonzero classes per prime. The record
$\tau$ gives the hit or a blank at each prime.

There is one choice of $M,B$ for which the following estimates
hold uniformly in $u$ and the word. Write $n_{\omega,\tau}$
for the counts in $C$ after (3) and $c\equiv1\bmod M$,
and $n_{\omega,\tau,b}$ for the further count at $c\equiv b\bmod A$.
There is a common probability law $\mu$ of records at fixed $u$
such that
$$
 \begin{aligned}
 \sum_\tau(n_{\omega,\tau}-2N_0\mu(\tau))_+
                     &\ll N_0 e^{-.003\sigma h},\\
 \sum_\tau\max_b n_{\omega,\tau,b}
                     &\ll N_0 e^{-.00005 h}.                    \tag{4}
 \end{aligned}
$$
Also $\#\{c\in C:c\equiv1\bmod M\}\sim N/\varphi(M)$.

**Filling missing units.** At primes dividing $c$ in the record
use an independent uniform unit in place of zero. Conditional on
$c$, its true record is preserved with probability at least
$1-\sum_{q\mid c}20h/(q-1)=1-o(1)$ uniformly. Thus true counts
for nonnegative tests are at most twice the resulting expected
counts. For a nonprincipal character at $q$, the expected value
after filling is exactly the character on $c$, including zero.
Take $\mu$ to be the resulting law on all of $C$, without (3)
or the class modulo $M$.

**Finite expansion.** For any function $F$ of the records bounded
by one, expand as a sum of mixed differences from the all-blank
record, using a residue indicator for each selected hit.
Truncate after $k=\lceil h(\ln L)^2\rceil$ hits. For $t$ variable
hits the error is bounded by
$E=2^{k+1}\binom{t}{k+1}$ by stopping each branch at its
$(k+1)$-st difference, with remaining records left at their
actual values. Under independent uniform unit residues the mean
hit count is $O(h\ln L)$, so $\mathbb E E\le
( O(h\ln L)/(k+1))^{k+1}\le e^{-2k}$ eventually.

For both the truncated polynomial and $E$, each multiplicative
Fourier coefficient at nontrivial conductor $d$ is
$O(d^{-.68})$. Indeed $d$ has at most $k+1$ prime factors and
is at most $Y^{k+1}=X^{o(1)}$. At each active prime the sum of
absolute character masses over the categories is at most
$40h/(q-1)$ by complementing the blank. When at most $k/2$
primes are active the conditional mean of $E$ given their
categories is at most $e^{-2k}$ eventually. This follows by
summing over the at most $2^{k/2}$ subsets of these primes
in a term of $E$. Each subset leaves at least $k/2$ hits on
the other primes, whose factorial moment is at most
$(O(h\ln L)/k)^{k/2}$, absorbing the extra $2^{k+1}$.
Thus the coefficient is bounded by twice the product of the
indicated masses. With more active primes use the expansion
directly, at cost $\prod_{q\mid d}40h/(q-1)$ times
$\prod_{q\le Y}(1+40h/(q-1))\le e^{O(h\ln L)}$.
Both bounds suffice since $q> L^{.64}$,
$40h/(q-1)\le q^{-.685}$ eventually, and in the second case
$\ln d\gg k\ln L$. The constant coefficients are bounded by two.

**Averaging the character bounds.** The conductor on $MB$
is denoted by $s$. For any fixed $\psi$ the expected sum
of the error majorants
$$
    \sum_{s\mid MB}\sum_d d^{-.68}\sum_{\chi\bmod sd}^*
                   |S(\chi,\psi)|\,\mathbf1_{sd\ge Q_0}
$$
is $O(Q_0^{-.008})$ for $Q_0\ge R$, with $d$ ranging over
all squarefree $d\le Y^{k+1}$ supported on primes in
$(z,Y]$ outside $B$, including one.
Indeed enlarge to all squarefree $d\le Y^{k+1}$ coprime to $s$
and average $s\mid MB$ first. An integer $v=sd$ then carries weight
at most $v^{-.68}\sum_{s\mid v,\ q\mid s\Rightarrow q\ge R}s^{-.23}
\ll v^{-.68}$ since $v\le X^{o(1)}$ has $O(L)$ prime factors.
Apply (1) dyadically. Take one choice for which the majorant
at $\psi=1,Q_0=R$ is at most $e^{-.004\sigma h}$ and at $Q_0=e^{.01h}$
both its value at $\psi=1$ and its average over $\psi$ are
at most $e^{-.00006h}$.
Markov's inequality gives these simultaneously.

By character inversion of the class modulo $MB$, normalized
by $N_0$, each character modulo $MB$ appears with a unit
coefficient. The primitive product with a record character of
conductor $d$ has conductor $sd$ since $M$ has no primes
through $Y$ and the markers were omitted. Each such primitive
product occurs at most once, and the filling gives precisely
its ordinary average on $C$, even for nonunits. Thus the
component $s=1$ is the unconditional average
on $C$. All remaining terms for the truncated polynomial and
its error have $sd\ge R$ and are covered by the first majorant.
The average of $E$ on $C$ is itself $O(e^{-.004\sigma h})$,
since $d\ge R$ is covered by that majorant, and fewer than
$R^2$ characters with $d<R$ have coefficient at most $e^{-2k}$
by the independent mean of $E$. Thus the same comparison holds
for $F$. Explicitly, the normalized filled expectation of $F$
on the word class differs from its $\mu$-average by
$O(e^{-.004\sigma h})$, uniformly in $F$. Taking $F$ to indicate the set of positive discrepancies
and undoing the filling proves the first part of (4).
The class count modulo $M$ follows likewise using only $d=1$.

For the second part choose one label $b(\tau)$ for each record.
The condition $c\equiv b(\tau)\bmod A$ inserts an average over
$\psi$ of $\psi(c)\overline{\psi(b(\tau))}$, choosing unit labels.
Expand the record function separately for each $\psi$.
The truncation error in absolute value is bounded by the
normalized mean of $E$ on the specified class modulo $MB$.
For $sd\ge e^{.01h}$ this error and the truncated main expression
are covered respectively by the untwisted and averaged bounds
at $Q_0=e^{.01h}$. For smaller products the
truncated expression costs $O(e^{.02h} A^{-.32})$ by (2),
since $s,d$ are determined by the product for fixed $M,B$.
For the error on these smaller conductors use the independent
mean $e^{-2k}$ per coefficient and the trivial bound on the
character sums. Maximizing the labels and undoing the filling
proves the second part of (4).

## 4. Keeping prime predecessors

Keep the elements of $C$ equal to $1\bmod M$ in a most populated
dyadic interval $[Z,2Z)$, giving $\gg N/(L\varphi(M))$ choices.
Put $U=X/(ZMW)\ge X^{.6-o(1)}$. For each such $c$ and each word,
$u$ has one prescribed class modulo $4MWB$. Requiring $cu-1$
prime in $[2.45X,2.55X]$ gives $\gg U/(BL)$ choices by the
[uniform prime progression bound](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
at exponent $.41$. Indeed $4cMWB\le X^{.4+o(1)}$ avoids the
exceptional divisors and the class is reduced. The residues at
$\ell_j$ are $j-1$ and at each marker are $-D_j-2-\omega_{j,b}$,
all nonzero there. At factors of $cW$ the residue is $-1$.

Requiring $(c,u)=1$ still leaves this lower bound. For each
prime $q\mid c$ the extra class $q\mid u$ increases the prime
modulus by a factor $q=L^{O(1)}$. By the
[Brun–Titchmarsh bound](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44)
the total loss is
$$
       \ll \frac{U}{BL}\frac{4cMWB}{\varphi(4cMWB)}
                     \sum_{q\mid c}1/q=o(U/(BL))
$$
by Mertens' bound $O(\ln L)$ on the ratio and Section 2.

There are $O(U)$ possible multipliers before the word condition,
since $u$ is in one class modulo $4MW$ in an interval of length
$O(X/Z)$. The total incidences are
$\gg U N_0 4^h/L^2$ since $B/\varphi(B)=1+o(1)$, and (4)
bounds each multiplier's count by $O(N_0 4^h)$.
Thus $\gg U/L^2$ multipliers have at least
$c_1 N_0 4^h/L^2$ vertices each, for some fixed $c_1>0$.
Within any one multiplier the vertices $n=cu$ have a common
totient. The condition on $\ell_j$ gives
$\ell_j\mid n-j$ and hence $A\mid a_{n-j}$ for
$2\le j\le h+1$. Therefore
$$
                  P_{n-2}\equiv0\pmod A,\qquad P_{n-1}\equiv(u/2)c-1\pmod A.
                                                                    \tag{5}
$$
The second label is a bijective transform of $c\bmod A$.

## 5. Four choices at each cut

At fixed retained $u$ discard whole word-record cells with count
above $4N_0\mu(\tau)$. By the first part of (4) this
deletion loses $O(N_0 4^h e^{-.003\sigma h})$ vertices.
Also discard any record for which
one early label has more than
$N_0 4^h e^{-.00002h}\mu(\tau)$ remaining vertices in total.
By the second part of (4) such records have total $\mu$-mass
$O(e^{-.00003h})$, so the loss is negligible by the word cap.
Choose one remaining record with at least
$c_1 N_0 4^h\mu(\tau)/(4L^2)$ vertices.

For precision about the size of this record, discard before
making the choice all records with more than $k$ hits among
the variable primes. They are bounded by $E$, whose normalized
mean on each class was proved negligible in Section 3.
The number of remaining records is at most
$(1+20hY)^{k+1}=X^{o(1)}$. We can therefore also require the
chosen record to contain $N_0 4^h X^{-o(1)}$ vertices, by
discarding all records failing the displayed relative lower
bound and choosing a largest remaining record.

Partition this record further by the following data.

* Bin $n$ and the truncation of $s_n$ through $\lceil3\log_2 X\rceil$
  terms separately at width $Xe^{-2\sigma h}/2$.
  The omitted tail is $O(X^{-2})$.
* Fix $n$ modulo $\operatorname{lcm}(1,\ldots,\lfloor\ln h\rfloor)$
  and modulo all omitted primes in $\mathcal B$ through $z$.
* Fix the first $\lceil\sigma h\rceil$ bits of the label (5).

There are at most $e^{5\sigma h}$ parts for large $X$. A largest
part $\mathcal G$ has size at least $X^{.259-o(1)}$. Each word
occupies at most a fraction $4^{-h}e^{6\sigma h}$ and each early
label at most a fraction $e^{-13\sigma h}$ of this part, by the
caps and the relative lower bound above. Distinct labels give
the required level and gap by (5).

The Euler products at $n+D_0+l$, $1\le l\le20h$, through $Y$
omitting the markers are now fixed. Denote them by $F_l$.
Indeed the factors through $z$ are fixed by $W$, parity and
the extra classes, and all larger ones by the record.
At least $.1h$ slots $j$ satisfy
$$
               F_{16j+1}\ge .5,\qquad F_{16j+2}\le .5 .         \tag{6}
$$
The second inequality follows from parity. For the first,
the mean over $j$ of the sum of reciprocals of odd primes
in that product is at most
$\sum_{r\ge3}r^{-2}+h^{-1}\sum_{q\le Y}1/q<.41$, since each
odd prime hits one class modulo that prime. Here the first sum
is over integers. Use Markov's inequality and
$\prod(1-x)\ge1-\sum x$ for factors in $[0,1]$.

At each slot in (6) color a vertex heavy if its late label
$P_{n+D_j}\bmod 2^{D_j+1+h}$ has at least
$B_*=\lceil X^{.057}\rceil$ occurrences in $\mathcal G$, and
light otherwise. We claim there is a slot in (6) and two sets
of at least $|\mathcal G|e^{-2h}$ vertices with the same color
there but different early labels and different symbols at that
slot, each set constant in all three data.

Indeed call a triple of color, early label and symbol popular
at the slot if it has that many occurrences. Removing all
nonpopular occurrences at all slots loses at most
$8hA|\mathcal G|e^{-2h}=o(|\mathcal G|)$ vertices.
If the assertion fails, at each slot and for each color the
popular label-symbol combinations either have just one symbol
or just one label, unless empty. This follows by considering
two combinations of different symbols. Discard the single
labels in the latter case across all slots and colors, losing
at most $2h|\mathcal G|e^{-13\sigma h}$. The remaining vertices
can have at most two symbols per slot in (6), hence use at most
$4^h2^{-.1h}$ words. The word cap makes this impossible.

## 6. The sign and the common late residue

At such a slot $j$ put $D=D_j$. Let $b$ be the first differing
bit within its symbol, and put $p=p_{j,b}$. Orient $n,n'$ so that
their bits there are respectively zero and one. The marker
positions are distinct from all earlier block arguments modulo
their own prime, since $p> D+2$. For $1\le l\le20h$ let
$F_l(n)$ include the markers as well.
For any cross pair between the two sets, replacing the linear
numerators on both sides by $n$ gives
$$
 \frac4n(s_{n'+D}-s_{n+D})
   =\sum_{a=1}^{20h-16j}2^{1-a}
          (F_{16j+a}(n')-F_{16j+a}(n))+o(1/R).
$$
The errors are $O(e^{-2\sigma h}+L/X+L/Y+2^{-4h})$.
Each marker prime hits only its indicated position. Thus earlier
slots contribute nothing. At the chosen slot the difference is
$$
     (F_{16j+1}-F_{16j+2}/2)
       \sum_{t=1,2}\frac{\omega'_{j,t}-\omega_{j,t}}{p_{j,t}}
                  +O(R^{-2}).
$$
By (6) its main term is at least
$\tfrac14(1/(1.01R)-1/(16R))$ if $b=1$,
and at least $1/(68R)$ if $b=2$.
Later slots contribute in absolute value at most
$4\sum_{l\ge1}2^{-16l}/R<.001/R$ by telescoping products.
This proves the signed estimate uniformly on the entire rectangle.

Finish by [the matching argument](adjacent-prime-collisions.md#5-matching-in-the-two-colors).
In the heavy case there are at most $|\mathcal G|/B_*$
labels on each side, so take one largest label on each side
and match arbitrarily. This gives $X^{.057-o(1)}$ disjoint
pairs with common late residue. Otherwise all retained
multipliers give light rectangles, totaling
$X^{.6+2\cdot.259-o(1)}$ ordered pair occurrences.
Fix the slot, the symbols, both early labels and the signed
late residue at cost $X^{1+o(1)}$. Any endpoint then has at
most $2B_*X^{o(1)}$ occurrences since each multiplier divides
that endpoint and the opposite late label is fixed once
the endpoint and orientation are specified. Greedy matching
gives $X^{.061-o(1)}$ disjoint pairs. In both cases
[the prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ legal depths per pair with the first current
position prime $3\bmod4$ and the other half-totient even.
Counting incidences leaves $\gg X/L$ common depths with at
least $X^{.05}$ pairs each. This proves the assertion.
