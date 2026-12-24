# A two-step drop and return on three prime forms

This construction concerns the block in
[exact returns](exact-returns.md#4-exact-two-step-returns).
It uses no prior equal incoming totient. Sharing one prime
between opposite corners of the block leaves only three prime
forms. All three versions below are conditional.

* Qualitative Dickson for three forms gives strict drops at
  every prescribed minimum starting level, with a visible
  interior split.
* A fourth prime gives an **exact prescribed starting level**
  with all levels visible.
* The Hardy–Littlewood prediction for three forms gives visible
  levels at arbitrarily large scales, with many disjoint pairs.
  The starting level can tend to infinity.

## 1. The three forms

Write $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$, $\Delta f_j=f_{n+j}-f_{v+j}$,
$M_j=1+v_2(\Delta P_j)$. Use
$$
   n=46x,\qquad v=52x-1,\qquad
   x,\quad (46x+1)/7,\quad (52x-1)/21\quad\text{prime}.          \tag{1}
$$
For large $x$ the four totients are
$$
  \begin{array}{c|cc}
        & 0 & 1\\ \hline
   n & 22(x-1)& 6(46x-6)/7\\
   v & 12(52x-22)/21&24(x-1).
  \end{array}
$$
Thus
$$
 \Delta\varphi_0=-6(9x+11)/7,\qquad
 \Delta\varphi_1=-2\Delta\varphi_0,\qquad
 \Delta P_1=4\Delta P_{-1},\qquad \Delta s_1=4\Delta s_{-1}.
                                                                    \tag{2}
$$
Prescribe $x=19\bmod441$ and $x=1\bmod8$. The three forms
are integral and units at $2,3,7$, since at $19$ the two
quotients are $125,47$ and their parities stay odd. We get
$v_2(\Delta\varphi_0)=3$. Hence if $M_{-1}\ge4$ then
$$
                       M_0=3,\qquad M_1=M_{-1}+2.               \tag{3}
$$

Here and below qualitative Dickson for $k$ forms means that
any $k$ pairwise nonproportional linear forms with integer
coefficients and positive slopes, with no fixed prime divisor
of their product, are simultaneously prime infinitely often.

Fix $s\ge7$. For $1\le j\le s$, the forms $n-j,v-j$ are
nonproportional to the three prime candidates. The only
negative constant in (1) occurs on $52x-1$, which cannot be
proportional to $46x-j$ since $52j\ne46$. Force every such
entry to have at least $s+2$ distinct odd prime divisors,
using new primes one at a time and a single class for $x$ at
each. Omit the primes of existing moduli, slopes, denominators
and nonzero determinants with the prime candidates. Thus the
prime candidates stay units and all remaining primes exceed
three. On this fixed progression Dickson for three forms gives
arbitrarily large examples. We have $M_{-1}\ge s+1$ since
all these half-totients vanish modulo $2^s$. This level is
finite because $v>n$ and the prefixes are strictly increasing.

The strict drop is therefore genuine. This first argument alone
need not put the starting level below a legal depth.

## 2. Exact visible recovery with four prime forms

Keep (1) and the initial classes at $2,3,7$, but prescribe
a fixed large prime $Q$ with
$v_2(Q-1)=s-3$. Such primes exist by Dirichlet's theorem.
Choose it away from the determinants of $26x-1$ with the
three forms and from all their slopes and denominators.
Set $26x-1=Q\bmod Q^2$. Require the additional prime
$$
                              p=(26x-1)/Q .
$$
This fourth form stays a unit at $Q$, at two, and at $3,7$
since $26\cdot19-1=493$ is a unit there. The other three stay
units at $Q$. Since $x=1\bmod8$ and $Q=1\bmod16$ we have
$v_2(p-1)=3$, giving $v_2(\varphi(v-1))=s$ from $v-1=2Qp$.

Use the same preceding divisibilities as before except at
$v-1$. No other indicated entry is proportional to the new
form since $26j=46$ has no integer solution. All other primes
are at least five. At primes dividing a slope the corresponding
form is a nonzero constant modulo that prime, since the only
original constant terms before division are zero for the
unit-slope form $x$, and $\pm1$ for the others. This proves
admissibility on the resulting progression. By qualitative
Dickson for four forms there are arbitrarily large examples
with
$$
                        (M_{-1},M_0,M_1)=(s,3,s+2).             \tag{4}
$$

For each such pair take $.385n\le K\le.395n$. The positions
$n-1-K,v-1-K$ are legal at all three depths $K,K+1,K+2$
with signs $+1,-1$. The [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg n/\ln n$ choices. Since the
levels are fixed, these are actual midpoint levels on the
finite columns. The same legal depths and parity apply to the
other versions at every visible slot.

## 3. Visible levels from the three-form asymptotic

Assume the Hardy–Littlewood asymptotic for (1) restricted to
any fixed admissible progression. Only two consequences are
needed. In any proportional interval such a progression gives
$\gg X/(\ln X)^3$ triples. At every sufficiently large fixed
prime $p$ not dividing the progression modulus, the residue
of $x$ is asymptotically uniform among the $p-3$ allowed
classes. This follows by applying the asymptotic to each of
the classes, since the local factors on these subprogressions
are identical.

Then at unbounded integer scales $X$, for each fixed $s\ge7$,
we obtain $\gg_s X/(\ln X)^3$ disjoint pairs with
$$
 \begin{gathered}
 X\le n\le1.005X,\quad n<v<1.14X,\quad
 s+1\le M_{-1}\le\lfloor .30X\rfloor,\quad M_0=3,\quad
 M_1=M_{-1}+2.
 \end{gathered}
$$
At $\gg_s X/\ln X$ common depths $K\in[.389X,.394X]$ we get
$\gg_s X/(\ln X)^4$ of these pairs with odd pairing.
Indeed each pair contributes at $\gg X/\ln X$ depths even
on this smaller common interval by the argument in Section 2.
Sum incidences on a subcollection of size
$\asymp_s X/(\ln X)^3$ and discard depths below half the average.
The positions are disjoint for fixed $K$ by parity and injectivity
of $n,v$ in $x$.

### Keeping the real difference nonzero

Fix $P_0>10^4$ exceeding all prime divisors of slopes,
denominators and nonzero determinants among (1) and $n+2$,
using the three prime candidates in (1).
Put $c_0=\prod_{p\le P_0}(1-1/p)$ and choose $J$ with
$2^{-J}<c_0/1000$. Use the progression of Section 1,
adding conditions
$$
                \frac{\varphi(v+j)}{v+j}<c_0/1000,\qquad
                             2\le j\le J .
$$
For each such $j$ prescribe divisibility of $v+j$ by a
disjoint finite set of primes whose factors $1-1/p$
multiply to less than $c_0/1000$. This is possible by divergence
of the prime reciprocal sum. Choose all new primes, including
the preceding divisibility primes in Section 1, above $P_0$
and avoid simultaneous divisibility of $n+2$ or a prime
candidate. The determinants are nonzero since neither
$52/46$ nor $104/46$ is integral, and the earlier entries
with negative constant cannot be proportional to $n+2$.

Write $W$ for the resulting fixed progression modulus.
Among prime triples in the required interval the limiting
upper mean of
$$
                      \sum_{p>P_0,\ p\mid n+2}1/p
$$
is at most $\sum_{m>P_0}1/(m(m-3))<.01$. Indeed this bound
holds for every fixed truncation at $Z$ by the local
uniformity above. For $Z<p\le(\ln X)^2$ outside $W$,
restricting to $p\mid n+2$ leaves $\ll_W X/(p(\ln X)^3)
+O_W(X^{.06})$ prime triples. To see this, parameterize the
progression by $x=x_0+Ww$ and apply the
[one-progression upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
to $w$ in one class modulo $p$, using three forbidden
classes at all primes above $P_0$ through $X^\alpha$ except
divisors of $Wp$. The same square-weight proof applies since
$3^{\omega([l,k])}\le lk$ for those primes, and Mertens'
product gives the third power of the logarithm. This bounds
the omitted mean through $(\ln X)^2$ by $O_W(1/Z)+o(1)$.
Larger prime divisors contribute $O(1/\ln X)$ pointwise.
Take $Z$ to infinity after $X$.

Thus at least half the triples have $\varphi(n+2)/(n+2)
\ge c_0/2$, by Markov and $\prod(1-z_i)\ge1-\sum z_i$
for $0\le z_i\le1$. For them
$$
 s_{n+1}\ge c_0 X/8,\qquad
 s_{v+1}\le (v+J)c_0/2000 +2^{-J}(v+J+2)
               <c_0 X/16
$$
for large $X$. Hence $\Delta s_{-1}=\Delta s_1/4\gg X$.

### The upper bound on the first level

Let $T=\lfloor .30X\rfloor$, $N=X-2$, $Y=\lceil .15X\rceil$.
Use $P_i+s_i=2^{i-1}(S-3/4)$, where
$S=\sum_{j\ge1}2^{-j}\varphi(j)$. If $S$ is rational with
odd denominator part $q$, then $2^T\mid\Delta P_{-1}$
would imply $q\Delta s_{-1}\in 2^T\mathbb Z$. This contradicts
$0<q\Delta s_{-1}=O_q(X)$ for the selected triples.

If $S$ is irrational use the
[successive approximation argument](narrow-prime-collisions.md#1-an-exact-test).
If every sufficiently large integer $X$ has some pair with
$2^T\mid\Delta P_{-1}$ in our interval, set
$$
 z=2^{v-1-N}-2^{n-1-N},\qquad b=N-1-T .
$$
Then $1\le z\le2^Y$ and $\|z2^b S\|\ll X2^{-T}$
by the same prefix identity. This yields an approximant
$a/(z2^b)$ to $S$ with error $\ll X2^{-T-b}/z$.
Distinct approximants at successive scales have separation
at least $1/(zz'2^{\max(b,b')})$, which exceeds the sum of
the errors for large $X$ since $b,Y$ have bounded jumps and
$T-Y\gg X$. They must eventually be identical, contradicting
irrationality. Hence at unbounded scales all selected triples
give the desired upper bound.

These are large-error returns. In particular (2) gives
$|\Delta\varphi_0|\asymp n$, so $\Delta s_0$ and
$\Delta s_{-1}$ cannot both be $o(n)$. The argument does
not imply irrationality or the equal incoming condition of
[the six-prime construction](six-prime-return.md).

## 4. A finite example without hypotheses

Trial division verifies the three primes $11599201,76223321,
28721831$ of (1), giving $n=533563246$ and $v=603158451$.
For $i=0,\ldots,7$ the differences
$\varphi(n-1-i)-\varphi(v-1-i)$ are
$$
 \begin{array}{rrrr}
 43119568 &-355155888 &320184384 &-425341774\\
 229407872 &-136885056 &77878080 &-328726104 .
 \end{array}
$$
Their weighted sum with weights $2^i$ is $256\bmod512$.
All earlier terms vanish in this modulus since they have
even differences. Hence the levels are $(8,3,10)$.
The depth $K=208089671$ gives positions $325473574$ and
$395068779$, with totients $162736786$ and $218363040$.
The signed difference of their half-totients is odd.
