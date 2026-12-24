# An exact extra jump immediately after the equal-totient step

The [single-pair experiment](experiments/adjacent/single_pair.md)
found most of its small normalized errors when the entering
totient difference tied the valuation of the preceding contribution.
Here we force that tie and **choose the number of extra bits**
on the same two positions. The gap still gives the first level.
The centers are odd, with composite predecessors. We use two
prime factors on opposite sides of one center.

## 1. Result

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$, and write
$\Delta F_j=F_{n+j}-F_{v+j}$ and $\nu=v_2$. Fix $\eta>0$. For
a sufficiently small $c=c(\eta)>0$ set
$$
       L=\ln X,\qquad H=\lfloor c\sqrt L\rfloor,\qquad
       J=\lfloor H/\ln L\rfloor .
$$
At every sufficiently large $X$ prescribe any integer $1\le G\le H$.
There are $\gg H$ choices of $m$ in $[H,440H]$ with the following
property, separately for each choice. At each of $\gg X/L$
depths $K\asymp X$ there are at least $X^{1-\eta}$ disjoint pairs
$n<v$, both of order $X$, with
$$
 \begin{gathered}
   \varphi(n)=\varphi(v),\qquad \nu(v-n)=m,\qquad
   a_{n-1-K}\text{ odd},\qquad a_{v-1-K}\text{ even},\\
   \nu(\varphi(n+1)-\varphi(v+1))=m+2,\\
   1+\nu(\Delta P_{-1})=m,\qquad
   1+\nu(\Delta P_0)=m+1,\qquad
   1+\nu(\Delta P_1)=m+2+G.                                    \tag{1}
 \end{gathered}
$$
Thus the two positions $n-1-K,v-1-K$ with coefficients $+1,-1$
give the indicated midpoint levels at $K,K+1,K+2$ with odd
current pairing throughout. Also
$$
   \Delta P_0=2\Delta P_{-1},\quad \Delta s_0=2\Delta s_{-1},
   \qquad v-n\ll Xe^{-H},\qquad
   \max_{-1\le j\le1}|\Delta s_j|\ll X2^{-J}.                    \tag{2}
$$
In particular $G=H$ gives a gain of order $\sqrt{\ln X}$
from cancellation alone. Even then our upper bound on
$|\Delta s_1|/2^{m+2+G}$ grows with $X$. Irrationality would
follow from a sequence on which this ratio tends to zero.

### How the tie works

Put $M=m+2+G$. We make $P_{n-2},P_{v-2},a_{v-1},a_{v+1}$
all vanish modulo $2^M$. On writing $n=2z+1$ with $z$ odd,
the desired cancellation is
$$
 \nu(\varphi(z))=m,\qquad
             \frac{2\varphi(z)}{\varphi(z+1)}
                         \equiv -1+2^G\pmod{2^{G+1}} .          \tag{3}
$$
The fraction in (3) is a 2-adic unit, with common factors of
two canceled. Indeed $\varphi(n-1)=\varphi(z)$ whereas
$\varphi(n+1)=2\varphi(z+1)$. Thus $\nu(\varphi(n+1))=m+2$ and
$$
 \nu(4\varphi(n-1)+\varphi(n+1))=m+2+G .
$$
This last combination is $2\Delta P_1\bmod 2^{M+1}$ by
$\Delta a_0=0$. The recurrence proves (1). To get the incoming
equality we will arrange $n=au$ and $v=bu$ with
$\varphi(a)=\varphi(b)$ and $(u,ab)=1$.

## 2. Preparing the two prime factors

Use the [progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
with $k$ a sufficiently large fixed integer for the
[prime transfer](maynard-transfer.md#1-transfer-statement).
We use the same conductor list $\mathcal D$, with parameters
$1000k^2$ and $10000k^2$ there, and the same reserved primes
$\mathcal R$ as in [the core progression](gain-scale.md#3-choosing-the-core-progression).
The product of this reserve before its last prime is at most
$L^{10000k^2}$, every member exceeds $\ln L$ and the sum of
their reciprocals is $o(1)$. Avoid all of them in the final modulus.

We adapt the [prescribed-level construction](prescribed-gain.md#2-prime-choices-before-sampling-the-gaps).
We give the changes explicitly since doubling the arguments
introduces a factor of two on only one side. Put
$f(d)=\varphi(d)/d$ and $\rho=\prod_{p\le k}(1-1/p)$.
For each edge $e=(i,j)$, $1\le i<j\le k$, choose distinct odd
primes $A_e,B_e$ with
$$
       \frac{2 f(A_e)}{\rho f(B_e)}
                        \equiv-1+2^G\pmod{2^{G+1}}.             \tag{4}
$$
Indeed take fixed $l,l'\ge1$ with $1+l-\nu(\rho)-l'=0$.
Prescribe $f(A_e)/2^l\equiv(\rho/2^{\nu(\rho)})(-1+2^G)$
and $f(B_e)/2^{l'}\equiv1$ modulo $2^{G+1}$.
Each prescription $f(p)\equiv b$ with $b$ even asks for
$p\equiv(1-b)^{-1}$ at the indicated power of two.
Throughout we can take primes for such classes in dyadic intervals
above $e^{4H}$ of log size $O_k(H)$, with modulus below the
tenth root of the interval length, by the
[uniform estimate for powers of two](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate).
The exponentially many choices permit avoiding all earlier
primes and the reserve.

Also take the [optional pairs of primes](prescribed-gain.md#primes-whose-extra-copies-are-optional)
for each edge. For $Z=2^b-1$ the first such number at least
$D\ln H$, use $b$ pairs $r_s,r'_s$ with
$$
   f(r_s),f(r'_s)\equiv 2^{2^s}\pmod{2^{2^s+G+1}}
                                      \qquad(0\le s<b).
$$
Here $D$ is a large absolute constant chosen below. We will
multiply $A_e$ by $r_s$ and $B_e$ by $r'_s$ together at selected
digits. This adds $2^s$ to both valuations in (4) without
changing the congruence.

Choose offsets $h_1<\cdots<h_k$ by the
[gap construction](extra-bits.md#3-which-factors-survive-division-by-the-gap).
At primes $p\le k$ use $h_i=p^i\bmod p^{k+1}$. At the
remaining primes through a large fixed cutoff use distinct
residues. At each prime $p$ of edge $e$, including optional
ones, take $h_i,h_j$ equal to $0,p\bmod p^2$, with the others
distinct in $(p/4,p/3)\bmod p$. Let $M_0$ be the product
of these moduli. Choose each $h_i$ independently in its class
in $[2iU,(2i+1)U)$, $U=M_0^3$, so $U\le g_e=h_j-h_i\le3kU$
and $\ln U=O_k(H(1+\ln\ln H))$.

Use the [random gap estimate](prescribed-gain.md#3-valuations-of-the-random-gap-factors).
We can require no unassigned prime to divide two gaps, no
reserved prime to divide any gap and
$$
        \sum_{p\mid g_e,\ p\nmid M_0}\nu(p-1)=O_k(\ln H)
$$
on every edge. The failure probabilities can be made less
than $1/2$ in total, with constants independent of fixed $D$
for sufficiently large $X$. Impose one further bound. With
$Y=e^J$, require
$$
          \sum_{p\le Y,\ p\mid\prod_e g_e}\ln p\le H.            \tag{5}
$$
Indeed the fixed primes cost $O_k(1)$, all primes chosen for
edges exceed $Y$, and the other primes have expected total
$\ll_k\sum_{p\le Y}(\ln p)(1/p+M_0^{-2})=O_k(J)=o(H)$.

Before activating the optional primes the values
$w_e=\nu(\varphi(g_e))-\nu(f(A_e))$ are $2Z+O_k(\ln H)$.
Choose $D$ large enough that their spread is at most $Z$.
Activate the digits of $w_e-\min_f w_f$ on each edge, just as
in [the equalization step](prescribed-gain.md#4-equalizing-the-valuation-shifts).
Thus with the enlarged products all $w_e$ equal some
$w_*=O_k(\ln H)$ and (4) still holds.

Use the least common multiple of incident gaps at vertex $i$,
one additional copy of $\prod_{p\le k}p$ at vertex $k$, and
one extra copy of the factors in $A_e$ at $i$ and $B_e$ at
$j$ for $e=(i,j)$. These multipliers have log size
$O_k(H(1+\ln\ln H))$ and totient valuations $O_k(\ln H)$,
since the extra copies of odd primes do not raise that valuation.

For **any** $H\le m\le440H$ use the
[private adjustment](prescribed-gain.md#5-a-simultaneous-adjustment-by-private-primes)
with $V=m+w_*$ and precision $G$. The only hypotheses needed
there are the valuation bounds just given, $\nu(h_i)=i$ equal
to the 2-adic valuation of the initial multiplier, and
$V\gg H$, $V=O(H)$. In particular the additional three primes
can all exceed $e^{4H}$ and avoid the gap factors and reserve.
Writing $d_i$ for the adjusted multipliers, this gives
$\gcd(d_i,d_j)=g_e$ and
$$
 C_i(t)=\varphi(d_i)((t+h_i)/d_i-1),\qquad
                C_i(t)/2^V\equiv1\pmod{2^{G+1}}
$$
when $t\equiv0\bmod2^{k+G+2}$. Impose $t\equiv-h_i\bmod d_i$
and lift one additional power at each odd multiplier prime to
make all $p_i=(t+h_i)/d_i$ units, by
[the unit calculation](extra-bits.md#6-preserving-prime-candidates-and-adjusting-the-forward-sums).
This defines a core class modulo $W_0$ with
$\ln W_0=O_k(H(1+\ln\ln H))$. Its prime divisors through $Y$
all divide the gaps or are at most $k$.

For any two large prime hits $p_i,p_j$ on edge $e$, set
$z=(t+h_i)/g_e$. Then $z$ is odd and $z+1=(t+h_j)/g_e$ is
even. The [totient identities](extra-bits.md#5-the-extra-bits-for-every-possible-prime-pair)
give
$$
     \varphi(z)=C_i(t) f(A_e)/\varphi(g_e),\qquad
     \varphi(z+1)=C_j(t)\rho f(B_e)/\varphi(g_e).
$$
This proves (3). The next step selects the available $m$
without using the private primes. Those primes can be chosen
afterward to avoid the extra factors selected there.

## 3. Equal totients with the right gap

Write $b_e^*=h_i+h_j$ and
$$
                    n_e=(2t+b_e^*)/g_e .
$$
We want a separate ratio $\lambda_e=b_e/a_e>1$ on each edge
such that $v_e=\lambda_e n_e$ has the same totient whenever
$n_e=a_e u_e$ and $(u_e,a_e b_e)=1$. The ratio should be
close to one both in the reals and at many small primes.

Use the product $P$ of the following distinct primes, including
the reserved primes in this product even though they will be
absent from $W_0$ and the final progression modulus.

* All primes through $H$.
* All primes through $Y$ dividing any gap.
* The members of $\mathcal R$ through $Y$.

By (5), the prime number theorem and the reserve bound,
$\ln P\le3H$ eventually. We will take $a_e,b_e$ congruent
modulo $P$.

**A supply on disjoint prime sets.** Put $w=300H$, $y=w^{3.25}$.
Use primes $p\in(y,2y]$ with $P^+(p-1)\le y^{.30}$. By
[Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
there are $H^{3.25-o(1)}$ of them. Omit primes in $\mathcal R$,
primes dividing a gap, and prime divisors of the nonzero numbers
$$
           2h_s-b_e^*,\qquad b_f^*+j g_f-b_e^*
               \quad(f\ne e,\ 1\le j\le J+1).                 \tag{6}
$$
The first expression is taken for all $s,e$. All are nonzero.
For the first use a prime assigned to edge $e$ if $s$ is not
on that edge, and otherwise the gap. For the second reduce at
a prime assigned to $f$, where the two offsets on $f$ vanish
and the sum on $e$ is nonzero. The exclusions cost $O_k(H^2)$
primes, by counting log sizes and using $J=O(H/\ln L)$.

Partition the remaining pool into $\lfloor H^{2.1}\rfloor$
disjoint groups of size $H^{1.15-o(1)}$ each. In one group
take all products of $\lfloor w/\ln(2y)\rfloor$ distinct primes.
Their number is at least
$$
       \exp\left(\left(\frac{.15}{3.25}-o(1)\right)w\right).
$$
The binomial coefficient bound gives this since the log of
the ratio of pool size to number of factors is at least
$(.15-o(1))\ln H$. The products are at most $e^w$. As in the
[product argument](prime-fiber-levels.md#1-a-product-with-a-flexible-length),
their totients have at most $\exp(O(w^{.975}\ln w))=\exp(o(H))$
possible values. Partition also by product modulo $2^H P$ and
by log product at width $e^{-H}$. A single class still has
at least $e^{6H}$ products, since the two additional costs
together are at most $\exp((4+\ln 2+o(1))H)$.

At least a constant times $H$ distinct values of $\nu(b-a)$
occur in this class over distinct products $a<b$. Indeed,
if just $s$ bit positions can be the first differing bit,
the bits in those positions distinguish all products, so
$2^s\ge e^{6H}$. All these valuations are between $H$ and
$w/\ln2<440H$. By counting incidences with groups there are
$\gg H$ values $m$ each available in $\gg H^{2.1}$ groups.
Fix any one such $m$ and one realizing pair per available group.
Each pair has $\varphi(a)=\varphi(b)$, $a\equiv b\bmod P$,
$\nu(b-a)=m$ and $1<b/a\le\exp(e^{-H})$.

**Avoiding interference.** Choose one of these groups independently
and uniformly for each edge, using its realizing pair as
$(a_e,b_e)$. We can insist that the groups are distinct and that
for all $f\ne e$ and $1\le j\le J+1$,
$$
       \gcd\big(a_e b_e,\ b_f(b_f^*-b_e^*)+j a_f g_f\big)=1 .   \tag{7}
$$
To check nonvanishing of the second argument, suppose
$\lambda_f(b_f^*-b_e^*)=-jg_f$. Reduce at the original
edge prime of $f$ in $A_f$, which exceeds $e^{4H}$ and hence
is coprime to all the product factors in $(y,2y]$. The
offset sum on $e$ is nonzero there, a contradiction.
Conditional on the choice for $f$, all such integers for $e,j$
have total log size $O_k((J+1)H(1+\ln\ln H))=O_k(H^2)$.
Since the groups are disjoint in prime support, at most
$O_k(H^2)$ choices for $e$ fail. A union bound proves existence.

## 4. Simultaneous congruences

Finish the core choice at this $m$. At each prime of
$a_e b_e$ impose $n_e=a_e u_e$ with $u_e$ a unit there,
and keep all $p_i$ units. Also avoid divisibility there of
$n_f+j,v_f+j$ on every edge $f$ for $1\le j\le J+1$.

Here are the details. All these primes are odd and coprime
to all gaps and core multipliers. At $p\mid a_e$ we must have
$2t=-b_e^*\bmod p$, which misses all prime form roots by (6).
The other edges then miss the forbidden classes by (6) and (7).
At the edge itself $n_e+j$ is nonzero modulo $p$.
Choose a lift modulo $p^2$ to make $u_e$ a unit and avoid
$b_e u_e+j=0\bmod p$ for every listed $j$. This works because
$a_e$ is squarefree and the lift varies $u_e$ through all classes.
At $p\mid b_e$, $p\nmid a_e$, avoid the roots directly modulo
$p$. The value $v_e+j$ is automatically nonzero there.
Only $O_k(J+1)$ classes need to be omitted at a prime
exceeding $y$. These choices are compatible by the Chinese
remainder theorem. In particular the resulting modulus is
divisible by every $a_e g_e$.

Finally impose a fresh prime $q\equiv1\bmod 2^{M+1}$ on each of
$$
      n_e-l,\ v_e-l\quad(2\le l\le M+1),\qquad
                              v_e-1,\ v_e+1 .                    \tag{8}
$$
Use distinct primes with logarithm $O_k(H)$ above $Y$ and
all product factors, avoiding every prime divisor of every
member of $\mathcal D$ and every previous modulus. Require
each new root to miss the prime form roots. This is possible
because no form in (8) is proportional to $t+h_s$. For $n_e-l$
the test is $b_e^*-2h_s-lg_e\ne0$. For $v_e\pm l$ it is
$b_e(b_e^*-2h_s)\pm l a_e g_e\ne0$. If $s$ is outside $e$,
reduce at the original prime in $A_e$. At an endpoint use
$l\ge2$ in the first test and $1<\lambda_e<2$ in the second.
The extra exclusions therefore cost only $L^{O_k(1)}$ primes.
The same power-of-two progression estimate suffices. The
divisibilities in (8) give exactly the vanishing conditions
in Section 1.

Write $t=t_0+Wv'$ in the resulting class with $1\le t_0\le W$.
The total log cost is $O_k(H^2)$. We can take
$W\le X^{\min(.001,\eta/4)}$ by decreasing $c$. All its
prime factors except those in (8) have total log size with
multiplicity $O_k(H(1+\ln\ln H))$. In particular the
[conductor check](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem)
works verbatim. For $d\in\mathcal D$ the bound
$d/(d,W)>L^{10000k^2}$ holds since otherwise
$d<\exp(L^{2/3})$ and the reserved primes would be missing.

## 5. Keeping the later terms close

Let $x=\lceil3kUX/W\rceil$ and take $x\le v'<2x$.
By the gap bounds $z,n_e,v_e\asymp X$. The forms
$p_i=(t+h_i)/d_i$ have positive slopes $W/d_i$ with precisely
the prime divisors of $W$, and are units at all those primes.
Outside $W$ there are at most $k$ excluded classes at primes
exceeding $k$. We have $X^{.99}\le x\le X^{1.01}$, the slopes
are below $x^{.003}$ and the intercept over the slope is
$(t_0+h_i)/W\le x^{.01}$. Thus the same application of
[Maynard's Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2)
as in [the large modulus argument](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem)
gives $\gg x/L^k$ prime pairs even without the following
restriction. In particular (1) and the gap bound need no
real-tail transfer.

For (2) apply the [local transfer](maynard-transfer.md#1-transfer-statement)
at scale $x$. The needed prime hypotheses, including the
summable twists for the slope times each fixed integer, follow
from [estimates (3) and (5)](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
with the conductor check above. Use model parameter $T=c\sqrt{\ln x}$,
primes through $e^{2T}$ and at most $O_k(T)$ hits per prime.
As usual condition on all prime forms being units at each model
prime. Our additional event requires that at every prime
$$
                     H<p\le Y,\qquad p\nmid W,
$$
none of $n_e+j,v_e+j$, $1\le j\le J+1$, for any edge, vanish
modulo $p$. The slopes of these forms are units there. This
removes $O_k(J)$ residues out of at least $p-k$ remaining,
a fraction $O_k(1/\ln L)$. The product probability satisfies
$$
       \mu\ge\exp\left(-O_k\left(J\sum_{p\le Y}1/p\right)\right)
                     \ge e^{-O_k(H)} .
$$
For a nonprincipal character of any $p_i$ in this product model,
take a nontrivial component of largest prime modulus $p$.
The normalized conditional mean of that component on the event
is $O_k(1/p+J/H)$ by summing over the omitted classes.
Indeed the complete unit sum vanishes, there are at most
$k$ form roots, and the additional exclusions apply only
above $H$. Other factors cost at most one. Multiplying by
$\mu$ proves the required character bound. The constants in
these estimates are independent of sufficiently small $c$.
The transfer gives $\gg\mu x/L^k$ choices with two prime hits
and the event, on taking $c$ small enough.

For each hit edge the numbers $n_e+j,v_e+j$ have identical
prime divisors through $Y$ for each $1\le j\le J+1$.
Indeed at primes of $P$ this follows from $a_e\equiv b_e$,
at product primes from the construction in Section 4, and
at all remaining primes through $Y$ from the event. No other
prime of $W$ through $Y$ remains. Larger primes contribute
$O_k(L/Y)$ to the reciprocal sum pointwise. Since
$v_e-n_e\ll Xe^{-H}$ the Euler products give
$$
   |\varphi(n_e+j)-\varphi(v_e+j)|\ll_k X(e^{-H}+L/Y).
$$
Here $L/Y=o(2^{-J})$. Sum with geometric weights up to $J$
terms and use $s_i\le(i+2)/2$ for the omitted remainder.
This proves (2) at offsets 0 and 1, and the incoming equality
gives it at $-1$.

Keep one hit edge on a constant fraction of the sample.
The centers on each side depend injectively on $v'$, so greedy
matching loses only a constant factor. There remain at least
$X^{1-\eta/2}$ disjoint pairs for large $X$. For each pair use
$.38n\le K\le .40n$. All positions are legal through $K+2$
since $v/n=1+o(1)$. The [prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices with just the first current entry odd.
Counting incidences gives the stated common depths. Each finite
weighted sum agrees with its endpoint prefix to the required
precision since $M<K$.

Finally if $S=\sum_{i\ge1}\varphi(i)2^{-i}$ is rational with
odd denominator part $q$, the identity $P_i+s_i=2^{i-1}(S-3/4)$
gives $q\Delta s_1\equiv2^{M-1}\bmod 2^M$ at large scales.
This proves the lower bound $|\Delta s_1|/2^M\ge1/(2q)$
which the construction would have to violate.
