# A fixed ternary identity for arbitrarily many totient shifts

Let $a_m=\varphi(m)/2$ for $m\ge3$. Fix an integer $d\ge1$
and any $0<\eta<1/2$. We construct a nonempty finite set
$\mathcal C$ of pairs $(A,b)$ and signs $y_{A,b}=\pm1$ with
$$
           R\le A\le(1+\eta)R,\qquad 0\le b<A
$$
for some integer $R\ge2$. On one fixed progression of positive
integers $n$ we have the exact identities
$$
          \sum_{(A,b)\in\mathcal C}y_{A,b}\,a_{An+b+j}=0
                     \qquad(1\le j\le d).                  \tag{1}
$$
In addition, **any one** of the occupied arguments $An+b$ at
shift zero can be made prime $3\bmod4$ with every other current
entry even, infinitely often in that progression.

The signs, slopes, offsets and progression are fixed before
choosing $n$. For fixed $\eta$ and every $\epsilon>0$, for all
sufficiently large $d$ the number of terms, largest slope and
modulus of the progression for (1) are each at most
$$
                     \exp(\exp((1+\epsilon)d)).            \tag{2}
$$
[Allowing composite divisors](composite-divisors.md) replaces
$(1+\epsilon)d$ here by $e^{-\gamma}d+O_\eta(\sqrt d\ln d)$.

In particular the number of terms needed for odd pairing and
these $d$ individual cancellations on $[aX,b'X]$ is bounded
independently of $X$, for fixed $0<a<b'$ and all sufficiently
large $X$. Choose $1+\eta<b'/a$ and then use a fixed interval of
possible parameters of length $\gg X$.

The construction allows repeated slopes and distinct offsets.
At each shift, we divide a shifted argument by **one of the
primes in its slope** and combine all terms with the same
quotient as an affine function. The prime used may depend on
the column and on the shift. Section 4 uses the identical
slopes together in the binary test.

## 1. A supply of columns

Fix constants $C>1$, $1<B\le2$ and $0<\rho<1$. Take a large integer
$Y>d+2$. Use the disjoint prime bands
$$
 [B^i Y,B^{i+1}Y),\quad 0\le i<I,\qquad
 I=\lfloor(C-1)\log_B Y\rfloor.
$$
Write $\mathcal P$ for all their primes, $P$ for their product
and $N_i$ for the prime count in band $i$. Take all squarefree
slopes $A$ made from exactly $t_i=\lfloor\rho N_i\rfloor$
primes of each band. Retain a subfamily $\mathcal A$ in a
multiplicative interval $[R,(1+\eta)R]$ containing the maximum
possible number $m$ of these slopes. One may take $R$ to be
its least member.

For each retained slope take offsets $b$ with $0\le b<A-d$,
$(b,A)=1$, and
$$
               (b+j,A)>1\qquad (1\le j\le d).             \tag{3}
$$
We bound how many survive. Write $\mu_A=\sum_{p\mid A}1/p$.
By the prime number theorem and the prime reciprocal sum estimate,
uniformly in the choices,
$$
   \mu_A\ge (\rho/B)\ln C-o(1),\qquad
   \sum_{p\in\mathcal P}1/p=\ln C+o(1).
$$
Indeed in each band even the largest primes have reciprocals
at least $1/B$ times the largest reciprocal in that band, and the
rounding costs $O(1/Y)$. The reciprocal estimate also follows
by partial summation of the
[prime number theorem with its error term](https://dlmf.nist.gov/27.12).


For a uniform residue $b\bmod A$ each $p\mid A$ hits at most
one of the shifts $0,\ldots,d$, with probability $1/p$ per
shift, independently across primes. Replace the vector at
each prime by independent Poisson variables of mean $1/p$ per
shift. Their total variation error is $O((d+1)^2/p^2)$ by
comparing zero and one hit and bounding the probability of
multiple hits. The total error over all primes is $O(d^2/Y)$.
Consequently the proportion with no hit at zero and at least
one hit at each other shift equals
$$
                e^{-\mu_A}(1-e^{-\mu_A})^d+O(d^2/Y).
$$
The endpoint restriction loses at most $d/A$.

Choose $n_0\bmod P$ so that many columns also satisfy
$$
                         (An_0+b,P)=1.                    \tag{4}
$$
For a random class the probability for any surviving column is
$\prod_{p\in\mathcal P,\ p\nmid A}(1-1/p)\gg_C1$. Keep just
those satisfying (4) for one class with at least this average
count, and henceforth take $n\equiv n_0\bmod P$.

## 2. Exact compression after removing a prime

For each retained column and each $j\ge1$ through $d$ choose
a prime $p\mid(A,b+j)$. Set $D=A/p$ and $k=(b+j)/p$, so
$0\le k<D$ and
$$
       a_{An+b+j}=a_{p(Dn+k)}
                =w\,a_{Dn+k},\qquad
       w=p-1+\mathbf1_{p\mid Dn_0+k}.                     \tag{5}
$$
The weight is fixed throughout the progression. Give this
column the integer label $w$ in coordinate $(j,D,k)$ and zero
in the other coordinates for shift $j$.

For a given prime band $i$, only $O_{B,\rho,\eta}(m)$ different
quotient slopes $D$ occur. In fact each such $D$ can be extended
back to a slope with the original prime counts in at least
$N_i-t_i+1$ ways by multiplying by an unused prime in that
band. All resulting slopes lie in
$$
                   [R/B,B(1+\eta)R].
$$
Cover this by a bounded number of multiplicative intervals of
ratio $1+\eta$. Each contains at most $m$ slopes by maximality.
Each resulting slope is counted at most $t_i$ times by deletion
of a prime in band $i$. This proves the bound.

Since $D\le(1+\eta)R/(B^i Y)$, the total number of coordinates
is $O_{B,\rho,\eta}(dmR/Y)$ by a geometric sum. At a fixed
coordinate a choice of $p$ determines $A=pD,b=pk-j$. Thus the
sum of its labels over **any subset** is an integer from zero
to $Y^{2C}$. The logarithm of the total number of possible
subset label vectors is at most
$$
                    O_{C,B,\rho,\eta}(dmR\ln Y/Y).         \tag{6}
$$

For fixed $d$, Section 1 gives $\gg_{d,C,B,\rho}mR$ columns
for large $Y$. Two different subsets therefore have exactly
the same label vector. Subtract them to get $\mathcal C$
and the signs. By (5) all coefficients of every quotient
argument cancel separately, proving (1).

At shift zero all affine forms are primitive and have
distinct rational roots, since $(b,A)=1$ and the pairs are
distinct. Fix one term to be odd. For each other form prescribe
divisibility by a different fixed prime $1\bmod4$ avoiding $P$,
all slopes and the nonzero cross determinants. This forces its
normalized totient even. Impose that the chosen argument be
$3\bmod4$, possible since its slope is odd. By (4) and the
cross determinant condition, the chosen argument now runs
over a reduced progression, including at primes dividing its
slope. The [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html)
gives the stated prime choices, also on any fixed proportional
interval at large scales.

In fact, let $M$ be any positive integer coprime to $P$.
Up to two copies realize **every residue modulo $M$** at shift
zero. Given $z$, choose one column of sign $y$. If $1+2yz$ is
coprime to $2M$, prescribe its argument to be prime congruent to
$1+2yz\bmod 2M$. This always works for $M$ a power of two.
Force every other argument divisible by a distinct auxiliary
prime $1\bmod 2M$, using the same determinant exclusions as above.
This suffices for the prescribed sum. For general $M$ use two
disjoint copies, writing $z=z_1+z_2$ with both
$1+2yz_i$ coprime to $2M$. Modulo each odd prime dividing $M$
at most two residues for $z_1$ are forbidden. Apply the preceding
argument separately and choose the two parameters in disjoint
subintervals, both sufficiently narrow and close to keep different
slopes separated.

## 3. Size as the number of shifts grows

Choose $C$ so large that $-C\ln(1-1/C)<1+\epsilon/4$.
Choose $B>1$ sufficiently close to one and $\rho<1$ sufficiently
close to one so that
$$
            -C\ln(1-C^{-\rho/B})<1+\epsilon/3.
$$
Take $Y=\lceil\exp((1+2\epsilon/3)d/C)\rceil$. In Section 1
the main proportion is at least
$\exp(-(1+\epsilon/2)d/C)$ for large $d$, since
$\mu_A\le\ln C+o(1)$. This dominates both the error $O(d^2/Y)$
and $d\ln Y/Y$. Hence after (4) the logarithm of the subset
count still exceeds (6). Finally $\ln P=O(Y^C)$ by the prime
number theorem, each slope is at most $P$ and there are at most
$\sum_{A\mid P}\varphi(A)=P$ possible columns. This proves (2). It bounds the
progression used for the identities, before imposing the extra
prime restrictions at shift zero.

## 4. Bounded support at any fixed number of consecutive depths

Use the [consecutive-depth test](consecutive.md) with the following
change. Allow repeated slopes by using (1) at the entering
arguments $An+b+1$. Thus the low labels to compare are
$$
             B_n(l)=\sum_{A,b}y_{A,b}\,A_{An+b}(l),\qquad
             A_z(l)=\sum_{u=0}^{l-1}2^u a_{z-u}\pmod{2^l}.
$$
Take parameters in the fixed progression $n\equiv n_0\bmod P$
from (4). In the linked test let $r$ be the number of distinct
occupied slopes, $Q$ the largest of them, and keep the same
interval $I$, low precision $\lceil\log_2(X\ln\ln X)\rceil$
and high precision $D=8r^2 QH$.

At unbounded scales a split of **any chosen low match** is
equivalent to irrationality of $S=\sum_{m\ge1}2^{-m}\varphi(m)$.
The very same signed columns work through $d+1$ consecutive
depths, with peak coefficient one and support at most
$2|\mathcal C|$, independent of the scale.

Here are the details needed for repeated slopes. The divisibility
and rational persistence arguments of
[Section 2](consecutive.md#2-the-low-match-and-the-test)
work unchanged since there are only finitely many affine forms.
In the separation proof group all equal slopes into a single term
with fixed integer coefficient
$$
                 c_A=\sum_{b:(A,b)\in\mathcal C} y_{A,b}2^b .
$$
This is nonzero by binary dominance. The determinant
argument does not require any grouped coefficient to be odd. For an endpoint $An+b$, the
phase in (2) of the linked proof at precision $D$ is
$2^{An-1-D}2^b S$ modulo one before multiplying by $2^D$.
Thus [the determinant argument](consecutive.md#3-separation-at-any-fixed-number-of-slopes)
applies with coefficients $c_A$ and intercept one in each
grouped phase. The errors are still $O_{\mathcal C}(HX2^{-D})$.
The largest-slope phase at the beginning of the first window
is $2^{QX-1}S$, with the same successive-scale multiplier $2^Q$.
This gives full separation at unbounded scales under irrationality.

For two distinct parameters $n,n'$ in the test, equal slopes cause
no overlaps since $0\le b<A$, while different slopes belong to
disjoint intervals eventually. At the first split $m$ put signs
$y_{A,b},-y_{A,b}$ at columns $An+b-K,An'+b-K$ respectively.
As in [Section 4](consecutive.md#4-transfer-through-the-consecutive-depths),
choose $K$ on a proportional interval so all columns are allowed
and exactly one current entry is odd. Write the resulting
vector as $z$. Equation (1) cancels every entering sum from
step one through $d$, giving
$$
 W_{K+j}(z)=2^jW_K(z)\equiv 2^{m+j-1}\pmod{2^{m+j}}
                 \quad(0\le j\le d)
$$
with no change to the pairing $\sum_v z_v a_v$. The existence
of the affine identities alone does not prove the split. In
particular the large support bound (2) is still far too costly
to infer irrationality from the unconditional odd pairing.
