# Many high binary words of actual totient tails

Take $X=2^s$, sample $n$ uniformly at $X\le n<2X$, and set
$$
 T_n=\sum_{j\ge1}2^{-j}\varphi(n+j),\qquad
 m=\lfloor c\sqrt{\ln X}\rfloor,\qquad
 B_n=\lfloor 2^{2m}b T_n/X\rfloor\bmod 2^m ,
$$
where $b$ is any fixed positive integer and $c>0$ is a sufficiently
small absolute constant. The word $B_n$ reads positions $s-2m$
through $s-m-1$ of $\lfloor bT_n\rfloor$. Use the same $X$ and
$m$ at all offsets. No rationality assumption is used.

**Joint distribution.** Choose any offsets
$0\le i_1<\cdots<i_R\le m$ with gaps at least $C\ln m$,
for a sufficiently large absolute $C$. The joint law of
$$
 (B_{n+i_1},\ldots,B_{n+i_R})
 \tag{1}
$$
has total variation distance $o(1)$ from $R$ independent uniform
$m$-bit words. This holds uniformly in the choice of offsets. In
particular one can read $\gg \ln X/\ln\ln X$ independent bits
up to a total variation error tending to zero.

**Entropy at constant spacing.** For each $\epsilon>0$ there is
a fixed integer $D$ such that at spacing $D$ the joint Shannon
entropy in bits is at least $(1-\epsilon)mR$ for all sufficiently
large $X$. Thus $R=\lfloor m/D\rfloor$ gives $\gg\ln X$ bits of
entropy. Section 4 also gives independence of a high word from
a large modulus of the actual binary prefix, including the modulus
in [the repeated tails argument](prime-collisions.md).

The issue with applying an ordinary Fourier estimate to (1) is
that $2T_n-T_{n+1}=\varphi(n+1)$. Many frequencies cancel on
most of the shifts in the tail. We isolate a single event that
works simultaneously for all frequencies, and count how many
coordinates can be chosen freely when cancellations occur.

## 1. A common probability model

Let $Q=2^m$, $J=12m$, $Y=Q^{12}$ and
$$
 f_j=\prod_{\substack{p\le Y\\ U_p=-j\bmod p}}(1-1/p)
 \quad(1\le j\le J).
$$
Here the $U_p$ are independent uniform residues modulo primes $p$.
Split $[X,2X)$ into $Q^8$ equal subintervals and let $u$ be the
left endpoint of the sampled one divided by $X$. In the model take
$u$ with this same distribution independently of the residues.
For $0\le i\le m$ define circle variables
$$
 Z_i=bQ u\sum_{i<j\le J}2^{i-j} f_j\bmod 1 .
$$

One can couple the model to the actual sample so that, except
with probability $o(1)$, simultaneously for $0\le i\le m$,
$$
 \left\|bQ T_{n+i}/X-Z_i\right\|\le Q^{-6}.
 \tag{2}
$$
Here $\|\cdot\|$ is distance to the nearest integer. Indeed use
the [finite record comparison, equation (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
with $A=8$, $t=Q$, trivial progression modulus and each subinterval
separately. This gives the parameters $J,Y$ above and error
$O(Q^{-9})+\exp(O(m^2))Q^8/X=o(1)$ on choosing $c$ small.
It controls total variation of the whole residue record, so one
can match the two records with probability $1-o(1)$ by keeping
their common mass. On matching records, replacing $(n+j)/X$
by $u$ costs $O(Q^{-8}+J/X)$ before scaling. The weight beyond
$J$ is $O(2^{m-J})$, also allowing for the linear growth of the
numerators. Each actual integer through $n+J$ has at most
$O(\ln X)$ prime factors, so those above $Y$ cost
$O((\ln X)/Y)$. Multiplication by $bQ$ proves (2).

## 2. Choosing usable offsets

For now take any integer $1\le D\le m/4$ with all the chosen
offsets at least $D$ apart. Work in the independent model. Consider
the primes in the band
$$
 \mathcal P=\{p:Q^{1/4}<p\le Q^{1/2}\}.
$$
For large $X$ each can hit at most one of the $J$ shifts. Reveal
the hit counts at each shift, keeping the prime labels hidden.
Also reveal $u$ and all residues outside the band. For a fixed
integer $l$ to be chosen below, keep the offset $i$ if at least
$l$ distinct shifts in $i+1,\ldots,i+D$ have a hit in the band.
Call the resulting subset of offsets $G$.

For $D\ge l$ a specified offset is discarded with probability at most
$$
 \binom D{l-1}\exp\left(-(D-l+1)\sum_{p\in\mathcal P}1/p\right)
 \ll_l e^{-c_0D}
 \tag{3}
$$
for an absolute $c_0>0$. In fact restrict all hits in this interval
to any $l-1$ positions and use independence over primes.
The reciprocal sum tends to $\ln 2$ by partial summation of the
[prime number theorem](https://dlmf.nist.gov/27.12).
The total number of hitting primes in the band has mean $O(m)$,
so we can also discard the event that this count exceeds $m^2$,
at cost $o(1)$. We use **all** remaining count configurations.

We claim that conditional on any of the remaining revealed data,
the words $\lfloor Q Z_i\rfloor$ at $i\in G$ have joint law
within $o(1)$ in total variation of independent uniform words.
Circle representatives are always in $[0,1)$. The estimate is
uniform in the data, with no lower bound on their probability.

## 3. Conditional Fourier estimate

Order the retained indices as $a_1<\cdots<a_r$. For integers
$|k_j|\le Q^5$ write
$$
 w_j=k_j+\sum_{v<j} 2^{a_v-a_j} k_v .
$$
Call $j$ active if $|w_j|\ge 1/2$. At an inactive index there is
at most one choice of $k_j$ given all earlier frequencies. Thus
a nonzero frequency has some number $h\ge1$ of active indices
and at most $\binom rh(2Q^5+1)^h$ such vectors have that number.

At each active index mark one hitting prime at each of the first
$l$ occupied shifts in $(a_j,a_j+D]$, chosen uniformly among
the prime labels at the given shift. Different marked slots use
distinct shifts. Reveal all unmarked hitting primes and their
shifts. Let $S_0$ be their set of labels. Conditional on these
choices, the ordered labels $p_1,\ldots,p_{lh}$ of the marks
have weights proportional to
$$
 \mathbf1_{\text{distinct}}\prod_{\nu=1}^{lh}\frac1{p_\nu-J},
 \qquad p_\nu\in\mathcal P\setminus S_0 .
 \tag{4}
$$
Indeed a given hit instead of no hit has probability ratio
$1/(p-J)$, and all counts and marking probabilities are fixed.
The normalizing sum is at least $c_1^{lh}$ for some absolute
$c_1>0$, by choosing the labels in order. At each step at most
$m^2$ labels are unavailable, of total weight $o(1)$.

Write $e(t)=\exp(2\pi i t)$. A marked label at shift $a_j+d$,
$1\le d\le D$, contributes the factor $e(-v/p)$ to
$e(\sum_j k_j Z_{a_j})$, where
$$
 v=bQ u\,2^{-d}w_j f_{a_j+d}^{\,*}.
$$
The product with the mark omitted is denoted by $f^*$.
All other factors of the phase are fixed. The elementary prime
product bound in [the Fourier proof](carry-density.md#2-an-exponential-sum-over-primes)
gives $f^*\gg1/\ln Y$. Hence
$Q^{2/3}\le|v|\le Q^7$ for all sufficiently large $X$. By
[Lemma 1 there](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation on dyadic intervals there is an absolute
$0<\delta<1/8$ such that
$$
 \left|\sum_{p\in\mathcal P\setminus S_0}
               \frac{e(-v/p)}{p-J}\right|\ll Q^{-\delta}.
 \tag{5}
$$
Indeed $|v|/p$ lies between $Q^{1/6}$ and $Q^7$, and removal
of $S_0$ costs $O(m^2 Q^{-1/4})$.

For $a=lh$ labels expand the distinctness constraint in (4)
by summing over the permutations of the labels, with the sign
of the permutation, requiring equality within each cycle. This
gives the indicator since the sum of signs on any class of
at least two equal labels is zero. A one-cycle contributes
$O(Q^{-\delta})$ by (5). A cycle of length $v\ge2$ contributes
at most
$$
 \sum_{p\in\mathcal P}(p-J)^{-v}
 \ll 2^{v} Q^{-(v-1)/4}\ll 2^v Q^{-\delta v}.
$$
Accounting for the normalizing sum, the conditional Fourier
coefficient is at most $a! C_2^a Q^{-\delta a}\le Q^{-\delta a/2}$
for large $m$, since $a\le J$. This remains true on averaging
over the unmarked labels. Fix $l$ with $\delta l/2>10$.
Summing over all nonzero frequencies in the box now costs at most
$$
 (1+(2Q^5+1)Q^{-10})^r-1=o(1).
$$

For the passage to words add independent circle noise to each
retained coordinate with density the Fejér kernel
$Q^{-5}|\sum_{v=0}^{Q^5-1}e(vx)|^2$. Its Fourier coefficients
are bounded by one and supported inside this box. The resulting
joint density differs from one uniformly by $o(1)$. With probability
$1-o(1)$ all noises have size at most $Q^{-3}$ by the geometric
sum bound and integration, with failure probability $O(r Q^{-2})$.
The probability that any smoothed coordinate is within $2Q^{-3}$
of a word boundary is $O(rQ^{-2})$ by the density estimate.
Thus smoothing and the additional errors in (2) leave all retained
words unchanged except on a set of probability $o(1)$. The coupling
error in (2) is used only after averaging over the revealed data.

This proves the conditional claim for the model. In the coupled
experiment the joint law of the revealed data and the actual
retained words is consequently within $o(1)$ of drawing those data
and filling the retained slots with independent uniform words.
No conditioning on rare actual records is asserted.

Take $D=\lceil C\ln m\rceil$ for (1) and use (3) and the union
bound. For the entropy assertion take $D$ a large constant so
the expected retained fraction is at least $1-\epsilon/2$. In
the coupling, with error probability $o(1)$ the actual words at
the retained slots agree with independent uniform ones given the
data. Given these data and the actual vector, the uniform vector
can be described by the error indicator and, on error, at most
$mR$ more bits. Thus the entropy of the actual vector is at least
$m\mathbb E|G|-1-o(mR)$, as claimed.

## 4. Independence from the weighted prefix modulo a large integer

Let $L=\ln\ln X$ and let $M$ be the product of prime powers
in [Section 1 of the repetitions proof](prime-collisions.md#1-a-common-divisor-on-a-short-block).
It has
$$
 \ln M=L(\ln L-\ln\ln L+O(1)).
$$
Choose arbitrary initial $C_X\bmod M$ and arbitrary integral
multipliers $u_n$ and set
$$
 C_n\equiv 2 C_{n-1}-u_n\varphi(n)\pmod M\qquad(n>X).
$$
Then, uniformly in these choices,
$$
 d_{\rm TV}\big(\mathcal L(B_n,C_n),
       \mathrm{Unif}(\{0,\ldots,Q-1\})\otimes\mathcal L(C_n)\big)
 \longrightarrow 0 .
 \tag{6}
$$
Here $\mathcal L$ denotes distribution and $d_{\rm TV}$ is the
supremum of the absolute differences of event probabilities.
One example is the negative prefix $-\sum_{j\le n}2^{n-j}\varphi(j)$.
If $S=\sum_{j\ge1}2^{-j}\varphi(j)$ is rational with odd denominator
part $b$, one can take $C_n=bT_n\bmod M$ at all large $X$.
Indeed $bT_n$ is then integral and
$2bT_{n-1}-bT_n=b\varphi(n)$. Thus (6) would concern two
observations of the very same integer.

Take $D=\lceil C_3\ln L\rceil$ with $C_3$ a sufficiently large
absolute constant, $R=\lfloor L^2/D\rfloor$, and $i_j=(j-1)D$,
$1\le j\le R$. The proof of (1) works since
$R\exp(-c_0D)=o(1)$ and $L^2=o(m)$. Couple the high words to
independent uniforms $V_1,\ldots,V_R$ with probability of any
error $o(1)$. Also, with probability $1-o(1)$, the block estimate
in the repetitions proof gives $M\mid\varphi(n+i)$ for all
$1\le i\le L^2$. Thus every $C_{n+i_j}$ simultaneously equals
$2^{i_j} C_n\bmod M$ except on a set of probability $o(1)$.

For any event $A$ on pairs, set
$$
 f(v,z)=\mathbf1_{(v,z)\in A}
       -Q^{-1}\sum_{w=0}^{Q-1}\mathbf1_{(w,z)\in A}.
$$
Shifting the sample by any $i_j$ changes its law by at most
$L^2/X$ in total variation. Averaging over these shifts and using
the coupling gives
$$
 |\mathbb E f(B_n,C_n)|\le o(1)+
 \mathbb E\max_{z\bmod M}
 \left|R^{-1}\sum_{j=1}^R f(V_j,2^{i_j} z\bmod M)\right|.
$$
For each fixed $z$ the summands are independent, centered and
in $[-1,1]$. Their exponential moments at parameter $t$ are at
most $\cosh t\le e^{t^2/2}$ by convexity. Taking both signs and
summing the exponential bound over $z$ gives an upper bound
$\sqrt{2\ln(2M)/R}$ on the expected maximum by Jensen's inequality
and optimization in $t$. This tends to zero since $\ln M=o(R)$.
The bound is uniform in $A$, proving (6).

This argument permits any additional labels that follow a prescribed
path on these offsets with probability $1-o(1)$, provided the
logarithm of the number of paths, including the choices for $C_n$,
is $o(R)$. It does not show that $C_n$ is uniform modulo $M$.
In the rational case divisibility by a large power of two is
actually forced at most positions. The high words remain far
from the units place, so (6) alone does not decide rationality.
