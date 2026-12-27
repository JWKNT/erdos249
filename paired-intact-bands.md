# Joint Fourier bounds on disjoint proper-divisor bands

Keep the [full progression](paired-intact-gram.md) at any
of its good starts, with $J=\lfloor c\sqrt m\rfloor$ and the
same valuation records $\mathcal R_j$. Write
$$
       H_s=Z_{(2^{s-1},2^s]},\qquad J\le s\le 2J,
                \qquad Z=A_i\ \text{or}\ Y_i.
$$
Thus $\sum_{s\in S}H_s$ uses the specified bands of actual
proper divisors, including every eligible occurrence.

## 1. Uniform bound

Take any nonzero integer vector $(k_s)$ with
$|k_s|\le 2^{.01J}$, and $j=\max\{s:k_s\ne0\}$. For any
fixed
$$
          0<\alpha<\alpha_*=\frac{1+\ln\ln 2}{\ln 2}
                                   =.913928\ldots
$$
one has
$$
 \mathbb E_r\left|\mathbb E_r\left[
      e\left(\sum_s k_s H_s\right)\,\middle|\,\mathcal R_j
                              \right]\right|
                     \le \exp(-J^\alpha).                     \tag{1}
$$
All starts, steps and references have the quantifiers of
the linked bound. The number of potentially nonzero coefficients
grows with $J$. One can also add $k_* Z_{\le 2^{J-1}}$ with
an integer $|k_*|\le 2^{.01J}$ inside $e(\cdot)$ in (1).

In particular the bound $4/\pi+o(1)$ for sums of two
moduli in [the adjacent-level estimate](paired-intact-shell.md)
holds for **any two distinct subsets of the bands deleted**.
The empty subset leaves the original paired lists untouched.
Among all $2^{J+1}$ choices there is at most one where
either actual mean exceeds $.637$. If the uncut mean
reaches $.832$ at either reference, **every nonempty deletion**
leaves both actual means of absolute value less than $.420$.
Both original omitted means are $\rho+o(1)$ throughout,
even if the corresponding bands are removed from the omissions.
These conclusions allow the uncut trial to be exceptional.

## 2. Keeping the slot laws separate

Put $D=2^j$. Use the coupling and the column $t+2rh+n$
of §2 of the full-progression proof. The same errors
$\exp(-\Omega(J))$ suffice even after summing over all bands
with the stated multipliers. The test of (1) against an
arbitrary function of the record bounded by one requires
only the joint coupling once.

Leave unexposed the primes $D^{.97}<q\le D$ avoiding
differences of distinct remote addresses. Let $a_n$ be the
entire $\Pi$-part of the input. Outside probability
$\exp(-\Omega(J))$, at least $.05j$ slots in $[.25j,.4j]$
have $a_n\le D^{.01}$. Condition on the primes through $P$
determining these parts. Discard also the at most one slot
divisible by the step prime $p_*$, which exceeds $m^3-1$.

For the remaining $d\gg j$ slots consider the valuations
at primes $P<\ell\le D^{.03}$ other than $p_*$. In the
model these are independent across primes, and a prime hits
at most one slot since $\ell>j$. For estimating the
probability of a bad set of slots we may use independent
valuations **also across slots**, with their usual individual
laws, then take a square root of the bound and multiply by
an absolute constant.

Indeed at each prime the second moment of the likelihood
ratio of the exclusive law relative to this product law is
$$
    \frac{(1-d/\ell)^2}{(1-1/\ell)^d}
      +\frac{d/\ell}{(1-1/\ell)^{d-1}}
                   =1+O(d^2/\ell^2).
$$
Higher valuations conditional on a single hit have the same
law in both experiments. The product of the second moments
is bounded since $j^2=O(P)$. Apply Cauchy–Schwarz. Only the
slots in this test are needed in the likelihood ratio.

## 3. Many products at one slot

We next prove a supply of well separated products. Fix
$1<x<1/\ln 2$ and any sufficiently small $\epsilon>0$.
Use exposed prime divisors $l$ of a slot in the range
$$
              j^\nu\le \log_2 l\le j/(\ln j)^2
$$
for $\nu>0$ sufficiently small. We may round the log endpoints
inward to powers of two. These primes exceed $2m^3$ and are
below $D^{.9}$. At each position the event of
having $O(\ln j)$ hits and at least $j^{x\ln 2-\epsilon}$ squarefree products
$s\le D^{.01}$ of these primes with pairwise log-base-two
distance greater than two has probability at least
$$
     j^{-I(x)-\epsilon},\qquad I(x)=x\ln x-x+1.              \tag{2}
$$
To prove it tilt the independent Bernoulli probabilities $1/l$
to $x/l$ at this position. There are
$(x(1-\nu)+o(1))\ln j$ hits in probability, by reciprocal
prime sums and the variance bound. Split $\log_2 l$ into
bins $[u,2u)$ for dyadic $u$. For each bin, with probability
tending to one simultaneously, its cumulative number of hits
through that bin is at most
$$
             x' (\ln u-\tfrac12\nu\ln j),
           \qquad x<x'<1/\ln 2 .
$$
Indeed the expectation is $x(\ln u-\nu\ln j)+O(1)$,
and Chernoff with an additive constant times $\ln j$
beats the $O(\ln j)$ bins. Conditional on the counts, order
the hits by bin with uniform order within each bin. The
$k$th hit in bin $u$ then satisfies
$u\ge j^{\nu/2}\exp(k/x')$. Given all the other ordered hits,
its distribution in that bin is proportional to $x/(l-x)$
over unused primes. The total remaining weight is bounded
below by a positive constant and the weight on any interval
of log-base-two length four is $O(1/u)$ by prime counting.
Each point has conditional mass $O(2^{-j^\nu})$.

Among the $2^a$ subsets of the $a$ ordered hits, the expected
number of ordered pairs of distinct subsets at log-product
distance at most two is
$$
       \ll 2^a\sum_{k=1}^a 2^k j^{-\nu/2}\exp(-k/x')
                     =o(2^a).
$$
Use the largest disagreement $k$ and expose all hits except that
one. All products are $\le D^{.01}$ eventually. Deleting the
colliding products leaves at least half with probability tending
to one. Finally the log likelihood ratio of tilted to ordinary
law is $a\ln x-(x-1)(1-\nu)\ln j+O(\ln\ln j)$ on these records.
This proves (2) on choosing $\nu$ small.

## 4. A nonzero change even with arbitrary signs

At the same slot also require no hits at any of the other
primes in $(P,D^{.03}]$ except $p_*$. By the Mertens
product this costs a factor at worst $j^{-\nu-o(1)}$,
including the inward rounding in §3. Require no squares
at the primes selected in §3. Given the hit primes on
the stated count event this costs a factor $1-o(1)$.
We work with the product law in §2 for now.

Write the selected primes as $l_1,\ldots,l_a$. Consider
a further prime $q$ in the unexposed range. Each divisor
through $D$ containing it that is eligible at this slot
has the form
$$
            a_n q\prod_{i\in S}l_i,\qquad S\subset[1,a].
$$
Indeed the factor besides $q$ is less than $D^{.03}$,
the small part is compulsory, and the only other prime
factors available through this bound are the selected
ones. Conversely every displayed divisor at most $D$
qualifies. Its contribution has the common factor
$\pm 2^{-n}\varphi(a_n)(q-1)$ times
$$
                k(S)\prod_{i\in S}(l_i-1)
$$
where $k(S)$ is its band coefficient. Use $k_*$ (zero by default) below
the first band and zero above $D$.

We show that on the slot event one can insist that
$$
                 \sum_S k(S)\prod_{i\in S}(l_i-1)\ne0          \tag{3}
$$
for **every** such $q$ with a divisor in the top band.
In the tilted experiment, condition just on the counts
in the bins, in the range used in §3. As the binary logs
of the $a$ primes and of $q$ vary, the assignments $k(S)$
are determined by sides of at most $O(j2^a)$ hyperplanes.
At a boundary one can decrease $\log_2 q$ infinitesimally,
since each band is closed at its upper end. Thus at most
$\exp(O((\ln j)^2))$ assignments occur. Indeed $M$
hyperplanes in dimension $d$ give at most
$\sum_{i=0}^d\binom Mi$ open cells by induction, counting
the cells split by the last hyperplane on that hyperplane.

For any one assignment with a top-band term the polynomial
in (3) is nonzero formally. In the variables $l_i-1$ the
monomials are distinct and the top coefficient $k_j$
is nonzero. Its probability of vanishing is
$O(a2^{-j^\nu})$ by the conditional point mass bound
in §3. To see this, take a variable occurring in a
nonconstant polynomial and first bound the probability
that its leading coefficient vanishes by induction.
Otherwise there is at most one root given all the other
variables, since each degree is at most one. The same
conditional point mass bound holds on revealing fewer
variables by averaging. A union bound over assignments
therefore costs $o(1)$ under the tilted law.

The likelihood calculation of §3 thus still applies.
Taking $\nu$ sufficiently small in terms of $\epsilon$,
the probability of all the requirements at one slot under
the original independent slot law is at least
$j^{-I(x)-2\epsilon}$. By independence and the Chernoff
bound, then §2, there are
$\gg j^{1-I(x)-2\epsilon}$ successful slots except with
probability $\exp(-\Omega(j^{1-I(x)-2\epsilon}))$ in the
coupled prime model. We used the polynomial bound **before**
counting successful slots. Its one-slot error need only
tend to zero.

## 5. Summing the independent prime contributions

At each successful slot use the separated products $s$
in §3. For each such product the interval
$$
                  D/(2a_n s)<q\le D/(a_n s)
$$
is in the unexposed range apart from the polynomially many
excluded primes. These intervals are disjoint at one slot.
They supply reciprocal mass $\gg1/j$ each and put $a_n s q$
in the top band. By (3), the integer coefficient multiplying
$\pm2^{-n}(q-1)$ is nonzero. Its absolute value is at most
$2^{.01J} b^2$ where $b=\lfloor D/q\rfloor\le 2D^{.02}$,
by summing all possible weights through $b$. Every band
assignment is fixed for fixed $b$, since
$\lfloor 2^h/q\rfloor=\lfloor b/2^{j-h}\rfloor$ for $h\le j$.

The reduced modulus is between $D^{.18}$ and $D^{.4}$
for large $m$. By [the elementary sieve and no-hit
comparison](paired-intact-shell.md#2-independent-changes-in-the-band)
each product therefore costs $\gg1/j$ in the negative
logarithm of the conditional magnitude. Contributions of
distinct unexposed primes add independently since no
divisor through $D$ has two such factors. The conditional
magnitude after fixing the exposed primes is at most
$$
      \exp\left(-\Omega\left(
           j^{1-I(x)-2\epsilon}j^{x\ln2-\epsilon}/j
                            \right)\right).
$$
Now $x\ln2-I(x)\to\alpha_*$ as $x\uparrow1/\ln2$,
and $1-I(x)>x\ln2-I(x)$ in this range. Choose $x$
first and then $\epsilon$ small. Including the exceptional
probabilities and taking conditional expectation down to
$\mathcal R_j$ proves (1).

## 6. Applying the estimate to the original lists

The difference of two selections of bands uses coefficients
in $\{-1,0,1\}$. Every fixed nonzero harmonic of this
difference tends uniformly to zero by (1). The rotation
and integration argument in §3 of the adjacent-level proof
therefore applies verbatim to any two selections, giving
the stated bounds. In particular the final weighted estimate
there with $z=1.31$ gives the $.420$ bound. Removing bands up to $2^{2J}$ changes
an omitted angle by $O(2^{4J-L})$, uniformly even for the
whole selection.

There is a useful count even though the total number of
choices is exponential. Let $Z=A_i$ or $Y_i$ and put
$V_S=e(\sum_{s\in S}H_s)$ for any selection $S$. For
$|f|\le1$ let
$$
 c_S=\mathbb E_r\left|\mathbb E_r[f\overline{V_S}
                                    \mid\mathcal R_J]\right|.
$$
For any family $\mathcal F$ of $R$ selections, (1) gives
$$
            \sum_{S\in\mathcal F} c_S^2
                         \le 1+(R-1)\exp(-J^\alpha).
$$
Indeed multiply each $V_S$ by a unit factor measurable on
$\mathcal R_J$ to attain $c_S$ by duality. Each off-diagonal
Gram entry is at most $\exp(-J^\alpha)$ since $\mathcal R_J$
is contained in every $\mathcal R_j$. Bound the norm by
the maximum absolute row sum.

Taking $f=e(A_i)$ with $Z=A_i$, at most two selections
can have either actual cosine mean above $.578$ because
the moduli of the two row averages agree, and
$3(.578)^2>1$. More generally for $0<\beta<\alpha_*$,
at most $\exp(3J^\beta)$ selections have $c_S>\exp(-J^\beta)$
for a fixed $f$, by taking $\alpha>\beta$. This applies
also with the weight $e(A_i-U_i)$, directly testing each
modified list against its unmodified omission.
