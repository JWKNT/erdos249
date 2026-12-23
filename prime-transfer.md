# Transferring Euler factor records to prime arguments

Let $w$ be a fixed nonnegative nonzero smooth function supported
inside $(2.4,2.7)$. Use the prime average
$$
     \mathcal P_X F=\frac1X\sum_{p\ {\rm prime}}(\ln p)w(p/X)F(p).
$$
The purpose is to control oscillation on primes when the function
depends on small divisors at many shifts. We use **one maximum**
over the multiplicative Fourier coefficients of the finite model.
In particular a possible exceptional real character is included.

## 1. A summable estimate for primitive twists

For $Q=X^{1/100}$ we have
$$
             \sum_{q\le Q}\sum_{\chi\bmod q}^{*}
                          |\mathcal P_X\chi|\ll_w 1,            \tag{1}
$$
including conductor one. The star selects primitive characters.

Here are details to specify the dependence on the modulus. First
replace the sum over primes by $\Lambda$ on all integers.
The total change is $O_w(Q^2 X^{-1/2}\ln^2 X)=o(1)$.
Let $W(s)=\int_0^\infty w(u)u^{s-1}\,du$, rapidly decreasing in
vertical strips. For a primitive character of conductor $q\le Q$,
the smoothed explicit formula gives
$$
 \frac1X\sum_n\Lambda(n)\chi(n)w(n/X)
  =1_{q=1}W(1)-\sum_\rho X^{\rho-1}W(\rho)
                   +O_w(X^{-1}\ln(2qX)),
$$
with nontrivial zeros counted with multiplicity. Indeed integrate
$-(L'/L)(s,\chi)X^{s-1}W(s)$ initially on real part two and
move to $-1/2$. The functional equation and the absolutely
convergent series at $3/2$ bound the logarithmic derivative on
the new line by $O(\ln(2q(2+|\Im s|)))$. The possible residue
at zero costs $O_w(1/X)$. The horizontal sides can be taken at
heights tending to infinity at distance $\gg1/\ln(2qT)$ from
zero ordinates, using the usual local zero count
$O(\ln(2qT))$ in a unit interval and the partial fraction formula
for the logarithmic derivative. The resulting squared-log bound
is absorbed by the decay of $W$.

For $\Re\rho<1/2$ the total absolute contribution is
$O_w(Q^2 X^{-1/2}\ln(2Q))$ by that same zero count.
For $\Re\rho\ge1/2$ and $|\Im\rho|\le Q$, group by
$$
        j\le(1-\Re\rho)\ln X<j+1,\qquad j=0,1,\ldots .
$$
By the [log-free zero density estimate, Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
with exponent $5/2$, the number in each group over **all**
the primitive characters is at most
$$
             O((Q^3)^{(5/2)(j+1)/\ln X})=O(\exp(0.075(j+1))).
$$
For the last group use the maximum of $1/2$ and the nominal
lower endpoint for the density parameter. Each zero contributes
$O_w(e^{-j})$, a summable bound in total.
Above height $Q$ the decay $W(\rho)\ll_w(1+|\Im\rho|)^{-6}$
and the local zero count suffice even on summing over $O(Q^2)$
characters. This proves (1).

## 2. A comparison by maximum Fourier coefficient

For $J\to\infty$ and $Y\ge4J+4$ let
$$
    R=4\prod_{2<r\le Y}r,\qquad G=(\mathbb Z/R\mathbb Z)^\times,
$$
over primes $r$. Use the uniform probability measure on $G$.
Keep full residues for primes up to $4J+4$, including the residue
modulo four. At each larger prime through $Y$ keep which, if any,
of at most $J+1$ preassigned reduced residues was hit.
For applications these are the distinct residues among $1,-1,
\ldots,-J$. Let $F$ be any complex function of the records
with $|F|\le1$.

**Proposition.** For every fixed $A>0$ there is $C_A$ such that if
$Q_0=\exp(C_A J\ln Y)\le Q$, then
$$
     |\mathcal P_X F|\ll_{A,w} e^{-AJ}
       +\max_{\substack{\chi\in\widehat G\\ {\rm cond}(\chi)\le Q_0}}
                       |\mathbb E_G F\overline\chi| .          \tag{2}
$$
In particular the conductors in this maximum have logarithm
$O_A(J\ln Y)$ even if $X$ is much larger.

We give the approximation argument. As in the
[short record comparison](bands.md#2-a-comparison-for-short-blocks-at-large-frequency),
partition the larger primes into blocks
$(Y^{2^{-l-1}},Y^{2^{-l}}]$. Let $N_l$ be the hit count
in block $l$ and $b_l$ the least even integer at least
$C(J+l+1)$, with $C$ sufficiently large in terms of $A$.
In the uniform model the hit indicators at distinct primes are
independent with probabilities at most $(J+1)/(r-1)<1/2$.
The mean count in each block is $O(J)$ by the prime reciprocal
sum. Hence
$$
  \mathbb E_G\binom{N_l}{b_l+1}
       \le(C'J)^{b_l+1}/(b_l+1)!\le e^{-C''(J+l+1)}
$$
for arbitrarily large fixed $C''$ by increasing $C$.

There exist functions $P,B$ on $G$ satisfying
$$
             |F-P|\le B,\qquad B\ge0,\qquad
             \mathbb E_G B\ll_A e^{-AJ},                       \tag{3}
$$
both supported in Fourier space on conductors at most $Q_0$.
To construct them, retain the record patterns with at most
$b_l$ hits per block. For each pattern impose the small residues
and all prescribed hits by their indicator $I$.
For the primes remaining in each block, let $n_l$ count their
hits. Replace the no-hit indicator $1_{n_l=0}$ by
$$
 U_l=\sum_{j=0}^{b_l}(-1)^j\binom{n_l}j,\qquad
 0\le U_l-1_{n_l=0}\le E_l=\binom{n_l}{b_l+1}.
$$
For $P$ sum $F$ of the pattern times $I\prod_l U_l$.
For $B$ sum $I\sum_l E_l\prod_{k\ne l}U_k$ over these patterns
and add $\sum_l\binom{N_l}{b_l+1}$ for the unretained records.
The pointwise bound follows by telescoping. For the expectation,
the independent no-hit probability in any remaining block is
at least $\exp(-O(J))$. Thus the expected $E_l$ is at most
$e^{-(A+3)(J+l+1)}$ times that probability for large $C$.
By independence of the remaining primes the expected error for a
pattern is $O_A(e^{-AJ})$ times its actual model probability.
Summing proves (3).

Every expanded term uses at most $2b_l+1$ primes per block,
and may use the full small modulus. The logarithm of its modulus
is bounded by
$$
         O(J\ln(2J))+\sum_l(2b_l+1)2^{-l}\ln Y\le C_A J\ln Y.
$$
Characters occurring in the term factor through this modulus.
Hence (1) bounds the prime average of either polynomial by
$O_w(1)$ times its largest Fourier coefficient on $G$, since
each character of $G$ comes from one primitive character and
the primes sampled are larger than $Y$. Every coefficient of
$B$ is bounded by its mean. Those of $P$ differ from the
corresponding coefficients of $F$ by at most this same mean.
Using positivity of the prime weights in (3) now proves (2).

The same argument with ordinary character orthogonality and (1)
gives $\mathcal P_X 1_{p\equiv a\bmod r}\ll_w1/\varphi(r)$
for every reduced class with $r\le Q$. This is useful for
discarding primes beyond the record cutoff.
