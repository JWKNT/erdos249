# Polynomial tests of the whole earlier block at a common odd depth

The [marker construction](marker-words.md) plants a word of
$h\asymp\sqrt{\ln X}$ binary choices after both blocks. We can
keep **a positive fraction of the words at one common depth**
with equal incoming totients, consecutive first splits, and odd
pairing. On this sample a bounded polynomial rule using all the
earlier normalized totients guesses the word with probability
$O(2^{-h})$, up to total degree $(\ln X)^{2-\alpha}$ for any
fixed $\alpha>0$. Rationality would give exact recovery from
one rapidly varying function of those same inputs.

## 1. Statement

Use the notation and parameters of [Sections 1–4 of the marker
construction](marker-words.md#1-statement), taking $0<\alpha\le1$
fixed and $c$ sufficiently small also in terms of $\alpha$.
In particular $L=\ln X$, $T=c\sqrt L$, $Y=e^{8T}$, $J=\lfloor
8T/\ln2\rfloor$ and $h=J-O_k(\ln L)$. The centers are
$N_b=U(Qt+h_b)$, and we set
$$
 e=N_i-1,\qquad f=N_j-1,\qquad g_b=N_k-N_b .
$$
The words $\omega$ specify residues $t_\omega\bmod W'$,
where $W'=W\prod_{l\le h}p_l$. They all have the same residue
modulo $W$. The common interval for $N_k$ has length at most
$X^{1/4}$. Write $I$ for the corresponding real interval in $t$.
Put
$$
 \mathcal R=\frac{W'}{\varphi(W')},\qquad
 N_{\rm bin}=\mathcal N X^{-3/4}
          \asymp \frac{X^{1/4}}{UQW'}\frac{\mu\mathcal R^k}{L^k}
          =X^{1/4-o(1)}.
$$
Here $\mathcal R\asymp\ln L$, by the primorial through $L^{.56}$
in $W$, $\ln W'=O_k(L^{.64})$ and Mertens' theorem. Indeed
the prime divisors above $L$ contribute $O(L^{-.36})$ in
reciprocal sum.

**Common depths.** For $\gg X/\mathcal R$ choices of
$K\in[X,1.03X]$ there is a set $\mathcal W_K$ of
$\gg 2^h$ words. Each such word has a set $\mathcal A_{\omega,K}$
of $\gg N_{\rm bin}\mathcal R/L$ distinct parameters in its
class in $I$ satisfying (1)–(2) of the marker construction and
$$
             e-K\text{ prime }3\bmod4,\qquad a_{f-K}\text{ even}.
$$
All these pairs have the same $i,j$, gap and two levels $m_i,m_j$.
In particular the signs $+1,-1$ have odd pairing at $K$ and the
first split moves from $m_i$ to $m_i+1$ at $K+1$.

**Prediction bound.** Fix any of these depths. Draw $\omega$
uniformly in $\mathcal W_K$, then $t$ uniformly in
$\mathcal A_{\omega,K}$. Supply the vector
$$
 Z(t)=\left(\frac{\varphi(N_i+a)}{5X}\right)_{0\le a\le f-e+A},
             \qquad H=f-e+A+1\le 2L.
$$
This includes every totient used to compute the earlier weighted
sum. For any family of real polynomials $P_\eta$ in $H$ variables,
indexed by the retained words, assume
$$
 \deg P_\eta\le L^{2-\alpha},\qquad
 P_\eta\ge0,\quad \sum_{\eta\in\mathcal W_K}P_\eta\le1
                      \quad\text{on }[0,1]^H .
$$
Then unconditionally
$$
                  \mathbb E P_\omega(Z(t))\ll 2^{-h}.            \tag{1}
$$
Constants may depend on the fixed construction parameters and
$\alpha$. The polynomials may depend on the depth and the full
common data. The cube condition makes their values probabilities
even away from the arithmetic sample.

## 2. Controlling the extra prime at the current position

Start with the $\gg2^h$ words from [Section 4](marker-words.md#4-common-data-and-odd-pairing)
before selecting a depth, each with $\gg N_{\rm bin}$ parameters.
For $q\le Y$ prime outside $W'$ let $B_q$ be the forbidden
residues of $t$ consisting of the form roots and the additional
roots for forward arguments. These sets are the same for every
word, since all the changed residues are at primes in $W'$.
We have $|B_q|\ll_k T$ and $q>L^{.56}$. For each such $q$ let
$r_q(K)$ be the unique root in $t$ of $e-K$ modulo $q$.
Use the quantity
$$
     C(K)=\sum_{\substack{q\le Y,\ q\nmid W'\\ r_q(K)\in B_q}}
                     \frac1q
$$
and keep only depths with $C(K)\le1$.

For every fixed parameter, $\gg X/L$ depths give the required
prime and parity by the [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing).
Among depths with $e-K$ prime the sum of $C(K)$ is
$$
     \ll \frac XL\sum_{q>L^{.56}}\frac{T}{q^2}=o(X/L).
$$
Indeed $r_q(K)$ runs bijectively through residues with $K\bmod q$.
Each class restricts the prime to one progression, giving
$O(X/(qL))$ possibilities uniformly for $q\le Y=X^{o(1)}$.
This follows also by [the elementary upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with one forbidden class at every prime except $q$, up to a
small fixed power of $X$. Its rounding error $O(X^{.06})$
is negligible. So $\gg X/L$ depths per parameter remain.

On the other hand there are only $O(X/\mathcal R)$ possible
depths over all parameters and words. Indeed $e$ has a fixed
residue modulo $W$ and $e-K$ must be coprime to $W$, as
$W=X^{o(1)}$ and $e-K\asymp X$. Count complete periods and
use $W/\varphi(W)=(1+o(1))\mathcal R$ since $p_l>L^3$.

## 3. A common upper bound in the variable t

For each kept depth construct a nonnegative weight $\mathcal U_K(t)$
at least one on every required parameter. It is the same function
of $t$ for all the words. Write $\xi=\alpha/1000$.
We will use the bounds
$$
 \begin{aligned}
 \sum_{\substack{t\in I\cap\mathbb Z\\t\equiv t_\omega\bmod W'}}
               \mathcal U_K(t)&\ll N_{\rm bin}\mathcal R/L,\\
 \mathcal U_K(t)&=\sum_\nu c_\nu\mathbf1_{t\equiv a_\nu\bmod d_\nu},
 \qquad (d_\nu,W')=1,\qquad \sum_\nu |c_\nu|\ll X^{8\xi}.
 \end{aligned}                                                   \tag{2}
$$

At $q\le Y$ outside $W'$ exclude $B_q\cup\{r_q(K)\}$.
Use the product of even Bonferroni upper bounds in logarithmic
bands from [the relative estimate](avoidance-transfer.md#3-relative-polynomial-estimates).
Its mean for independent uniform residues is the survival
product times $1+O(e^{-3T})$. Decrease $c$ so its expanded
moduli are at most $X^\xi$, possible by the log modulus bound
$O_k(T^2)$ there. Each squarefree modulus occurs from one subset
of primes, with at most that many classes as its modulus and
coefficients of modulus one. The total absolute coefficient
sum is $O(X^{2\xi})$.

At $Y<q\le X^\kappa$ outside $W'$ forbid the roots of the $k$
forms and $e-K$. Use the [Selberg square](odd-valuations.md#11-a-sieve-in-one-progression)
supported on divisors through $X^\xi$, taking $\kappa>0$ smaller
than the roughness exponent and sufficiently small in terms of
$k,\xi$. The same calculation works with varying root counts
$\nu_q\le k+1$ by taking $a(q)=\nu_q/q$ there. The mean log
divisor is at most $(k+1)\kappa L+O_k(1)$, so the square has
mean at most twice the survival product. Its absolute coefficient
sum after expanding into classes is $O(X^{6\xi})$ from at most
$X^{2\xi}$ divisor pairs, weights bounded by $X^\xi$ each and
at most $X^{2\xi}$ classes per pair.

Multiply the two upper bounds. Their prime supports are disjoint.
Without the extra root for $e-K$ the survival product would be
$$
      \mu\prod_{q\le X^\kappa,\ q\nmid W'}(1-k/q)
                    \ll \mu(\mathcal R/L)^k .
$$
A new root costs a factor at most $1-1/q$. The sum of $1/q$
where the root was already forbidden is at most $1+o(1)$.
Up to $Y$ this is the condition on $C(K)$. Above $Y$ a collision
with form $b$ forces
$q\mid U(h_i-h_b)-1-K$, a nonzero integer of size $O(X)$.
These primes contribute $O_k(L/Y)$. Thus the extra cost is
at most a constant times $\mathcal R/L$ by Mertens' theorem.
The resulting mean bound times $|I|/W'$ proves the first
estimate of (2), allowing $O(X^{8\xi})$ for rounding since
each progression intersects the word class in one class by CRT.

We now have $\gg 2^h N_{\rm bin} X/L$ incidences of parameters
with depths, spread over $O(X/\mathcal R)$ depths. By (2) each
word contributes $O(N_{\rm bin}\mathcal R/L)$ per depth.
Consequently $\gg X/\mathcal R$ depths each have
$\gg 2^h N_{\rm bin}\mathcal R/L$ incidences, and at each
such depth $\gg 2^h$ words have $\gg N_{\rm bin}\mathcal R/L$
parameters apiece. This proves the common-depth assertion.

## 4. Comparing the polynomial sums

For a polynomial $P$ of degree $D\le L^{2-\alpha}$ bounded
in modulus by one on the real cube write
$$
    S_\omega(P)=
        \sum_{\substack{t\in I\cap\mathbb Z\\t\equiv t_\omega\bmod W'}}
               \mathcal U_K(t)P(Z(t)).
$$
We claim, uniformly in two words and in $P$, that
$$
        |S_\omega(P)-S_{\omega'}(P)|
                  \le X^{(1-\alpha)/4+8\xi+o(1)} .              \tag{3}
$$
Take one class in the expansion of (2). Partition it further
by the residue of $t$ at all primes through $z=L/(\ln L)^3$
outside $W'$, at a cost of $\exp(O(z))=X^{o(1)}$ choices.
Compatibility is independent of the word.

On each piece, the Euler factors at all primes through $z$
and all primes dividing $W'$ are fixed at each coordinate.
They are identical for the two words since $t\bmod W$ is fixed
and no marker prime divides any input for either word. Start
each coordinate at $(N_i+a)/(5X)$ times these fixed factors.
The resulting vector $x(t)$ is affine and in $[0,0.6]^H$ on
the entire real interval $I$.

The remaining primes $z<q\le3X$ outside $W'$ change the vector by
multiplying coordinates in one residue class modulo $q$ by
$1-1/q$. Each specified nonempty class of coordinates determines
one residue of $t$ since $UQ$ is invertible modulo $q$.
Use [the mixed difference bound and stopped expansion](marker-polynomials.md#4-a-bound-for-changing-several-euler-factors)
with $\epsilon=\alpha$, stopping when the product of selected
primes first exceeds $X^{1/4}$. There are at most
$r_0=1+L/(4\ln z)$ selected primes. For $r$ selected primes
of product $b$ the sum over all choices of their classes of
the uniform bounds for the differences is at most
$$
          \exp(O(L/\ln L))\, V^r/b,\qquad
                       V\ll L^{2-\alpha}(\ln L)^4 ,
$$
by (6)–(7) there. This holds for stopped terms too, since all
remaining substitutions commute and shrink the starting vector.
Summing over prime sets bounds the total by
$$
 \exp(O(L/\ln L))\sum_{0\le r\le r_0}
        \frac{(C L^{2-\alpha}(\ln L)^5)^r}{r!}
               \le X^{(1-\alpha)/4+o(1)}.                       \tag{4}
$$
Here $\sum_{q\le3X}1/q=O(\ln L)$. The displayed majorant is
increasing in the range of summation and the log of its last
summand is at most
$r_0((1-\alpha)\ln L+O(\ln\ln L))$ by the factorial bound.

For a completed term the class conditions intersect the fixed
piece with the same compatibility for both words. Whenever
compatible the resulting modulus is identical. The value on
that progression is a polynomial in $t$ of degree at most $D$
common to the two words, bounded on $I$ by the corresponding
mixed difference estimate. As in [the two-sample comparison](marker-polynomials.md#6-comparing-the-two-averages),
partial summation costs $O(D+1)$ times this bound for the
difference of the sums, using the variation on $I$. For a
stopped term the selected product exceeds $|I|$, leaving at
most one integer for each word. Thus (4), the cost of the
partition and (2) give (3).

To finish fix one reference word $\omega_0$. The prediction
probability in (1) is at most
$$
 \begin{aligned}
 \frac{C}{|\mathcal W_K|N_{\rm bin}\mathcal R/L}
                  \sum_{\omega\in\mathcal W_K} S_\omega(P_\omega)
 &\le \frac{C\,S_{\omega_0}(\sum_\omega P_\omega)}
                {|\mathcal W_K|N_{\rm bin}\mathcal R/L}
                + X^{-\alpha/4+8\xi+o(1)}\\
 &\ll 2^{-h}.
 \end{aligned}
$$
We used nonnegativity to pass from the selected samples to
their upper bounds. The reference sum is bounded by (2), and
$2^h=X^{o(1)}$. This proves (1) without having to evaluate a
polynomial average restricted to simultaneous prime values.

## 5. A quantitative test for the actual weighted sum

With $R,\lambda_l$ from [equation (5) for the words](marker-words.md#5-recovering-every-bit)
write
$$
 \begin{aligned}
 V_A&=\sum_{l=1}^{A+1}2^{-l}(a_{e+l}-a_{f+l}),&
 u&=\{-V_A/2^{M_0}\},\\
 \Gamma(t)&=\exp(2\pi i\,2^{g_j}(u-R)),&
 \gamma_\omega&=\exp\left(2\pi i\,2^{g_j}
                               \sum_{l=1}^h\omega_l\lambda_l\right).
 \end{aligned}
$$
The $\gamma_\omega$ have mutual distances $\gg 2^{-h}$ by
the finite geometric series in that proof. Rationality of the
series implies uniformly on the selected samples
$$
       |\Gamma(t)-\gamma_\omega|\ll BL\,2^{g_j-J}=o(2^{-h}),     \tag{5}
$$
since going from $u_J$ back to $u$ costs at most $2^{-J}$ before
rescaling. Here $B=X/2^{A+M_0}$.

**Necessary condition for rationality.** Let $Q_0$ be any complex
polynomial of degree $d$ bounded by one on $[0,1]^H$. For any
integer $1\le m\le 2^h$ with $2(m-1)d\le L^{2-\alpha}$,
rationality would imply
$$
        \Pr\left(|\Gamma(t)-Q_0(Z(t))|\le\frac1{10m}\right)
                       \ll \frac1m .                           \tag{6}
$$

Indeed the normalized Fejér kernel
$$
 F_m(\cos\theta)=
       \left|m^{-1}\sum_{b=0}^{m-1}\exp(i b\theta)\right|^2
$$
is a polynomial of degree $m-1$ in its argument. On the real
cube take
$$
           H_\eta=F_m(1-|Q_0-\gamma_\eta|^2/2).
$$
These are nonnegative polynomials of degree at most $2(m-1)d$.
By the geometric sum they are bounded by
$\min(1,4/(m^2|Q_0-\gamma_\eta|^2))$, with value one at
coincidence. Every disk of radius $r$ meets $O(1+2^h r)$ centers
by circular spacing. Summing over a disk of radius $1/m$ and
successive doubled annuli gives
$\sum_\eta H_\eta\ll 1+2^h/m$ pointwise. Divide by this upper
bound and apply (1). It follows that
$\mathbb E H_\omega(Z(t))\ll 1/m$. On the event in (6), (5)
gives $|Q_0(Z(t))-\gamma_\omega|\le 1/(5m)$ eventually. The
angle in the kernel is then at most $1/m$ in absolute value,
so the real part of the normalized sum is at least $\cos(1)$.
This proves (6).

For example, take $\alpha=1/10$, $m=\lfloor L\rfloor$ and
$d\le L^{9/10}/2$. Finding a polynomial meeting the cube bound
whose approximation succeeds on a proportion at least $L^{-1/2}$
at unbounded scales would prove irrationality. The comparison
does not establish such an approximation. In particular the
linear expression inside the exponential defining $\Gamma$
has a coefficient of magnitude $5X\,2^{g_j-M_0}/8$ at $N_i+1$
for large $X$, after using $\varphi(N_i)=\varphi(N_j)$ to
cancel the first term. This is $X^{1+o(1)}$.
