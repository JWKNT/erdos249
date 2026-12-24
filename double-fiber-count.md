# Small sets of totients on the two sides of an injective middle

For every sufficiently large $X$ one can find a set
$\mathcal E\subset[2.4X,2.7X]$ of integers such that
$$
 \begin{aligned}
 |\mathcal E|&=X^{1-o(1)},&
 n\mapsto\varphi(n)&\text{ is injective on }\mathcal E,\\
 |\{\varphi(n-1):n\in\mathcal E\}|&\le X^{3/8+o(1)},&
 |\{\varphi(n+1):n\in\mathcal E\}|&\le X^{o(1)} .
 \end{aligned}                                                    \tag{1}
$$
One may even require the last set to be a singleton, by
pigeonholing after obtaining (1). The roles of the two
neighbors can be interchanged.

We use two external results as black boxes,
[Theorem 1.2 of the OpenAI preprint on smooth shifted primes](https://github.com/openai/math/blob/main/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/paper.pdf)
and [Pascadi, Proposition 6.3, page 37](https://arxiv.org/pdf/2505.00653#page=37).
We take the first statement as an input without independently
checking its proof. The [partial smoothness version](partial-smooth.md)
uses only Pascadi for the distribution estimates.
The power saving for arbitrary bounded coefficients in the
second input is important since our prime products can have
density substantially below any fixed negative power of a
logarithm.

## 1. Parameters for the triple convolution

Fix $0<u<1/100$ and use
$$
  \mu=3/8+u,\qquad \nu=1/4-u,\qquad \ell=3/8,\qquad
   r=5/8-3u/2,\qquad t=u/2 .
$$
Our scales $M,N,L,R,T$ have base-$X$ logarithms tending to
$\mu,\nu,\ell,r,t$ respectively, with $x=MNL\asymp X$.
Here $L$ is the third convolution length. Fix a sufficiently
small $0<\epsilon<u/100$. With $\theta=7/32$, the hypotheses
(6.9) of Pascadi's proposition are
$$
 \begin{gathered}
 x^\epsilon\le N,\quad NL\le x^{2/3-5\epsilon},\quad
 L\le x^{-\epsilon}M,\quad M\le R\le x^{-\epsilon} NL,\\
 N^2 L^3\le x^{1-\epsilon} R,\qquad
 N^{7-4\theta}L^{4-\theta}\le x^{2-2\theta-\epsilon}R^{2+\theta}.
 \end{gathered}                                                 \tag{2}
$$
All hold with fixed positive margins. In the last two
inequalities the limiting exponent gaps are $u/2-\epsilon$
and $(4-11\theta/2)u-\epsilon$, respectively.

Write $q\sim R$ for $R<q\le2R$, and likewise for the other
variables. With $a_1=2,a_2=1$ that proposition gives a
$\delta>0$ depending on $\epsilon$ such that
$$
 \sum_{\substack{q\sim R\\(q,2)=1}}
 \left|\sum_{m\sim M,\,b\sim N,\,c\sim L}\alpha_m\beta_b\gamma_c
 \left(\mathbf1_{mbc\equiv2\bmod q}
   -\frac{\mathbf1_{(mbc,q)=1}}{\varphi(q)}
      \sum_{\substack{f\mid q\\f\le x^\epsilon}}
          \sum_{\chi\bmod f}^{*}\chi(mbc\overline 2)\right)\right|
                  \ll_\epsilon x^{1-\delta}.                  \tag{3}
$$
Here the weights have modulus at most one, the star means
primitive characters, and $\overline2$ is an inverse modulo $q$.
The term of conductor one is included. We may shrink $\delta$
to be less than $u$. A bound $X^{o(1)}$ for the weights costs
only $X^{o(1)}$ on the right by scaling.

## 2. Four sets of products and one free interval

Fix a large constant $A>2$ depending on $u,\epsilon,\delta$.
Put $y=(\ln X)^A$. By the first external input at exponent
$1/(2A)$, there are $y^{1-o(1)}$ primes $p$ in $(2y,5y]$
with $p-1$ supported on primes at most $\sqrt{\ln X}$.
Split these primes into four disjoint pools of comparable size.

Use one pool for each of $\lambda=r,\mu-t,\nu,\ell$.
From its primes form all squarefree products of
$\lfloor\lambda\ln X/\ln(5y)\rfloor$ factors. These products
have size $X^{\lambda+o(1)}$ and their count is at least
$X^{\lambda(1-1/A)-o(1)}$ by the binomial coefficient bound.
Their totients have only $X^{o(1)}$ possibilities, by counting
the $O(\ln X)$ possible exponents at each of at most
$\sqrt{\ln X}$ primes. Thin to a common totient within each
pool, then to an interval $(S,1.01S]$ by a geometric partition.
These two losses are $X^{o(1)}$.

Denote the resulting sets by $\mathcal Q,\mathcal U,\mathcal B,
\mathcal C$ with respective lower endpoints $R,U,N,L$.
Choose
$$
              T=2.5X/(UNL),\qquad M=UT .
$$
Write $m=av$ with $a\in\mathcal U$ and $T<v\le1.01T$.
All variables satisfy the size constraints in Section 1.
For $b\in\mathcal B$, $c\in\mathcal C$ we have
$2.5X<avbc\le2.5(1.01)^4X$, so $n=avbc-1$ lies in the
desired interval. We count tuples
$$
        (q,a,v,b,c),\qquad q\in\mathcal Q,\qquad avbc\equiv2\pmod q.
                                                                    \tag{4}
$$
We have $(abc,q)=1$ identically. Write
$$
       Z=|\mathcal U||\mathcal B||\mathcal C|
                     (0.01T)\sum_{q\in\mathcal Q}1/q .
$$
Then $Z\ge X^{1-(1-t+r)/A-o(1)}$. Take $A$ large enough
that $(1-t+r)/A<\delta/4$.

## 3. Counting and keeping the middle argument simple

Apply (3) with the representation count of $m=av$ and the
two set indicators. The representation count is at most the
divisor function, hence $X^{o(1)}$. The error $X^{1-\delta+o(1)}$
is $o(Z)$. At conductor one the count of allowed $v$ coprime
to $q$ is $0.01T\varphi(q)/q+O(\tau(q))$, where $\tau$ is the
divisor function. This gives $Z(1+o(1))$.

Here is a uniform estimate also used below. For a nonprincipal
primitive $\chi$ of conductor $f\mid q$, $f\le x^\epsilon$,
$$
 \left|\sum_{T<v\le1.01T,\,(v,q)=1}\chi(v)\right|
                   \le f\tau(q).
$$
This follows by inclusion-exclusion and complete periods.
It still holds if $v$ is restricted to any class modulo a
prime $p\nmid q$, since the remaining step is coprime to $f$
for every divisor of $q$ coprime to $f$, and the other terms
vanish. There are at most $x^\epsilon\tau(q)$ characters in
the conductor sum. Hence the total absolute contribution of
all nonprincipal main terms is at most
$Z X^{2\epsilon-t+o(1)}$, using $q/\varphi(q)=X^{o(1)}$.
This proves that (4) has $(1+o(1))Z$ solutions.

We want the middle integer $n=avbc-1$ to have few distinct
prime factors. Fix $0<\kappa<\delta/10$. For an odd prime
$p\le X^\kappa$ impose $avbc\equiv1\pmod p$. Automatically
$p\nmid q$ on these solutions. Restrict (3) to the moduli
$q\in\mathcal Q$ coprime to $p$, and separately restrict
$m,b,c$ to each triple of unit classes modulo $p$ with product
one. This costs at most $p^2 X^{1-\delta+o(1)}$ in the total
error. In evaluating the resulting main terms, each fixed
$a,b,c$ with $p\nmid abc$ leaves precisely one class of $v$
modulo $p$. The preceding character bound still applies with
no multiplicity from the residue classes. For the principal
term the allowed interval count is now
$0.01T\varphi(q)/(pq)+O(\tau(q))$. Therefore the number with
$p\mid n$ is at most
$$
       Z/p + Z X^{2\epsilon-t+o(1)}+p^2 X^{1-\delta+o(1)}.
$$
The two errors sum to $o(Z)$ over these primes by the choices
of $\epsilon,\delta,\kappa,A$. The prime two contributes at most
one factor and there are only $O_\kappa(1)$ distinct prime
factors above $X^\kappa$. By Mertens and Markov at least half
the tuples have $\omega(n)=O(\ln\ln X)$.

Each $n$ occurs in at most $X^{o(1)}$ tuples since $q\mid n-1$
and $a,b,c\mid n+1$ determine $v$. On the retained integers
the multiplicity of any single totient is also $X^{o(1)}$.
Indeed for $s=\omega(n)=O(\ln\ln X)$ an ordered factorization
of $\varphi(n)$ into $s+1$ factors
$$
      n/\operatorname{rad}(n),\quad p_1-1,\ldots,p_s-1
$$
recovers $n$ when $p_1<\cdots<p_s$ list its prime divisors.
For a fixed totient, at primes through $\sqrt{\ln X}$ the
number of exponent allocations is at most
$(O(\ln X))^{(s+1)\sqrt{\ln X}}=X^{o(1)}$.
At larger primes split each occurrence into one of $s+1$
slots, with at most $O(\ln X/\ln\ln X)$ occurrences in all.
This again costs $X^{o(1)}$, including the choice of $s$.
Keep one integer per middle totient.

## 4. The neighbor counts

Write $n-1=qj$ with $j\ll X/R$. Then
$$
       \varphi(n-1)=\varphi(q)\varphi(j)g/\varphi(g),\qquad
                              g=(q,j).
$$
For each $j$ there are at most $\tau(j)$ choices of $g$ and
$\varphi(q)$ is fixed, giving at most
$X^{3/8+3u/2+o(1)}$ values on the left. Similarly
$n+1=(abc)v$ where $\varphi(abc)$ is fixed by disjointness of
the prime pools. There are at most $X^{u/2+o(1)}$ right values.
Thus for each sufficiently small fixed $u$ and any sufficiently
large fixed $A$ the set has
$$
  |\mathcal E|\ge X^{1-(1-t+r)/A-o(1)},\qquad
  |\varphi(\mathcal E-1)|\,|\varphi(\mathcal E+1)|
                       \le X^{3/8+2u+o(1)} .
$$
First choose $u$ small, then $A$ large, and diagonalize to
obtain (1) at every large scale. For the reverse orientation
use $a_1=-2$ in (3) and $n=avbc+1$ with the small-prime test
$avbc\equiv-1\pmod p$. All estimates are unchanged.

## 5. Checking the method one modulus at a time

Here is a separate proof of (1) with $1/2$ in place of $3/8$,
still using the same smooth-predecessor preprint. This gives
$\lambda=1/2$ and error $X^{3/4+o(1)}$ in
[the two-position argument](double-fiber.md).

Fix $0<\eta<1/20$. For squarefree $q\le X$ supported on primes
through $X^\kappa$, a nonprincipal character modulo $q$ and
an interval $I$ of length $V=X^{2\eta+o(1)}$ we use
$$
             \left|\sum_{v\in I}\chi(v)\right|\ll V X^{-\sigma}
$$
with $\kappa,\sigma>0$ depending on $\eta$. Indeed take the
smoothness exponent $\xi$ at $\Delta=\eta$ in
[Graham and Ringrose, Theorem 5, as restated on page 1 here](https://arxiv.org/pdf/2601.10927#page=1)
and choose $\kappa<\min(\eta/3,\eta\xi/2)$. Expand coprimality
outside the primitive conductor $f>1$ by inclusion-exclusion
over $d\mid q/f$. Terms with $d>X^{\eta/2}$ cost
$O(V X^{-\eta/2}+1)$ each. Otherwise the primitive sum has
length $N'\asymp V/d\ge X^\eta$. For $f<X^{\eta/2}$ use complete
periods and an error at most $f$. For larger $f$ we have
$f^\xi$-smoothness and $N'\ge f^\eta$, giving a fixed power
saving by the cited theorem. There are $X^{o(1)}$ terms.

Use three pools in Section 2 with exponents
$1/2-2\eta,1/2-\eta,1/2-\eta$ for $a,b,c$ respectively,
letting $A$ there grow sufficiently slowly. Write $B,C$ for
the lower ends of the last two size intervals. Count
$n+1=bcv$, $n-1=au$ with $I=[2.46X/(BC),2.50X/(BC)]$ for $v$.
At fixed $a$ count $bcv\equiv2\bmod a$, optionally also
$bcv\equiv1\bmod p$ for a prime $p\le X^\kappa$ not dividing
$a$. For $p\mid a$ the extra condition is impossible.
For either modulus $q=a,ap$ the count is
$$
     \frac Vq\#\{b:(b,q)=1\}\#\{c:(c,q)=1\}
           +O\left(\frac{VBC}{q}X^{-\sigma'}\right)
$$
for some $\sigma'>0$. Use orthogonality. The principal term
counts $V\varphi(q)/q+O(X^{o(1)})$ choices of $v$. For the
others use the short sum bound on $v$ and Cauchy-Schwarz
on $b,c$. For instance
$$
 \frac{1}{\varphi(q)}\sum_{\chi\bmod q}
     \left|\sum_b\chi(b)\right|^2\ll B(1+B/q)\ll B^2/q
$$
since $B,C\ge q$. The moduli meet the smoothness requirement.

There are $B X^{-o(1)},C X^{-o(1)}$ choices of $b,c$, all
coprime to $a$. Thus there are $X^{1-o(1)}$ tuples, with each
$p\le X^\kappa$ dividing $n$ on a proportion at most $2/p$.
Section 3 again gives $X^{1-o(1)}$ distinct middle totients.
The bounds for the two neighbors in Section 4 now have
exponents $1/2+2\eta+o(1)$ and $2\eta+o(1)$ by the ranges of
$u,v$. Let $\eta$ decrease sufficiently slowly.
