# A rational comparison respecting infinitely many prime laws

Let $\mathcal P$ be any fixed set of primes with counting function
$$
                   N(x)=\#\{p\le x:p\in\mathcal P\}=o(\ln x).
                                                               \tag{1}
$$
This includes primes $p_j\asymp\exp(j^2)$ and allows adjoining
any fixed finite set.

**Theorem.** Every conclusion of the
[grid comparison](grid-comparison.md) holds with the condition $p\le P$
in the prime laws replaced by $p\in\mathcal P$. Thus for any
prescribed positive odd denominator part $q$ we can take one
rational comparison $f$ satisfying
$$
          f(pn)=(p-1+\mathbf1_{p\mid n})f(n)
                     \qquad(p\in\mathcal P,\ n\ge1).
$$
It keeps the low congruences, the grid-scale fractional moments
for every fixed $0<\rho<1$, and the progression estimate for
$0<\rho<1/2$, with $d_s$ there now the largest divisor of $d$
supported on $\mathcal P$. The alternative preserving exact
sublogarithmic windows at almost all starts also works with
the same $X^{o(1)}$ cost as before. Constants can depend on
$\mathcal P$.

Call an integer smooth if all its prime factors lie in
$\mathcal P$, and rough if none do. For each $a>0$,
$$
   \sum_{s\ \mathrm{smooth}}s^{-a}
      =\prod_{p\in\mathcal P}(1-p^{-a})^{-1}<\infty,\qquad
   \#\{s\le X:s\text{ smooth}\}=X^{o(1)}.                     \tag{2}
$$
Indeed $N(x)\ll\ln(2x)$ gives convergence by grouping primes
dyadically, and the count follows by bounding it by $X^a$
times the sum for each $a>0$. Also
$\sum_{p\in\mathcal P,\ p>t}1/p\ll(\ln(2t))/t$.

## 1. Gaps between available rough parts

Fix $w$ as in the comparison. Choose $R$ the product of
$w+1$ distinct primes outside $\mathcal P$. Remove a finite
subset $\mathcal P_0$ from $\mathcal P$ so that the remaining
set $\mathcal P_1$ has reciprocal sum below $1/8$. Put
$$
                   W=R\prod_{p\in\mathcal P_0}p .
$$
Use the progression $r\equiv R\bmod W$ of positive candidates.
Retain precisely the candidates divisible by no prime in
$\mathcal P_1$. The retained candidates are rough.

A run of $t$ consecutive deleted candidates below $5X$ has
length $O(1+N(5X))$. In fact each prime $p\in\mathcal P_1$
hits at most $t/p+1$ candidates in the run, since $p\nmid W$.
Thus $t\le t/8+N(5X)$. In particular infinitely many candidates
are retained. For a retained candidate $r$ let $g_r$ be the
number of consecutive deleted candidates immediately preceding
it in the progression, stopping at its first positive member if
necessary.

For a positive integer $d$ let $\omega_{\mathcal P}(d)$ count
its distinct prime factors in $\mathcal P$. For every fixed
$C>0$ there exists $C'>0$ such that uniformly for $1\le Y\le5X$,
integers $d\ge1$ and classes $a\bmod d$,
$$
    \sum_{\substack{r\le Y\ \mathrm{retained}\\r\equiv a\bmod d}}
          \exp(C g_r)
       \ll_C \frac{Y}{d}\exp(C'\omega_{\mathcal P}(d))+X^{o(1)}.
                                                               \tag{3}
$$
The subpower error is uniform in $d$, including when the
progression is very short.

To see this, take $t$ sufficiently large and
$t\ge4\omega_{\mathcal P}(d)$. If $g_r\ge t$, the primes
$p\in\mathcal P_1$ up to $t$ hit at most
$t/8+N(t)\le t/4$ of the preceding $t$ candidates. Among
larger primes those dividing $d$ hit at most $t/4$ candidates.
Consequently at least $t/2$ distinct primes $p\in\mathcal P_1$
with $t<p\le5X$ and $p\nmid d$ hit these candidates.

Choose only $k=\lceil A t/\ln t\rceil\le t/2$ such primes,
where $A$ is a sufficiently large fixed constant depending on $C$.
For each prime there are at most $t$ residues $r\equiv jW\bmod p$
with $1\le j\le t$. Count integers $r\le Y$ in the given class
modulo $d$ satisfying these selected conditions, dropping the
other restrictions. The Chinese remainder theorem bounds their
total over all choices by
$$
     \frac{Y}{d}\frac{t^k}{k!}
        \left(\sum_{p\in\mathcal P,\ p>t}\frac1p\right)^k
       +\binom{N(5X)}{k} t^k .                               \tag{4}
$$
By (2) and the reciprocal tail bound the first term is at most
$(Y/d)(O(\ln t)/k)^k\le (Y/d)\exp(-At/2)$ for large $t$.
Choose $A>2(C+2)$. In the second term the binomial coefficient
is at most $2^{N(5X)}$ and $k\ln t=O_A(t)$. Since only
$t=O(1+N(5X))$ occur, even after weighting with $\exp(Ct)$
and summing over $t$ the errors cost $X^{o(1)}$ by (1).
Choosing a subset of the available primes in (4) keeps the
cost of listing their possible offsets under control.

For smaller $t$ use $Y/d+1$ and sum the geometric weights up to
$\max(O_C(1),4\omega_{\mathcal P}(d))$, still stopping at the
maximum possible run length. The contribution of the ones is
$X^{o(1)}$ by this last restriction. These estimates prove (3).

## 2. The construction and the moments

Keep the notation $k(X),G,\epsilon,B$ of the
[grid comparison](grid-comparison.md#1-simultaneous-data-in-a-single-rational-comparison).
List the retained rough candidates above a sufficiently large
threshold $B'>B$ in order as $r_i$. Use
$$
   g(r)=2^{k(r^{4/\epsilon})},\qquad
   u_i=g(r_i)\sum_{s\ \mathrm{smooth}}\varphi(s)2^{-s r_i}.
$$
In this notation $g(r)$ is the digit unit and $g_r$ counts
deleted candidates. Again
$g(r_i)2^{-r_i}\le u_i\le2g(r_i)2^{-r_i}$, so
$$
               u_{i-1}/u_i\le2^{1+W(1+g_{r_i})}.
$$
As in the linked construction take a rational $D\in(S,S+u_1)$
with odd denominator part $q$ and expand $D-S=\sum c_i u_i$
greedily, taking at each stage the floor of the remaining
amount divided by $u_i$. We have $c_1=0$ and
$0\le c_i\le2^{1+W(1+g_{r_i})}$ for $i>1$. The gap bound
gives $c_i=r_i^{o(1)}$ as an upper bound. Define
$$
          f(s r_i)=\varphi(s r_i)+c_i g(r_i)\varphi(s)
                           \qquad(s\ \mathrm{smooth})
$$
and take $f=\varphi$ elsewhere. Unique factorization proves all
the prime laws. Since $r_i-\varphi(r_i)\ge r_i/R$ we get
$\varphi\le f\le n$ on taking $B'$ large. The prescribed prefix
and all arguments with at most $w$ distinct prime factors remain
unchanged, and the sum of $f(n)2^{-n}$ is $D$.

For the low congruences in (1) of the linked proof, by (2)
small rough parts up to $X^{\epsilon/3}$ account for only
$X^{\epsilon/3+o(1)}$ indices through $5X$, so discarding them
and the next $k(X)$ positions costs $O(X^\epsilon)$.

For clarity, we prove both moment estimates together. With
$d\ge1$, $a\bmod d$, and $0<\rho<1$, write $d_s$ for the
smooth part of $d$. We have
$$
 \frac dX \sum_{\substack{n\le5X\\ n\equiv a\bmod d}}
       |f(n)-\varphi(n)|^\rho
       \ll_\rho G^\rho\big(d_s^\rho+d X^{\rho-1+o(1)}\big).     \tag{5}
$$
Indeed, for each smooth $s\le5X$ the condition $s r\equiv a\bmod d$
is either empty or prescribes one residue of $r$ modulo
$d'=d/(s,d)$. Use $g(r)\ll_\epsilon G$ for $r\le5X$ in the
construction and apply (3) with $Y=5X/s$ and $C=\rho W\ln2$.
The errors, after removing $G^\rho$, contribute at most
$(d/X) X^{o(1)}\sum_{s\le5X,\ s\ \mathrm{smooth}}s^\rho
\le dX^{\rho-1+o(1)}$. The main terms require
$$
  \sum_{s\ \mathrm{smooth}}s^{\rho-1}(s,d)
           \exp(C'\omega_{\mathcal P}(d/(s,d)))\ll_\rho d_s^\rho .
                                                               \tag{6}
$$
At $p\in\mathcal P$ with $v_p(d)=a_p$, the Euler factor
after division by $p^{\rho a_p}$ is
$$
     \sum_{j\ge0}p^{-(1-\rho)j}
          +e^{C'}\sum_{1\le j\le a_p}p^{-\rho j}.
$$
The two sums correspond to $v_p(s)\ge a_p$ and $v_p(s)<a_p$.
The product of the Euler factors over $p$ is bounded uniformly by (2) applied
with exponents $1-\rho$ and $\rho$. This proves (6) and (5).

Take $d=1$ for the ordinary moment, or $d\le X^{1/2}$ and
$0<\rho<1/2$ for the progression result. At either choice
$d X^{\rho-1+o(1)}=o(1)$. The tail estimate follows by applying
(5) on the translated classes with weights $2^{-j\rho}$ for
$j\le X$ and estimating the remainder using $f(n+j)\le n+j$.
Thus (2)–(4) of the linked proof follow with the same errors.
The Fourier conclusions there only use these estimates.

## 3. Exact short windows

For [the sparse variant](grid-comparison.md#3-exact-local-windows-on-a-density-one-set),
take $h(x)$ as there for the desired $H(X)=o(\ln X)$. After
selecting $r_i$, choose $r_{i+1}$ as the first retained candidate
at or above
$$
         r_i+W\left\lceil(\ln r_i)\sqrt{h(r_i)}\right\rceil .
$$
The added waiting time is $o(\ln r_i)$ by the deterministic
run bound of Section 1 applied through $2r_i$. In particular
the next retained candidate lies below $2r_i$ for large $r_i$.
The greedy digits still satisfy $c_i\le r_i^{o(1)}$.

For rough parts between $\sqrt X$ and $5X$ the lower gap bound
$D_X=(\ln X)\sqrt{h(5X)}/2$ in the linked proof still holds.
By (2), small rough parts account for $X^{1/2+o(1)}$ arguments.
The number with the larger selected rough parts is at most
$$
     \sum_{s\le5X,\ s\ \mathrm{smooth}}
              O(1+X/(sD_X))\ll X^{o(1)}+X/D_X.
$$
Multiplying by $2H(X)+1$ gives $o(X)$ since
$D_X/(1+H(X))\to\infty$. Thus the exact window conclusion
holds. As before, the digit unit may include any prescribed
sublogarithmic number of low bits and nested coefficient moduli
of logarithm $o(\ln X)$. For the weaker moments in this
variant use $c_i g(r_i)\le X^{o(1)}$ through $5X$ and sum the
smooth factors as in (5)–(6), with $C'=0$. This gives the same
$X^{o(1)}$ replacement for $G$ as in the finite-prime case.

The proof leaves open the use of substantially denser sets of
prime laws. It shows that requiring infinitely many such identities
by itself need not remove the rational comparison.
