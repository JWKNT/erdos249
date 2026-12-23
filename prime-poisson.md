# Coupling shifted totients at a prime with independent compound Poisson variables

Write $L=\ln\ln X$ and let $P$ be uniform on primes in $(X,2X]$
congruent to $3\bmod 4$. Fix a positive integer $r$. The integers
$$
 1\le i_1<\cdots<i_r\le2X
$$
are arbitrary and may depend on $X$. Write $V_j=v_2(\varphi(P+i_j))$.

**Theorem.** There is a coupling of $(V_j)_{j=1}^r$ with independent
random variables
$$
 Z_j=\sum_{a\ge1}aN_{j,a},\qquad
 N_{j,a}\sim\operatorname{Poisson}(L2^{-a}),
$$
where all $N_{j,a}$ are independent. For constants $c,C>0$ depending
only on $r$, uniformly in the shifts and $t\ge1$,
$$
 \Pr\left(\max_{1\le j\le r}|V_j-Z_j|>t\right)
 \ll_r L^C e^{-ct}+e^{-c(\ln L)^2}.
 \tag{1}
$$
Each $Z_j$ has the compound Poisson law of a sum of a
$\operatorname{Poisson}(L)$ number of independent marks with
$\Pr(w=a)=2^{-a}$ for $a\ge1$. Its mean is $2L$ and its variance
is $6L$. In particular the single choice
$$
 t=(\ln L)^2=o\left(\sqrt{6L/\ln L}\right)
$$
gives failure probability $o(L^{-A})$ for every fixed $A>0$.
The coupling is for any chosen tuple of shifts, with constants
uniform over tuples.

## 1. Weighted prime sums

For odd primes $q$ put $w(q)=v_2(q-1)$. Uniformly in $a\ge1$ and
$y\ge3$,
$$
 \sum_{\substack{2<q\le y\\ w(q)\ge a}}\frac1{q-1}
 =\frac{\ln\ln y}{2^{a-1}}+O(2^{-a/2}).
 \tag{2}
$$
Indeed put $D=2^a$. Up to $\exp(\sqrt D)$ the sum is
$O(D^{-1/2})$ by counting all integers $1+kD$ with $k\ge1$.
The main term up to this cutoff is $O((1+\ln D)/D)$ as well.
Above the cutoff use
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
for $D\le(\ln u)^2$ with error $O(u/(\ln u)^2)$ at $u$.
Partial summation with reciprocal weights gives error
$O(D^{-1/2})$, and changing $1/q$ to $1/(q-1)$ costs
$O(D^{-2})$ by comparison with the same progression of integers.
Subtracting (2) at $a+1$ gives
$$
 \sum_{\substack{2<q\le y\\ w(q)=a}}\frac1{q-1}
 =2^{-a}\ln\ln y+O(2^{-a/2}).
 \tag{3}
$$
In particular summation after multiplication by $2^{a/4}$ is
permitted, with a bounded total error.

Use the cutoffs and product
$$
 Z=\exp((\ln L)^2),\qquad Y=X^{1/L^5},\qquad
 D_*=\prod_{j=1}^r i_j \prod_{1\le j<j'\le r}(i_{j'}-i_j).
$$
Let $\mathcal Q$ contain the primes $Z<q\le Y$ not dividing
$D_*$. All other odd primes up to $X^{1/4}$ form the set
$\mathcal O$. We have
$$
 \sum_{q\in\mathcal O}\frac{2^{w(q)/4}}{q-1}\ll_r \ln L .
 \tag{4}
$$
In fact (3) bounds the part up to $Z$ by $O(1+\ln\ln Z)$ and
the part above $Y$ by $O(1+\ln\ln(X^{1/4})-\ln\ln Y)=O(\ln L)$.
For primes dividing $D_*$, use (3) up to $(\ln X)^2$ for
$O(\ln L)$, and then use $2^{w(q)/4}/(q-1)\le(q-1)^{-3/4}$.
There are $O_r(\ln X)$ prime divisors of $D_*$, so this last
part is $o(1)$. This handles offsets with many prime divisors
or widely shared residue classes.

Write
$$
 \lambda_a=\sum_{\substack{q\in\mathcal Q\\w(q)=a}}\frac1{q-1}.
$$
By (3) at $y=X^{1/4}$ and (4),
$$
 \sum_{a\ge1}2^{a/4}\big|\lambda_a-L2^{-a}\big|\ll_r\ln L .
 \tag{5}
$$

## 2. Replacing the retained prime records

At each $q\in\mathcal Q$ record $j$ if $q\mid P+i_j$, and record
zero if no such $j$ exists. The classes $-i_j\bmod q$ are distinct
and nonzero. In the comparison model take independent records over
$q$ with probability $1/(q-1)$ for each $j$, the rest at zero.
We claim that the two laws of the entire record vector differ in
total variation by $O_r(e^{-c_rL})$ for some $c_r>0$.

Let $N$ be the size of the prime sample, so $N\asymp X/\ln X$
by the prime number theorem in progressions. Write
$\pi_I(m,a)$ for the number of primes in $(X,2X]$ in class
$a\bmod m$. For odd $s$ put
$$
 E(s)=\frac1N\max_{(a,4s)=1}
          \left|\pi_I(4s,a)-\frac N{\varphi(s)}\right|.
$$
For every fixed $B>0$,
$$
 \sum_{\substack{s\le X^{1/4}\\s\ {\rm odd}}} E(s)
 \ll_B (\ln X)^{-B}.
 \tag{6}
$$
Indeed [Bombieri–Vinogradov in the prime-counting form, Theorem 13 of
Maynard's *Counting primes*](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
applies at $X$ and $2X$ to the moduli $4s\le X^{1/3}$ for large $X$.
This first gives the main term $(\pi(2X)-\pi(X))/(2\varphi(s))$
inside the absolute value. Its numerator divided by two differs
from $N$ by $O_B(X/(\ln X)^{B+4})$ by the same theorem at modulus
four. Use $\sum_{s\le X}1/\varphi(s)\ll\ln X$, obtained by expanding
$s/\varphi(s)=\sum_{d\mid s}\mu^2(d)/\varphi(d)$ and summing over
multiples. These estimates prove (6), taking the saving in the
first application larger than $B+2$.

A prescription of positive labels at distinct retained primes
of product $s$ gives just one reduced class modulo $4s$ when
combined with $P\equiv3\bmod4$. Thus its probability differs from
the model probability $1/\varphi(s)$ by at most $E(s)$.

Write $J$ for the number of positive records and $m=\lceil 100rL\rceil$.
The model mean $\nu=\sum_{q\in\mathcal Q}r/(q-1)$ is at most $2rL$
for large $X$ by (2). Its factorial moment
$\mathbb E\binom Jm\le \nu^m/m!$ is exponentially small in $L$.
Expanding that moment in the prime sample and using (6) costs
at most $r^m\sum_{s\le X^{1/4},\ s\ {\rm odd}}E(s)$, since
$Y^{2m}\le X^{1/4}$ and each product has at most $r^m$ assignments.
Taking $B$ sufficiently large in terms of $r$ makes this error
$O_r(e^{-L})$. Hence $J>m$ has exponentially small probability
in both laws.

For every pattern with at most $m$ positive records, impose the
specified positive labels and enforce no other hit by the two
Bonferroni sums through orders $m-1,m$ on the remaining primes.
In the model the differences between these bracketing sums, added
over all such patterns, are at most
$$
 \left(\sum_{j=0}^m\frac{\nu^j}{j!}\right)\frac{\nu^m}{m!}
 \le e^\nu\frac{\nu^m}{m!}\ll_r e^{-L}.
$$
Indeed the extra $m$ hits have disjoint primes from the specified
ones, and dropping that restriction in the numerical bound
only enlarges it. In both sums each term after expanding the
unspecified hits fixes positive labels at primes of product
$s\le Y^{2m}$. The total error in transferring both sums over
all patterns is at most
$$
 2(2r)^{2m}\sum_{\substack{s\le X^{1/4}\\s\ {\rm odd}}}E(s)
 \ll_r e^{-L},
$$
by (6) with sufficiently large fixed $B$. For each prime of $s$
one chooses its label and whether it is a specified or an extra
hit. These choices determine the pattern and the expansion term.
Thus the total multiplicity is only a fixed power of $\ln X$.
Summing the resulting probability bounds proves the claimed
total variation estimate.

## 3. Passing to independent Poisson marks

One may couple the two record vectors to agree outside the
total variation error by matching their common mass. At every
$q\in\mathcal Q$ in the comparison model, replace the categorical
record by $r$ independent Poisson counts, each of mean $1/(q-1)$.
For $\theta=r/(q-1)$ the count total is Poisson of mean $\theta$.
Its law differs from a Bernoulli variable of mean $\theta$ by
$O(\theta^2)$ in total variation, by inspection of the probabilities
at zero, one and above one. Conditional on one, the label is uniform
in both models. Coupling independently over primes gives total
failure probability
$$
 \ll_r \sum_{q>Z}(q-1)^{-2}\ll_r e^{-(\ln L)^2}.
$$
Grouping by mark now gives independent Poisson variables of means
$\lambda_a$ for each $j,a$.

For every coordinate $j$ and mark $a$, match a Poisson variable
of mean $\min(\lambda_a,L2^{-a})$ on both sides and add an
independent Poisson variable of mean $|\lambda_a-L2^{-a}|$ on
the larger side. Use independent couplings for distinct $j,a$.
These successive couplings can be joined by sampling conditionally
on the shared vector at each step. The final law is the stated
independent family $N_{j,a}$, and the absolute change of each
marked sum is at most the total weight $R$ of the unmatched marks
across all coordinates. By (5),
$$
 \mathbb E 2^{R/4}
 =\exp\left(r\sum_{a\ge1}|\lambda_a-L2^{-a}|(2^{a/4}-1)\right)
 \le L^{O_r(1)} .
$$
Markov's inequality therefore bounds $\Pr(R>t)$ by
$L^{O_r(1)}2^{-t/4}$.

## 4. Omitted factors at the actual primes

For each shift $i=i_j$ the exact formula is
$$
 v_2(\varphi(P+i))=
 (v_2(P+i)-1)_+
 +\sum_{\substack{q\mid P+i\\q\ {\rm odd\ prime}}}w(q).
$$
Repeated odd prime factors need to be counted only once.

We use the [Brun–Titchmarsh bound](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
$\pi(x;m,a)\le2x/(\varphi(m)\ln(x/m))$ for $(m,a)=1$ and $m<x$.
In particular for $s\le X^{1/2}$,
$$
 \Pr(s\mid P+i)\ll 1/\varphi(s).
 \tag{7}
$$
Indeed we can drop the mod-four condition in the numerator and
divide by $N$. A nonunit class gives no primes since $P>s$.
This also gives $\Pr(v_2(P+i)\ge a)\ll2^{-a}$ for $2^a\le X^{1/2}$.

For the primes in $\mathcal O$ dividing $P+i$, group them into
at most five sets with product at most $X^{1/2}$ in each.
To do this, add primes in order until the next one would violate
the product limit, and then start a new set. Every completed set
except possibly the last has product greater than $X^{1/4}$,
and $P+i\le4X$. If their combined weight exceeds $t$, some
such subset has weight above $t/5$. By (7), a union bound over
all eligible subsets, and then (4), the probability is at most
$$
 \ll 2^{-t/20}
 \prod_{q\in\mathcal O}\left(1+\frac{2^{w(q)/4}}{q-1}\right)
 \le L^{O_r(1)}2^{-t/20}.
 \tag{8}
$$
The product restriction on a subset is dropped only after (7)
is used.

Finally there are at most four distinct prime factors greater
than $X^{1/4}$ for sufficiently large $X$. For $D=2^a\le X^{1/8}$,
$a\ge1$, we claim
$$
 \Pr\big(\exists q>X^{1/4}:q\mid P+i,\ q\equiv1\bmod D\big)
 \ll L/D .
 \tag{9}
$$
For $X^{1/4}<q\le X$ split into
$X/2^{b+1}<q\le X/2^b$ for integers $b\ge0$.
Write $x_b=X/2^b\ge X^{1/4}$ for the upper endpoint of a nonempty
range. Brun–Titchmarsh at modulus $D$ bounds the number of candidate
primes in the range by $O(x_b/(D\ln X))$, since
$\ln(x_b/D)\ge(\ln X)/8$. For each candidate,
Brun–Titchmarsh at modulus $q$ and upper endpoint $2X$ gives
$$
 \Pr(q\mid P+i)\ll\frac{\ln X}{x_b(b+1)}.
$$
Again nonunit classes cannot occur since $P>X\ge q$. Summing over
$b=O(\ln X)$ gives $O(L/D)$. For $q>X$ put $s=(P+i)/q\le4$.
Then $P\equiv s-i\bmod sD$. This modulus is at most $4X^{1/8}$,
so a nonunit class is impossible, and (7)'s progression estimate
gives $O(1/\varphi(sD))=O(1/D)$ for each $s$. This proves (9).

If the large primes have total weight above $t$, one has weight
above $t/4$. Use (9) with
$a=\min(\lfloor t/4\rfloor+1,\lfloor(\log_2 X)/8\rfloor)$.
This gives probability $O(L(2^{-t/4}+X^{-1/8}))$. The same
bound suffices for the power of two in $P+i$ by (7).
A union bound over the fixed number of shifts, together with
(8) and the discrepancies in Sections 2 and 3, gives (1) after
changing the constants. No independence of the omitted factors
and the retained records is needed.
