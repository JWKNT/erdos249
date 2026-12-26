# Recovery from angular words at every start

The bit precision needed to recover a remote row differs across the cutoff at **every** start of the [disjoint test](paired-disjoint.md#1-the-statistic) for the original odd pair. The proof below works on any known arithmetic progression of rows, including steps with large prime factors. The precision depends on the logarithm of the progression length. The two new ingredients are a divisor count for a translated reciprocal modulo one and a short list of primes to exclude when the known coefficient is close to a rational.

## 1. Statements

Keep the original gap, odd pairing, $K=L$ or $m$, $P=m/10$, $H_0=3H$, $D=2H_0$, and $N=\lfloor X^{.8}\rfloor$. At any fixed legal $t$, draw $r$ uniformly on
$$
    r=r_0+\Delta l,\qquad 0\le l<M,\qquad
    \{r_0,\ldots,r_0+\Delta(M-1)\}\subset[N,2N),
$$
with positive integer step $\Delta$. Put $w=\log_2 M$ and assume $w\ge (\ln m)^{2+\epsilon}$ for any fixed $\epsilon>0$. The decoder knows the progression, $t$, and the comparison parameters. For any one of the four choices $u,v\in\{0,1\}$ use
$$
     x_s=t+Dr+uH_0+vG+s,\qquad
     W_s(q)=\lfloor2^q\{2^{-s}V(x_s)\}\rfloor.
$$

There are absolute constants $C$ sufficiently large and $c>0$ sufficiently small with the following properties.

* Let $F\to\infty$ with $F\le (\ln w)/4$. At $q=\lceil C\sqrt{w/F}\rceil$ the words in **one actual list** at
  $$
               s=K-j,\qquad \sqrt w\,e^{F/2}\le j\le \sqrt w\,e^F
                                                                    \tag{1}
  $$
  recover the row with probability $1-o(1)$.
* At $q=\lceil C\sqrt w\rceil$ the words in **one omitted list** at $s=K+h$ with $q/8\le h\le q/4$ recover the row with probability $1-o(1)$.
* The same decoders work given arbitrary real angles within $2^{-q}$ in circle distance of the true angles, with up to $c\sqrt{wF}$ arbitrary exceptions in the first case or $c\sqrt w$ in the second. For each decoder the same good rows work for all these perturbations.
* At the smaller precision, even the complete omitted record from all four lists at every $s>K$ allows at most $2^{-w+o(w)}$ probability of decoding the row. Given this record, a list of at most $2^{(1-\eta)w}$ predictions of the actual angles in (1), for fixed $\eta>0$, has probability $o(1)$ of including any prediction with at most $c\sqrt{wF}$ errors larger than $2^{-q}$. All reference data may be supplied as well.

All error estimates are uniform in $t$ and the progression in this range. In particular on $[N,2N)$ we have $w=.8m+O(1)$, so the actual recovery and the separation of the individual angular coordinates at the smaller precision are uniform in $t$. This leaves open the separation of the ordinary harmonics after summation.

## 2. Angular model and the rule

In the actual case set $h=0$, and in the omitted case set $j=0$, so $s=K-j+h$. In both cases $j+2q=O(w^{3/4})$ and $q/\ln m\to\infty$. Use the primes
$$
     \mathcal P=\{p:p>P,\ p\nmid D\Delta\},\qquad
     Z_s=2^{j+2q},\qquad B_s=\prod_{p\in\mathcal P,\ p\le Z_s,\ p\mid x_s}p.
$$
Put $E(B)=1-\varphi(B)/B$, $x_s^0=x_s-Dr$, and
$$
 \begin{aligned}
 f_s&=F_P(x_s),\qquad
 g_s=\prod_{p\mid D\Delta,\ p\mid x_s}(1-1/p),\\
 d_s&=2^{-s}x_s^0(f_s-g_s),\qquad
 z_s=2^{-s}x_s^0g_s.
 \end{aligned}
$$
All these coefficients are known since every prime in $D\Delta$ has fixed divisibility on this progression and every prime through $P$ divides $D$. Mertens' bound gives $g_s\gg 1/m$ since $D\Delta\le X$ eventually. Thus
$$
     m^{-O(1)}2^{j-h}\le z_s\le m^{O(1)}2^{j-h},\qquad
     2^{-s}V(x_s)=d_s+z_s E(B_s)+o(2^{-q}).                      \tag{2}
$$
Indeed use the [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation). Primes beyond $Z_s$ outside $D\Delta$ cost $O(m^{2+o(1)}2^{-2q})$, the endpoint $\chi$ costs $2^{-s}$, and replacing the prefactor $x_s$ by $x_s^0$ costs $O(2^{-s}DN)=X^{-.2+.1/\ln 2+o(1)}$.

Choose a sufficiently small absolute $0<a<.01$ and let $b=a/10$, $\xi=b/100$. At each slot take the following preliminary step. If there exists a reduced rational $A_s/Q_s$ with
$$
             1\le Q_s\le2^{.04q},\qquad
           |z_s-A_s/Q_s|\le 2^{-h-.14q},                        \tag{3}
$$
exclude all prime divisors of $A_s$ from reporting at this slot. There is at most one such rational by spacing, and $A_s$ is positive by (2). It has $O(m)$ distinct prime factors by its size.

Take candidates $A\le2^{bq}$ squarefree with all primes in $\mathcal P$, exactly one prime
$$
               p_A\in\mathcal I=(2^{bq/8},2^{bq/4}]
$$
and all other primes at most $2^{\xi q}$. Require $p_A$ not excluded by (3). For the supplied angle $y_s$ (normally $2^{-q}W_s(q)$), report $p_A\mid x_s$ for the least candidate satisfying
$$
                 \|y_s-d_s-z_s E(A)\|\le 2^{1-q},               \tag{4}
$$
and give no report if none passes. Here $\|\cdot\|$ denotes circle distance. Whenever $\|y_s-2^{-s}V(x_s)\|\le 2^{-q}$ the true $B_s$ passes if it is a candidate, and every passing candidate satisfies
$$
                   \|z_s(E(B_s)-E(A))\|\le 4\cdot2^{-q}.        \tag{5}
$$

## 3. The supply of reports

For one or two tested slots use the independent uniform residue model at each $p\in\mathcal P$ through the relevant $Z_s$. The comparison with the actual law of dividing primes has total variation error $O_A(w^{-A})$ for every fixed $A$. Indeed the slope $D\Delta$ is a unit at these primes. Apply the [finite prime expansion](paired-sparse-divisors.md#4-counting-the-marks) with $k=\lceil(\ln w)^2\rceil$. The model expected number of hits is $O(\ln w)$, so the expected remainder is at most $(O(\ln w)/(k+1))^{k+1}$. The coefficient cost for the truncated expansion and the remainder bound is at most $(1+100\max Z_s)^{k+1}=2^{o(w)}$, and every prescribed set of residues transfers with error at most $M^{-1}=2^{-w}$ by the Chinese remainder theorem. At a common prime the two slot residues differ since the slot differences are smaller than $P$. Thus the model for two slots costs $O(1/m)$ more in total variation to replace by independent one-slot models, by summing $O(1/p^2)$.

In the model ask for exactly one hit at an eligible prime of $\mathcal I\cap\mathcal P$ not excluded by (3), and no other hit at a prime of $\mathcal P$ between $2^{\xi q}$ and $Z_s$. The probability is
$$
                 (1+o(1))\frac{\xi q}{j+2q}\ln 2 .
$$
Indeed the product of $1-1/p$ on this interval is asymptotic to $\xi q/(j+2q)$, and the sum of $1/(p-1)$ at eligible primes of $\mathcal I$ is $\ln 2+o(1)$. The primes dropped from these estimates, dividing $D\Delta$ or $A_s$, have reciprocal mass $O(m2^{-\xi q})=o(1)$ on the interval. Independently the product of hit primes through $2^{\xi q}$ has expected base-two logarithm at most $\xi q+O(1)$ and hence is at most $2^{bq/2}$ with probability at least $.95$. The combined event ensures the true $B_s$ is a candidate.

Write $F_0=F$ on the actual side and $F_0=1$ on the omitted side. The sum of $q/(j+2q)$ over tested slots is asymptotic to $qF/2$ in (1) and is of order $q$ on the omitted side. We therefore get at least
$$
                     n_0=c_0 b q F_0                             \tag{6}
$$
slots with a true candidate with probability $1-o(1)$ for a small absolute $c_0>0$. In fact the variance for the count of the sufficient events over $n$ slots is $O(n+n^2/m)=o(n_0^2)$, using $n=O(w^{3/4})$, $w\le m$ and the pair comparison. Choose $c_0$ independently of $a,C$ so the model expected count is at least $2n_0$ for large scales.

## 4. A divisor count for a translated reciprocal

Consider (5) when $B_s$ has a prime
$$
                      2^{aq}<p\le 2^{j+.20q}.                   \tag{7}
$$
We show this case has negligible probability at every fixed $t$. Work first in the prime model and fix a candidate $A$ and $R=B_s/p$. The necessary inequality (5) becomes
$$
     \|\alpha/p+\beta\|\le4\cdot2^{-q},\qquad
     \alpha=z_s\varphi(R)/R,\qquad \beta=z_s(E(R)-E(A)).
$$
Here $m^{-O(1)}2^{j-h}\le\alpha\le m^{O(1)}2^{j-h}$ by (2) and Mertens' bound through $Z_s$.

Take $1\le d\le 2^{q/2}$ and an integer $a'$ with $|d\beta-a'|\le 2\cdot2^{-q/2}$ by the pigeonhole principle. For each $p$ satisfying (5) and (7) in a dyadic interval $[T,2T)$, multiplying by $dp$ shows that some integer $n_p$ satisfies
$$
                  p\mid n_p,\qquad |d\alpha-n_p|\le 12T2^{-q/2}.
$$
If $k$ is the nearest integer to $\alpha/p+\beta$ take $n_p=(dk-a')p$. The integer $n_p$ is positive. Indeed $T2^{-q/2}\le 2^{j-.30q}=o(\alpha)$ since $h\le q/4$. Also $n_p\le 2^{O(m)}$. Thus among $O(1+T2^{-q/2})$ integers each has only $O(m)$ prime factors, giving
$$
       \sum_{p\text{ eligible in }[T,2T)}1/p
                 \ll m(2^{-aq}+2^{-q/2}).
$$
The dyadic interval can be taken to meet (7), so $T>2^{aq-1}$.

In the model the probability of the exact support $Rp$ is at most $1/(Rp)$. The sum of $1/R$ over squarefree supports through $Z_s$ is $O(m)$ by the Euler product. There are $O(m)$ dyadic intervals and at most $2^{bq}$ candidates. Since $b<a$ and $q/\ln m\to\infty$, the model probability is $2^{-\Omega(q)}$. By Section 3 and summation over slots, with probability $1-o(1)$ no candidate satisfies (5) at any tested slot containing a prime in (7).

## 5. Small factors and the rational exclusion

When (7) is absent, write $B_s^-$ for the part of $B_s$ supported on primes at most $2^{aq}$. On the actual inputs
$$
         |z_s(E(B_s)-E(B_s^-))|\le m^{O(1)}2^{-h-.20q}
$$
because $B_s\mid x_s\le4X$ has $O(m)$ prime factors. Suppose also $B_s^-\le2^{.02q}$. For any candidate satisfying (5), set $\delta=E(B_s^-)-E(A)$. Then
$$
                 \|z_s\delta\|\le 2^{-h-.19q}.
$$
If $p_A\nmid B_s^-$, the reduced denominator of $\delta$ is a multiple of $p_A$. Indeed $p_A$ is the largest prime of $A$, so $p_A\nmid\varphi(A)$, and the denominator of $E(B_s^-)$ is coprime to $p_A$. In particular $\delta\ne0$. Write $\delta=u'/v'$ in lowest terms. We have $|u'|\le v'\le AB_s^-\le 2^{.03q}$. Taking the nearest integer $k$ to $z_s\delta$ gives
$$
                |z_s-kv'/u'|\le 2^{-h-.16q}.
$$
This is the rational of (3), and its reduced numerator is divisible by $p_A$ since $p_A\mid v'$ and $p_A\nmid u'$. The exclusion in (3) rules this out. Consequently every such report is correct.

It remains to bound the slots where (7) is absent and $B_s^->2^{.02q}$. In the prime model these two events are independent. Their joint probability is
$$
             \ll \frac{a q}{j+.20q}\exp(-.02/a).                \tag{8}
$$
The first factor follows by Mertens' product, and the second by Markov applied to $(B_s^-)^{1/\ln(2^{aq})}$, whose expectation is bounded by an absolute constant. Indeed the Euler product has logarithm at most $\sum_{p\le Y}(p^{1/\ln Y}-1)/p=O(1)$ with $Y=2^{aq}$, by $p^{1/\ln Y}-1\ll(\ln p)/\ln Y$. Summing (8) gives $O(a e^{-.02/a}q F_0)$. Choose $a$ sufficiently small that the expected count is at most $n_0/20$ for large scales, including the model errors. The variance bound of Section 3 gives at most $n_0/10$ such slots with probability $1-o(1)$.

## 6. Decoding and separation

On the good rows of Sections 3–5, even if $n_0/20$ slots are arbitrarily corrupted, at least $19n_0/20$ reports occur and at most $3n_0/20$ are false. Choose the row satisfying the most reports. It shares at least $n_0/2$ correct reports with the true row. Their primes are distinct, as the tested slot differences are smaller than $P$. Each divides $l'-l$ for the two progression indices since it is coprime to $D\Delta$. Their product has base-two logarithm at least $n_0 b q/16>w$ on taking $C$ sufficiently large in Section 1. This forces $l'=l$. The allowed numbers of corruptions follow by taking $c$ sufficiently small in comparison with (6).

Finally, for any $q=O(\sqrt w)$ the number of complete omitted records on the four lists is at most
$$
             2^{2q^2+O(q\ln m+(\ln m)^2)}=2^{2q^2+o(w)}.
$$
Indeed use only $V(x)\le x$, with at most $q-h+O(\ln m)$ bits at each effective slot $K+h$ and zero words after $q+O(\ln m)$ slots. At the smaller precision $q^2=o(w)$, so at most $2^{o(w)}$ rows can be correctly decoded from these records. A list of $2^{(1-\eta)w}$ predictions per record gives at most $2^{(1-\eta)w+o(w)}$ decoded rows. Outside this vanishing fraction and the exceptional rows of Sections 3–5, no prediction can meet the error tolerance. This proves all claims.

## 7. A quantitative exceptional fraction

In both reconstruction results write $n$ for the number of tested slots, so $n\asymp\sqrt w\, e^F$ on the actual side and $n\asymp\sqrt w$ on the omitted side. The failure probability, including the allowed adversarial errors, is
$$
           \ll \exp\left(-c_1\frac{w\ln\ln w}{n\ln w}\right)    \tag{9}
$$
for some absolute $c_1>0$. In the list prediction bound of Section 1 one may replace $o(1)$ by (9) plus $2^{-\eta w+o(w)}$. We give details of the transfer for many slots, since the two-slot variation estimate alone would yield only a polynomial saving.

Let $d$ be the largest even integer at most $c_2 w/(n\ln w)$ for sufficiently small fixed $c_2>0$. For any choice of at most $d$ slots the joint prime model of Section 3 has total variation error at most $\exp(-10d\ln w)$. Indeed take $k=\lfloor c_3 w/n\rfloor$ in the finite expansion, with $c_3$ sufficiently small and then $c_2$ much smaller than $c_3$. We have $\ln\max Z_s=O(n)$, and the cost of coefficients for the truncation and the remainder bound is at most
$$
              (1+100d\max Z_s)^{k+1}\le 2^{w/2}.
$$
At each prime there is at most one hit among the slots. Its state can specify one of at most $d$ slot indices. The model expected number of hit primes is $O(d\ln w)$, so the model expectation of the remainder bound is at most $(O(d\ln w)/(k+1))^{k+1}$. This gives the claimed error by the same transfer as in Section 3. In particular this replaces the transfer error in Section 4, where even after the union over $n$ slots the exceptional probability is bounded by (9), since $q\gg w/n$.

For each slot let $Y_s$ be an indicator of an event depending on its own prime record, minus its one-slot model mean. We prove
$$
                 \mathbb E\Big|\sum_s Y_s\Big|^d
                                   \le (C_1\sqrt{dn})^d.         \tag{10}
$$
The transfer error in expanding this moment is at most $2n^d\exp(-10d\ln w)$. For a fixed tuple of $d$ slots, possibly repeated, let $l$ be the number occurring exactly once. In the joint model we claim
$$
                  \Big|\mathbb E\prod_{i=1}^d Y_{s_i}\Big|
                                  \le e^{O(d)}(d/m)^{l/2}.       \tag{11}
$$
For each prime $p$ consider the distinct slots in this tuple whose cutoffs include $p$. Write $u=\delta_1-\delta_0$ and $B=\delta_0+u/p$ for signed measures on a single hit bit. The prime's joint law puts probability $1/p$ on each possible singleton hit and all remaining probability on no hit. Expand it in tensor products of $B$ and $u$, by substituting $\delta_0=B-u/p$ in the no-hit point mass and its single-coordinate differences. For a subset of $k$ slots assigned $u$ and all other slots assigned $B$, its coefficient is
$$
                            (1-k)(-1)^k p^{-k}.
$$
In particular the empty subset gives the independent law, singletons disappear, and a subset of size $k\ge2$ costs at most $(4/p)^k$ in total absolute mass.

Expand over primes. Every one of the $l$ slots occurring just once must be assigned $u$ somewhere for a nonzero term, since otherwise its independent marginal gives expectation zero. Using $z=\sqrt{m/d}\ge1$, the total absolute mass of eligible terms is therefore at most
$$
 z^{-l}\prod_{p>P}\left(1+\sum_{k=2}^d\binom{d}{k}(4z/p)^k\right)
     \le z^{-l}\exp\left(O\left((dz)^2/m\right)\right).
$$
Indeed $dz/p=o(1)$ uniformly and $\sum_{p>P}p^{-2}=O(1/m)$. The integrands are bounded in modulus by one, proving (11).

For a partition of the $d$ positions into $b'$ distinct slot classes, $b'\le(d+l)/2$. There are at most $\binom d{b'}(b')^{d-b'}$ such partitions by specifying the first occurrence in each class and assigning the other positions. There are at most $n^{b'}$ choices of labels. Since $n\ge d$,
$$
            d^{d-b'}n^{b'}\le (dn)^{d/2}(n/d)^{l/2}.
$$
Sum using (11) and $n\le m$ to obtain (10).

Apply (10) to the sufficient events in Section 3 and the exceptional events of (8). In the first case the model mean count is at least $2n_0$, and in the second it is at most $n_0/20$. A deviation of $n_0/20$ has probability at most
$$
        (20C_1\sqrt{dn}/n_0)^d
             \le \big(O(1/\sqrt{\ln w})\big)^d
$$
by (6). This proves (9), and the final counting step of Section 6 gives the quantitative prediction bound.
