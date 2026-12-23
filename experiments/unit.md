# Exactly one at the current shift

For $K\ge1$, take $m$ columns from $B=K+3$ and put
$$
 F_j=\sum_{i=0}^{m-1}y_i\varphi(B+i+j)/2.
$$
We require **$F_0=1$** in every calculation. The
[recorded vectors](unit) are checked in [this table](unit.txt).
All heights are upper bounds. At height one, optimality of the
peak follows from the nonzero target. We have no minimality claim
for the number of columns here.

* **All.** Every $F_j$ for $1\le j\le K$ is zero. Verified ternary
  vectors cover every depth from 1 through 22.
  At depth 22 the [118-column vector](unit/022_0118_001_000_all.json)
  has 63 nonzero digits and ends in five zeros, so 113 columns suffice.
  At depth 23 the [121-column vector](unit/023_0121_001_000_all.json)
  has a single $-2$ and all other coefficients ternary. It gives no
  lower bound beyond one.
* **Low and high.** Leave the indicated consecutive shifts $u,\ldots,g$
  free, setting the rest of $F_1,\ldots,F_K$ to zero. Additionally
  require $\sum_{j=0}^K 2^{-j-1}F_j$ to be integral in the low case
  and half-integral with odd numerator in the high case. These are
  precisely the two targets of [the gap result](../gap-residue.md).
  The table lists low cost first in rows with two costs.

Cost is $\sum_i |y_i|(2K+5+i)$. The experiment uses short gaps and
much smaller support than the asymptotic theorem. The low and high
searches give similar finite bounds at the sampled depths. This
does not determine their minima or asymptotic growth.

## Check

Run from the repository root with standard Python.

~~~sh
python3 -B experiments/verify_unit.py
~~~

The verifier counts coprimes directly, computes every pairing, and
uses exact rational arithmetic for the residue. The search uses a
totient sieve and a modular equation. The verifier needs neither
the search packages nor the basis produced during reduction.

## Search

[unit.py](unit.py) uses the packages in [requirements.txt](requirements.txt).
Use the following commands for representative searches from the
recorded data. On a repeated search at the same dimensions, only
improvements in peak height and then cost are written. In
the `--snap` mode the sum of excesses above one in absolute value
breaks ties in peak height before cost does. Pass a
different output directory with the option shown below to leave
the certificates unchanged.

~~~sh
.venv/bin/python -B experiments/unit.py --out scratch/repeat 8:40 12:64 16:88 20:108 24:120 32:144 48:174 64:192 80:240 96:288 112:336 128:384
.venv/bin/python -B experiments/unit.py --out scratch/repeat --block 16 16:88:1:5 20:108:1:6 24:120:1:6 32:144:1:6 48:174:1:7 64:192:1:7 80:240:1:8 96:288:1:8 112:336:1:8 128:384:1:8
.venv/bin/python -B experiments/unit.py --out scratch/repeat --block 26 --loops 5 --width 5000 --seed 55 18:98
.venv/bin/python -B experiments/unit.py --out scratch/repeat --block 26 --loops 5 --width 5000 --seed 56 19:104
.venv/bin/python -B experiments/unit.py --out scratch/repeat --block 26 --loops 5 --width 5000 --seed 57 20:110
.venv/bin/python -B experiments/unit.py --out scratch/repeat --seed 822653 --block 27 --loops 4 --width 3600 --ternary .75 .75 .03 21:117
.venv/bin/python -B experiments/unit.py --out scratch/repeat --seed 728817 --block 27 --loops 3 --width 2400 --ternary 1 .667 .015 22:115
.venv/bin/python -B experiments/unit.py --seed 71886 --block 29 --loops 4 --width 10000 --snap 1.1 1 .5 22:118
.venv/bin/python -B experiments/unit.py --seed 76500 --block 32 --loops 7 --width 12000 --tail 0010111 --snap 1.1 1 .5 23:121
~~~

The lattice embedding records the coefficients $y$, a weighted
auxiliary variable $t$, and a much more heavily weighted discrepancy
from the requested target multiplied by $t$. For a residue constraint
one additional generator adds the modulus to that discrepancy.
We use FLINT reduction to find rows of zero discrepancy with $t=0$
and a particular row with $t=1$ up to sign. BKZ reduces the rows
with $t=0$. Their integer combinations may be added freely to
the particular solution. The search considers the two nearest
integers on each successive orthogonal projection, keeping a bounded
set of candidates and penalizing coordinates exceeding the target
height. With the optional `--ternary` scoring, the penalty uses three
Gaussian peaks centered at $-1,0,1$. The remaining projection
length of each coordinate determines their widths. Near the end of
the search this favors coordinates already close to a ternary digit.
The program verifies every accepted solution by integer arithmetic.
Floating-point decisions in this heuristic can vary by platform.

The alternative `--snap` score adds a penalty for each projected
coordinate $x$ with remaining squared projection length $r$.
For parameters $\beta,\tau,\eta$ this penalty is
$$
 \frac{\beta}{0.006+r}
 \left((|x|-\tau)_+^2+
 \eta(1-5r)_+\operatorname{dist}(x,\{-1,0,1\})^2\right).
$$
The second term starts to matter as the remaining projection
shrinks. Fixing the last few digits with `--tail` moves their
contributions to the right side before lattice reduction. The
string lists digits in increasing column order, with `-` for $-1$.
