# Descending to individual sites of isolated cycles

The [isolated component bound](rank-transfer-components.md)
charges the number of states on selected cycles. This can be
large even when every individual site has a short description.
Here we descend into a selected cycle only at the **target site**.
When the target is beyond its empty terminal, we restart at that
terminal with two constant possibilities.

The descent also gives a quantitative saving in width. For long
intervals of length greater than R, a child cycle loses more
than \(\log_4 R\) sites. In the recurrence the length of the
target factor stays fixed on descent. Thus R can be chosen
large without multiplying the cost by R at every generation.

## Setup

Fix the original width \(n\ge2\) and an integer \(R\ge1\) for
all generations. Start with the packed orbit. Each orbit used
below is an inverse cycle of Catalan rows of some width \(m\le n\).
Use \(W_i=(x_i,s_{i+1})\) with \(s_i=[x_i>0]\), external
support zero and cyclic time. A source at i, \(1\le i<m\),
has \((s_{i-1},s_i)=(0,1)\) on a maximal interval. Treat an
entirely periodic repetition of 01 at a fixed site as a
permanent source. All other sources are finite. A finite source
is long if its length exceeds R.

On a finite long source at i one may select a Catalan row of
width c in one of two ways.

* Take the segment starting at i up to, but excluding, the
  first site making its prefix surplus negative. Take the
  entire suffix if that site does not exist. Put \(e=i+c\).
* Take any Catalan prefix of this suffix with an empty terminal
  throughout its own inverse cycle. Put \(e=i+c-1\).

The first option always exists. The suffix has nonpositive total
surplus, and its first negative step, if present, takes a zero
from surplus zero. Both options give an isolated cycle with an
empty site e throughout the source. In the first option this
includes the possibility \(e=m\) of an exterior zero. With
\(s_{i-1}=0\) the internal inverse sweep is autonomous. In the
first option the terminal of the Catalan row is at most one,
so it sends nothing into the next zero. In the second the
terminal itself stays zero. Thus on sites \(i,\ldots,e-1\)
all actual W letters are exactly those of the selected cycle,
including the right bit of the last letter.

Allow also no selection. In this case the first option still
identifies \(W_i\) throughout the source with a segment of a
smaller head history. This last assertion holds also for a
permanent source.

Include the **entire cycle** of every selected row in the
family, process it by the same rules, and include each cycle
only once up to rotation. Each new cycle has smaller width.
Write \(\mathcal F_m\) for the resulting set at width m.

### Predictions and heads

Use the [transmitted tuples](rank-transfer-components.md#transmitting-the-row)
with one change for long zero stretches. Precisely, \(M_0\)
is empty. At site i on a finite long source use the current
selected row through site \(e-1\), or the empty tuple if none
was selected. On all other ticks remove the first entry of
\(M_{i-1}\), keeping an empty tuple empty. **Clear** \(M_i(t)\)
whenever
\[
                      s_i[t-R,t+R+1)=0^{2R+1}.
\]
This test uses only \(W_{i-1}\). In particular tuples cannot
cross a permanently empty site. Set \(V_i=(W_i,M_i)\).

At each fixed width m and site i pool occurrences over
\(\mathcal F_m\). Count at most E exceptional finite sources
in this pool. Require the following rules on the others, using
the R letters of \(V_{i-1}\) just before and just after the
source as l and r. The same rules using just \(W_{i-1}\)
are sufficient.

* For a short source, if \(M_{i-1}\) has at least two entries
  on every tick, no prediction is needed. Otherwise l, r and the
  length determine its profile \(1-s_{i+1}\).
* For a long source, l determines the chosen option and the
  selected row at the first tick. Likewise r does so at the
  last tick. When there is no selection, each key must say so
  and determine the profile from its respective end, with
  agreement through the shorter length.

For the head parameter, pool the following words.

* Take \(W_0\) on every reached orbit and \(W_i\) on every
  permanent source, both with arbitrary cyclic repetition.
* Take \(W_i\) restricted to each unselected finite long
  source, including exceptional ones, without wrapping at
  the ends of that interval.

All are head words or segments of head words by isolation.
Let A be at least one and bound the number of different
length-k factors across this pool divided by k, for all k.
Selecting every finite long source removes the second item.

## Bound

Put
\[
 d=1+\lfloor\log_4 R\rfloor,\qquad h=n+2R+2,\qquad L=k+2nh.
\]
Let \(D_{m,j}(k)\) count length-k factors of \(W_j\) pooled
over \(\mathcal F_m\), including arbitrary cyclic repetition.
Then for \(0\le j<m\)
\[
 \begin{split}
 D_{m,j}(k)\ \le\ &(j+1)A L+4j+j(2L+n+R)E\\
 &+\sum_{i=1}^{j}\ \sum_{c=j-i+1}^{m-d}D_{c,j-i}(k).
                                                        \tag{1}
 \end{split}
\]
In particular from n alone the period, midpoint bit and
physical count take deterministic
\[
       (1+A+E)^{O(1)}\,2^{O(\log(2R)+(1+n/d)\log n)}
                                                        \tag{2}
\]
bit work. Taking \(R=4^{\lceil\sqrt{n\log_2 n}\rceil}\)
gives an overhead \(2^{O(\sqrt{n\log n})}\) on top of a
polynomial in the head and exception bounds. The choice of
selections and all the parameters are used only for analysis.

This does not prove a subexponential bound on A or E. In
particular, assigning every finite long source its entire
first-negative row can demand more of the endpoint predictors
than assigning just its profile. The estimate allows a mix of
the two descriptions.

## Proof

### Width loss from the autonomous prefix

During a finite source at i let M be the mass strictly before i.
It is constant since \(x_{i-1}=0\). The first i sites run as
an autonomous prefix while its terminal stays zero. No prefix
state occurs twice during the source. A repeat would cycle
forever with empty terminal, independently of the suffix, and
site i would stay positive forever. This contradicts finiteness.

The Catalan prefix bound gives \(i\le M\). There are at most
\(\binom{M+i-1}{i-1}\le4^M\) nonnegative prefixes of this
mass. On a long source \(R<4^M\), hence \(M\ge d\). Either
selected row uses mass c, giving \(c\le m-M\le m-d\).
This argument does not require the parent cycle to visit the
all-one row.

### Following a target through space

Fix m, j, k. For every start t on every cycle at this width
consider
\[
           I_i=[t-(j-i)h,\ t+k+(j-i)h),\qquad 0\le i\le j.
\]
The goal is just \(W_j\) on \(I_j\). Normally transfer the
words \(V_i\) on \(I_i\) in order. Keep counts of distinct
words among starts still being transferred. Their initial
number at site zero is at most \(A L\). We describe two ways
to bypass the usual step at site i when \(I_i\) is wholly
inside a selected source.

* If \(j<e\), the entire target is a factor at site \(j-i\)
  of the selected cycle. Stop transferring this start. For
  fixed i and c all such outputs together cost at most
  \(D_{c,j-i}(k)\), independent of how many occurrences or
  entry phases supplied them. Here \(c\ge j-i+1\).
* If \(e\le j\), suspend this start and resume with \(V_e\)
  on \(I_e\). Site e is empty throughout \(I_i\). Its right
  support is therefore constant there. Since \(e\ge i+1\),
  \(I_e\) has at least h spare letters on either side in
  \(I_i\). The clearing rule forces \(M_e\) empty throughout
  \(I_e\), even if other selected sources overlapped in the
  skipped region. Thus **all** starts resuming at e, from
  any earlier site, contribute at most two constant words
  there.

The latter operation reintroduces actual augmented words at
the correct site. It needs no information about intermediate
predictions. In particular it costs at most \(2j\) in total.

### Ordinary steps and summation

At a normal step i, a permanent source or an unselected
finite long source containing \(I_i\) contributes at most
\(A L\) words altogether. Its tuple is empty, in the permanent
case because the preceding site is always empty.

For remaining starts, write \(I_i=[u,v)\). Charge those with
an exceptional finite source meeting \([u-n,v)\). As in the
[one-site proof](rank-factor-transfer.md#proof-of-the-transfer),
each short exception costs at most \(L+n+R\) starts, and each
long exception costs at most \(2L+n\) since all its interiors
have already been treated. This counting works modulo each
cycle's period, including windows longer than one lap.

On all other starts the same incoming \(V_{i-1}\) word on
\(I_{i-1}\) gives the same output, apart from at most two
constant words over the whole step. Indeed that word identifies
all short sources meeting the required range, their coverage
and their contexts. It shows at least one endpoint of every
long source meeting the range, together with its outer key and
\(R+1\) inner ticks. The predictions and incoming tuples thus
give the needed profiles and the outgoing tuples. The extra
clearing test is visible as well. On 11 ticks the right
support is the next own support. The preceding n ticks fix the
starting pile by the [reset argument](rank-transfer-components.md#proof).
A right support on own zeros persists up to the next positive
tick, and on entering a zero stretch it equals the test that
the prior pile exceeded one. The only possible ambiguity is
an entirely empty target with no outgoing tuple anywhere,
giving two constant words.

Thus each step adds at most \(A L+2+(2L+n+R)E\) words plus
the two possible resumptions. The transfer of remaining
words has coefficient one. Summing and adding the stopped
targets gives (1).

Every descent in (1) keeps k, decreases m by at least d and
has at most \(n^2\) choices. The total number of terms after
expanding is at most \((1+n^2)^{1+\lfloor n/d\rfloor}\).
Each additive cost divided by k is polynomial in n, R, A and
\(1+E\). Projecting the original orbit to individual occupancy
words and applying the [site counter](local-history.md) proves
(2), including discovery.
