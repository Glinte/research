# Legal delays that all resist the arithmetic test

The [mass counter](rank-mass-cuts.md) charges only difficult
substrings of its binary queries. If this charge is exponential
despite simple individual cuts, then one stretch admits
exponentially many [legal delays](rank-support-offset.md).
Every delay has to defeat the arithmetic test on the **same
central interval**, and any two delays must be distinguishable
on **both binary projections of one fixed query**. We can
keep the difficulty on its original length scale even when
one or both projections are periodic on a much shorter scale.

## What to count

Use the inverse packed lap without wrapping, including its
initial root. Fix a receiving site j and one binary query
from the [table](rank-mass-cuts.md#what-to-check), including
the choice of bit and b where applicable. Write X for the
left mask and Y for the right mask. Use the cut masses P,R,
supports S,U and common word C from the
[delay test](rank-support-offset.md#reading-the-cut-masses).
Include the visible schedule in C at even width. Annotate
the masks by the separate words
\[
        A=(P,S,P',S',C),\qquad B=(R,U,R',U',C),
\]
using primes for the next tick as in the mass counter.
The exterior site has zero support.

Fix an arithmetic budget \(a\ge1\). On a stretch indexed by
\([-12k,12k)\) for dyadic k take
\[
           J=[-8k,8k),\qquad I=[-4k,4k).
\]
Use a set of delays \(0\le s\le 2k\) including zero.
Require all the following.

* For every s, the joint word \((A(t),B(t+s))\) on J occurs
  somewhere on the packed lap at this same site. In particular
  the two C readings match. Each delay therefore gives a
  legal trajectory throughout J, using the original prefix
  and the donor suffix as in the
  [scalar test](rank-support-offset.md#the-legal-shifts-of-one-stretch).
  No claim is made that the resulting full rows are packed
  phases.
* For every s, the pair \((X(t),Y(t+s))\) is
  [difficult](rank-disjoint.md#a-check-on-one-interval)
  at scale a on \([0,2k)\). Thus every modulus up to a
  has a residue with more than \(a\) hits of each mask and
  more than \(a\) runs of equal successive gaps in at
  least one of the two hit lists.
* For every two different delays, their absolute difference
  is a period of **neither** X nor Y on I. In particular all
  translated Y words on J differ, as do the X words translated
  by the same amounts.

Take H to be the maximum size of such a set, with minimum
one. Take the maximum also over queries, sites and scales k.
Let F be the largest number of distinct difficult joint
k-words divided by k in the same queries and scales, with
minimum one. Write G for the maximum factor ratio of one cut
mass. Then
\[
                 F=O\big((n+1)^6 G^2 H\big).                    \tag{1}
\]
Consequently the mass counter takes deterministic
\(\operatorname{poly}(n,G,a,H)\) bit work from n alone.
Indeed increasing the arithmetic budget to at least
\(\max(a,\lceil F\rceil)\) can only remove difficult
substrings. The counter discovers its own scale. In
particular if G is subexponential but the least sufficient
scale in the mass theorem grows exponentially, then for
**every** subexponential choice of a, H must be exponential
along the same subsequence. Neither growth bound is settled.

## Removing offsets that contribute few new words

Fix a query and k. The factor ratios of A and B separately
are \(O((n+1)^3 G)\) by the
[cut readings](rank-support-offset.md#reading-the-cut-masses),
using one additional tick. At the head the left tape is
constant so (1) follows immediately.

Group the starts of difficult k-words by the
[template construction](rank-offsets.md#a-linear-number-of-templates-at-one-scale)
on A and B. Use centered windows of length \(26k\), grouping
k consecutive starts per saved window. There are
\(O((n+1)^6 G^2)\) pairs of templates, apart from \(O(k)\)
boundary starts. Within a group a target at time t starts at
template coordinates \(u,v\in[0,k)\) respectively. The
templates on \([-12k,12k)\) occur in full with their zeros
at \(x=t-u,\ y=t-v\). Write \(d=y-x=u-v\).

Select one occurring d. Remove it and also every occurring
\(d'\ne d\) for which \(|d'-d|\) is a period of at least
one of the two **projected masks** on the template interval
\([-3k,3k)\). Repeat to exhaustion.

Each selection costs at most \(2k\) distinct projected joint
targets, including the selected d itself. Indeed when X has
this period, a target with offset \(d'\) can be recovered
from v alone. Read Y at v and X at \(v+d\) instead of
\(u=v+d'\). Both k-intervals of X lie in \([-3k,3k)\).
The selected d itself uses the same formula. If Y has the
period, instead give u and read Y at \(u-d\). This proves
the charge without moving any of the **annotated** patterns
by a period of its binary mask.

For each retained d take one original target as witness.
Use the x-centered stretch of the witness with largest
offset \(d_0\). For any retained d take \(s=d_0-d\).
On J the shifted B reading in this stretch has template
coordinate \(t+s-d_0=t-d\), writing t now in local
coordinates. The unchanged A reading has coordinate t.
These are precisely the two readings of the d witness
relative to its x center. Its difficult target lies at
\([u,u+k)\subset [0,2k)\). Since easy intervals stay easy
on restriction, the larger interval is difficult as well.
The central template intervals used in the period tests fit
in I on the chosen stretch, since \(|d_0|<k\). Hence these
delays qualify for H. Summing the charges gives (1).

This proof works for arbitrary alphabets on either side,
with any letter projections and any hereditary direct test.
The step from a witnessed alignment to a legal motion is
specific to the two cut readings.

## Additional restrictions in the mass test

The delays distinguish states **at both ends of the same
time shifts**. At times \(-8k+s\) over the accepted delays
the strict suffix states are pairwise distinct. Otherwise
splice two equal suffixes to the same prefix at \(-8k\).
The central pile follows by subtraction and determinism
forces identical Y readings, contradicting the period test
on I. At the same times the [modified prefix](rank-prefix-input.md)
states are pairwise distinct as well. The C agreement
supplies identical inputs on the two shifted stretches
since the input is a first difference of a field of C.
Equal states would give identical P and S, hence identical X.
Both arguments need only internal transitions, since I and
its translates have ample margins. If h delays work, no
half with w sites and at most n particles can have fewer
than h states. Thus \(\binom{n+w}{w}\ge h\) on each side.

For any chosen positive integer M we can restrict the
delays to multiples of M in \([0,2k/M]\), at cost \(M^2\)
in (1). Split the candidate offsets into M equal-length
bins on \([-k,k)\) and M residues **before** the greedy
selection. This works even for M growing exponentially in
n. For any one \(q\le a\) we can also prescribe that all
the delays have the same offending residue for that modulus,
at cost q. Indeed give each original target a failing
residue in x coordinates. The two failures of the direct
test on that residue persist on enlarging the interval to
\([0,2k)\). Group by that residue alongside the templates.

## More than two words

For the [finite alphabet scanner](rank-disjoint.md#arbitrary-local-constraints-on-a-fixed-number-of-words)
let \(W_1,\ldots,W_r\) be the actual inputs, \(r\ge2\),
with individual factor ratios \(E_i\). Use any hereditary
direct test and define F as before for joint difficult
k-words. The following extension takes no additional
annotations. All fields required by the relation must be
included in the inputs.

Use one stretch \([-16k,16k)\) and one of two choices
of radii \((a,b)=(12,10)\) or \((4,2)\). Take
\(J=[-ak,ak)\), \(I=[-bk,bk)\). Choose one anchor l and
one other word i. Use a list of shift vectors with the
all-zero vector included and each coordinate in
\([-2k,2k]\), subject to the following tests.

* The anchor never shifts. The shifts of i are distinct
  and nonnegative. Every nonzero difference between these
  shifts, taken in absolute value, is a period of neither
  the anchor nor i on I.
* For each vector s the tuple \((W_j(t+s_j))_{j=1}^r\) on
  J occurs in the original joint word. It is difficult
  on \([0,2k)\).

Take H to be the maximum list length with minimum one.
Then for an absolute constant c,
\[
               F\le c^r H^{r-1} \prod_{i=1}^r E_i .             \tag{2}
\]
Thus for four tapes, such as the two incident collision
masks and their two reflected readings, large difficult
ratios with small individual ratios still force many
**jointly witnessed** shifts of one tape relative to
another. The other two shifts are allowed to vary. If
the two readings for one cut move by different amounts,
the conclusion need not describe motion of a physical
suffix. The two-cut result above keeps those fields together.

### Proof of (2)

Use centered windows of length \(34k\) in the template
argument to fix one template per tape on \([-16k,16k)\).
There are at most \(c_0^r\prod E_i\) groups and \(O(k)\)
boundary starts. Within one group let \(u_j\in[0,k)\) be
the target coordinate on tape j. Let \(p_j\) be its template's
least period on \([-8k,8k)\), and let l maximize \(p_j\).
As in the [ordered template argument](rank-spread-rectangle.md#composing-the-offset-comparisons),
reduce coordinates only where the corresponding periodic
windows supply the needed margins.

* If \(p_l\ge k\) take \(z_j=u_j\) for all j and use the
  larger radii.
* If \(p_l<k\) take \(z_j=u_j\bmod p_j\) and use the
  smaller radii.

Use center \(t-z_l\) for a target originally at t, and put
\(e_j=z_l-z_j\). Relative to this center the j-th template
is read at coordinate \(v-e_j\) at local tick v. This holds
on J **and for two additional k-tick margins**. Indeed the
true coordinate is \(v+u_j-z_l\). In the first case these
agree immediately. In the second both coordinates are in
\([-8k,8k)\) and differ by a multiple of \(p_j\).

For fixed \(i\ne l\), split the occurring \(e_i\) into
negative and nonnegative bins. In each bin select one
witness for each distinct residue modulo \(p_i\). Take
the stretch from the witness with largest selected \(e_i\)
and write its vector as \(e^0\). For each witness use
\(s_j=e^0_j-e_j\). The coordinate formula reproduces
the witness on J, and the original difficult target starts
at \(z_l\in[0,k)\).

Two selected values of \(e_i\) differ by less than
\(\min(k,p_l)\) in absolute value, since every \(z_j\)
lies in \([0,\min(k,p_l))\). Their positive difference
is not divisible by \(p_i\). It cannot be a period of
either template on \([-8k,8k)\). For i the only case to
check is \(p_i<k\), where a period below k would identify
two rotations of the primitive \(p_i\)-block and hence
be a multiple of \(p_i\). With the larger radii both
tested template intervals fit inside I. With the smaller
radii each tape on I contains at least two full periods
and has the same primitive block up to rotation. This
gives the required failures of periodicity there too.

Each bin therefore gives at most H residues. Specify
\(z_l\) and, for every other i, \(e_i\bmod p_i\) among
at most \(2H\) choices. This fixes each \(u_i\bmod p_i\)
and hence every target word. There are at most
\(k(2H)^{r-1}\) possibilities in the group. Summation gives
(2).

### Two offsets suffice for the four collision readings

For the [mask counter](rank-mask-clock.md) take the annotated
readings A and B on each of cuts j and \(j+1\), in that order.
Use E for the largest factor ratio of one raw collision mask.
Then for every arithmetic budget,
\[
                         F\le \operatorname{poly}(n) E^4 H^2 .
\]
At **even widths** one can restrict H to tests where the
anchor and the distinguished moving tape are on **opposite
cuts**. The other coordinates may still move. This is a
restriction on the obstruction, with growth open.

Use the groups in (2). Each individual ratio is \(O(n^2 E)\).
For \(k<8n\) just charge \(k^4\) targets per group. Otherwise
keep the anchor and two more coordinates. Their residues and
\(z_l\) specify the three target words including margins of
\(3n\) ticks on each side, since each \(u_i\) is known modulo
\(p_i\) and the padded intervals fit in \([-8k,8k)\).
There are at most \(k(2H)^2\) choices. We show that the
omitted word has only polynomially many possibilities.

First omit either **right** reading other than the anchor.
Work with raw masks M and N from the retained readings.
Suppose N on the right is missing. On the left the
[clock rule](rank-mask-clock.md#a-bounded-clock-comparison)
gives \(P=P_j\) and its flux throughout the target with
\(2n\) margins. Supply the initial P and use at most n
ticks of right lookahead. Supply also the initial central
pile x. Since \(xS_{j+1}=xM_{j+1}\), evolve
\[
               x'=xM_{j+1}+[x>0]+P-P'.
\]
This gives \(R=P_{j+1}=P+x\). Its flux emits the missing
N word on the clock \(t+n-R(t)\), which stays within n
ticks ahead. Thus the target and its n following bits are
covered. Supply the two initial residues of the omitted
reading to recover its annotations. Exterior masses and
readings are constants.

If M is missing instead, reverse the padded raw words and
exchange M with N on **both** cuts. Indeed for any actual
occurrence, reading N at decreasing ticks t gives M at
increasing ticks \(-t\) on the same cyclic lap, and conversely.
The preceding reconstruction therefore applies at these
new times, supplying fresh boundary data. Reverse the recovered
raw bits back and supply the original starting residues.
This argument never reverses running counts as though they
were raw bits.

At even widths we can also omit either **left** reading.
Again take missing N first. The right pair gives R and
\(F_{j+1}=R-R'\). Now
\[
                S_j=M_j\lor[F_{j+1}\ne0].
\]
Indeed a positive [left member](support-alphabet.md#two-ticks-at-even-width)
has a positive right neighbor. A positive right member
with \(M_j=0\) is even and sends positive flux if that
neighbor is empty. At zero both terms vanish. Supply a
final P and work backwards. At \(S_j=0\) take \(P=R\),
and at \(S_j=1\) take \(P=P'-M_j\). This recovers the
missing N by emission, with the same margins. Reversal
handles missing M. Hence at even width always omit the
anchor's partner on its own cut, so only opposite-cut
residue counts enter the proof.

### Sharp dependence on the number of shifts

For general input words even the difficult ratio can need
the power \(r-1\) in (2). Fix r and any direct-test budget
L, each independent of a growing integer m. Put
\[
        d=L!+1,\qquad q_i=r!L!(m+i)+1,\qquad p_i=dq_i
                \qquad(1\le i\le r).
\]
On tape i repeat two ones per period \(p_i\), at positions
0 and d except on tape 2 where the positions are 1 and
\(1+d\). Forbid simultaneous ones on all r tapes. There
is no conflict since the first two have different residues
modulo d. Each individual ratio is at most three. For length
below its period, a nonzero factor sees at least one of
two pulses at a specified offset. At longer lengths there
are at most \(p_i\) rotations.

Take the smallest dyadic k above
\((L+3)L\max_i p_i\). Every such window is difficult for
the finite alphabet scanner, and for r equal to two also
for the binary scanner. Indeed any stride from 1 through
L is coprime to every \(p_i\). In each residue it thus
samples at least \(L+3\) full periods of a cyclic word
with two ones. The ones are not equally spaced, since their
separation has additive order \(q_i>2\) modulo \(p_i\)
even after decimation. The zeros cannot be equally spaced
either, since \(p_i-2\) does not divide \(p_i>4\).
Both letters therefore exceed the gap-run budget in every
residue.

The \(q_i\) are pairwise coprime since each is coprime to
\(r!L!\) and their differences divide \((r!L!)^2\).
The joint period is \(d\prod q_i\), since each two-pulse
word is primitive. Take the input at least this long plus
k. The k-windows distinguish all joint phases, so
\(F=\Omega(m^{r-1})\). Meanwhile H is at most
\(\max p_i=O(m)\). Two shifts agreeing modulo the shifted
tape's period would fail the period restriction. This
shows sharpness for a fixed budget on general words only,
leaving the packed problem open.
