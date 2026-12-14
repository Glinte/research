# A seven-site device that changes both the amount and the last site

The [rigid strip](rank-mask-open.md) can terminate in seven
sites that give **simultaneous** [conflicts](rank-mask-conflicts.md).
They can do this for arbitrary binary data, returning to the same
state after each bit. A further construction keeps all the rank
reflections on the open strip.

**Result.** Take \(n=80m\), \(s=2^m\), m sufficiently large.
There is one periodic sequence of native Catalan rows satisfying
the inverse update on sites \([J-3m,J+7)\), where \(J=4m+1\).
The actual prefix masses on cuts \([J-3m,J+7]\) evolve with
the correct currents, so each has zero net current. They obey
the packed rank reflection. The period is below \(2^n\).

For every \(l\in[J-2m,J-m]\), use \(r=J+7\) and
\(b=\lfloor m/2\rfloor\). The whole family of windows required
in the conflict test occurs. In fact each of s disjoint interior
subintervals works simultaneously for **all pairs** of the
s windows, and edit distance at least s holds for **every**
way of tagging the entries, even if chosen separately for each
pair. Every ordinary mask pair has bounded cyclic factor score.
The period statement uses one primitive cycle of the strip.

The exterior of the strip is free. Distinct full rows can also
be imposed as below. The trajectory need never visit the packed
root, so this gives no lower bound for packed counting.

## A finite loop

Use local sites 0 through 6, with site zero a left member at
even local times. In a triple \((g,a,z)\), site zero is empty
on the first tick of g and positive on all remaining ticks.
Its incoming flux is \(a,0,(-1)^{g-2}\), where the exponent
means repetition. On the right give the g-bit mask of cut 7
as the binary digits of z, most significant first, padding by
zeros on the left. With that mask the outgoing current is
minus one on a hit and the last pile's excess on a miss.
All other updates use the ordinary inverse flux.

Start at \((0,0,0,0,3,3,0)\). For a bit u run the following
eleven triples, given by columns.
\[
\begin{array}{c|rrrrrrrrrrr}
 g&4&8&6&6&6&8&8&4&10&4&4\\
 a&6&6&4&8&4&4+2u&2&6-2u&2&2&2\\
 z&7&158&30&30&25&159&159&9&926&6&6
\end{array}
\]
Both runs return after 68 ticks. The entering pile at tick
30 has size \(4+2u\) on site zero at tick 31. For u zero it
dies at site 3 on tick 42. For u one it reaches site 6 on
tick 55. Thus the **same entry** differs in both amount and
last site, even after truncating at 6. The right mask and
the entire hole schedule at zero are independent of u.

## Reflection at a common reset

Here is a finite certificate for concatenating these choices.
The [program](rank_mask_device.py) surrounds the 68 ticks
by fixed lists PRE and POST and twelve idle triples at each
end. The idle triple is \((4,2,0)\) with initial state
\((0,0,0,0,1,1,0)\). This makes a block \(A_u\) of 234 ticks.
Store eight relative prefix masses \(Q_0,\ldots,Q_7\), starting
\(Q_0=0\), with \(Q'_j=Q_j-F_j\) and \(Q_{j+1}-Q_j=x_j\).

For each cut in this periodic block define
\[
             Q^*(v)=v+\max\{t:t-Q(t)\le-v\}.
\]
Since \(t-Q(t)\) is nondecreasing, this gives
\[
                  Q(t)\ge h\iff Q^*(h-t)\ge h.               \tag{1}
\]
Write \(B_u\) for this transformed block. The following finite
claims use only the displayed loop and the constants in the
program. The [checks](test_rank_mask_device.py) substitute
every tick of all four blocks.

* All four blocks satisfy the flux and native rules, have
  \(|Q_j|\le20\), and agree on the first and last 20 ticks
  respectively. The transformed blocks give back the original
  ones on applying the same transformation.
* On every block the holes at site zero begin at time zero,
  have even gaps from 4 to 10 and positive entering currents
  from \(2,4,6,8\). The other incoming ticks of each gap have
  currents zero and then minus ones as above.
* Both A blocks have identical hole times and right mask.
  They have 47 holes. Hole number 24, starting the count at
  zero, is at tick 118 and is the conflicting entry.

Use any finite nonempty list of A blocks, then append the
corresponding B blocks in reverse order. Extend periodically,
with the first A block at time zero. Identity (1) now holds
with **Q itself** in place of its transform. Indeed if
\(|h|>20\) the comparison is constant. Otherwise the reflected
tick \(h-t\) belongs to the partner block or lies within the
20-tick margin where it agrees with the periodic extension of
that partner. The same argument applies from B back to A.

## Extending the input to the left

Enumerate the site-zero holes \(T_q\) on the infinite clock,
with \(T_0=0\) and \(g_q=T_{q+1}-T_q\). For
\(B(t)=t-Q_0(t)\), (1) gives
\[
                B(t)\le-v\iff B(v)\le-t .
\]
At every strict increase \(B(t+1)>B(t)\) this pairs t to
the strict increase at \(-B(t)\). Indeed
\(B(-B(t))=-t\) by comparing t and \(t+1\), and
\(B(1-B(t))>-t\). This order-reversing involution fixes zero.
The increases occur at \(T_q,T_q+1\) only, so
\(B(T_q)=-T_{-q}\). The increase over one gap gives
\(F_0(T_q)=g_{-q-1}-2\).

For any local site \(j\le0\) let \(t+j=T_q+d\) with
\(0\le d<g_q\), and put \(v=j-q\). Use
\[
 Q_j(t)=T_q+T_v-2j+
   \begin{cases}
    0&d=0,\\
    \max(d,2)-g_{v-1}&d>0 .
   \end{cases}
\]
At j zero this is exactly the existing prefix word by its
flux. For \(j<0\) this is the [rigid construction](rank-mask-open.md#two-readings-of-one-stream)
with zero offsets. The proof uses only the gap bounds and
parities. Explicitly the pile is zero, \(g_{v-1}-2\), or
\(g_{v-1}-1\) according as d is zero, one, or larger.
The last left pile sees the required support at zero even
though the actual site-zero size follows the device.
The [same three-case reflection](rank-mask-open.md#reflection-at-every-cut)
proves (1) throughout the extension.

For physical site \(J+j\) and inverse time \(t-20m\), take
prefix mass \(40m+Q_j(t)\). This gives
\([P_i(t')\ge h]=[P_i(h-n-t')\ge h]\) in physical coordinates.
All piles on the rigid side are at most nine. Even including
one extra site to the left, the prefix masses are at least
\(40m-20-9(3m+1)\) and at most \(40m+20\).

To complete each row, begin the retained sites at a left
member, extending one site left if necessary. At this cut the
prescribed prefix mass is even by the formula for Q. Place it
at the head at even physical time, or put one at site zero and
the rest at site one at odd physical time. Pad to the retained
strip by zeros. At local site 7 put one on a right mask hit and
zero otherwise. If this is a left member, repeat it at 8.
These are valid aligned pairs by the finite checks. The mass
through these completed pairs is even. Follow them by zero
and the entire remaining mass, then zeros to width n.
The bounds above give the Catalan inequalities. This procedure
realizes both prescribed boundary currents, without specifying
any exterior update.

## A single family with edit separation

Use the A side to prescribe a binary word of length
\[
 L=4sW,\qquad W=s(D-2),\qquad D=64s^2 .
\]
For \(0\le k<sW\) take bit \([D/4\le k\bmod D<D/2]\)
and put zeros elsewhere. Then perform the reflected return.
The 234-tick blocks on the seven sites come from four fixed
words. Their joint sequence has bounded factor score. Indeed it is a bounded number of pieces
of periodic sequences with at most two run boundaries per
period in block units. Count k-factors by the offset at which
they meet a piece end or a run boundary, with constantly many
constant-run alternatives. Expanding fixed-size blocks preserves
this bound. In the rigid part every support is a translate of
the site-zero support. Hence every fixed pair of masks also
has bounded score. To spell out the shift issue, after grouping
into 234 ticks each shifted reading uses at most two adjacent
shifted block streams. Split at all their piece ends. On each
resulting interval they have a common D-periodic extension
with constantly many run boundaries per period. Exterior
supports only require parity and the right mask.

The listed period \(468L\) is primitive already for the
seven-site pile word. The row \((4,0,0,0,2,0,0)\)
occurs just at tick 49 of each A block and never in a B
block, by the finite check. Its occurrence positions have a
unique longest cyclic gap, proving primitivity.

For simplicity take windows beginning at A-block indices
\(iW\), \(0\le i<s\), and use the same subinterval of
relative frames in each, omitting the first and last D/16
blocks to avoid all effects of neighboring B blocks. The
ordinary supports in the rigid part and the right mask agree
throughout. For each \(0\le h<s\) use the interior subinterval
of block numbers \(hD+[D/8,3D/8)\). These fit with more than
\(2n+3\) ticks to spare. In this subinterval the switch in
window i occurs at \(hD+D/4+2si\).

At local cut \(j=l-J\) the entry that reaches cut zero on
hole q enters at \(T_{q+j}-j\), with unchanged amount. This
follows by advancing one hole per move. Thus its offset from
the device event is independent of the bit, at most
\(10|j|\) ticks here. All entering paths have at least b
preceding and following transfers within the rigid length,
or up to reaching the device. Eligibility is exactly the
site's hole schedule. The schedule on the A side has period
234 and 47 ones per period. It is primitive since
\(\gcd(47,234)=1\).

In each interior subinterval for windows \(i<i'\), the bits
are opposite for at least \(2s\) consecutive blocks.
Discarding the first and last quarter of this stretch leaves
at least s full blocks of incoming ticks with the opposite
conflicts in each 234 ticks, since the transfer delay is
\(O(m)\). No equal run of 234 tagged letters can lie in
that region in the two windows. Its blank pattern would
force the starts congruent modulo 234, and its conflicting
position then differs for either tag. More precisely, if
an alignment costs less than s, the displacement is less
than s ticks, so the second reading remains inside the
opposite stretch. A run of s full blocks then has at most
s exact-match runs of length at most 233, plus fewer than
s deleted or substituted letters. They cannot cover \(234s\)
ticks. This proves the claimed distance and all the conflicts.

## Predictors and distinctness

In particular the [predictor budget](rank-mask-conflicts.md#allowing-a-predictor-with-memory)
on this sequence is at least s at every indicated l, for any
initial state of the predictor at the start of the period.
A radius at least s already costs that much. Otherwise trim
s ticks from each end of each of the s windows. The observations
including the radius are identical and every pair still has a
conflict. With J errors at least \(s-J\) windows have perfect
answers. Their states at the trimmed starts must all be distinct.
Indeed starting from equal states, the chosen fields and correct
values agree inductively until a conflict makes that impossible.
Thus \(K+J\ge s\) for a predictor with K states.

One may additionally enforce distinct rows by the
[exterior digits](rank-mask-open.md#optional-distinct-exterior-rows).
Before the final zero and remaining mass, insert \(2m+9\)
groups of four positive piles encoding the time modulo
\(468L<4^{2m+9}\). Use one three in the indicated position
of each group and ones elsewhere. Subtract the cost \(12m+54\)
from the remaining mass of at least \(40m-22\). This fits
for large m. The head determines parity and hence the group
locations. All new supports depend only on parity and location.
As before, these exterior values need not obey the updates.
