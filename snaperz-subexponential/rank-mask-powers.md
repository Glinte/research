# Repetition on the noncollision clock forces many changes of amount

On an inverse packed lap let \(S_j=[x_j>0]\), \(M_l=S_{l-1}S_l\),
with zero exterior masks. Index the zeros \(t_q\) of \(M_l\) from
\(t_0=0\) in cyclic order. Put \(F(q)=x_{l-1}(t_q)(1-S_l(t_q))
-S_{l-1}(t_q)\), the nonnegative amount sent at that tick.

We give a test in one direction on this clock. Its input is an
exactly repeating record of local events. It tests how often a
transfer ending nearby can have a different amount on **other
copies of the same event**. It applies even to periods p of the
record that grow exponentially with n.

## A local record

Fix an integer \(b\ge0\), \(b+4\le l\le n-b-1\).
At a positive transfer follow the [pile path](rank-mask-transport.md#following-a-pile)
in both directions. Keep up to b previous and b subsequent
transfers, including the amount at the center as well.
Call it eligible if both sides reach b. Define A by recording the
position of the center and the list of amounts, with the following
conventions.

* On an eligible transfer subtract the smallest of the amounts
  minus one from **all** entries. Only the differences remain.
* On a shorter path keep the amounts unchanged. Use a blank for
  \(F(q)=0\).

This A can be read from supports on \([l-b-1,l+b]\) with
\(2n+2\) ticks of margin. The supports identify a positive transfer
by a vacancy becoming occupied. On a stay at j the pile gains
\(1-S_{j-1}\), and on a move it loses one. Thus all differences
are known. If a search falls short it gives the absolute amount
too. Backwards the path starts at a new unit, and forwards it
ends as a unit. The [path clock](rank-mask-transport.md#following-a-pile)
gives the margin.

Let D at q be the same record read on the descending diagonal
through \((l,t_q)\). In spatial order the amounts here are
\(\gamma_{l+j}(t_q-j)\), where \(\gamma_i(t)\) counts the ones of
\(M_i\) immediately before a zero and vanishes on hits. Take the
positive component of the center, stopping at distance b or at a
zero on each side, and use the same conventions as for A.

The record for the test is
\[
  W(q)=\big(S_{l-1}(t_q), S_l(t_q), M_{l+1}(t_q), A(q), D(q)\big).
\]
It depends on the specified supports and \(M_{l+1}\). This
last bit is already read from the supports when \(b\ge1\),
and is in the aligned mask band also for \(b=0\).
On reversing q the
first three fields stay fixed and the two lists exchange.
Indeed the [matching zero rule](rank-mask-diagonals.md#the-path-in-the-other-time-direction)
gives \(D(-q)=A(q)\) and
\[
                  F(q)=\gamma_l(t_{-q}).
\]
The two support bits are retained at matching zeros by
[edge reflection](support-mirror.md#what-one-edge-sees).
The third bit is zero unless these bits are 01, in which case
it is also retained. The [two implementations](rank_mask_powers.py)
read D directly and obtain A by either reflection or the
support search. The [checks](test_rank_mask_powers.py)
compare them through width 19 and test the clipped observations.

## The test

Write E for cyclic factor score, the maximum distinct k-factor
count divided by k. Assume
\[
                  \mathbb E_{i\ne j}\log E(M_i,M_j)=o(n)         \tag{1}
\]
over distinct internal edges. Suppose
\(\max_h E(M_h,M_{h+1})\ge2^{\epsilon n}\) along a subsequence
for fixed \(\epsilon>0\). Fix any sufficiently small constant
\(\eta>0\) and put \(w=\lfloor\eta n\rfloor\).

**Theorem.** There is \(c>0\) independent of b, and at each such
width an interval of at least cn cuts, with the following property.
For every fixed b, all but \(o(n)\) cuts l of this interval pass
the following test at \(s=\lceil 2^{cn}\rceil\).

Find positive integers p and B with \(sp\le B\), and s disjoint
intervals on the zero clock reading exactly the same W word of
least period p. In **each** interval find s subintervals separated
by gaps of at least \(2B\), with at least B margin on either side
in the containing interval. For **every** subinterval and **every**
\(1\le e\le s\), there must be a position q in that subinterval
satisfying all these requirements.

1. Its transfer is eligible and its path ends strictly before site
   \(l+w\).
2. There is a nonzero multiple d of \(ep\) with \(|d|\le B\)
   and \(F(q+d)\ne F(q)\).

The positions q can depend on e. Both transfers have the same
normalized shape because W repeats. The second need not stop
nearby. In particular **every** one of these short multiples ep
fails to be a period of F at s separated places in each interval.
Indeed the chain from q to \(q+d\) in steps of magnitude ep has
an unequal consecutive pair somewhere within B of q. One can
also simply test for an \(s^2\)-fold repetition of W broken in F
at all these multiples, ignoring the stopping condition and the
separation. Gaps between subintervals give enough repetitions
for \(s\ge2\).

Let V be the maximum passing s, at least one, setting it to one
for invalid cuts. Then (1) and
\[
                 \inf_{b\ge0}\limsup_n
                        n^{-1}\mathbb E_l\log V=0              \tag{2}
\]
for arbitrarily small fixed \(\eta>0\) suffice for
subexponential counting by the [two-edge algorithm](rank-local-pairs.md).
The same implication holds for the simpler necessary tests.
There is no established bound on these quantities on packed laps.
The test can ignore long paths passing all the way through
the chosen strip. A [further consequence](#a-test-on-one-ordinary-mask)
uses just the 0 and 1 runs of one ordinary mask.

## Aligning both orientations on a common band

Use the [marked slots](rank-mask-passages.md#a-common-strip-in-many-windows)
after reducing \(\epsilon\) there if necessary. Write
\[
  Q=2^{\lfloor\epsilon n/128\rfloor},\quad
  G=Q^{\epsilon/16},\quad m=\lfloor\eta n/3\rfloor ,
\]
where \(\eta\) is small enough that
\(\binom{n+3m}{3m}\le Q\). Mark first occurrences of all
nonwrapping k-words of the target pair \(M_h,M_{h+1}\) at a
witnessing k. As there, \(h\ge2m\) and there are at least
\(2^{\epsilon n/2}/4\) disjoint windows with anchors t, a common
slot length \(L\ge Q(k+n+1)\), and margins \(5L\) about
\([t,t+QL)\). Each has marks in at least G of its Q slots.

Take **three** candidate l in \([h-m,h-\lceil m/2\rceil]\) with
disjoint mask bands \([l-b-3,l+b+1]\). Also take two right
singletons in \((h,h+m]\), or use just the constant right
mask at n if \(n-h\le m\). All pairs of masks from different
parts, omitting the constant, can be required to have common
bound \(2^{o(n)}\) under (1). As in the passage proof we can
choose the three l from any positive fraction of the interval,
since b is fixed.

Use the [alignment argument](rank-mask-passages.md#aligning-the-observations)
on this multipartite graph, once on ordinary masks and once on
\(N_i(t)=M_i(-t)\). Reversal preserves every pair bound.
For each orientation it costs \(O(Q)2^{o(n)}\) classes of
windows to fix the chosen neighborhood and its readings on
\[
                             [-4L,(Q+4)L)
\]
about an origin between \(t-L/64\) and t. The two origins
u and v can differ. Each neighborhood includes at least two
entire left bands. Thus on a largest joint class we can fix
one **common** band centered at l and a right mask r in the
ordinary readings. We have \(h<r\le l+w\). In both time
directions fix the terminal support bits for the
[backward fill](rank-mask-fibers.md#which-paths-survive), in
actual inverse order. This loses only \(2^{O(b+1)}\).
Both support bands are now fixed except at the outermost ticks.
Finally fix the ordinary row on \([l,r)\) at \(u-2L\), losing
at most Q choices. There are still at least \(Q^{50}\)
windows at large n.

## One period for all displacements

Use integer extensions of the zero clocks, with the ordinary
zero \(t_q\) at index q and the reflected zero \(-t_q\) at
index \(-q\). In each window let x and y be the indices of
the first ordinary zero at or after u and first reflected zero
at or after v. The displacement \(z=x-y\) has absolute value
at most \(L/64+2n+2\) by the
[clock comparison](rank-mask-diagonals.md#changing-to-zero-indices).
Put \(B=\lfloor L/(128(n+1))\rfloor\). Bin z into intervals
of diameter B, losing only \(O(n)\) choices. Retain at least
\(Q^{48}\) windows.

Index the ordinary zeros on \([-2L,(Q+2)L)\) relative to u
by their offsets from x. Their interval I of indices is fixed
across the windows, and W there is common by the support
calculation. There are also common words U and H on the
reflected zeros, indexed relative to y. Take for U the record
W at the negated tick, swapping its last two fields, and for
H the value of \(\gamma_l\) at the negated tick. In window a
we have on I, with relative indices i,
\[
                  W(i)=U(i+z_a),\qquad
                  F_a(i)=H(i+z_a).                             \tag{3}
\]
Indeed the matching reflected zero of an ordinary zero at tick
t lies at \(t+n-P_l(t)\), with \(P_l\) the mass before l. It
has the very same integer index. The matched positions lie
strictly within \([-3L,(Q+3)L)\) relative to v, providing
all the required margins.

The \(z_a\) are distinct. Otherwise the entire ordinary currents
on the replay interval would agree, using \(-1\) on collisions.
By the fixed initial row and right mask, all target masks there
would agree. A mark of the later window would then already occur
in the earlier window. Thus every pair gives a nonzero difference
of displacements, necessarily a period of W on I by (3).
All these differences are multiples of its least period p.
Indeed their magnitudes are at most B and I has length at least
\(QL/(n+1)-1\), by the maximum gap between zeros. Each
difference therefore matches whole primitive p-blocks, whose
different rotations are distinct. In particular
\(p\le B/(Q^{48}-1)\) by spacing.

## Forcing a short ending at every multiplier

Use the marked slots \([jL,(j+2)L)\) relative to u. They
include the original mark and its whole k-word. Group windows
marked at j by their initial strip row at that slot. There are
at most \(Q^2\) groups over all j. Within each group, every two
members must have a [conflict](rank-mask-conflicts.md#why-a-conflict-is-necessary)
at a common relative tick in the slot. Indeed their target
words on the slot differ while their band readings, initial
row and right mask agree. The two transfers in a conflict
have different F and different last sites truncated at \(r-1\).
Thus in at least one member the path ends before \(l+w\).

Fix a group and an integer \(1\le e\le s\). Split the members by
\(z_a\bmod ep\). There are at most e classes since all z agree
modulo p. For two members a and f of a class, their conflict
occurs at a common index i relative to x. If a has the short
ending there, use \(d=z_f-z_a\). It is a nonzero multiple of
ep of magnitude at most B, and (3) gives
\[
                          F_a(i+d)=F_f(i)\ne F_a(i).
\]
The shifted position lies in I by the slot margins and zero
gap bound. If f has the short ending use the opposite shift.
Hence **at most one member per class can fail the test** at
this slot and multiplier. Delete the failures for all groups
and all e. This loses at most \(Q^2s(s+1)/2\) windows.

Choose c small enough that \(s\le G/8\) at large n. At least
s windows remain. Each has at least G marked slots where
every multiplier works. Take s slots with indices separated
by at least four. Their zero subintervals have gaps exceeding
\(2B\) and margins exceeding B by construction. This proves
the test at one of the three left cuts. A positive fraction of
failures would permit choosing all three from those failures,
so the stated quantifiers follow.

## A test on one ordinary mask

In fact the preceding proof forces periodicity of the **pattern
of positions** with a positive run length, together with many
failures of every corresponding small period on the lengths
themselves. Both readings below use only \(M_l\), with no support
bits or other masks:
\[
                 X(q)=\gamma_l(t_q),\qquad C(q)=[X(q)>0].
\]
The positive entries of X are the lengths of 1-runs. The distances
between consecutive positive entries are exactly the intervening
0-run lengths. Thus a period of C specifies repeating gaps while
leaving the 1-run lengths open.

Under the hypotheses of the theorem we can require **in addition**
that X too is identical on all s intervals. Within each of the
s selected subintervals it fails to have period ep for every
\(1\le e\le s\). Here p is the period of W. C has period p since
it records precisely whether D is nonblank. The failures also
hold for the least period \(p_0\) of C on the containing
interval. Indeed \(p_0\) divides p by whole primitive blocks, so a
period \(ep_0\) would give period ep wherever both are tested.

In particular define \(V_0(l)\) to be the largest s, taking at
least one, for which **one** interval of the cyclic zero clock of
length at most one lap has the following properties.

* C on it has least period \(p_0\) and length at least \(s^2p_0\).
* X on it has no period \(ep_0\) for any \(1\le e\le s\).

Then
\[
           \mathbb E_l\log V_0(l)=o(n)                         \tag{4}
\]
together with (1) suffices for subexponential counting. This
version drops the multiplicity, the stopping requirement and all
the checks in the subintervals. One can retain any of those
conclusions to get a weaker hypothesis. The growth estimate
(4) is open. A long stretch with isolated collisions of constant
length costs nothing in this test, regardless of how its gaps
are arranged.

### Using the other replay

In the two alignments keep also a right mask \(r'\) from the
reflected neighborhood. It can differ from r.
X is common on I by the fixed ordinary masks, including enough
margin for the preceding runs. At a reflected zero with index
offset j from y, the actual amount in **negated** time equals
\[
                              X(j-z_a)                          \tag{5}
\]
in window a, whenever the indicated positions lie in I. This
is the other direction of (3).

For a slot with index h' write \(a_0=h'L\). In reflected
coordinates about v take the ticks
\[
              [a_0-L/2,\ a_0+5L/2]
\]
rounded inwards. Replay in increasing inverse time on their
negatives. Within the windows marked at this slot, group by
the initial strip row on \([l,r')\) and the mass \(P_l\)
at this start. This is at most \((n+1)Q\) groups. Two members
of one group must have different left currents on this
replay interval. Otherwise the common right mask supplies
the right boundary in actual inverse time. Ordinary strip
replay gives identical \(P_h,P_{h+1}\) throughout, with h
the fixed target site. The [rank identity](rank-mask-bidirectional.md#four-edges-in-two-directions)
\[
                     [P_i(t)\ge d]=[P_i(-t-n+d)\ge d]
\]
gives these two masses on the ordinary interval
\([a_0,a_0+2L]\) about v, with a tick to spare. Their positive
increments give the target masks. This interval contains the
original marked k-word even with v as origin, contradicting
the later first occurrence.

Each current mismatch is at a zero, with the same offset j
from y in both windows. The two indices \(j-z_a\) in (5)
lie in the common zero subinterval corresponding to
\([a_0-L,a_0+3L)\) about u. Indeed matching changes the time
by at most n, and u and v differ by at most \(L/64\).
If that X subinterval has period ep, two members of a group
with displacements congruent modulo ep would have identical
currents, a contradiction. So in this case at most
\(e(n+1)Q\) windows can be marked at that slot.

Over the Q slots and all \(1\le e\le s\), discard at most
\((n+1)Q^2s(s+1)/2\) windows with any such mark. This still
leaves more than s windows after the previous deletions.
Use the enlarged subintervals just described for both tests
and select slots spaced by at least six. There is still a
margin of L ordinary ticks inside I and at least \(2L\)
between chosen subintervals. The same zero gap bound gives
the stated margins in indices. This proves the strengthening
and (4).
