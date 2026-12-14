# The fastest boundary supply on the paired tape

Keep the first B sites in the [paired row](paired-layers.md).
Choose the bit at site B anew before each row, then discard it
after the row. This is the entire right-hand input needed by
those B sites.

**Theorem.** From any fixed initial bits and phase, supplying one
every row simultaneously maximizes the number of marks in each
prefix at every time, over all right-hand inputs. Thus this one
trajectory gives the earliest possible time to fill each prefix.
No Dyck condition is needed for the comparison.

This is a spatial boundary analogue of the [clamped particle
comparison](docs/notes/pulses/pulse-lift-clock.md), with arbitrary
binary inputs and the same time at every site. Together with the
[insulated prefix criterion](paired-boundary.md#filling-the-left-prefix)
it gives a deterministic extremal test. A legal prefix of a tape
where every mark attains its maximum must eventually fill. The
first fill of a prefix of length B can be tested within
\(2^{B+1}\) steps, after which a phase and state would repeat.

## A comparison that survives a change of tiling

Write W for the clamped row and V for any competitor. Complete W
by ones on the right, and V by any bits giving its chosen input.
If the rows differ, let j be the first active bond in which they
differ. The following three properties hold before the update.

1. On bond j, W dominates V bit by bit.
2. On j and every later bond the right bit of W is one.
3. At the end of j and every later bond, W has **strictly** more
   marks in the prefix ending there.

They hold initially since only the right completions can differ.
They imply the desired weak inequality at every site. Within a
later bond a lead of one suffices even if the competitor alone
has a mark at its left site.

The same control is applied at j on both tapes. Hence after the
row its two output bits still obey individual dominance and at
least one differs. At every later bond W emits a one to the left
site, since its preceding bond is occupied and its own right bit
is one. Earlier bonds have identical outputs.

The new bonds consist of a right output and the next left output.
If the left output at j differs, the first different new bond
ends at that output. Otherwise it starts with the right output
at j. In both cases the first two properties follow. At the
first different bond the lead is strict by individual dominance.
Every later new bond ends just after a left output equal to one
in W, having had a strict lead already at the preceding old bond
end. The latter lead is preserved by the swaps inside old bonds.
This proves the third property.

Restoring the right completions preserves all three. If the
interior still differs, the first difference remains in the
interior and beyond the cut W supplies only ones. If the interior
agrees, the initial argument applies again. This completes the
induction, including a cut in the middle of a bond.

## A monotone family of packed lower bounds

For \(m\le B\le3m+1\) start with m marks followed by zeros,
using the packed phase. Let \(T_B\) be the first **positive even**
time when the first m sites are full under the clamped rule.
Then

\[
   T_m\le T_{m+1}\le\cdots\le T_{3m+1}=p_{2m}.
\]

Indeed each larger computation is an allowed boundary history
for the smaller one. The true tape supplies such a history too.
When \(B=3m+1\) the crossing bond starts at \(3m\), and both
control bits are beyond the maximum mark site \(3m-3\). The
supply never enters. The first phased packed return takes
\(p_{2m}\) rows by the paired conjugacy.

The [implementation](paired_clamp.py) costs \(O(BT_B)\) bit
operations and \(O(B)\) bits for one bound. For example at
\(m=25\), \(T_{75}=2372\) while \(T_{76}=439822\).
Every bound through \(B=3m\) is exactly a
[smaller erasure time plus a linear offset](paired-erasure-bound.md).
The [complete exit list](paired-exits.md) at \(B=3m\) gives
every ordinary deletion time in either sector, even for a
partially erasing start.
The final jump can bury most of the work. The bounds do not give
a subexponential counting algorithm.

Run `python3 -m unittest test_paired_clamp`. The tests explore
every reachable comparison from equal initial bits for widths
through ten, including non-Dyck prefixes and both choices on each
row. They check the bound chain against the independent idle-row
counter through \(m=17\).
