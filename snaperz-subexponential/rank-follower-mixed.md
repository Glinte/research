# How many split bits do mixed bottom durations require?

Take any chain of [duration-two peaks](rank-follower-chain.md)
with straight valleys between them. The peak heights and the
bottom durations of the valleys may vary arbitrarily. We count
possible vectors of split bits at all peak stays given the
path of Y alone. The bottom stays are always tied.

**Theorem.** Cut out each valley with both

* at least three visits at the bottom, and
* a difference of at least two between the two peak heights.

Keep every peak, even if it stands alone between cuts. Orient each
cut from the higher peak's segment to the lower peak's segment.
Every segment with an incoming arrow has all its bits determined.
Every other segment has at most two choices. If there are two,
they are exactly

1. every peak splits, or
2. every peak below the segment maximum splits and all peaks
   attaining that maximum are tied.

In particular the number of split vectors on a chain with q cuts
is at most \(2^{1+\lfloor q/2\rfloor}\). For a cycle with
\(q>0\) cuts the exponent drops to \(\lfloor q/2\rfloor\).
Indeed adjacent segments cannot both lack an incoming arrow.
There is no multiplication for repeated changes of bottom
duration within a segment. The local rules alone also permit
unique vectors with tied peaks below the maximum. For instance
heights 2,1,2,3 and durations 2,3,2 give only 0110.

## Propagating through an uncut segment

Classify a valley by its bottom duration as 1, 2 or \(3+\).
Consecutive valleys of the same class share a frozen height r.
Write a **switch** for a peak between different classes. At a
switch of height h touching class 1 both heights equal \(h+1\)
and the peak is tied. At a switch of classes 2 and \(3+\) the
[local rule](rank-follower-chain.md#two-incident-valleys) gives

| Split | Frozen height on 2 | Frozen height on \(3+\) |
|---|---:|---:|
| No | \(h+1\) | \(h+1\) |
| Yes | \(h+2\) | at least \(h+3\) |

Fix the bit at any one switch. It determines all bits on the
segment. To see this, work away from the switch in each direction.
Whenever the frozen height is known, it determines all peak bits
through the consecutive valleys of that class, including the
next switch. The sole case where the table passes just a lower
bound is entering \(3+\) on a split. The next peak u is at most
\(h+1\), because the valley was retained. Hence it also splits.
If u is a switch or an end, continue or stop accordingly. If u
is between two \(3+\) valleys its frozen height must be \(u+2\)
on this split, so it too gives an exact value. This proves the
propagation claim.

If there is no switch, a common frozen height throughout
the segment already gives the two-choice bound and the stated
form of ambiguity. A single peak is immediate. Otherwise if
two assignments exist **every switch changes its bit** and all
switches are between classes 2 and \(3+\).

* A consecutive block of class 2 at a switch of height h
  must realize both \(h+1\) and \(h+2\) as frozen heights.
  All its peak heights are at most h. Any second switch
  at the other end also has height h and changes in unison.
* A block of class \(3+\) at such a switch must realize
  \(h+1\) and some value at least \(h+3\). An internal
  peak u of this block would restrict both values to
  \(\{u+1,u+2\}\), which is impossible. So it consists
  of just one valley. The other peak is at most h, and
  if also a switch it must attain h to change its bit.

Thus all switches attain the same maximum, all lower peaks
split, and peaks at the maximum share the same bit. This
also proves the assertion for a cycle without cuts by opening
it at a peak and repeating that peak at the end.

## How a cut determines the lower segment

Let the lower peak have height h. The cut valley has frozen
height at least \(h+3\), forcing a split. If the peak has
a remaining incident valley it must be of class 2. Indeed
class 1 is impossible at a split with \(3+\), and two \(3+\)
valleys would require frozen height \(h+2\). The table now
fixes the remaining height to \(h+2\). This starts the same
propagation through the entire lower segment.

## Matching distinct maxima

There is a further reduction across segments. Take two
maximum peaks of their respective segments with common height
H. For adjacent peaks the straight valley equates their bits.
Otherwise let m be the largest height strictly between the
two peaks, and let b and c count visits at the first and last
valley bottoms between them. The [matching rule](rank-follower-bridge.md)
equates the two bits whenever
\[
  \min(b,c)\le H-m
  \quad\text{or}\quad
  b=c=H-m+1.
\]
If \(b<c\) and \(b=H-m+1\), the first peak is tied. The
symmetrical case fixes the other peak. In particular with
\(b=c=2\) and \(m<H\) the two bits always agree.

One may therefore join any segments equated this way and
charge a single bit per resulting component, omitting every
component with any determined maximum. This gives a bound
directly from the heights and durations. On a window of the
tagged path with visible peak stays it applies just to those
peaks and the complete valleys between them. It does not
bound how many components can remain on a long packed lap.

The [tests](rank_follower_mixed_tests.py) enumerate the relaxed
local rules through four valleys with peak heights in a common
range of four sites. They check the ambiguity count, the two
possible forms and the fixed segments. They also exhibit a
chain requiring two bits under these rules alone. The test
does not assert that every assignment extends to a packed lap.

    python3 -m unittest rank_follower_mixed_tests
