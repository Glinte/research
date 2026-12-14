# An excess test for positive entropy in a native limit

For any row x define its maximum interval excess
\[
 E(x)=\sup_{a\le b}\sum_{a\le i<b}(x_i-1).
\]
The supremum includes zero and may be infinite. There
is **no lower bound** on the interval sums in this test.

Suppose a jointly stationary law of infinite inverse trajectories
satisfies the [native pair constraints](support-alphabet.md#two-ticks-at-even-width)
with a choice of parity phase. No ergodicity or mean density
assumption is needed. Write h for the entropy rate in bits
of one unmarked collision bit.

**Theorem.** On the event that **at some time** 28 consecutive
rows all have \(E\le4\), every fixed finite spatial window
has an almost surely periodic time history. The period may
depend on the window and the trajectory. This event contributes
zero to h. In particular with probability at least h,
**every** 28 consecutive rows contain a row with an interval
carrying at least five more particles than sites.

This rules out a class of [packed window limits](rank-spread-code.md#a-stationary-limit-of-packed-windows)
at even widths, including all mixtures supported on the
low-excess event. The test allows long empty stretches,
the all-one state, intermittent large excursions outside
the 28 rows, and different height origins at each time.

## Proof

It suffices first to handle the event of low excess on
rows 0 through 27. Conditioning on this event preserves
spatial stationarity. On row zero define the parking
coordinates
\[
 u_j=\max_{i\le j}\sum_{i\le k<j}(x_k-1),\qquad
 p_j=x_j+u_j-u_{j+1}.
\]
Thus \(0\le u_j\le4\), \(u_{j+1}=\max(0,u_j+x_j-1)\)
and \(p_j\in\{0,1\}\). A hole \(p_j=0\) implies
\(x_j=u_j=u_{j+1}=0\).

**If there are holes**, almost surely there are infinitely
many in both directions. A leftmost or rightmost one would
have a translation invariant probability distribution on
integers. To see their permanence, keep p fixed and update
\[
    u'_j=u_j+[x_{j-1}>0]-x_{j-1}[x_j=0].
\]
The relation \(x'_j=p_j+u'_{j+1}-u'_j\) holds by conservation.
The coordinates remain nonnegative since
\(u_j\ge x_{j-1}-1\). At each hole the left pile is at most
one, so both adjacent currents vanish, the two u values
stay zero and the hole stays empty. This argument iterates
without any further excess bound. Between consecutive holes
there is an autonomous finite evolution with conserved mass.
Every finite spatial window therefore has an eventually
periodic future, as in the
[record argument](bulk-entropy.md#4-subcritical-zero-entropy-without-product-inputs).

**If there are no holes**, take \(H_j=u_j\). The minimum
is zero. Indeed \(x_i-1=u_{i+1}-u_i\), and the maximizing
interval for each j must start at some \(u_i=0\).
The heights evolve by the [native local rule](rank-native-height.md).
As long as the row is nonconstant in height, the minimum
is preserved almost surely. By spatial stationarity, a
nonconstant row attaining its minimum must have a downward
step to that minimum somewhere. Otherwise its minima form
an initial half-line with a last element. The minimum just
after such a step is unchanged by the update, which can
never create a smaller height. The same argument applies
at each of the finitely many times needed, since the
evolved height rows remain spatially stationary under
the original conditioning and the no-hole event.

If a constant height row occurs, the all-one occupancy
row persists. Otherwise on each of the first 28 rows
the minima are zero and unbounded to the left almost
surely. Thus \(H_j\le4\) by using a minimum to its left
and applying the interval excess bound. The
[height theorem](rank-native-height.md) now gives period
dividing 60 from row three onward.

Finally take the union over all possible time origins.
On this invariant event every finite window has an
eventually periodic future almost surely. Time stationarity
removes the transient. For each possible period d, a
nonempty set of d-step disagreements bounded above
would have a last element, an event of probability zero.
Hence every such window is periodic in both directions.
For a binary reading with random finite period, conditioning
on whether the period is at most D bounds its length-k
entropy by
\[
  1+\log_2\left(\sum_{i=1}^{D}2^i\right)
     +k\,\Pr(\text{period}>D).
\]
Divide by k, then send k and D to infinity. Splitting
the stationary law into the two invariant cases costs
at most one bit per word. On the complement the rate
is at most one, giving the stated probability bound.
