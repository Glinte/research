# Isolated site activations give exactly the rank endpoints

Take the ordinary packed lap, using the outputs of ticks 1 through p.
A site is active when its pile is positive. For a contiguous range
of sites and an interval of ticks, require

* the two exterior sites, where present, stay empty on every output,
* at least two particles lie in the range,
* every site in the range is active at least once, with the final
  tick the first time this holds.

Record the final occupancy word of the range, keeping even its
trailing zeros. Let K be the number of distinct words over all these
witnesses. Call a witness a **core** if it uses just one tick, or if
some site other than the rightmost in the range first becomes active
on the final tick.

**Theorem.** Trim the trailing zeros of the core outputs. These are
exactly the [rank endpoints](rank-merge.md) in occupancy coordinates.
In particular, writing J for their distinct count,

    J <= K <= (2n−1) J.

Thus K=exp(o(n)) suffices for subexponential counting and is equivalent
to the existing criterion. The equivalence works also for an initial
segment of outputs. The two counts need not be equal.

## The particle and site ranges

Work with output rows only. A site empty on two successive outputs
permits no transfer across it between them. Indeed the forward sweep
could only give a zero output at that site with effective count zero.
So in a site witness the same range of ranks occupies the sites
throughout. Its exterior rank gaps are at least two. The leftmost
occupied site is fixed since the first positive pile after an empty
exterior stays positive. It must be the first site of the range.

Conversely, on outputs with both exterior rank cuts free the first
particle stays at a fixed site a. The first particle beyond the right
cut, if present, also stays fixed. This follows from the rank rule
since a move of either such particle would leave a gap of at most
one. Thus if b is the maximum position attained by the last particle
in the range, both exterior sites of [a,b] are empty throughout.

In either description, up to any current tick let b be the maximum
position so far. The sites ever active are exactly the whole interval
[a,b] if and only if all internal rank cuts have had contact. A cut
free throughout would have a fixed right head q, leaving q−1 empty
throughout. Conversely a missing site inside [a,b] separates a fixed
positive mass on each side, by the zero rule, so a cut stays free.

## Matching the final tick

For any rank witness take [a,b] over the entire interval. This is a
site witness by the preceding equivalence. If there is a preceding
tick in the interval, choose an internal rank cut first receiving
contact on the final tick. Its earlier fixed right head q proves
that q−1, strictly below b, first becomes active on that tick. So
the site witness is a core.

Conversely a one-tick site witness has all contacts. In a longer
core with some site j below b first active on the final tick, the
previous maximum attained was at least b−1. Indeed the last particle
can increase its position by at most one per tick. The site j was
therefore already in the spanned interval and still missing. By
the equivalence an internal cut had not yet had contact. This proves
the exact assertion for cores and shows J<=K.

For an arbitrary site witness of width w take its first rank cover
in the same interval. If this ends on the final tick, the rank output
and w specify the site output by zero padding. Otherwise the rightmost
site was never active through that rank cover. If it had been active,
all sites would already have been covered. From the rank endpoint run
the isolated system of width w until the rightmost site first activates.
The output is exactly the site endpoint, by the empty exteriors.
This second option needs w>=2. Thus there are at most 2n−1 descriptors
per rank output. This counts possibilities without asking the counter
to compute an unbounded wait in order to construct a descriptor.

## Measurement

Write L_i for the last active tick through t at site i, P_i for the
same through t−1. Use zero outside the row and for unseen sites. A
range [a,b] of mass at least two qualifies at tick t exactly when

    s = min(L_i for a<=i<=b) > max(L_(a−1), L_(b+1), min(P_i for a<=i<=b)).

Indeed s is the latest possible starting tick. It witnesses a core
exactly when s=t or some P_i<s for i<b inside the range.

The [measurement](carry_return_activation.py) uses a stack of increasing
levels as in rank measurement. It records both old minima, over a whole
stack block and with the last site omitted. Merging adjacent blocks
takes the whole minimum on the first and the appropriate minimum on the
second. This takes O(n) stack operations per tick in addition to writing
the output words. At n=16 the counts are J=182 and K=333. The
[tests](test_carry_return_activation.py) compare both sets with all
ranges in the two coordinate systems through n=20, including capped
runs.
