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

## Jumps at changes of the first activation block

Assume n>=2. Start the forward cycle at the all-one row O, present
n−1 sweeps after the packed root. Number the sites from one. Let
L_i(t) be the last active time up to t on this trajectory, with
L_i(0)=0. Put

    g(t) = min_i L_i(t),
    V(t) = first i attaining that minimum.

The inverse first activation time from the current row at i is
t−L_i(t). By the [sorted factorization](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row),
V is exactly the **width of the first block**. The cut is balanced
and both sides are Catalan. The leftmost choice matters at ties.

The site q=V(t) stays selected until its next activation. Every other
last time is nondecreasing. As soon as q activates it loses selection,
since q=1 occurs exactly at O, and the next step from O leaves O.
If q>1 then site q is empty. The next change can therefore be
calculated by these operations.

1. Find the first positive terminal time h+1 on the isolated q-prefix.
2. Advance the suffix, if any, independently by h sweeps. The prefix
   query also supplies the row after h sweeps.
3. Sweep the combined row once. Take the latest positive times from
   the two intervals and this final output, retaining older times on
   sites never seen. Count positive terminal visits by using the right
   interval on the h input ticks and the final input directly. For
   q=n those h inputs have terminal zero.

The first h steps are independent because the prefix terminal stays
zero. At q=1 take a single literal step. At O every site activates,
so no change can skip the next return to O. Thus these operations
recover p and the terminal parity in one lap. The width-one case takes
one step and uses parity zero.

### Counting the jumps

Let C count the distinct width-n words in K, and let N count changes
of V in a lap. Then

    C <= N <= n C.

Indeed g increases exactly when every previously oldest site has
activated. By the last-time test these are precisely the full
site endpoints. Changing the start of the lap from the packed root
to O does not change this count. In the first n−1 steps from the
packed root the terminal remains empty until O, so no earlier full
site endpoint is possible. The same holds for the cyclic g increases
on that stretch because at the root the terminal is uniquely oldest.
Its inverse first activation takes n−1 steps, with site i first
activating after i−1 steps. This follows by tracking the moving pile
of size n−j at site j+1 after j inverse sweeps. At O there is a full
endpoint and g increases. Afterwards O gives a known last time at
every site. All phases in one lap are distinct. Between strict
increases of g, including the final tick of increase, each change of
V eliminates a different site from the previously oldest group.

For comparison use the ordered clock

    f = L_1 composed with L_2 composed with ... composed with L_n.

Starting from p−1, let d_g and d_f be the numbers of iterations of
g and f respectively to reach zero. The latter is exactly the number
of [reverse erasure jumps](reverse-erasure.md) after their initial
inverse step. Indeed L_n goes back to the last terminal one. Pop
that one and use L_(n−1) on the prefix, and so on. The prefix agrees
with the full row throughout each wait because a zero terminal in
the prefix makes its inverse boundary inert.

One has

    d_f <= d_g <= n d_f,       d_g <= C <= N <= 1+n d_g.

The maps are nondecreasing and never exceed the identity. Thus
g iterated n times is at most f, and f is at most every L_i.
Both g and f decrease strictly between 0 and p. The d_g distinct
images on the descending chain include zero. Adding g(p)=p proves
d_g<=C. For any one interval (u,v] of that chain, u=g(v), every
oldest time through v is at most u. After a site changes V in this
interval, its new time exceeds u and it cannot do so again. There
are at most n such changes. Include the step from p−1 to p separately.

These comparisons show why a sparse list of changes alone would
not settle the cost of the two interval queries.

### Charging the interval queries

The [implementation](carry_return_activation.py) uses a common
[rank merge table](rank-merge.md). It adds last positive output
times to complete links and their binary powers. On concatenation
use the translated later times wherever present. Also store the
array at each committed frame. To read a certified partial cover,
start with the last frame at or before the horizon, then take
component histories since each component's birth through the
requested time. The frame and component histories can overlap.
Take maxima on the overlap, in joint site and time coordinates.
This adds polynomial work per operation. At a new merge the prefix
ending one tick earlier is already certified, so the final positive
sites update that summary directly.

When searching for the prefix hit, double the horizon up to 4^q.
A hit exists by erodibility and cannot be later than the Catalan
period bound. Before committing any proposed merge, read the
certified part through the preceding tick. Its peak last-particle
position detects a hit in that part, locatable by binary search.
Also test the disputed tick by one isolated step. Do not commit the
merge if this is the hit. In the absence of a proposed merge the
whole requested horizon is certified. The suffix power is requested
only after determining h.

Every committed event in the two intervals therefore lies in the
actual h free ticks, with free rank exteriors. Indeed the empty
prefix terminal separates the last prefix particle from the first
suffix particle by at least two. The rank merge charging proof
applies inside each interval. Even when the interval straddles the
packed root, no new witness has to wrap the lap. At that root every
rank cut has contact, so a first rank cover cannot extend strictly
across it. There are at most two additional initial keys per jump.
Since N<=n K and K<=(2n−1)J, the work is still poly(n)(1+J) including
all the searches.

    from carry_return_activation import Oldest
    table = Oldest()
    print(table.packed(28))
    print(len(table.jumps), len(table.frames))

| n | p | N | C | d_g | d_f | Table keys |
|---:|---:|---:|---:|---:|---:|---:|
| 11 | 64 | 10 | 6 | 5 | 2 | 50 |
| 16 | 466 | 7 | 3 | 3 | 2 | 156 |
| 21 | 1874 | 26 | 15 | 11 | 4 | 245 |
| 28 | 7520 | 10 | 4 | 4 | 2 | 444 |
| 31 | 115318 | 128 | 116 | 96 | 44 | 11592 |

The [tests](test_carry_return_activation.py) check every jump through
n=28 against literal sweeps, including the oldest times, terminal
parities and both chain inequalities. They also check the extra
initial keys through n=22 and last times on powers beyond 2^60.
