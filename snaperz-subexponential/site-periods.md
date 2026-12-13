# Recovering a full lap from individual site periods

The [algorithms](site_periods.py) take any nonempty Catalan row. They
find its primitive period, the primitive period at each site, and the
number of terminal visits in a full lap. They need no return marker
and no decomposition into smaller systems.

Let d_i be the primitive period of the occupancies at site i and
M the largest d_i. Then

* `periods` uses fewer than 4M inverse sweeps, O(nM) operations on
  indices and small integers, and polynomial bit work for the final
  arithmetic.
* `compressed` works in deterministic poly(n,D) bit time, where D
  uses the [individual substring ratios](local-history.md) over one
  full lap. This includes constructing all necessary histories.

The joint period can be exponentially larger than M. The
[interacting feedback registers](local-history-feedback.md) have
M at most 2 to the power O(sqrt(n)) and both period and
[rank endpoint count](rank-merge.md) at least exponential in n.
The [nonlinear scanner family](local-history-spectrum.md) improves
this to polynomial M on interacting examples at every sufficiently
large width. Both counters work directly from these rows without
using the construction parameters.

At the packed start M equals the period. Sections 4 and 5 prove that
the site periods form a divisibility chain and that at least a
logarithmic prefix has the full period. [Aligning two erasing
prefixes](carry-return-alignment.md) gives the full period at
the first 29 sites when present, and at every site for n through 52.
The [large pile bound](giant-activation.md) improves the growing prefix.
The compressed version still gives the [site criterion](local-history.md)
there.

## 1. No increase in period from the right support

Write s_i for positive support. Observe pairs W_i=(x_i,s_(i+1))
at every inverse tick. Take outside support zero. The primitive
period of W_i is exactly d_i.

Indeed, the [local decoder](local-history-measure.md) gives the
right support from the two neighboring occupancies in time, the
current one, and one carried bit. Its incoming bit is the preceding
right support or the test that the preceding occupancy was at least
two. If x_i ever reaches two or more this bit therefore resets, so
a shift of d_i leaves the decoded sequence unchanged. Otherwise,
any right zero stays zero forever, since a pile of at most one sends
nothing to an empty neighbor. Periodicity makes the right support
constant in this case.

Consequently the two messages that i sends to i+1 and receives
back, namely

    f_i = x_i (1−s_(i+1)) − s_i,        s_(i+1),

have periods dividing d_i. They are also determined by W_(i+1),
since f_i is the change in x_(i+1) plus f_(i+1). Both periods thus
divide gcd(d_i,d_(i+1)).

## 2. A finite test for infinite periodicity

For B=1,2,4,... generate the first 2B+1 pairs at each site, beginning
one tick after the given state. Find the least positive shift
agreeing throughout the overlap at each site. Stop when every shift
is at most B.

**Why this suffices.** Repeat the initial block of each successful
shift independently forever. Two periodic streams of periods a,b
agree everywhere if they agree for a+b letters. Indeed the first b
positions of the second then agree with their translates by a,
so a is also a period of that stream. Now the first a positions
suffice.

On each edge compare the two periodic versions of the messages in
Section 1. Both agree through at least 2B observed letters, allowing
for the one-letter lookahead. They therefore agree forever. The
outside bits and zero flows also persist. The repeated streams
satisfy all the inverse equations and start at the correct row.
They are exactly the true trajectory. A shorter true period would
have passed the overlap test. Hence the shifts are the d_i.

It follows that the joint period is the lcm of the shifts. Multiply
the number of terminal hits within one terminal period by the
quotient of joint and terminal periods. If B>=M, all tests must
succeed. At the first success 2B+1<4M, including M=1. The literal
counter finds the shifts by the linear prefix function, subtracting
the longest proper border length from the word length. Rebuilding
this function on every doubling costs O(M) per site. The bound
counts index operations on O(n)-bit indices since M<4^n.

## 3. Searching compressed histories

Use the [local copy algorithm](local-history.md) to extend all
histories to each requested horizon. A repeated row is allowed.
No copy is asked to detect a return. At most four copies of the
full lap suffice through the last test. A full-lap word with
substring ratio D repeated four times has ratio at most D+3,
since at most 3(k−1) additional length-k substrings cross seams.
Rotating or reversing the chosen lap costs at most one more in
the ratio. Thus the same phrase and bit bounds apply. Truncating
the last copy for a doubling test adds only O(n) extra rounds.

For a pair word of length 2B+1 seek its length-(B+1) prefix at
starts 1 through B using the [compressed search](local_history_words.py).
Take the first such start d and test the entire overlap at shift d.
If any shift e<=B works, the observed word is a prefix of the
infinite repetition of its first e letters. Equality through B+1>=e
letters at d forces that infinite repetition to have period d.
Thus the first start suffices. With no start, or with a failed test,
double the horizon. Counting terminal hits needs a sum on a
substring of the support grammar. These steps preserve poly(n,D)
bit work.

## 4. A divisibility chain on packed laps

At the packed start, in physical site order,

    d_(n−1) divides ... divides d_1 divides d_0 = p.

More precisely, for each i>0 the incoming flow f_(i−1), the mass
on sites i through n−1, site i itself and that whole suffix have
**equal primitive periods**.

The flow is the difference of successive suffix masses. Conversely,
if the flow has period d then that mass also has period d, because
the net change over d ticks must be zero by boundedness. At time
zero the suffix is empty, hence it is empty again at d. The same
periodic incoming flow now drives the same suffix from the same
state. This proves repetition of the entire suffix. Section 1 shows
that the incoming flow has period dividing d_i, giving all equalities.
The argument only needs that this suffix is empty at some phase.

For n>=2 we also have d_1=p since the suffix mass determines the
head. In general the p/d_i phases at multiples of d_i are distinct
rows with all n particles in the first i cells, so

    p / d_i <= binom(n+i−1,i−1).

In particular for i=o(n) a subexponential upper bound on d_i
would already imply the same for p. Discarding a short initial
segment of sites does not bypass the period question. This concerns
primitive periods, not the size of compressed descriptions.

## 5. Which sites must see the whole packed period?

For every i<n we have d_i=p if **either** i<=17 **or** 4^i<=n.
In fact, we can replace the second condition by a bound on the
erasure time of certain prefixes along the packed orbit.

Let x(t)=A^t R_n, take 0<i<n, and set a=n−i. At phase −i the
suffix from i is the packed row R_a by the
[inverse root formula](canonical-loop-markers.md). At phase n−1
it is all ones. If d_i<p, Section 4 gives a different state

    x(−i+d_i) = u || R_a

with the same suffix observations. In particular u is balanced.
Its [erasure time](eroding-prefix-invariant.md) H(u) is finite
by prefix coupling and erodibility of the packed orbit.

**Claim.** Any such alternative must have H(u)>n. In fact only
the two indicated observations of the suffix are needed.

Start a marker at i on the pile of size a. Until the prefix has
emptied, its next position is the new length of the eroding
prefix. Each deletion pulls the pile one site to the left, adding
one particle. On every other tick the pile stays put and loses at
most one particle. This is the ordinary sweep with a balanced
prefix, whose final effective occupancy can only be zero or one.
At time H=H(u) the head therefore has at least

    a+i−(H−i) = n+i−H

particles. There are L=n+i−1−H sweeps left to the second
observation. If H<=n then L>=i−1. The head pushes on every one
of these L sweeps. Each push passes through the positive run
without emptying a cell and extends it by at least one if a
zero remains. Thus the first i cells are positive at the second
observation. All remaining cells are ones, so the entire row is
all ones. By invertibility the two starting states were identical,
proving the claim.

An erasing trajectory cannot repeat a nonempty state. Thus H(u)
is at most the sum of the Catalan numbers at widths 1 through i,
which is less than 4^i since each term at width j is at most 4^j/2.
This proves the growing prefix bound.

For the fixed bound it suffices by divisibility to check i=17
when n>=18. At −17 a suffix repetition places a pile of size
n−17 at site 17. Site 17 must be empty at each of the next two
times. The first sweep must therefore pull that pile, leaving
n−16 at site 16. The second sweep must pull this new pile too,
since otherwise it sends a unit into site 17. By the
[sixteen-cell kernel](peak-gap-prefix.md), every positive pull
from site 16 on the packed lap starts sixteen consecutive pulls
to the head. They take all n particles to the head exactly at
the shifted phase zero. This forces the shift to be a multiple
of p. The same sixteen-cell argument at −16 works for n=17.
For n<=16 the [small direct check](test_site_periods.py) applies.

## Checks

    from site_periods import periods, compressed
    row = (1, 2, 1, 0) + (1, 2, 1, 1, 0) + (1, 2, 3, 1, 0, 0, 0)
    print(periods(row))
    assert compressed(row) == periods(row)

The period is 231 and the largest individual period is 11.
The [tests](test_site_periods.py) compare with direct forward
cycles through width nine, the compressed construction through
width seven, and all short binary overlap tests through B=5.

    python3 -m unittest test_site_periods
