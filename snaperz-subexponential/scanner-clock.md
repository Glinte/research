# A bounded range of stopped clocks throughout universal computations

Write T(x) for the number of stopped sweeps P needed to reach the
packed root. Use the [cap-six scanner](frontier-six.md), including
its original marker. Let D count tape letters with the marker,
m=D-1, and C be their mass. Let n=543m+C+8.

**Theorem.** Uniformly in the simulated circuit, input, and ordinary
phase x on its cycle,

    1085m + C - 9 <= T(x) <= 1085m + C + 8W + 11,               (1)

where W is a fixed constant specified below. In particular

    T(x) <= (2 - 1/543)n + O(1).

The [linear-space period simulation](frontier-rotor.md) therefore
works with the additional promise that **all stopped clocks on a
lap lie in a known interval of constant length**. Even the stopped
marginals 1+T(Ax)-T(x) are bounded by a constant. For every
sufficiently large n there are exponentially many distinct ordinary
periods in the same interval promise, by the width adjustment below.

These are two different dynamics on the same initial states. The
stopped trajectory has a short route to the packed state. The
ordinary trajectory stays in the silent part of its stopped basin.
In particular the period simulation makes no hardness claim about
the packed trajectory.

## 1. An exact delay of the head events

Use any Catalan cycle with [head-one section code](frontier-rotation.md)
w of first zero index i>=2. That index is constant at every section
visit. Write x(t) for the ordinary phase at time t. Then

    x_j(t)=0   iff   x_0(t-j)=1,      1<=j<=i.                  (2)

In fact for a section starting at s with code head a=w_0, the
following is an equality of ordered lists of entire suffixes.
For 2<=j<=i take the suffix from site j at times s+j through
s+j+a+1. With v=w[j:], use the following list.

    J^u(0 || K v),    u=0,...,a,     then A J^a(0 || K v).     (3)

Here K is the tail triangle, A the ordinary sweep, and J adds one
at the head before sweeping. In particular the
[site test](frontier-balanced.md#3-silence-and-a-uniform-occupancy-bound)
can be used with the exact delay j.

For j=2 the first sweep from the section produces

    (a+2,0) || K(w[1:]).

The next sweep, since w_1 is positive, gives the required suffix
0 || K v. Another a sweeps inject into it since the preceding
site remains positive and receives a unit on each sweep. The first
of these a sweeps and the others use the same injection rule.
The next sweep reaches the head peak of the following section
and sweeps this suffix without injection. Equivalently the next
section has code (w_1,R(a,v)) with K R(a,v)=A J^a(0 || K v).

For the induction at j<i write v=(h,z) with h positive. Deleting
the initial site from the u=1 through a terms of (3) gives
J^r(0 || K z) for r=0 through a-1. Indeed the first injection
produces (1+h,0) || K z and successive injections pass through
the positive head. The final A contributes J^a(0 || K z).
The term u=0 from the next section contributes A J^a(0 || K z),
since its code suffix from j is R(a,z) by positive passage.
The shift by one term gives exactly the new delay.

In (3) the first head is zero, every injection leaves it positive,
and the final A preserves that positivity. The lists concatenate
since the price of a section is a+2. At j=1, precisely a head
one empties the second site at the next sweep. This proves (2).

## 2. Pricing the marker by visits

Place a [stopped marker](peak-gap-prefix.md) on any positive site
1<=j<=i at time t. It moves to the preceding position exactly
when its present position becomes empty in the next ordinary row.
Indeed a pull on its left is the only way to clear a positive site,
and such a pull leaves the new marked site positive.

Let s be the first head-one time strictly after t-j. The first
fall occurs at s+j. Every subsequent fall uses the **next**
head-one time and decreases the position by one. The gaps between
head-one times are at least three, so the resulting clock strictly
increases. The j-th fall therefore reaches the head one tick after
the j-th section start strictly after t-j. Those starts that are
strictly before t are counted by the zeros at positions 1,...,j-1
at time t. This gives another form of the same rule.

**Visit rule.** Count the positive entries strictly before the
marker at time t. Starting at t inclusive take that many head-one
visits. The marker reaches the head one step after the last visit.

## 3. Uniform control of the remaining sites

For the scanner i=542m. The [site support calculation](scanner-basin.md)
gives the last occupied site at most i+9. It is at least i-1 by
(2), since consecutive section starts are impossible. In addition
every safe instruction sees a zero at each physical site i+2
through i+9 on the retimed list. This is the second
[finite test](scanner_basin.py), now testing zero instead of
positivity, padding the local words on the right. By (3) with j=i
the list is chronological. Moving the first two samples to the
preceding scan in the site support calculation simply adds two to
the delay. The instruction boundaries for this test are therefore
physical times offset by i+2. At i+1, the initial term of (3)
with j=i has second site zero, so a zero occurs at least once
per section.

Use the following bound in ordinary sweeps, with M the marker
length in tape letters and the maximum over the four instruction
words of lengths l and masses c.

    W = 2 max(1627 l + c) + 1627 M.

From any phase there is a complete retimed instruction in the
next W sweeps, allowing a partial instruction and a separating
marker first. Thus every fall starting at i+2 or farther takes
at most W. A fall at i+1 takes at most six sweeps, the maximum
section price. Within 8W+6 steps at most, the marker lies at
j=i or i-1, with no delay needed if it was already there.

## 4. One tape's worth of sections

The first fall in the range of (2) now takes one through six
sweeps. The remaining r=j-1 falls cost precisely the sum of
r successive section prices minus r. Here

    542m-2 <= r <= 542m-1.

Every 542 sections one is active of price 4+x for the next
tape letter x, and all others have price three. Therefore the
sum is 2r plus the sum of 1+x over m-1 or m successive scans.

Any D consecutive scan letters have mass C up to error one.
Indeed a complete tape pass has mass C. In passing across the
join to the next pass, the change in a prefix mass is at most
one. Each instruction keeps its length and mass and can change
only the pair (1+x,2-x) corresponding to its data bit. Only a
partially included instruction can affect the sum. Omitting up
to two tape letters loses at most four more units. The scan
contribution consequently lies between m+C-6 and m+C+1.
Substitution gives (1). Finally 2n-(1085m+C)=m+C+16>=n/543.

For the [width-adjusted spectrum](scanner-width.md), choose the
largest counter bit count leaving the specified constant slack.
Then the total slack is bounded by that constant plus the fixed
price difference between adjacent bit counts. All extra marker
lengths are consequently bounded by a common constant. The same
proof works with this larger fixed W. At each n one circuit and
one value of 1085m+C serve every period multiplier.

Run `python3 -m unittest test_scanner_clock test_scanner_basin`.
The [delay tests](test_scanner_clock.py) check every suffix in
(3), every mask in (2), and the visit rule from all permitted
markers on all qualifying cycles through width ten. The support
tests check zeros and positive values separately on all safe
instructions.
