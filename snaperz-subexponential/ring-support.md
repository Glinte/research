# Counting rings from their occupied sites

On a ring of N sites with known mass M between 1 and N, the exact
number of consecutive support masks needed to distinguish all starting
rows is

    H(1),...,H(5) = 1,1,2,3,5,
    H(M) = 2M−6 for M >= 6.

At M >= 7 the only pairs agreeing one frame short of this are rotations
of the [ordinary extremal pair](support-wave.md) with N−M extra zeros.

The [maximum number of indistinguishable states](#the-maximum-ambiguity-at-every-observation-length)
at each shorter horizon is given by three explicit binomial
bounds and one exceptional width. The same families attain the
maximum on ordinary rows and all wider rings.

There is also a counting formula for **arbitrary** mass. On a given
finite or periodically repeated sequence of masks the compatible
initial states have a coordinatewise minimum. All the freedom consists
of adding independent nonnegative integers at certain sites. For a
periodic prescription, one repetition rotates these extra values.
In particular, on any periodic orbit the occupancy period divided by
the support period is an integer at most N. It is one when M <= N.
For M > N it can be of order N.

The [algorithm](ring_support.py) computes the minimum and the free
sites in O(Ng) integer operations from any binary concatenation
grammar with g rules for the finite sequence or the repeating block.
It needs no bound on the mass. Discovering such a grammar remains
a separate issue. The masks here specify all sites simultaneously.

## Counting and composing

Use [inverse ring time](ring-predecessors.md), with all sites indexed
cyclically. Write s for the positive indicator of x. Observe each mask
*before* its tick. Where s_i=1,

    y_i = x_i s_(i+1) + 1 − s_(i−1).

Where s_i=0 the new value is max(0,x_(i−1)−1). Thus a single mask
requires at least one unit at each positive site and zero elsewhere.
An extra at a positive site stays if its right neighbor is positive
and moves one place right otherwise. No two destinations coincide.
The map on these sites preserves cyclic order.

Summarize any possible observation word by (a,b,f). The allowed
inputs are a plus arbitrary nonnegative extras on the domain of f.
Their outputs are b plus the same extras moved by the partial
injection f. The one-mask rule just proved gives the initial summaries.
To compose two summaries (a,b,f) and (c,d,g), at each intermediate
site j compare

    b_j + u = c_j + v.

Here u is a free incoming extra if j has an f-predecessor, zero
otherwise. Similarly v is free if j has a g-successor. Take the
smallest common value max(b_j,c_j), rejecting if a fixed side
falls short. Add its required u to the appropriate initial coordinate
of a and its v to the appropriate output coordinate of d. Only
where **both** sides are free can one add any further equal amount.
This gives the composite partial injection. All sites can be treated
independently. This proves the claimed description and preserves
cyclic order.

With k free sites, the count at mass M is the number of weak
compositions of M−sum(a) into k parts, zero for negative remainder.
Zero parts allow just the zero remainder. The integer sizes of a
and b in a summary of length L are O(log(NL+1)) bits. Indeed the
minimum mass at a concatenation is the sum of the common seam
values and is at most the sum of the two minimum masses. Counts
use at most O(N log(M+2)) bits.

If the word visits every site at least once, sum(a) >= N. A ring of
smaller mass has a [permanently empty parking site](ring-parking.md).
Consequently at excess r=M−N >= 0 there are at most

    binom(N+r−1,r)

compatible states, subexponential in N whenever r=o(N). A single
covered history at critical mass determines its initial state even
if very short.

## Repeating forever

Let c=b−a. Extend extras z by zero outside the domain of f. At a
block boundary the new extras at j have to equal c_j plus the old
extra at its f-predecessor, with missing predecessors contributing
zero. Because f is a partial injection its graph consists of paths
and cycles.

* A path starts with no incoming edge. After at most the length
  of the path in vertices, its extras equal the partial sums of c
  along the path. All must be nonnegative and the last must be
  zero. This assignment is forced from the beginning as well.
  The update on the path is injective on the allowed inputs,
  since the last site has no free extra.
* On a cycle c must sum to zero. A negative drift would make an
  extra negative, and a positive drift would exceed the finite
  total mass. Form partial sums of c around the cycle and subtract
  their minimum to obtain a fixed vector w. Relative to w the
  extras rotate. Every such rotating entry must be nonnegative
  since it will pass through a minimum of w. This condition is
  sufficient.

Add the forced path values and all w to a. The result is fixed by
one block and is the minimum over the infinite word. The remaining
free sites are precisely the cycles of f. On their union the update
is an order-preserving permutation of a finite cyclic list, hence a
rotation by some shift s. On k > 0 sites, after l blocks it has
gcd(k,ls) cycles of equal size. To count states returning then,
divide the mass above the minimum by that size, requiring exact
division, and distribute the quotient over the cycles.

For example, the following observation block rotates 74 free sites
by one place. A single extra unit gives primitive occupancy period
222 and support period three.

    from ring_support import Support

    s = (1, 1, 0) * 37
    block = Support.word(s[t:] + s[:t] for t in range(3))
    loop = block.periodic()
    assert loop.source == (1, 2, 0) * 37
    assert loop.count(112) == block.closed_count(112, 74) == 74
    assert block.closed_count(112, 1) == 0

Indeed each pair of successive positive sites has minimum values
one and two. The zero moves one place left per tick, with the old
first site increasing by one and the second moving right and losing
one. After three ticks every extra has gone to the next positive
site in the original cyclic order.

## Exact horizon at or below critical mass

Suppose distinct x,y of the same mass M <= N have h >= 1 common
frames. Their coordinatewise minimum z has mass at most M−1 and
evolves as the minimum throughout agreement by the one-mask rule.
Cut z at its [empty parking sites](ring-predecessors.md).
The intervening blocks are Catalan rows of their own widths, possibly
empty. They evolve independently. These cut sites are zero in x and y
throughout agreement as well, because the masks coincide with z's.

If only one block of width m contains differences, x and y restrict
there to rows of the same mass d >= m. Pad each of these restrictions
to width d with zeros. They are Catalan and evolve with common masks
throughout the h frames. In fact the left boundary stays empty, and
any positive transfer into the right separator before the last frame
would contradict its observed zero. Thus h < H(d) <= H(M) by the
[finite-row theorem](support-wave.md).

If at least two blocks have differences, choose the smallest such
block of z. Its width m is at most (M−1)/2. Follow one difference
within that block, starting at local index j and with prefix mass
P through j in the minimum. Its position plus P increases by one
each tick, since a stay gains one in the prefix and a move preserves
the prefix mass through the new position. While masks agree it must
remain at a positive site of the same block. Thus j+P starts at
least at one and never exceeds 2m−1. It follows that

    h <= 2m−1 <= M−2 < H(M).

This proves the upper bound. For M >= 7 only the one-block case
with d=M can attain H(M)−1. Its padded pair is the unique ordinary
extremal pair. All other sites are empty, giving the asserted
classification. Conversely the ordinary extremal pair has a
permanently empty last site for M >= 6, so padding it and rotating
it realizes the bound for all N >= M. At M=3,4,5 the ordinary pairs
120/210, 1210/2110 and 13010/22010 keep a common terminal zero
through their one, two and four matching frames respectively.
For masses one and two the initial support alone suffices.

Run `python3 -m unittest test_ring_support`. The tests compare the
counts, closed counts and endpoints with literal evolution, check
the horizon at all masses through width eight, and compose a
rotation raised to a power of more than a thousand bits.

## The maximum ambiguity at every observation length

For M particles and h >= 1 frames let C(M,h) be the largest number
of rows sharing their first h masks. This quantity is **exactly the
same** on ordinary Catalan rows of width M and on labelled rings
of any width N >= M. It is the largest of the following integers.
Ignore empty ranges.

* One.
* The central binomial coefficient of order M−h if h <= M.
* binom(u+v,u) over nonnegative integers satisfying
  2u+3v <= 2M−h−2.
* M−3 if h=4.

For example, at M=10 the maxima until separation are

    126, 70, 35, 20, 10, 10, 6, 6, 4, 3, 3, 2, 2, 1.

The function `largest_fibre(M,h)` returns both the count and an
attaining family with M sites. Pad on the right for a wider ring.

In particular let rho > 1 satisfy rho^3=rho+1. Uniformly in h,

    log C(M,h) = max(0, (M−h) log 2, (2M−h) log rho) + O(log(M+1)).

For the third candidate, summing instead of maximizing counts all
words with letters of costs two and three and total cost at most
2M−h−2. The count at exact cost L obeys a_L=a_(L−2)+a_(L−3)
and is of order rho^L for L >= 2, by induction from L=2,3,4.
Taking a maximum loses only a polynomial factor. The same argument
for binary words gives the second candidate. Thus an o(M) logarithm
of worst-case ambiguity requires at least 2M−o(M) frames.

### Simultaneous lifetimes

In an ordinary row of width m, mark some initial positive sites.
Follow each mark by the single-mask rule, killing it when its
destination becomes empty. Count the initial frame. For 1 <= k <= m
the longest possible common lifetime of k marks is

    2m−1                            if k=1,
    4                               if (m,k)=(4,2),
    max(m−k+1, 2m−3k+1)             otherwise.              (1)

Here is a proof of the upper bound. For a live mark at j write P
for the prefix mass through j, Q=j+P and B=P−x_j−j. At every step
of continued life Q rises by one and is at most 2m−1. Also B is
nonnegative and never decreases. A move preserves B and a stay
adds the support bit to the left. This proves the one-mark bound.

Suppose k >= 2 marks live through h frames. If one always stays,
its prefix gains h−1 units while retaining at least one initial
unit per mark on or to its left. Those to its right still need
one each, so h <= m−k+1. From now on assume h > m−k+1.

The Q values of successive marks differ by at least three. A gap
of two would place them on adjacent sites with the right pile
equal to one. It cannot move without dying or grow while staying,
since the left mark stays beside it. Thus the last mark starts
with Q >= 3k−2. We obtain h <= 2m−3k+2.

Consider equality. Then m >= 2k, the first mark starts at the head
with value one, and all Q gaps equal three. The last mark ends at
the last site with value one, hence its B vanishes throughout. A
gap of three permits just two words strictly after the left mark
through the right mark,

    A = (2),         D = (0,1).

In A the left mark stays and the next word is D exactly when
the right mark moves. In D the left mark moves and the right
mark must stay, giving A. Consequently for steps t starting at one,

    move_i(t+1) = move_(i+1)(t),         1 <= t <= h−2.      (2)

The rightmost mark must move in A since a stay would increase B.
It therefore alternates moves and stays.

Initially every mark has B=0. Indeed work backwards from the last.
If the right mark has B=0 in A, the surplus just after the left
mark is zero, forcing its B=0 and its value one. In D this surplus
is one and the left mark must move on the first step, forcing
value two and again B=0. Thus the initial values alternate one,
two, one, two from the head. Mark two moves on the first step.
For k=2 this follows from B=0 throughout at the last mark. For
k>2 the next gap is D. On the second step mark one moves from
the head to site one with value one. From then on the positive
head prevents its growth and another move would kill it.

But the last mark moves at precisely the steps of parity opposite
to k. By (2) mark one must move on every even step t with
k <= t <= h−1. As h−1 >= k+1, for k>=3 this requires another
move at or after step four. For k=2 it does too unless m=4.
This proves the upper bound in (1), including the exception.

For attainment, the all-one row at time t through m−1 is

    (1+t, 1^(m−1−t), 0^t).

Its first k marks all survive m−k+1 frames. Its head mark grows
to m and then moves m−1 times, giving 2m−1 frames. The first
two marks of 1201 survive four frames. Finally if m>2k and k>=2
use the [three-phase background](support-wave.md#4-a-single-extra-unit-and-the-complete-orbit)
of width m+1 with the last zero removed. The mark starting at
site one is at 1+floor(t/2) for 0 <= t <= 2m−6 and alive
throughout. The head mark reaches that initial situation after
three ticks. The row itself repeats after three ticks, so the
marks starting at

    0,     1+floor(3i/2) for i=0,...,k−2

are simultaneous copies of that path spaced by three ticks.
Even the last lives at least 2m−5−3(k−2)=2m−3k+1 frames.

### Optimizing the number of extras

For k >= 1 let w(k) be the least width supporting k marks through
h frames. Inverting (1) gives

    w(1) = ceil((h+1)/2),
    w(k) = min(h+k−1, floor((h+3k)/2))       for k >= 2,

with w(2)=4 at h=4. This function is subadditive. For two arguments
at least two, subtract k from w(k). The result is the minimum
of h−1 and ceil((h+k−1)/2), hence subadditive since h >= 1.
At h=4 the exceptional reduction still leaves each term at least
two and the sum need only reach three. For adding one to any
argument the increment is at most two, and at h=1 it is one.

Consider a history realized by at least two rows of mass M on a
ring. Its minimum a from the composition formula has mass m<M,
so it splits at empty parking sites into Catalan blocks. A site is
free just when its initial mark in a survives all h frames. Indeed
an extra moves with the mark and would change the first mask where
it reaches an empty destination. These marks stay in their blocks.
If k of them survive, applying (1) in each block and subadditivity
give m >= w(k). Thus the number of states is at most

    binom(M−w(k)+k−1, k−1).

This ring upper bound covers the ordinary counter too, by adjoining
a single permanent zero. Conversely take an attaining block of
width w(k) from (1), pad it to M and distribute M−w(k) units
arbitrarily on its k surviving marks. Every resulting row is
Catalan, and the extras stay on positive sites of the original
block through frame h. When there are extras, the final padding
zero ensures the same history on any ring of width at least M.
This proves attainment.

For the first branch of w(k) the binomial has top M−h. The other
branch allows u extras at v+1 marks precisely when
2u+3v <= 2M−h−2. The exceptional block gives M−3 choices.
This proves the formula for C. The tests compare the maximum
for every length through separation with direct enumeration on
both ordinary rows and rings through mass eight. They also check
(1) through width ten and the explicit maximizing families through
width 36.

## The even sectors

Use the [pairing rule](defect-front.md) from the even packed
trajectory. On an even ring allow either phase of the same rule,
pairing across the seam when necessary. A legal pair is (0, even)
or (odd, odd). The inverse ring tick exchanges the two pairings.
Indeed on two successive pairs (a,b),(c,d), when c>0 the updated
middle pair has both entries odd if b>0, and is (0,c+1) otherwise.
When c=0 it is (0,0) for b=0 and (1−[a>0],b−1) otherwise.

Unless the whole mask is constant in space, the last positive
site before a zero fixes the orientation since it must be second
in its pair. The mask then fixes all parities. The all-positive
mask requires every entry odd, and the empty mask has just one
realization. Thus the same counting algorithm works on paired
rings. Reject a forbidden support or a forced parity mismatch,
round each free minimum up if necessary and distribute the remaining
mass in units of two. Use `paired_count` on a finite or periodic
summary.

### Sharp counts for the first part of the ordinary horizon

Let C_pair(M,h) be the largest number of width-M ordinary rows
in the two even sectors sharing h support masks. For M even set

    L = max binom(u+v,u) over u,v >= 0 with 2u+v <= M−h,
    R = floor((2M−h−1)/4),
    U = binom(R,floor(R/2)).

Use one for an empty range or negative R. Then

    L <= C_pair(M,h) <= max(L,U).                              (2)

In particular `paired_bounds` gives the **exact count** whenever
L >= U. For any fixed c below

    (4 log phi − 2 log 2)/(4 log phi − log 2) = 0.43724...,
    phi = (1+sqrt(5))/2,

this includes all h <= cM for sufficiently large M. Indeed summing
the candidates of total cost exactly M−h gives the Fibonacci count
of compositions into ones and twos. Maximizing loses at most a
polynomial factor. Compare with U <= 2^R.

For the lower bound start with M−2u ones followed by zeros and
add u pairs of units on the first v+1 marks. These rows obey
the aligned pairing and the marks survive h frames by (1).

For the upper bound take the coordinatewise minimum z of any
ambiguous family with common masks. Let its mass be m=M−2u.
It has the common parities and masks. Append a zero and use the
ring argument. All differences from z are even extras on the k
surviving marks. If one never moves, its prefix gains h−1 units
and the other marks still need one each. Thus m >= h+k−1,
giving the bound L with v=k−1. For h=2 this inequality also
holds when all move, as their initial values must then be at
least two.

Otherwise h >= 3 and every surviving mark moves at least once.
At positive sites the initial Q values all have the same parity.
Indeed a positive first site of a pair ends an odd prefix mass
and a second site ends an even one. In staggered alignment the
head itself has even mass. Q gaps of two cannot occur between
surviving marks that move, by the proof of (1). Thus the gaps
are at least four. Within any parking block of z the same bound
holds, since subtracting the preceding offset preserves differences.
The appended zero is a separator since all suffixes of z have
mass at most their length. With b surviving marks in a block of
width l, the last Q starts at least at 1+4(b−1) and ends at most
at 2l−1. So 2l >= h+4b−3. Summing over occupied blocks with
survivors gives 2m >= h+4k−3. Consequently u+k−1 <= R,
giving U. This leaves the exact longer-horizon counts open.

### A signal inside identical complete masks

For every d >= 1 there are 2^d staggered Catalan states of width
130d+2 with **the same 12d complete masks**, yet different
occupancy words at a single site. This holds even in the
[stopped basin](peak-gap-stopped.md).

Use the constructor `paired_corridor`. Start with 20, then 13d
blocks numbered from zero of the form

    (2+2b, 5−2b, 3, 0).

For block 7d−j put b equal to message bit j, for j=0,...,d−1.
Use zero elsewhere and pad the state with zeros to its mass.
Each block meets the prefix bounds, and every initial interior
zero is filled on the first inverse step. This proves the basin
claim.

In the bi-infinite version all choices follow the same
[rigid zero motion](ring-transport.md). The zeros move one place
left. A positive site carries the label given by its value plus
one if the preceding site is empty. The label moves one place
right whenever a zero passes it, hence four places in 12 ticks.
Consequently site 2+28d at time 12j reads 2+2b for bit j.

For the boundary check, the only initially varying positions in
block-region coordinates are between 24d+4 and 28d+1 inclusive.
Every output at time t < 12d that can depend on one of them
looks back no farther than 2t sites from this range, by the
radius-one rule. That entire interval is inside the 52d sites of
the blocks. Thus the infinite calculation applies to every
potentially differing output. This obstruction concerns local
reconstruction in the paired sectors. It does not show that the
packed trajectory visits the examples.

### The excess controls all perpetual marks

For a nonconstant periodic paired ring of mass M=N+r, let k be
the number of free sites of its periodic support summary. If k>0,
then k <= r. In fact the same bound holds on a paired observation
word of h >= 3N−2 frames whose last mask is not all positive.

A surviving mark of value one after the initial frame has a
positive left neighbor. If it stayed, the previous value was one
and the left neighbor was positive and remained so. If it moved,
the old value was two, necessarily with zero left neighbor, so
the vacated site got one. Such a mark can no longer gain or move
while remaining alive. Further, N−1 consecutive stays force the
entire ring positive at their start. Positivity on the right of
a staying mark can persist k ticks only if the required chain
of neighbors was already present, since a positive site with
positive left neighbor survives exactly when its right neighbor
is positive. The all-positive ring would remain fixed.

Thus the k marks have height at least two at times 1 through h−N.
Subtract one from all of them at time one. The reduced trajectory
keeps the same supports over these h−N frames and still carries
k live marks. If M−k<N, each such mark would live inside an
ordinary block of width at most N−1 for at most 2N−3 frames by
(1). Since h−N >= 2N−2 this is impossible.

This applies to the least paired realization too. Thus for r>=1
the number of paired realizations at excess r of any such history
is bounded by

    max binom(u+k−1,u) over k >= 1, u >= 0, 2u+k <= r.

A unique realization also meets this bound. Its exponential rate
in r is phi. For exact cost r the sum counts compositions of r−1
into ones and twos. Allowing smaller costs cannot increase the
maximum since one can always increase k.

Both the mark bound and the exponential rate are attained. Repeat

    0031021304

d times. One inverse step shifts the word right by three sites,
so the support has period ten. Direct composition over ten steps
gives unrestricted minimum (0021011203)^d and free sites
2,5,7,9 in each copy. Their extras rotate by two places. The
least paired row is the displayed starting row, with k=r=4d.
Adding u pairs of units arbitrarily on these marks gives exactly
binom(u+4d−1,u) paired realizations at excess r=4d+2u.
Taking k a multiple of four costs at most a polynomial factor in
the optimum for large even r. Indeed a maximizing k of exact
cost r is even, and if necessary one can lower it by two and
increase u by one, changing the binomial by at most a factor
r². At k=2 make the opposite adjustment.

The tests cover the ordinary bounds through width 12, ring
counts through width six and mass ten, all messages through five
bits, and the ten-site rotation and its counts through ten copies.
