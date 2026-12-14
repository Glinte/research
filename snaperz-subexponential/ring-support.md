# Counting rings from their occupied sites

On a ring of N sites with known mass M between 1 and N, the exact
number of consecutive support masks needed to distinguish all starting
rows is

    H(1),...,H(5) = 1,1,2,3,5,
    H(M) = 2M−6 for M >= 6.

At M >= 7 the only pairs agreeing one frame short of this are rotations
of the [ordinary extremal pair](support-wave.md) with N−M extra zeros.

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
