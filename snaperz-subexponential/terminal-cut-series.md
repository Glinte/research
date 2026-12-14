# Counting a prescribed motion of the last cut

Use the [last-prime observations](terminal-profile.md) for T ticks.
Specify the entire copy sequence ℓ₀,...,ℓ_T and the displacements
d_i of the cut before the clipped prime. Leave its initial position
free. The generating function counting all initial rows by width is

    z^(1+ℓ₀) C Q(z) R(z,C),         C = 1+z C².                   (1)

Q is an integer polynomial of degree at most T. R is a sum of
nonnegative terms z^a C^b with b≤2T+2. Its z exponents lie in a
single interval of length at most 2T+1, which can be far from zero.
If the copy ever changes, R is zero or one monomial z^a.

Compilation costs 2^O(T) times a polynomial in the **binary**
input length. There is no exponential cost in the sizes of
the jumps. Increasing any sufficiently large jump by 2^T
just translates the width by 2^T. The same holds for any
multiple of 2^T. No assumption on erodibility is needed.

[Compiler](terminal_cut_series.py) · [Tests](test_terminal_cut_series.py)

## Example

Keep the top copy, move right by k≥1, then hold twice. The
right factor is z^(k+4) C^5. The left polynomial depends on k
modulo four.

| k mod 4 | Q |
|---:|:---|
| 0 | 1−z−z²−z³ |
| 1 | z²−z³ |
| 2 or 3 | z³ |

For example the following calculation handles a 201-bit jump.

    from terminal_cut_series import Profile, series
    k = 1 << 200
    p = Profile((0,0,0,0), (k,0,0))
    assert series(p).count(k+5) == 1

The four cases come from cycling the two remaining deletion bits
by singleton insertion. In order the cycle is 00, 10, 01, 11.

## The two tests

At every observation write the row uniquely as

    u || P(v) || 1^ℓ,

with P wrapping one Dyck prime. Both words are Catalan. The
right input v must be nonempty on top (ℓ=0). Below, an empty
v represents the case ending in 11.

A down step d=−1 requires unchanged copy. Other steps have
d≥0. Write b=[d=−1]. Sweep u, test that the terminal bit is
b, delete it if one and append max(d,0) singletons.

On the right use the following rules.

* At b=1 replace v by A(1 || v).
* At b=0 remove exactly k leading singletons, where k=d+1 for
  a change from top to bottom and k=d otherwise. Without a
  copy change the remnant must be nonempty with head at least
  two. Sweep that remnant.
* At a copy change the k singletons must consume all of v.
  The new v is empty when arriving below and (1) when
  arriving on top.

Indeed these are the [ordinary cut transfers](prime-slices.md)
until the inner word empties. On top the new last singleton
is clipped and the preceding one becomes the clipped prime.
Below the singleton and the clipped bit turn into 20.
This gives the changes of copy including k=0 below.

All tests on u are independent of v and conversely. Every
accepted pair has width 1+ℓ₀+|u|+|v|. This proves the product
in (1) with C Q and R the two input series.

## Left inputs, including long insertions

Take the [deletion polynomials](erasure-polynomials.md) at
length T. For each record require its first bit to equal b,
remove that bit, then apply singleton insertion max(d,0)
times to the remaining bits. Continue with the next tick.
Sum the polynomials of the accepted records. This is Q since
a deletion step just shifts its own record.

On h bits the insertion map has fewer than 2^h transient
steps and [every period divides 2^h](queue-cycles.md#lift-one-more-bit).
All iterates and tails of realizable records are realizable.
Cache powers of two by repeated squaring on those records.
The number of different records used over all lengths is
O(1.73^T). This also bounds the exponential factor for the
left test, even when jumps are large.

## The right test backwards

When the copy is unchanged the output v' is always nonempty.
Put w=I(v'). For b=1 require its head to be one and remove
that head. For b=0 require its head at least two and prepend
d singletons to w. With a copy change check the unique output
and restore k ones. These give at most one preceding v.

If there is any change, start at the known output of the last
change and check the remaining suffix forward. Its width is at
most 1+T since only a down step can increase it. Check the
prefix backwards. Thus there is at most one right input.

During any backward check keep the exact length and just r_i
leading cells at observation i, or all cells if shorter. Set
r₀=1. Use r_(i+1)=2 across a copy change and otherwise use

    r_(i+1) = max(2, r_i + 1 − d_i).

An inverse sweep reads one extra site to compute a prefix,
by its [local update](peak-gap-window.md#constructing-the-guard-automaton).
A deletion costs one more. Prepended ones save their own
length but the head test still needs two sites. This proves
sufficiency, and r_i≤1+2i.

## Removing large rises when there is no change

Suppose j is the **last** index with d_j≥r_j. Then all tests
before j depend only on the d_j leading ones of v_j, since
its remaining head is at least two. To see the independence
from the length as well, at a step where more than r_i cells
are present the earlier guards only use the truncated prefix.
Induct backwards, treating all inputs of length at least r_i
with the same first r_i cells as equivalent. When fewer cells
are present use the entire row. This works by the preceding
inequality, also for the check of nonemptiness at time zero.

Test once using remnant 20. On success discard the earlier
ticks, set d_j to zero and require a nonempty starting row
for the retained tape. Prepending d_j ones and undoing the
earlier ticks restores the original inputs bijectively and
adds a fixed width

    a = sum_{i≤j} d_i ≥ 1+j.

The inequality follows by telescoping the lower bound on
r_(i+1). If no j exists, use the whole tape with shift zero
and the original initial nonemptiness test.

## A bounded rank test

Let L be the retained duration and use d for the new jumps.
For L>0 the first

    M = 1 + sum_i (d_i+1) ≤ 2L

particle positions of the initial v suffice. The inequality
holds since the new requirements start at one and satisfy
r_(i+1)=r_i+1−d_i with final value at least two. In the case
of a cut at j the first new requirement after a step is two,
exactly the old r_(j+1).

A forward sweep costs one common rank, as in the
[atom word test](terminal-word.md#positive-sweeps-on-the-right).
A down step inserts a singleton first, so costs no rank.
A step d≥0 tests d singleton sites and at least two particles
in the following pile. At that time there are at least d+2
common ranks. Removing d particles and taking one sweep costs
d+1. This proves the claim. Shorter inputs are read in full.

Enumerate the Catalan words of width at most M. An accepted
word of size e<M gives z^e. At e=M with the last particle on
site s, numbered from zero, all continuations together give
z^M C^(M−s+1) by the [parked extension formula](terminal-word-series.md#right-factor-and-the-last-shared-particle).
Include the earlier shift z^a. For L=0 take all allowed inputs.
This proves the stated construction and degree bounds.

Two shortcuts often eliminate the enumeration.

* With no positive jumps the head changes by +1 on a down
  step and −1 on a hold. Its minimum required initial value
  H is one minus the lowest partial sum, including zero.
  Inputs with head at least H have series z^H C^(H+1).
  Also include empty if allowed and every nonempty partial
  sum is positive.
* With no down steps use the [right drain walk](slice-clock.md#2-a-short-complete-code).
  The prescribed prefix has d releases and one wait at each
  tick. Read this prefix backwards, adding one on a wait and
  subtracting one on a release. Let H be one plus the maximum
  partial sum. The remaining positive walk must start at
  height at least H. This is a Catalan input of head at least
  H in the reflected coordinates. The result is
  z^(H+sum d) C^(H+1). Apply this rule to nonempty tapes.

## Translation and checks

For example a sufficient threshold for a large rise is
2T+2+2^T. The left test is already periodic in that rise
with period dividing 2^T. Without copy changes the right
test sees only the prescribed initial ones before that
rise. Its test from that tick on is the same after removing
those ones. A larger rise therefore just shifts the right
input width.

With copy changes a large rise strictly after the first
change is impossible, by the width bound from the first
reset. At or before that change the same initial-ones
argument applies. In particular a change with a large
rise specifies an all-one right input at that tick, so
the inverse check before it is unaffected. This proves
the translation claim in every case.

Run `python3 -m unittest test_terminal_cut_series`. Tests include
every profile of up to four ticks realized through width ten,
independent tests of each factor, copy changes, a mixed
seven-tick profile and large binary jumps. These counts apply
to the full Catalan ensemble. The selection of positions on
one packed lap remains open.
