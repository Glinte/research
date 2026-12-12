# Orbits missing the four-particle section lift with degree at most two

Use native erodible cycles throughout. Let m=k+2, k>=2 even.
Every width-(m+2) orbit missing the [four-particle section](cut-time-register.md)
comes from a **unique** width-m orbit with the same first k
particle histories. Conversely a width-m orbit has at most two
such lifts. Their periods are its period p or twice p, and their
sum is at most 2p.

These lifts admit a direct algorithm on compressed block words.
At most two nontrivial input-output pairs suffice at a whole
segment. Each also produces a concatenation grammar of the actual
upper blocks. No traversal of a repeated subword is needed. This
is a result about the complementary cycles. The packed cycle
meets the section by construction.

## Which ranks lift

For a proper even rank use the [native block rule](cut-time-native-blocks.md).
Each JJ pair starts one block. Say it is **proper** if the
primitive arch in it has positive length. Record each proper
block by

    (H,d,L,e)  for  JJ D^d P U^e,     |P|=2L,      L>=1.          (1)

Here H is the site at the start of P and the block costs
g=2+d+2L+e. Its start site is H-d, its end site H-e.
An ordinary width-m cycle has only proper blocks at rank k,
and its last pair is determined by these, taking DU in every
slot. The word used here contains the blocks over the **entire
primitive orbit**, even if this particular trace itself repeats.

In a width-(m+2) orbit the section X is precisely a JJ pair at
rank m ending with rank k at the same site. Indeed after a JJ
at m there must be a release with two singleton piles on the
right, and agreement of the two even positions means the last
pile before them has size at least three. At a proper block of
rank k, every JJ at m is at site H+1 while rank k stays at or
below H. At an empty-arch block the forced JJ of m ends at the
same site as rank k. Hence absence of X is equivalent to all
blocks at k being proper.

With this condition truncate after rank k and append the unique
ordinary last pair. The history up to k is preserved, since the
odd particle immediately following it is unchanged by the slot
choices. All those ranks touch their maximal sites. The appended
pair has contact too since all slots are DU. Thus the result is an
erodible ordinary width-m cycle, fixing its time direction and
phase up to rotation. More generally one can truncate this way
at **any** even rank whose blocks are all proper in an erodible
trajectory.

## Active blocks and the level

To lift (1), the output at rank m must be

    D^(d+1) S_1 ... S_L U^(e+1),      S_i in {DU,JJ}.

The output needs a JJ somewhere and all its own blocks must be
proper. Call an input block active if one or more slots are JJ.
Between consecutive JJ slots of one block there must be exactly
two DU slots. Fewer would leave an empty arch and more would
return to the crest before the arch ended. Before the first JJ
and after the last in a block there can be at most one DU slot.
For instance two trailing DU slots would return to the crest
after the first fall, and there is still a later rise before the
next JJ because the next active block starts with D. The initial
bound follows by reversing the argument.

Let i be the index of the first JJ, starting at one. Let j be
the index of the last JJ counted from the right. The slots are
therefore fixed by

    i,j in {1,2},        L+1=i+j+3a,       a>=0,                   (2)

where there are a+1 occurrences of JJ. An active block emits a
copies of (H+2,1,1,1) from the internal intervals between its JJ
pairs.

A bridge between successive active blocks, ending at the first JJ
of the next active block, uses a common level

    r = H+j-1 = H_next+i_next-1.

Its two crest visits are at r+1. Every intervening inactive block
must satisfy H_passive<=r-2, since its crest H_passive+2 must
lie strictly below r+1. These conditions suffice. Between the two
crest visits the final descent and initial ascent have no further
turns except the intervening inactive blocks. The resulting
upper block has data

    (r+1, j-1, L', i_next-1),
    2L' = e+j + sum_passive g + d_next+i_next.                    (3)

This follows by counting letters, including the two partial slots.
The upper slopes in both kinds of output are always zero or one.

Equivalently start a block with the level r carried from the last
bridge. If r<H the input fails. If r>=H+2 the block is passive
and the level does not change. Otherwise i=r-H+1 is forced, and
(2) determines j modulo three. A zero residue fails, and a
nonzero residue exits at H+j-1. This is precisely the integer
part of the register rule. Require the maximum output crest to
be two more than the maximum input crest M. This is equivalent
to contact at the new even rank. The odd partner and the final
ordinary pair then have contact as well.

## Products, degree and clock

On any segment with maximum M every integer r>=M+2 passes
unchanged. On the remaining levels the through map is a partial
injection with range at most M+1. At a block of height M only M
and M+1 among these can continue. Thus there are at most two
nontrivial paths. For each retain the two unfinished ends of
(3), with the time from any leading or trailing passive blocks
added to those ends. Also retain a grammar for the inner output.

To concatenate segments, match an exit level to the entrance
of the next segment. If both are active install one block using
(3) and join the two grammars. With a passive side, simply extend
the open end by its duration. This constructs at most two paths
at the parent and stores the high passive range implicitly.
There is no need to test all possible levels. The
[implementation](cut_time_cover.py) uses a constant number of
operations and new grammar nodes per concatenation. A power of
a single block costs logarithmically many concatenations by
squaring. For a grammar of size s including binary exponents the
cost is O(s) arithmetic operations and O(s) new nodes, with
integers of O(log(p+m)) bits on a physical input.

For the whole lower lap, the only possible lifts are cycles on
the nontrivial paths. An entirely passive input could never
provide the required JJ. Each cycle closes one more bridge and
gives exactly the claimed factors 1 and 2, provided it passes the
contact test. The history is now completely specified because
the final pair uses only DU. Its primitive upper period must be
a multiple of p by the unique truncation. For a two-cycle the
two passes have different slot choices at a maximal crest, so
the period really doubles. Distinct register cycles give distinct
upper orbits because the level is recovered from the positions
of the first and last JJ slots and each phase of the lower
primitive orbit occurs just once per lap.

For example the packed width-ten graph has a single block
(7,7,8,7). It lifts to one width-twelve orbit of period 64 with
six blocks. The latter is necessarily a different orbit from
the packed width-twelve one.

Run `python -m unittest test_cut_time_cover`. The tests compare
the complete multiset of predicted cyclic block words to the
actual erodible cycles missing X through width sixteen. They
also check the example and a binary power with more than
10^150 copies of a formal block.
