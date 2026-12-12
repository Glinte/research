# An explicit period-64 family with a closed erasure formula

Choose a message in 0,1,a and an ending length m of two or four.
Sum the widths and weights in the following table over the message.

| Letter | Added width | Weight | Exit residue |
| --- | ---: | ---: | ---: |
| 0 | 44 | 150 | 13 |
| 1 | 44 | 182 | 51 |
| a | 32 | 144 | 51 |

Write W for the weight sum and c=10 for m=2, c=16 for m=4.
The resulting trajectory has

* width 46+m plus the sum of added widths,
* ordinary primitive period 64, in the alternating even sectors,
* maximum occupancy at most 16,
* 24 terminal-one visits per period for m=2 and 16 for m=4,
* time to empty from phase t under terminal deletion
  `231 + W + c - ((t+W+c-48) mod 64)`.

Completion always lands at phase 23. Different messages and endings
give distinct cycles. The first 46 particles have exactly the same
history throughout this family. Their first eight cells are ones at
time zero, so these orbits meet the [eight-cell section](unimodal-return-kernels.md).
Even at fixed width and ending one can vary a binary message of
fixed weight freely without changing the entire terminal or erasure
duration history.

This is an explicit witness for the [first unbounded native
family](native-arch.md). It requires **five short sweeps around
closed cycles** to certify, independently of the large discovery
graph. The packed-root cycle at any of these widths has larger period.

## The five words

Use the following strings of occupancies. D denotes thirteen.

    P   1111111131001113020013020013001D00020000000000
    0   D1110000020004020000000011111111511111110000
    1   11310011310011130031001111130200310017000000
    a   11310011310071113111310000000000

For each of P11, P1111 and P followed by one of the three middle
strings and then 11, tabulate particle positions at times 0 through
63. The [small verifier](test_period64_code.py) checks closure by
ordinary sweep. The first 46 particles have identical trajectories.
Use these columns as the P table. For each middle string take its
particle columns from its single-letter example, subtracting 46.
For the two endings use the last m particles of the corresponding
empty-message example, again subtracting 46.

To construct the trajectory read the tables left to right, starting
at t on P. For each middle letter use phase t plus the weights
**before** that letter and for the ending use phase t+W. Translate
the positions by the number of particles already included. The
occupancies themselves need not concatenate at an arbitrary phase,
since particles can cross back over a block boundary.

## Checking all joins

Within each table the [rank rule](facilitated-sweep.md) already
holds for particles strictly inside it. So do the physical left
boundary of P and the physical right boundary of each ending.
At a join the test checks order and the two remaining rank gates
for every one of the 4 times 5 choices of adjacent tables and all
64 phases. Each gate sees its already updated left neighbor and old
right neighbor. These checks suffice at every width by induction in
rank. All tables have particle heights between one and sixteen and
each column touches one, proving the Catalan, occupancy and
[erodibility](periodic-contact-transfer.md) assertions. The even
sector property follows from the same five words. A rank pair is
never cut internally. The split and parity conditions stay true
under even translations of both time and space. At a positive
left pile, the last rank is odd by the forced-join test for even
ranks in [Section 1](native-arch.md#1-one-walk-for-each-pair-of-particles).
In particular a stall of an even particle still forces a join
by the checked boundary gate.

The P table alone has 64 distinct phases, proving primitivity and
fixing the phase in any comparison. The first 32 particle positions
of the three middle tables at their local phase zero distinguish
the letters. Compare at the phase making the first differing letter
start there. If one message is a proper prefix of another the
widths already differ. This proves injectivity even up to rotation.
The last particle gives the stated terminal counts.

## Erasure and random access

The next deletion of rank i is at its next strictly later height-one
time by [prefix coupling](particle-pump-completion.md). For any
of the tables write d(u) for the time to delete its own ranks from
right to left, starting at its local phase u. The verifier checks

    P          d(u) = 231 - ((u-48) mod 64)
    middle     d(u) = w + r - ((u+w-48) mod 64)
    ending     d(u) = c + ((u+d(u)-48) mod 64) - ((u+c-48) mod 64).

Here w,r are from the table. The ending equality is a check on
the actual d(u), computed by the strict contact rule. At removal
of a middle table the exit phase on the remaining prefix has
residue r after subtracting 48. Hence all intermediate residues
cancel, giving the time in the theorem. A nonempty submessage
always exits with the residue of its leftmost letter.

The [code](period64_code.py) accepts a straight-line program. Each
instruction is one of the three quoted letters or a pair of earlier
instruction numbers to concatenate. The last instruction produces
the message. The [shared evaluator](particle_program.py) stores
only width, weight and exit residue per instruction. It can skip
a whole subtree forward to find one particle, or backward to locate
an erasure event. At most sixteen possible ranks contribute to
a given site. These queries take polynomial bit work in program and
query lengths, including the small ordinary tables. Expanding a full
state takes additional work proportional to its length.

```python
from period64_code import Program

p = Program.literal("a10", exit_width=4)
assert p.width == 170 and p.weight == 476
assert p.terminal(0, 64) == 16
assert p.remaining(0, p.lifetime()) == 0
```

Run `python -m unittest test_period64_code` for the local certificates,
literal erasure checks and a message with 2^1025 letters.
