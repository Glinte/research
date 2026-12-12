# The first parity defect moves one cell at a time

There is a single moving cut even when many pairs fail the
[even-sector test](local-score-obstruction.md). Its location, the mass on
its left and both incident directions are computable from one snapshot.
This gives a way to select smaller ordinary even sweeps on **odd**
canonical histories. The length of an interval on which the same mass
cut works is a separate issue.

## Two incident directions from a single row

Use zero-based indices. A pair is good if it is (0, even) or (odd, odd).
For a nonempty Catalan state x, start testing consecutive disjoint pairs
at site 0 if the head is odd, at 1 otherwise. Test a single leftover
coordinate against a virtual zero. If all tests pass, x is in one of
the two even sectors. Indeed the mass is even and a leftover terminal
cell passing the test must be zero. These sectors are exchanged by A,
so their complement is invariant as well.

Otherwise let k be the first failing site, (a,b) its pair and M the
mass strictly before it. M is even. For k>0 let c be the terminal
coordinate of the isolated sweep on those k cells. It too is even,
by propagation of good pairs. For y=Ax and z=inverse(x), put
D=k(y)-k(x), B=k(x)-k(z). Then

| Condition | D |
| --- | --- |
| k=0 | [a>1] |
| k>0, a=0 | +1 if c=0, else -1 |
| k>0, a=1 | +1 if c>0, else -1 |
| k>0, a>=2 | +1 if a odd, else -1 |

For k>0, B is +1 exactly when a>0 and either a is even or b=0.
Otherwise B is -1. At k=0, B=-[b>0]. The mass update is

    M(y)-M(x) = max(a-1,0)    for D=+1,
              = -c            for D=-1,
              = 0             for D=0.

**Proof.** A positive even head starts as an even carry. For an odd head
with a good initial pair, processing that pair emits a positive even
head and leaves an even carry. Each further good pair with incoming
even carry emits a good pair and leaves an even carry, by the
[local table](local-score-obstruction.md). This works with a virtual
leading zero on the aligned input. Hence the next output pair to test
starts at k-1. Two gates on (c,a,b) give the following prefix and carry.

| c | a | output pair | carry |
| --- | --- | --- | --- |
| 0 | 0 | (0,0) | b |
| 0 | 1 | (0,b+1) | 0 |
| 0 | >=2 | (0,a-1) | b+1 |
| positive | 0 | (c-1,b+1) | 0 |
| positive | positive | (c-1,a) | b+1 |

A failed output in this table is either (0,odd) or (odd,positive even).
The first defect then moves left and loses c from its preceding mass.
For a good output the new carry is odd because the input pair failed.
Every odd carry >=3 emits a positive even value. Carry one absorbs
the next cell, emitting a positive value followed by zero. Either way
the next output test fails immediately. This gives the right step,
including the stated mass gain, and separates the two incoming cases
by the failed pair alone. At a last real site an odd carry is necessarily
one and fails against the virtual zero. If k=n-1 then a=1 and c=0,
since the preceding prefix is balanced with an even terminal carry.

At k=0 the head a is odd and b even. If a>1 the new even head a-1
leaves odd carry b+1, giving k(y)=1. If a=1 the head becomes b+1
followed by zero, giving a hold. Those outputs account exactly for
the incoming directions at zero. Width one holds forever. At larger
widths a hold is followed by a right step since a=1 forces b>=1.
The [implementation](defect_front.py) needs O(n) operations on
O(log n)-bit integers and O(1) such scratch registers.

## Even mass projection at an odd defect

For M>0, take the first M particles and pad to width M. This gives
u=x[:k] followed by M-k zeros, a Catalan state in an even sector.
Indeed the completed pairs are good and the zero padding preserves
the sector. Every nonzero defect mass is strictly less than n because
the failed pair has positive mass. The first M particles in Ax give
exactly A_M u. To see this, the M-th particle lies strictly before
the (M+1)-st, so the [ordinary projection rule](controlled-peak-recursion.md)
applies. Thus over a constant positive mass run of length h the smaller
even orbit supplies the left particles for h steps including the exit.
Only the prefix projection is asserted. M can change after a single step.

## Canonical consequences

At odd n>=3 the jump from zero mass at a hold's output to n-1 occurs
exactly at the root. The mass gain forces a=n and the root's predecessor
is (1,n-1,0,...). Thus even this scalar mass history has primitive period
p_n. The number of holds is congruent to p_n modulo two since the other
steps pair off as equal numbers of right and left steps.

At odd n>=17 use the [sixteen-cell suspension](section-prefix-recognizer.md).
Let r count visits per lap to (H,0^16,...) with odd H>=17. Then

    count(k=j) = 2r at every j=0,...,14,
    p_n = 30r + count(k>=15),       p_n mod 2 = r mod 2.

Indeed each autonomous sixteen-cell prefix is in an even sector and the
drain (a,1^15) passes all tests starting below 15. For the affine response
F_j(c) the seventeenth coordinate is zero. At even c every test below 15
passes. At odd c the successive sites for j=0,...,29 are exactly

    14,13,...,1,0,0,1,...,13,14.

This is a finite certificate on the [affine trace](sixteen_section.py).
Each entry is a nonnegative constant or c plus a nonnegative constant,
so c=1 and c=2 settle positivity and parity for all parameters. The
test checks both rows at every phase, with H=c+16 at j=15. Each such
response contains a single hold. These statements also hold on the
other odd-width cycles of the suspension, apart from the unique root
marker which requires the canonical cycle.

Run `python -m unittest test_defect_front`. The tests include all
23,713 nonempty states through width ten, both affine residue classes,
and complete odd canonical laps from 17 through 31. The parity above
is the parity of the ordinary period. The physical midpoint bit still
requires a separate readout. Neither r nor the times spent at larger
sites are computed cheaply by these identities.
