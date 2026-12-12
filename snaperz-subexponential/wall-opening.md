# The first two pulls at every cut of a packed orbit

Start with n particles on the first of n sites. At any cut after h
sites, 1 <= h < n, the first two [active pulls](peak-gap-active.md)
occur by pre-sweep phase **n+908**. Equality occurs precisely at
n=28, h=16. With cut 16 excluded the sharp bound is **n+472**,
attained for example at n=44, h=32.

The [algorithm](wall_opening.py) gives both phases, the incoming
mass at the first pull, the reentry phase of the first suffix site
and the number of pushes before the second pull. It takes
O(log(n+1)) bit operations either for a specified cut or for the
histogram of these five quantities over **all** cuts. The times in
the output are relative to the all-ones phase n-1.

    from wall_opening import opening, histogram
    print(opening(28, 16))
    print(opening(512, 120))
    assert histogram(2**4000).total() == 2**4000-1

For example at width 512, cut 120 the answer is
`Opening(first=15, head=2, entry=31, pushes=2, second=47)`.
The [long wait for pile 392](wall-reflection.md) at this same cut
occurs in the one-site wall problem with 512 particles on 121 sites.
It cannot occur between the first two pulls at this cut on **any**
equal-mass packed orbit. Later arrivals are a separate question.

## The first arriving mass

Write O_b for b ones and A for an ordinary sweep. At time i through
n-1 the packed orbit is

    (n-i, 1^i, 0^(n-1-i)).

Every transfer before time n-1 is a push or touches an empty site.
So there is no earlier active pull. In what follows use time zero
at O_n and write b=n-h. A pull at phase g clears the suffix head
on the sweep from g to g+1.

The [wall timings](wall-kernels.md) give the first pull phase g.
The prefix O_h evolves independently for g sweeps, since each
swept prefix has final zero up to and including that time.
The suffix also evolves independently and its head stays positive.
Thus the first incoming mass a is the head of A^g O_b.

| g | a at successive b beginning at one, repeating the last value forever |
|---:|---|
| 0 | 1 |
| 1 | 1, 2 |
| 5 | 1, 2, 1, 2 |
| 15 | 1, 2, 1, 4, 1, 2, 1, 2 |
| 435 | 1, 2, 1, 4, 1, 2, 1, 2, 2, 2, 1, 8, 4, 2, 1, 2 |

These finite lists suffice. For the last b in each list, O_b has
terminal zero after each of sweeps 1 through g. The boundary gate
is therefore inactive during those sweeps even with any further
sites appended. The [finite check](test_wall_opening.py) computes
each displayed value and checks each such boundary.

## The second pull

Compare the physical trajectory with the one-site wall starting
at O_h followed by (a). At phase g the two prefixes and the mass
at the first suffix site agree. The pull leaves that site empty.
Its tail cannot fill it from the right while it is zero. At reentry
it receives a push and remains positive until the next pull,
because sweeping a positive head preserves positivity. Until then
all gates from the prefix into the suffix are idle or push a unit,
so the earlier h cells continue to agree. Hence the reentry phase
s and second pull phase t are identical in the two problems.
The one-site wall pile just before the second pull counts the
pushes r. In the actual suffix some of those units can travel
farther right.

Substituting the possible a into the wall rules gives the table.

| Cut h | g | s | r | t |
|---|---:|---:|---:|---:|
| 1 mod 4 | 0 | 2 | 1 | 2 |
| 3 mod 8 | 0 | 6 | 1 | 6 |
| 7 mod 16 | 0 | 16 | 1 | 16 |
| 15 mod 16 | 0 | 436 | 1 | 436 |
| 2 mod 8 | 1 | 5 | a | 5+a |
| 6 mod 8 | 1 | 5 | 1 | 5 |
| 4 mod 16 | 5 | 13 | a | 17+a |
| 12 mod 16 | 5 | 13 | a | 17-a |
| 8 mod 16 | 15 | 31 | a | 45+a |
| 16 | 435 | 467 | a | 901+a |
| 16 mod 32 above 16 | 435 | 451 | 1 | 451 |
| 0 mod 32 | 435 | 451 | a | 465+a |

The sole exceptional waits left by substitution are at h=12 mod
16 with a=1 or 2. At h=12 literal sweeps from O_12 followed by
(a) give t=16 and 15 respectively. This requires at most 17
sweeps including the clearing. Any number of O_16 blocks can be
prepended without changing that calculation since their boundaries
are inactive for 435 sweeps.

The maximum t=909 requires h=16 and a=8, which requires b=12.
For other cuts the maximum is 473 at multiples of 32 with b=12.
Adding n-1 proves both bounds. These count successive pulls on
the trajectory, including a repeated pull after a lap if needed.

## All cuts at once

Keep the at most fifteen cuts with b<16 individually. Among the
remaining cuts keep h<=16 individually. On the interior b>=16,
h>=17, the table depends only on h modulo 32. For each representative
h from 17 through min(48,n-16), its multiplicity is

    1 + floor((n-16-h)/32).

This proves the bit bound and also shows that increasing n by 32
adds exactly one full interior block to the histogram for n>=32.
Direct observation of the local gates checks both times and all
other fields at every cut through n=145. Run
`python3 -m unittest test_wall_opening test_wall_kernels`.

For longer initial intervals the [window counter](wall-window.md)
counts all transfers and terminal visits by repeating whole columns.
A bound for the full sequence of intervening pulls is still needed
to turn the wall method into a subexponential period counter.
