# First contact of a long all-one suffix under arbitrary left control

Take a rightmost block of at least 1307 ones, including the final
singleton. At each tick allow **any** of the three following updates
to the block's first entry before sweeping the block.

* Leave it unchanged.
* Add one.
* Clear it.

This includes every incoming gate of an ordinary physical prefix.
There is no bound on the prefix size or its memory, and choices on
different ticks need not be consistent with a single prefix.
Assume the final occupancy never exceeds one up to and including
the first clearing. This condition is automatic in a Catalan row.

The following are exactly the possible times of the first clearing
of the final singleton, and the numbers of further *consecutive*
left steps of the last occupied site. The initial row is at time zero.

| First clearing | Further falls |
|---:|---:|
| 1 | 0 or 2 |
| 2 | 1 |
| 6 | 3 |
| 16 | 7 |
| 304 | 1 |
| 436 | 7 |

All seven outcomes occur already with the [weighted
reservoir](terminal-recursion-family.md) as the controller. In
particular 304 is a genuine extra case beyond the [ordinary
packed opening](wall-opening.md). The length 1307 is sufficient.
Its optimality is unknown.

## A finite certificate

Let B_t be the isolated width-16 row after t sweeps from sixteen
ones. Its last entry is zero for 1 through 435. For 0 <= t <= 435
the [certificate](mass_kernel_suffix.py) constructs a length N_t.
Write Z_t for the last N_t letters of arbitrarily many copies of B_t,
ending at a block boundary. The invariant is that after t ticks
without clearing, the N_t entries just before the terminal singleton
are Z_t. At t=0 this only requires 1306 ones.

Work backwards from t=435 to 0. For a candidate Z_t, try all three
incoming actions and sweep Z_t in isolation, writing z for the result.
Any actual sweep restricts to one of these three possibilities at
the left edge of the window. Its right edge still has the gate with
the terminal singleton to perform.

* If z ends in zero the terminal site remains a singleton. Require
  t < 435, N_t >= N_(t+1) and the last N_(t+1) entries of z equal
  to Z_(t+1).
* If z ends in one the remaining gate gives the suffix obtained
  by replacing that one by the pair (2,0). Keep at most its last
  40 entries. Try all three incoming actions again on every tick
  of a strict descent. Record the length at the first failure
  to descend, and reject the certificate if eight further falls
  are possible.
* A larger final entry of z pushes into the terminal site and
  violates the stated occupancy bound.

The tracked rightmost pile starts at least 14 sites from the left
edge after the clearing, so it remains in the window throughout
the descent test. At a pull the pile increases by one and all sites
to its right stay empty. Every fall in this test therefore identifies
the movement of the same pile.

The program takes the first passing length in the indicated finite
search at each step. Only the successful checks matter to the
induction. The table above is the union of the recorded options.
Thus no assumption that a long periodic state has already formed
is used.

## Reservoir examples and a consequence

In the weighted family with k+1 physical sites begin at the end of
the initial release of k+1 units from the packed root. The physical
row is all ones. It evolves freely for q ticks. Next the first site
is cleared and its tail evolves freely for d ticks. Take d=500.

| k | q | First clearing | Further falls |
|---:|---:|---:|---:|
| 1313 | 500 | 1 | 0 |
| 1315 | 500 | 1 | 2 |
| 1314 | 500 | 2 | 1 |
| 1316 | 500 | 6 | 3 |
| 1320 | 500 | 16 | 7 |
| 1312 | 303 | 304 | 1 |
| 1312 | 500 | 436 | 7 |

The [test](mass_kernel_suffix_test.py) replays each case directly.
Run `python -m unittest mass_kernel_suffix_test` and
`python mass_kernel_suffix.py` from this directory.

More generally, at arbitrary d,q >= 0 every tick acts on sites
2 through k+1 by an allowed incoming action and a sweep. With
the reservoir counted before the physical sites, the first j
physical sites together with it hold at least j units. A pull
preserves these bounds, an injection preserves them by moving
the unit from storage to the head, and ordinary gates preserve
them by the usual prefix argument. Consequently the last site
holds at most one unit.

If k >= 1307, the last k physical sites alone meet the length
requirement. Thus **no weighted reservoir, whatever its two
exponents, can make the first contact start k consecutive falls**
at this size. This puts a uniform ceiling on applying the
[unimodal reduction](unimodal-return-kernels.md) to weighted
seeds by this mechanism. It leaves open a reduction permitting
reversals or using a different section.
