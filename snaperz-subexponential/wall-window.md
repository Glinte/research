# Counting physical transfers in a fixed time window

Start the ordinary sweep A at the width-n all-ones row O_n. This is
phase n-1 from the packed root. In the next T sweeps let

* V(n) count visits to the last site at times 1 through T,
* P(n) count active pulls (a singleton on the left pulls a positive
  pile on the right),
* M(n) sum the masses of those piles,
* J(n) count pushes of a single unit to the right.

The transfer counts include all cuts. The starting terminal visit
is excluded from V. Write F(n) for the four counts in that order.

**Exact increments.** For every n >= k in the corresponding row,

    F(n+d) = F(n) + (0, delta P, delta M, delta J).

| T | k | d | delta P | delta M | delta J |
|---:|---:|---:|---:|---:|---:|
| 475 | 32 | 32 | 1805 | 4481 | 4380 |
| 246317 | 5376 | 64 | 1823111 | 4409516 | 4409209 |

In both cases d is the **least** eventual step giving a constant
increment of P. The least eventual period of V is **32** in both
cases. No minimality is claimed for k.

[The 98 reference rows](results/wall-window.jsonl) suffice to
compute F at any eligible binary width with O(log(n+1)) bit work.
For example at n=10^18 and T=246317 the result is

    V = 52073
    P = 28486109374999999903707
    M = 68898687499999995064900
    J = 68893890624999995059993.

The [profile algorithm](wall_window.py) also recovers the endpoint
and transfer counts at **any specified cut** in this example by
simulating width 6720. It works for other horizons as well, including
the cost of constructing a suitable repetition rule. The horizon
still enters the running time. This is a count on an initial
interval of a packed trajectory, with no bound here on the work
for the whole period.

## Using the counters

The [aggregate lookup](wall_totals.py) needs Python alone. It uses
the two displayed horizons and requires n >= k.

    python3 wall_totals.py lookup 1000000000000000000 246317

For individual sites, smaller widths or a different horizon,
compile the [ordinary sweep](wall_window.cpp) and run

    g++ -O3 -march=native -std=c++17 wall_window.cpp -o /tmp/win
    python3 wall_window.py /tmp/win 512 475 --site 120
    python3 wall_window.py /tmp/win 1000000000000000000 246317 --site 10001
    python3 wall_window.py /tmp/win 1000000000000000000 3000 --derive

A column at h records the final occupancy at zero-based site h
and the three transfers P, M, J across the cut just before it.
Site zero has no incoming gate. For example site 10001 in the
large example ends at three, with 38017 active pulls, 102550
units pulled and 102547 pushes. Use `count` and `profile.column(h)`
to read more sites from one calculation. The C++ worker takes
a positive representative width and a nonnegative horizon, each
fitting an unsigned 32-bit integer. The original width can be
much larger.

## Moving the insertion through time

Let G sweep and delete the final cell if it becomes a singleton.
Let D_T(h) be the deletion record of O_h through time T, padded
with zeroes after extinction. Suppose

    D_T(k) = D_T(k+d),       d > 0.                        (1)

The [erasure queue identity](queue-cycles.md) shows that the
record at h+1 is a fixed function of the record at h. Thus
D_T(h)=D_T(h+d) for every h >= k.

For any suffix v the [moving prefix identity](erasure-profiles.md)
gives

    A^t(O_h || v) = G^t O_h || Z_t,
    Z_0 = v,     Z_(t+1) = A(1^a || Z_t),

where a is the next deletion bit of O_h. When the prefix has
emptied, a is zero. This also applies to the empty suffix.
In particular, at every t through T we can write

    A^t(O_k     || v) = X_t || Z_t,
    A^t(O_(k+d) || v) = X_t || Y_t || Z_t.

Here X_t=G^t O_k and Y_t is the length-d remainder of G^t O_(k+d).
Prefix coupling and (1) prove the split. Both X_t and Y_t are
independent of v. The extra block need not sit at a fixed site.

Sweep these two rows. The carry entering the added Y_t equals
the next deletion bit of O_k. The carry leaving it equals the
next deletion bit of O_(k+d), which is the same. Therefore all
transfers in the old suffix, including the gate into its first
cell, are unchanged. The extra transfers are exactly those made
on processing the d cells of Y_t with this input carry. An empty
left part uses carry zero and its absent first gate contributes
zero. These extra counts are independent of v. The terminal outputs
also agree, even when Z_t is empty, by the equal outgoing bits.

Taking v to be any number of singletons and summing over sweeps
proves the increment rule from k onward. This proof works for
each sweep separately. The following two certificates give (1).

* At T=475 direct erasure of O_32 and O_64 gives only the eight
  deletion ticks 436 through 443 in both cases. See also the
  [32-site plateaus](all-one-erasure-plateaus.md).
* At T=246317 the [64-site window](erasure-window.md) verifies
  the two records at 5376 and 5440, retaining 4100 and 4164 cells.

The numerical increments now need just the ordinary counts at k
and k+d. For all residues store F(k) through F(k+d). Write
n-k=qd+r with 0 <= r < d and return F(k+r)+q(F(k+d)-F(k)).

## Why these steps are minimal

If P has a constant eventual increment c at a second step e,
then computing its increment over de both ways gives
d c = e delta P. Each displayed delta P is odd and d is a power
of two, so d divides e.

For the visits, the long table has identical first and second
halves of length 32. In both tables shifting by 16 fails. At
the short horizon V(32)=3 and V(48)=7. At the long horizon
V(5376)=52073 and V(5392)=40506. The sequences recur exactly, so
the mismatch persists at arbitrarily large widths. Any additional
eventual period would also give its greatest common divisor with
32 as a period on the repeating block. This proves minimality.

The whole sequence of terminal bits also has least eventual
period 32 **as a function of width** at both horizons. The moving
insertion proof gives equality at each tick for a shift of d.
For the long horizon it remains to compare widths 5376+r and
5408+r for each r from 0 through 31. The `records` checker below
uses the [parity layers](parity-layers.md) from the packed root,
skips the first n-1 sweeps and compares every bit in these pairs.
It also checks the short horizon and the tabulated totals. The
lower bound follows already from the visit counts.

Use `wall_totals.terminal_record(n, t)` to return the bits at times
1 through t as bytes, for 0 <= t <= 246317. The same width reduction
works for any shorter prefix of the verified record.

## A fixed insertion for entire columns

Write l=|G^T O_k|. Set

    B = k + d ceil((k-l)/d).

Equality of successive records separated by d gives
|G^T O_B| >= k and |G^T O_(B+d)| >= k+d. The same bounds hold
at every earlier tick and at larger widths by prefix coupling.
For n >= B compare O_n with O_(n+d).

1. Columns h < k have identical histories by the common prefix
   G^t O_B. This covers the gates into these sites too.
2. The columns k through k+d-1 in the larger row are independent
   of n by the common prefix G^t O_(B+d).
3. A column h >= k in the old row has exactly the history of h+d
   in the new one. Use the moving prefix formula with the same
   suffix O_(n-h). In Z_t the physical column lies at the common
   offset given by the number of deletions so far. The gate into
   this column sees the same carry in both systems, including at
   offset zero. For h=0 that carry is zero and there is no transfer.

Consequently, increasing n by d inserts an identical d-column
block at the **fixed** site k. Each column includes all its
occupancies and transfers through T. For the two certificates B
is 64 and 6656 respectively.

Keep one copy of the inserted block and fold away any extra
copies. The representative width is less than B+2d. The worker
stores only the endpoint and counts. Check the balance at every
cut by subtracting h from the final mass strictly to its left.
The result must equal M-J for that cut.

## Construction and verification cost

The [bulk constructor](erasure-bulk.md) computes suitable k,d
for any T. The option `--derive` runs it from scratch, stopping
early when no compression can help at the requested width.
The two fixed certificates can be reused at any shorter horizon
with their original, possibly conservative, B. Outside those
ranges the program uses direct simulation at small widths or
derives a new window. Very large horizons can be expensive.

For the derived window, k and d are nondecreasing during
construction. The eroder costs O((T+1)(k+d)) coordinate work.
Since k-l <= T the representative simulation costs
O((T+1)(k+d+T)) coordinate work and O(k+d+T) words. Its counts
have O(log((T+2)(k+d+T+1))) bits. Forming the full totals adds a
constant number of operations on the binary width and counts.
Building a full table from scratch costs d+1 simulations at widths
k through k+d after the certificate is known. In particular nothing
here assumes free preprocessing at a growing horizon.

To regenerate the reference data or verify both complete blocks
of width residues at both horizons, run

    python3 wall_totals.py build /tmp/win --jobs 4 > /tmp/window.jsonl
    cmp /tmp/window.jsonl results/wall-window.jsonl
    python3 wall_totals.py check /tmp/win --jobs 4
    python3 wall_totals.py records --jobs 2
    python3 -m unittest test_wall_window test_erasure_window test_erasure_bulk

Each reference line contains n, T, V, P, M, J in that order.
The full checker directly simulates 192 cases. The unit tests
also reconstruct per-cut transfers from differences of prefix
masses, check moving and fixed insertions at small horizons and
compare the table with the long compressed example.
