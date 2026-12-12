# Exact first visits and restart rows

The [event counter](event_clock.cpp) takes any nonempty Catalan row x.
It finds the first **positive** time t at which the last k cells of
the ordinary row contain a particle, in forward or inverse time. It
returns the whole row at t. A search can be capped, and it can also
prove that a tail is permanently empty.

Build beside [the shared header](layer_row.h) and supply one input
row per line. The tail size defaults to one. For example

    g++ -O3 -march=native -std=c++17 event_clock.cpp -o /tmp/events
    printf '3 0 0\n1 2 1 0\n' | /tmp/events
    printf '6 0 0 0 0 0\n' | /tmp/events --inverse --tail 2 --cap 1000

The first two queries print

    {"status":"hit","steps":2,"method":"parity","row":[1,1,1]}
    {"status":"silent","steps":3,"method":"parity","row":[1,2,1,0]}

* `hit` includes the tick of the first visit, even on a return to
  the initial row or at the cap. A `scanned` field reports the
  shorter search length if a reflection completed the return.
* `silent` reports the primitive period and the unchanged initial
  row. The tail is empty on the entire orbit.
* `cap` certifies no visits at times 1 through the reported number
  of steps. Reuse the printed row as input to continue. Several
  short capped calls may miss the period test if each is shorter
  than the period. For a general silence decision use an uncapped call.

Use `--parity` to force the general parity encoding even on native
even rows. Defining `LAYER_CLOCK_PORTABLE` at compile time selects
the 64-bit limb implementation on machines with 128-bit integers.
The cap fits an unsigned 64-bit integer. The uncapped clock uses
the same growing decimal counter as the [period search](layer-clock.md).

## Matching an ordinary row to a packed row

Index particles from zero. The [rank schedule](facilitated-sweep.md)
puts the gate moving the final particle into the first layer U.
Write V for the other layer. The retiming map sends an ordinary
row to the particle positions

    p_0 = 0,     p_j = position of particle j in A^floor((n-j)/2) x
                 for 1 <= j < n.

These are the schedule offsets since successive adjacent gate
orders alternate. Thus a forward step applies U then V, an inverse
step V then U. The last particle has delay zero. To restore the
ordinary endpoint decode the positions, undo one round at a time
and read particle j after undoing its delay. In particular the
routine needs no initial trajectory log. The rank gate moving j
exchanges positions p_(j-1) and p_(j-1)+1 as choices for p_j if
both are legal, using p_n=n as the last guard.

In the [parity encoding](parity-layers.md) let P_i be parity
through bit i of the retimed Dyck word. The first layer uses the
toggle in 01*0 at even n and in 10*1 at odd n. Reversing the
order inverts a round. A tail visit requires that the last
one bit be at position at least 2n-k-1. Equivalently some P_i
differs from n modulo two for

    2n-k-2 <= i <= 2n-3.

Indeed the site immediately before the final one has opposite
parity, and sites from the final one onward have the final parity.
Width one is always a hit.

In the [paired encoding](paired-layers.md) at n=2m store the marks
s_j=p_(2j)+j and the phase L=(1-x_0 mod 2 + m) mod 2, where
1-x_0 mod 2 is the good-pair start. For clarity, this start is
zero at an odd head and one at an even head. For a forward step
use bonds of parity L. An inverse step uses parity 1-L since each
row of swaps is involutive. Either way L then flips.

If s is the last mark, the last particle is at

    s-m+1 + [s mod 2 differs from L].

The final pair always has a positive gap to the sentinel, so the
split test here depends only on the phase. The tail test is
s >= 3m-k-1, also accepting equality one site earlier when the
split test succeeds. At k=1 it suffices to inspect bit 3m-3
and the phase. The program compares both packed planes and the
phase with the starting values after each unsuccessful test.
Bijectivity of the encoding and the sweep proves the silence result.

The two conversions each take O(n²) coordinate operations.
The scan costs O(n) bit operations per step, including the worst
case of the comparison. The total is O(n² log(n+1) + nt) bit
operations and O(n log(n+1)) working bits for t examined steps.
Long waits still incur that linear dependence on t.

## Reflecting a gap between visits

When the initial row already visits the tail and no cap is given,
an idle layer can certify the second half of the interval. Use
[contact reflection](reflection-bridge.md) K. It reads particle j
at ordinary time n-1-j, so it preserves the last position and
every tail test. Write rho for the retiming above. Then

    rho K = V rho.

Indeed the retimed position of j in Kx comes from time
n-1-j-floor((n-j)/2) in x since K reverses the sweep. If n-j
is odd the original delay is unchanged, and V fixes this
particle. Otherwise the delay is one less. Then U fixes the
particle, and U rho A^(-1) = V rho gives the same answer.
Particle zero is fixed throughout.

Write B for the direction being scanned, either A or its inverse.
Count completed ordinary steps s, including the step containing the
idle layer. An idle layer in the table gives B^d x=Kx.

| Direction | Layers | First layer idle | Second layer idle |
|---|---|---:|---:|
| Forward | U, V | d=2s-1 | d=2s |
| Inverse | V, U | d=2s-2 | d=2s-1 |

For V idle the row at time s or s-1 respectively is fixed by K.
For U idle the rows at s-1 and s are exchanged by K. Applying
reversal proves the table. On a paired row U always moves, and
an unchanged swap layer detects precisely the idle V. The initial
inverse center d=0 is ignored.

If steps 1 through s are empty and d>s, then steps 1 through d-1
are empty by the symmetry between i and d-i. At d the tail is
occupied since it was occupied at zero. Return d and construct
Kx directly. Capped calls always use the full scan up to a hit,
period or cap. On the width-50 inverse gap of 293552, reflection
examines 146777 steps. In the forward direction from its endpoint
it examines 146776. A visit can occur before any usable symmetry,
so this result does not imply a bound on all gap sizes.

The packed root gives a test at any width. Take 1 <= k <= n-2
and r=n-k. The root is fixed by K. Its expanding pile first reaches
the last k cells at time r, in the row
`v=(k,1^r,0^(k-1))`. By reflection the preceding visit is Kv
at time -r. Thus the gap is exactly 2r and its center is fixed by
K. A forward scan from Kv takes r steps and an inverse scan from
v takes r+1. The tests use this identity across limb boundaries
through width 1025.

## Completing wall runs

The [wall timings](wall-kernels.md) leave a first-event query at
at most fifteen pile sizes per cut. [The wrapper](wall_wait.py)
evaluates the closed formulas directly and uses the event counter
for those remaining cases. For instance

    python3 wall_wait.py /tmp/events run 24 395 --save /tmp/wait.jsonl --block 1000
    python3 wall_wait.py /tmp/events check /tmp/wait.jsonl --jobs 3

Both recover a second departure at 4686. In this example the
prefix for the remaining wait is at time 435, the first hit takes
4252 steps and the terminal pile clears on that tick. Its last
positive phase is therefore 435+4252-1.

The optional file contains the cut and pile, then lines giving
elapsed time and occupancy row, starting with the computed input
at time zero. Verification rebuilds that input and checks every
interval by the general parity rule. Every nonfinal interval must
end at its declared row with no hit. The final one must have its
first hit exactly at its right endpoint. These conditions suffice
by induction on the intervals and allow independent replay in
any order. Storing checkpoints trades extra space for restart
and parallel verification. Replay still covers the full time span.

For pile 392 and cuts congruent to eight modulo sixteen, the
[reflection method](wall-reflection.md) starts 13 sweeps earlier
at a known visit. The [cut 120 trace](results/wall-wait-120.jsonl)
can be checked by replaying the first 185618509851 sweeps from
the exceptional input and verifying the reflection, or by
checking all 371237019715 sweeps with the ordinary block checker.

Run `python3 -m unittest test_event_clock test_layer_clock test_wall_kernels test_wall_reflection`.
The checks cover both directions at every tail size on every Catalan
row through width nine, limb boundaries, zero and exact caps, a
293552-step inverse return at width 50, large exceptional waits,
and deliberately damaged checkpoints.
