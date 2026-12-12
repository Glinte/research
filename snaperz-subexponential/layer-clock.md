# A packed counter for the period, midpoint and pulse count

Build the [C++17 program](layer_clock.cpp) with [its header](layer_row.h)
in the same directory and choose a width. The [event counter](event-clock.md)
uses the same row operations for arbitrary starting states.

    g++ -O3 -march=native -std=c++17 layer_clock.cpp -o /tmp/snaperz-layers
    /tmp/snaperz-layers 50
    /tmp/snaperz-layers 69
    /tmp/snaperz-layers 224 1000000

The first two runs print

    {"n":50,"rows":219911,"done":true,"period":439822,"epsilon":0,"pulses":439773}
    {"n":69,"rows":1125011,"done":true,"period":1125011,"epsilon":0,"pulses":1124943}

The optional second argument is a cap on rows, including the idle
one if reached. A run that stops early prints `done=false` and the
last row with site zero on the left. It omits all unknown counts.
For odd n this is the 2n-bit prefix parity, for even n=2m it is the
paired word through site 3m-3. Thus even a short run gives an exact
lower bound on p_n and a state to compare against other formulas.

The program needs no tables, learned parameters or previously counted
periods. It accepts a positive 32-bit width and an optional unsigned
64-bit cap. An uncapped count can exceed 64 bits. Work is O(n p_n)
in bits and O(n) bits of memory. The resulting exact algorithm still
requires a subexponential bound on p_n to meet the asymptotic goal.

## Two planes

At odd n, put the even-indexed bits of the [parity row](parity-layers.md)
in a and the odd-indexed ones in b. The initial a is all ones and b
has zeros in its low floor(n/2) bits, then ones. Write L and R for
shifts left and right by one bit, inserting zeroes. The two masks
of sites to toggle are

    odd step    L(a) AND b AND NOT L(b),   L(b) AND R(a) AND NOT a
    even step   L(b) AND NOT (L(a) OR b),  a AND NOT (L(b) OR R(a)).

This is direct substitution of the four-site rule. Use at least
n+1 bits per plane. The high ones implement the right boundary.
At site 2n-1 the two neighbors 2n-2 and 2n are both one, so it
cannot fire. Farther right the two preceding bits are one, also
ruling out a toggle even at the truncated edge. The first idle
step is p_n. If even, read epsilon by XOR at sites 2n-2 and 2n-3.

At even n=2m put both sites of every active bond of the
[paired row](paired-layers.md) in corresponding bits of a,b.
With even bond starts, bit i represents (2i,2i+1). With odd
starts it represents (2i-1,2i), including a zero at site -1.
The initial starts have parity m-1. Set

    h = (a XOR b) AND L(a OR b),    l = a XOR h,    r = b XOR h.

This is a simultaneous exchange wherever the preceding bond has a
mark. To advance the tiling take (a,b)=(L(r),l) after even starts
and (a,b)=(r,R(l)) after odd starts. An idle test uses h before
retiling. The 2-Dyck bounds keep all marks through site 3m-3,
so floor(3m/2) bits per plane suffice. If the first idle step is q,
p_n=2q and epsilon is the mark at 3m-3 for odd q, zero for even q.

In both cases T_n=(1+epsilon)p_n-n+1. The inner loop works in
batches of at most a billion rows. Totals use base one billion.
For widths beyond the first two 64-bit limbs the generic loop passes
the single crossing bit to the neighbor on each shift. Define
`LAYER_CLOCK_PORTABLE` to use this loop also for the second limb on
compilers with a 128-bit scalar type.

## Verification and example timings

Run `python -m unittest test_layer_clock`. Tests check complete scalar
counts through 27, saved pulse counts through 50 plus 66, 69 and 72,
and partial rows against the Python rules at limb boundaries up to
width 1025. They exercise both portable and wide variants, caps at
the exact stopping time and one earlier, repeated odd batch lengths,
decimal carry and borrow beyond 100 bits, and input validation.

The following wall times in seconds are medians of five launches,
alternating order against `snaperz::blockless::half::run<>` from
`../snaperz-extenders/src/blockless_half.h` at revision 76ba8b8.
Both were compiled with GCC 13.3, `-std=c++17 -O3 -march=native`
on an AMD Ryzen 5 PRO 215. All three outputs agreed in each run.
Timings depend on load and CPU frequency.

| n | p_n | Packed | Section half-cycle |
| ---: | ---: | ---: | ---: |
| 49 | 94695837 | 0.226 | 0.588 |
| 66 | 74828050 | 0.065 | 0.418 |
| 80 | 55206952 | 0.048 | 0.304 |

Larger complete checks gave p_67=3395067278 across four batches
and p_92=333244330, with epsilon zero in both cases. Their pulse
counts 3395067212 and 333244239 agree with the saved data. Capped
runs through 23007 rows at selected widths 1 to 2001 were also
checked with `-fsanitize=undefined -fno-sanitize-recover=all`.
