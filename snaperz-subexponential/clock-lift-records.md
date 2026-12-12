# A lower bound at every strict rise of the all-one erasure clock

Write H_n = H(O_n). Call n >= 2 a record when H_n > H_(n-1).
There are infinitely many records, since H_n is nondecreasing by
[prefix coupling](erasure-front-counterexample.md) and H_n >= n.
Every record is even by [paired erasure](paired-erasure-clocks.md).

**Theorem.** At every record,

    H_n >= 2n - 1 + r(n-2) >= 2n - 5 + 2 log_2(n+2),        (1)

where r(a) is the smallest nonnegative even R satisfying

    a <= 2^(R/2+2) - R - 4.                                 (2)

The first inequality also holds for H(x) of **any** erodible state x
in the even alternating sector with a positive
[erasure marginal](erasure-marginal-clock.md), with n = |x|.
The second inequality follows by taking logarithms in (2).

The [64-cell window](erasure-window.md) strengthens (1) at every
record n > 5376 to

    H_n >= 2n + 243653 + r(n-1340)
        >= 2n + 243649 + 2 log_2(n-1336).                     (3)

The [canonical lower bounds](erasure-front-counterexample.md) give
T_n >= H_n and p_n >= H_n+n-1 for n >= 5. Thus infinitely many
widths have p_n >= 3n + 243648 + 2 log_2(n-1336). These statements
do not bound gaps between records or provide a subexponential counter.

## The last singleton

Let x=u||(1) have H(x)>H(u). The [driven queue](queue-cycles.md)
of the last singleton, initialized at (1), receives the deletion
bits of u followed by zeros. Write Q_t for its contents at time t.
Then

    G^t(x) = G^t(u) || Q_t.

Since the empty queue remains empty on every input, Q_t is nonempty
until t=H(x), when it empties. This is the use of strict inequality.

For x in the stated even sector, its terminal one forces aligned
good pairs (sector S_0). The preceding cell is odd and at most one by
the Catalan suffix bound, so u=v||(1) with v empty or in S_0. At tick
one the isolated sweep of v is empty or in S_1 and ends in zero.
Thus u deletes, Q_1=(2,0), and the rest of the input consists of pairs
00 or 11 by paired erasure of A(v). At the end of each pair Q remains
in S_1 or empties. For 00 this is closure of G^2. For 11 the result
is G^2((2,0)||Q), since A((2,0)||Q)=(1)||A((1)||Q).
The equality still holds on deletion of the first terminal one,
since stripping it leaves the initial singleton in place.

## How many arrivals can one queue accept?

Start at any nonempty S_1 queue with even head h_0. Feed it paired
bits up to and including the first time it empties. Each 11 pair
adds two to the head. A 00 pair subtracts two, except that when the
head reaches zero we either empty or start over with another even
head h_i >= 2. Indeed the first idle sweep at head two leaves a
leading one. The second sweep either deletes the last singleton
or pulls a new positive head from the next cell. Call each such
nonempty restart a reset and put R equal to the sum of reset heads.
The starting h_0 is excluded.

Partition the run into stages i = 0,...,s, each starting at h_i
and including its final 00, which resets or empties the queue.
Write A_i for the number of input **ones** in the stage and
B_i = sum_(j>=i) A_j. Counting head changes gives duration h_i+2A_i.
In particular the total elapsed time is

    h_0 + 2 B_0 + R.                                        (4)

Just before the final 00 in stage i, the first prime of the queue
has length at least 2+A_i. Indeed an incoming one to a first prime
P(v) produces P(A((1)||v)), one cell longer. An idle sweep before
the final pair acts at head at least three, giving P(A(v)) of the
same length. Both [prime identities](prime-slices.md) leave a final
zero, so the first prime stays intact regardless of the remaining
suffix or any deletion there. The stage starts with first prime
length at least h_i >= 2.

There are at least 2+A_i cells to discharge from this point as
well as the B_(i+1) future arrivals. At most one cell leaves per tick.
Comparing to the two ticks of the final 00 and all remaining stages,

    2 + B_i <= 2 + sum_(j>i) h_j + 2 B_(i+1).

Taking B_(s+1)=0 gives B_s=0 and by iteration

    B_0 <= sum_(1<=j<=s) (2^j-1) h_j
        <= 2^(R/2+2) - R - 4.                               (5)

The last step splits each h_j into h_j/2 twos, which can only
increase the weighted sum since its weights increase with j.
For the last singleton start at time one with h_0=2 and B_0=n-2.
Equations (4) and (5) prove (1).

A finite-horizon form works if the run ends at a pair boundary
with L cells still present and head h. Then stage s is incomplete,
A_s <= L-h_s by first-prime growth, and (4) loses h ticks.
In each earlier comparison the right side increases by L-h.
It follows in particular that

    B_0 <= (2^(s+1)-1) L + sum_(1<=j<=s) (2^j-1) h_j
        <= 2^(R/2) (2L+4) - R - L - 4.                     (6)

## Spending the certified initial time only once

At t=246317 the window theorem gives

    G^t(O_(5376+64j+r)) = U || V^j       (j>=0, 0<=r<64)

with |U|=4100, |V|=64 and head of V equal to 16. Thus a record
above 5376 is a multiple of 64, and its final singleton queue
at t is exactly V. The prefix O_(n-1) has lost 5376-4100+63=1339
cells by then, leaving n-1340 future arrivals. Time t is odd, so
the paired bound starts anew at t. By (4) and (5),

    H_n >= 246317 + 16 + 2(n-1340) + r(n-1340),

as required.

Run `python -m unittest test_clock_lift_records` for direct paired
drives, the positive marginals in small even sectors, all-one
records and the arithmetic from the saved window. The
[integer bounds](clock_lift_records.py) use O(log n) arithmetic operations
on O(log n)-bit integers. They assume the indicated promises.
