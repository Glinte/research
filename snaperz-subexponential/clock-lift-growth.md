# A growing additive delay at every width

Put H_n=H(O_n) and m=n-5376. For **every** n>5376,

    H_n >= n + 244978,
    H_n >  n + 244838 + (35/4) log_2 m.                       (1)

At each strict rise H_n>H_(n-1) the stronger estimate is

    H_n > 2n + 243636 + 2 log_2 n + (1/2) log_2 m.             (2)

An improved estimate uses the synchronization of a surviving queue.
For n>5376 set

    B = H_n−n−244978,     j(B) = floor((B+20)/34).

Then

    m < 64 * 2^(j(B)) * (2B+j(B)+7).                         (3)

In particular H_n ≥ n + 34 log₂ n − 34 log₂ log₂ n − O(1).
At every strict rise one also has

    H_n > 2n + 243628 + 2 log₂ n + log₂ m.                    (4)

The [canonical inequalities](erasure-front-counterexample.md) give
T_n>=H_n and p_n>=n-1+H_n here. The delay H_n-n therefore grows
without bound even allowing arbitrarily long plateaus. Infinitely
many widths satisfy (2). The estimates leave the asymptotic upper
bounds and the subexponential counting question open.

## Synchronization from a surviving queue

Consider the [driven map](queue-cycles.md) Q_x on t-bit words for a
nonempty tile x of length L. Fix a d-cycle and a drive w on it whose
queue is still nonempty after t bits. Write I for the number of zeros
in w. Every word converging to this cycle is already cyclic after at
most

    d (2I+2+ceil(log₂(dL)))                                   (5)

applications of Q_x. A [constructor](clock_lift_growth.py) gives a
possibly shorter schedule of prefix lengths under a succession of
whole laps.

Indeed, align the starting word with its eventual phase, so the two
trajectories agree after sufficiently many steps. Suppose they already
agree on the first r bits. They then agree on these bits at all later
steps. If r<t, after d more applications they agree through r+1. The
map on that next bit over the lap must either be constant or already
have matching inputs, since a permutation on two distinct inputs would
keep them distinct forever.

Within those d applications one expected input is w. On that step
both queues after r bits are identical, with head h_r. When h_r≥3
their next h_r−2 outputs, truncated at the horizon, agree regardless of how
the remaining inputs differ. Indeed until those outputs are made the
head at the start of each tick is at least three. By the
[first-prime identities](prime-slices.md) the first prime then
stays intact, ends with a zero and sends nothing to the rest of the
queue under either input. Thus the guaranteed prefix increment per
lap before truncation is at least max(1,h_r−2).

An arrival increases the head by one and an idle tick decreases it by
at most one while the queue survives. Thus h_r ≥ 1+r−2I. The total
queue width over a cycle is dL, so t ≤ 2I+dL−1. Use single increments
until r reaches 2I+2 or the end. Thereafter r−2I−1 at least doubles
on each untruncated lap. This proves (5).

## A surviving singleton just beyond a given width

Let d_t be the minimal [bulk period](erasure-bulk.md) at tick t.
From t_0=246317 on, define

    K_t = 5376 + sum_(t_0<=s<t) d_s.

By the [64-cell window](erasure-window.md), d_(t_0)=64 and all
widths from K_(t_0) onward are in the periodic part of the deletion
record. At a single tick the periodic part can start at most one
old period later. Thus all widths >=K_t are in it at t.

Given n, take the largest **odd** t>=t_0 for which K_t<=n-1 and put

    u=t-t_0,    d=d_t=64 * 2^J.

Since the periods never shrink, and at most one doubling can occur
in these last two ticks,

    64u < m <= sum_(t_0<=s<t+2) d_s <= 2d(u+2).             (6)

The eroder from O_n is still nonempty. At t_0 it has at least
4100+64 floor(m/64) cells, and it has lost at most u more.

Write D_i(s) for the number of deletions through tick s from O_i.
The i-th singleton queue is the suffix of G^s(O_i) after the
retained prefix G^s(O_(i-1)). Empty queues stay empty. Take the
first i>n with its queue Q still nonempty at t. Such an i occurs
within a period, since the total width across one period of queues
is d. Hence, at every s from t_0 through t, Q is nonempty and has
length at most d_s. The index i is a multiple of 64, since only
these queues survive in the periodic part at t_0. In particular
the inputs from tick t_0+1 onward are paired, by erasure of O_(i-1).
When n is itself a record we may instead take i=n. In this case
n=5376+64j for j>=1 and at t the queue survives by the strict
rise.

With the first choice, G^t(O_n)=G^t(O_(i-1)) since all intervening
queues have emptied. Thus D_n(t)<=D_(i-1)(t). The window gives for
either choice

    Q(t_0)=V,    head(V)=16,    D_(i-1)(t_0)=1339.

Let I count idle ticks and R count the sum of reset heads of Q
in the following u ticks. The [queue head rule](clock-lift-records.md)
gives

    h(t) = 16 + u - 2I + R.                                  (7)

## The charge at doublings

At every doubling level s in the visible periodic part, Q has
head two. Indeed the full tile there has only
[shallow primes](clock-lift-doublings.md). At an odd tick these
are P_l=(2)||O_(2l-2)||(0). The cuts defining the queue are
balanced, so it too consists of such primes.

At consecutive doubling levels in this range the
[gap theorem](height-window.md) gives at least 64 intervening ticks,
counting the tick of the first doubling. The queue survives the
whole interval. By the [last reset constraint](mass-kernel-carrier.md#the-last-reset-between-saturations)
there is at least one reset. Indeed without one the arrivals would
come first and occupy half the interval. At the old cut these
arrivals are the output of an arbitrarily wide shallow tile by
periodic repetition. Its initial run has
[length at most twelve](height-runs.md).

Consequently each complete interval costs at least two in reset sum.
It costs at least (64+2)/2 idle ticks by the equal endpoint heads,
and this idle count is even by pairing, hence at least 34. Before
the first doubling Q has gone from head 16 to head two and has used
at least 14 idle ticks. Thus through the j-th doubling level after
the window, for j≥1,

    R ≥ 2(j−1),       I ≥ 14+34(j−1).                         (8)

## All widths

Here we use the actual first cyclic width k_t at each depth. Choose
T maximal with t_0≤T≤H_n and k_T≤n. This is possible by the window
and its positive residual width. At T take i>n minimal with a live
queue, exactly as above. Write d=d_T=64 * 2^J. Both i−1 and i are
in the periodic part at every depth from t_0 through T. Let I count
the idle ticks on this queue after t_0 through T, including any
incomplete pair. Then

    H_n ≥ n+T−D_n(T) ≥ n+T−D_(i−1)(T) = n+244978+I.

In particular B≥I≥0. All the complete intervals in (8) are still
available, so J≤j(B), including the case J=0.

Start the synchronization argument at width 5376 with t_0 bits
already matched, by the window. Indeed the projection to those bits
is already cyclic there. The distinguished drive is the word emitted
by O_(i−1) through T, on the eventual d-cycle. After matching t_0+r
bits, the head at its phase is at least 16+r−2I. At r=T−t_0 the
head is at most d, so T−t_0≤2I+d−16. Use at most 2I single
increments and then double the matched excess r−2I+14 until the
horizon is reached. This gives

    k_T ≤ 5376 + d (2I+log₂ d).

If T<H_n, maximality gives n<k_(T+1)≤k_T+d. If T=H_n, the bound
on T−t_0 gives n≤1323+d+I. In either case

    m < d (2I+log₂ d+1),

proving (3). If B<34 log₂ m, taking logarithms in (3) gives
log₂ m ≤ B/34 + log₂ log₂ m + O(1). The asymptotic bound follows
in both cases.

For comparison the old estimate (1) follows directly. We have
j(B)≤1+B/34 and 2B+j(B)+7 ≤ 77 * 2^(B/34) by x≤2^x for x≥0.
Then m<2^(16+B/17), sufficient for (1).

## Records

Take i=n and use the odd t from (6).

Partition the u ticks into intervals starting at odd times at
each period d_j=64 * 2^j, 0<=j<=J. Include the pair which doubles
the period in the earlier interval. The last interval may be empty.
Write R_j for the reset sum within interval j, and u_j for its
duration. Its starting head is at most d_j and its ending length
is at most 2d_j. The finite-horizon capacity inequality (6) in
[the reset bound](clock-lift-records.md) gives for its arrivals A_j

    A_j <= 2^(R_j/2) (4d_j+4) - R_j,
    u_j <= d_j + 2 A_j + R_j <= 10 d_j * 2^(R_j/2).

Each pair in this interval contributes at most 3d_j to the
period sum, with one extra pair for the final failed bound.
By (8), R_j≤R−2j+2. Therefore

    m <= sum_(j=0)^J 16 d_j^2 * 2^(R_j/2)
      <= 2^17 * 2^(R/2) * sum_(j=0)^J 2^j
       < 2^18 * 2^(R/2+J)
      <= 2^(19+R).

Here J≤R/2+1 again by (8), also valid at J=0. Thus
R>log₂ m−19, which with R≥0 also gives R>(log₂ m−21)/2.
There are at least n-1340-u>=n/2 more arrivals after t.
By the completed queue bound, these cost at
least 2 log_2 n-6 in additional reset sum. The exact starting
cost from the window gives

    H_n = 2n + 243653 + total reset sum after t_0.

This proves (2) and (4). The two reset sums concern disjoint intervals.

[Integer bounds](clock_lift_growth.py) use binary search and
O(log n) arithmetic operations on O(log n)-bit integers. They do
not compute K_t, locate a surviving label or detect a record.
Run `python -m unittest test_clock_lift_growth test_clock_lift_records
test_clock_lift_doublings` for arithmetic and structural checks.
