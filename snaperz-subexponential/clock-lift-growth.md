# A growing additive delay at every width

Put H_n=H(O_n) and m=n-5376. For **every** n>5376,

    H_n >= n + 244978,
    H_n >  n + 244838 + (35/4) log_2 m.                       (1)

At each strict rise H_n>H_(n-1) the stronger estimate is

    H_n > 2n + 243636 + 2 log_2 n + (1/2) log_2 m.             (2)

The [canonical inequalities](erasure-front-counterexample.md) give
T_n>=H_n and p_n>=n-1+H_n here. The delay H_n-n therefore grows
without bound even allowing arbitrarily long plateaus. Infinitely
many widths satisfy (2). The estimates leave the asymptotic upper
bounds and the subexponential counting question open.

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

    64u < m <= sum_(t_0<=s<t+2) d_s <= 2d(u+2).             (3)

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

    h(t) = 16 + u - 2I + R.                                  (4)

## The charge at doublings

At every doubling level s in the visible periodic part, Q has
head two. Indeed the full tile there has only
[shallow primes](clock-lift-doublings.md). At an odd tick these
are P_l=(2)||O_(2l-2)||(0). The cuts defining the queue are
balanced, so it too consists of such primes.

Between two doubling levels, a reset-free Q can only start with
P_1 as first prime and must end with P_l for l>1. To see this,
head two at both ends means equal positive numbers b of incoming
ones and idle ticks. Write the first prime as P(v), in the
[wrapped-word notation](prime-slices.md). An arrival updates
v to A((1)||v), and an idle tick to A(v), since each idle pair
without a reset starts at head >=4. Thus v starts as O_(2l-1)
for some l and ends as O_k for k=2l-1+b. In reverse,

    A^(-j) O_k = (j+1) || O_(k-1-j) || 0^j      (0<=j<k).

For 1<=j<=b the inverse head exceeds one. Thus the last b actions
are all idle, and all b arrivals come first. The core after b
consecutive arrivals starts with b+1 followed by b zeros, by the
first gate. The displayed inverse formula is compatible with this
only at k-1-b=0, or l=1. The final first prime is strictly longer.

Consequently any two consecutive intervals between doubling levels
contain a reset. Up to and including the j-th doubling level after
the window, Q has accumulated reset sum at least

    2 floor((j-1)/2) >= j-2.                                (5)

## All widths

Here take i>n, so both boundary markers of Q are in the periodic
part throughout. If J>=1, the [doubling gap](clock-lift-doublings.md)
makes the J-th doubling level at least 34(J-1) ticks past t_0.
Apply (4) up to this level, using h=2 and (5). As idle count can
only grow,

    2I >= 34(J-1) + 14 + (J-2) = 35J-22.

This remains true for J=0. Thus d<=128 * 2^(2I/35). Also
2I<=35 * 2^(2I/35) by x<=2^x for nonnegative x. From h(t)<=d
and (4), u+2<=2I+d. Equation (3) now gives

    m <= 2 * 128 * (35+128) * 2^(4I/35) < 2^(16+4I/35).

Finally

    H_n >= n+t-D_n(t) >= n+t-D_(i-1)(t) = n+244978+I,

which proves (1).

## Records

Take i=n and use the same t as above.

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
By (5), R_j<=R-j+2. Therefore

    m <= sum_(j=0)^J 16 d_j^2 * 2^(R_j/2)
      <= 2^17 * 2^(R/2) * sum_(j=0)^J 2^(3j/2)
       < 2^18 * 2^(R/2+3J/2)
      <= 2^(21+2R).

Here J<=R+2 again by (5), also valid at J=0. Thus
R>(log_2 m-21)/2. There are at least n-1340-u>=n/2 more
arrivals after t. By the completed queue bound, these cost at
least 2 log_2 n-6 in additional reset sum. The exact starting
cost from the window gives

    H_n = 2n + 243653 + total reset sum after t_0.

This proves (2). The two reset sums concern disjoint intervals.

[Integer bounds](clock_lift_growth.py) use constant powers and
O(log n) arithmetic operations on O(log n)-bit integers. They do
not compute K_t, locate a surviving label or detect a record.
Run `python -m unittest test_clock_lift_growth test_clock_lift_records
test_clock_lift_doublings` for arithmetic and structural checks.
