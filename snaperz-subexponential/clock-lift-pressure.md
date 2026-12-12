# Mandatory zero bits under arbitrary queue drives

Let P be [singleton insertion](queue-cycles.md) on binary streams.
Set K=10775540 and L=336991. For n>=K put m=n-K+1 and

    T(n) = L + floor((m-1)/64),
    Z(n) = max(141506, 141367 + floor((35/4) log_2 m)).

**Theorem.** For every binary stream a, the first T(n) bits of
P^n(a) include at least Z(n) zeros. This uses only those first
T(n) bits of a. Equivalently, the queue O_n on any drive must
miss at least Z(n) departures by then. Here T(n)<n/16 so the
queue remains nonempty throughout.

Thus for every Catalan word v, including empty,

    H(v || O_n) >= |v| + n + Z(n).                          (1)

The [all-one estimate](clock-lift-growth.md) has a smaller cutoff
and a larger constant for empty v. The uniformity here also gives
a bound for a different clock with **excess** mass.

## Paid steps of the overflow eraser

Use the [overflow notation](overflow-clock.md). For a word y with
excess mass and at least one legal forward step, let h(y) count
the legal steps, C(y) count steps plus drops, and z(y) count
steps with no drop. On finite clocks, 2h=C+z.

For n>=K+2L=11449522 write n-K-2L=66q+r with 0<=r<66 and put

    w = K + 64q + min(r,63).

Then

    z(y || O_n) >= Z(w),
    2 h(y || O_n) >= C(y) + n + Z(w).                        (2)

Indeed 2T(w)<=n-w. The prefix y || O_(n-w) has weighted cost
at least C(y)+n-w by the overflow extension theorem, so supplies
a legal drive for at least T(w) steps. The remaining w singletons
produce at least Z(w) zeros. This proves the first inequality.
For the second apply the weighted extension theorem once more.
An infinite run has infinitely many zeros since it has only
finitely many cells to drop.

For the reverse overflow eraser put B(x)=I(x||1). On a normalized
excess word x, the conjugacy of the two erasers gives

    2 d(B^n x) >= W(x) + n + Z(w).                           (3)

Moreover the reverse clock at B^n x needs at least Z(w) paid
inverse sweeps in addition to
the drops. In detail the number of these sweeps is 2d-W on a
finite run, equal to z at the forward dual. The dual at B^n x
is E(x)||O_n, where E(x) has a legal first step. For arbitrary
excess x one may start at B(x), which is normalized. These
statements strengthen bounds on the **unweighted** and paid
counts. They leave open whether the weighted increment
W(B^n x)-W(x)-n must diverge.

## Counts at the three queue windows

The [uniform window certificate](queue-windows.md) places the
K-th and later iterates of any drive on one of three branches.
At depth t_0 the 64 final queues are empty except for the last
queue V in the chosen orientation. Its head is h_0. Here are
the exact additional counts.

| Branch | t_0 | h_0 | Ones in phase 0 | Fewest zeros |
| --- | ---: | ---: | ---: | ---: |
| 0  | 246317 | 16 | 1276 | 244978 |
| 10 | 142383 | 22 | 814  | 141506 |
| 11 | 336991 | 6  | 1716 | 335212 |

To replay the table keep the whole tile and a count for the
first phase. At each lift add its initial bit. Use zero at a
doubling, the branch choice at a split, and the common outgoing
bit at a constant lift. This is the same orientation as in the
window certificate. Starting with count zero on the empty
input, this gives the fourth column. Passing from one phase to
the next adds one minus the final queue length to the count of
ones by mass conservation. At the stated depths this adds one
at each of the first 63 transitions, proving the last column.

## Continuing the bound

Follow the cycle branch of the given stream from t_0 on, writing
d_s for its period at depth s. The transient of the s-bit stream
under P is at most

    K_s = K + sum_(t_0<=j<s) d_j

by the [lift rule](queue-cycles.md). Take the largest odd t with
K_t<=n, and set u=t-t_0 and d=d_t=64 * 2^J. Then

    64u < m <= sum_(t_0<=s<t+2) d_s <= 2d(u+2).

Thus t<=T(n). Index the singleton queues by insertion number.
Let i>n be the first index with a nonempty queue at t. Such an
index exists within d steps because n is in the periodic part.
This queue stays nonempty through t. Every output from insertion
n+1 through i-1 at horizon t has at least as many ones as its
input, since each corresponding queue has emptied. It suffices
to lower bound zeros in the input of queue i.

Throughout depths t_0 through t the index i lies in the cyclic
part. Its input consists of pairs from t_0+1 through t by
[pairing on every branch](clock-lift-doublings.md). Its head
starts at h_0>=6 and ends at most d. Write I for the number
of idle inputs in these u ticks and R for their reset sum.
The [head rule](clock-lift-records.md) gives u+2<=2I+d.
At the j-th doubling level the head is two and the accumulated
reset sum is at least j-2 by the
[reset-free interval argument](clock-lift-growth.md).
There are at least 34(J-1) ticks before the last such level
if J>=1. Therefore

    2I >= 34(J-1) + (6-2) + (J-2) = 35J-32,

also true at J=0. As in the all-one calculation,
d<=128 * 2^(2I/35) and 2I<=35 * 2^(2I/35), so m<2^(16+4I/35).
Adding the at least 141506 initial zeros proves the theorem.
Apply it to the deletion drive of v to obtain (1).

Run `python clock_lift_pressure.py` for the cyclic bit counts and
`python -m unittest test_clock_lift_pressure` for the three saved
tiles, phase-count formula and integer bounds. The stated bounds
use fixed powers on O(log n)-bit integers after the fixed finite
certificates.
