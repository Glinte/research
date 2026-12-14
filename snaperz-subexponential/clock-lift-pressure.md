# Mandatory zero bits under arbitrary queue drives

Let P be [singleton insertion](queue-cycles.md) on binary streams.
Set K=10775540 and L=336991. For n>=K put m=n−K+1. Define

    j(c) = floor((c+34)/54),      d(c) = 64 * 2^(j(c)),
    W(c) = d(c) (2c+j(c)+7).

Take B to be the least integer c≥0 with m≤W(c). Use the bounds

    Z(n) = 141506+B,
    T(n) = L + floor((m−1)/64),
    S(n) = L                                      if B=0,
           L + max(0, 2c+d(c)−194629), c=B−1      otherwise.

**Theorem.** For every binary stream a, the first S(n) bits of
P^n(a) include at least Z(n) zeros. This uses only those first
S(n) bits of a. Equivalently, the queue O_n on any drive must
miss at least Z(n) departures by then. Here

    S(n) ≤ T(n) < n/16,      S(n) = O(n/log n),
    Z(n) = 54 log₂ n − 54 log₂ log₂ n + O(1).

The original linear horizon T(n) remains convenient for overflow
below. The earlier bound Z(n) ≥ 141367 + floor((35/4) log₂ m)
also follows, since W(B)<2^(16+B/17) by the same estimate as
in the [all-one calculation](clock-lift-growth.md).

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

Let z count zeros in the first H bits of P^n(a) at any H≥L.
Write b=z−141506, which is nonnegative by the table. We prove
the following alternative.

    m ≤ W(b)     or     H−L ≤ 2b+d(b)−194630.                  (4)

Follow the eventual cycle branch of the given stream a at each
depth. Write k_t for the actual number of applications of P to
reach this cycle at depth t, and d_t for its period. In the
window of the selected branch, write z_0 for the entry in the
last column of the table. Take t maximal with t_0≤t≤H and
k_t≤n. In particular k_(t_0)≤K.

Index the singleton queues by insertion number. Let i>n be the
first index with a nonempty queue at t. Such an index occurs
within d_t steps since the total width over the cycle is d_t.
Write w for the input to queue i. Every queue from n+1 through
i−1 ends empty, so each output through t has one more one than
its input. Hence the number of zeros in w through t is at most z.
The distinguished queue i survives throughout. At t_0 it holds
the window tile V of head h_0. Its input from then on is paired,
apart from a possible final unmatched digit.

Let I count the zeros of w from t_0+1 through t. Then
I≤b−(z_0−141506). Write d=d_t=64 * 2^J. If J≥1, the first
doubling level after the window has head two at this queue, and
so requires at least h_0−2 idle inputs. Between each two such
levels there are at least 54 idles by the
[reset and pairing bound](clock-lift-growth.md#the-charge-at-doublings).
Thus

    b ≥ (z_0−141506) + h_0−2 + 54(J−1) ≥ 54J−34.

The last inequality uses all three lines of the table. This gives
J≤j(b), also true at J=0.

If t<H, apply the [prefix synchronization argument](clock-lift-growth.md#synchronization-from-a-surviving-queue),
starting at insertion K with the first t_0 bits already matched.
After matching t_0+r bits, the head at phase w is at least h_0+r−2I.
Use at most 2I single increments, then double the matched excess
r−2I+h_0−2 until reaching the horizon. At r=t−t_0 that excess
is at most d−2. Thus k_t≤K+d(2I+log₂ d). The next depth takes
at most one additional lap, giving

    n < k_(t+1) ≤ K + d (2I+log₂ d+1) ≤ K+W(b).

This proves the first alternative of (4). If t=H instead, use
h_0+H−t_0−2I≤d. The three values of

    (L−t_0) + h_0 + 2(z_0−141506)

are all at least 194630. This gives the second alternative.

For H=S(n) and B>0, the choice c=B−1 makes both alternatives
impossible if b≤c. When B=0 the table suffices. For c<74 the
shorter horizon is just L. For c≥74 we have d(c)≥256 and

    (m−1)/64 ≥ W(c)/64 ≥ 2c+d(c),

so S(n)≤T(n) as claimed. The asymptotic estimates follow from
W(c) being of order (c+1) 2^(c/54), together with
W(B−1)<m≤W(B) when B>0. Applying the theorem to the deletion
drive of v proves (1).

Run `python clock_lift_pressure.py` for the cyclic bit counts and
`python -m unittest test_clock_lift_pressure` for the three saved
tiles, phase-count formula, integer thresholds and both horizons.
The [integer routines](clock_lift_pressure.py) invert W by binary
search on O(log n)-bit integers.
