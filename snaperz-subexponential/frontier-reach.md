# An inverse support window with an autonomous middle

Let r be the one-based rightmost occupied position, with r(empty)=0.
Take x in C_n and write its first positive run as (a,u) with m=|u|.
Put W=a+m, e=n-W. For I the inverse sweep,

    sum((I^(n-a+j) x)[:j]) <= e+j,          0 <= j < W.          (1)

Consequently the first time r reaches at least h is at most n-a+h-1
for every 1 <= h <= W. No assumption on orbit membership is needed.

For x=(a,u,0,...,0) with a>=2 the exact first extension time to m+2
is independent of a. Its upper bound

    2m+1+sum(u_i-1) = m+1+sum(u_i)                           (2)

is sharp. It suffices that every suffix of j positive cells of u has
mass strictly below 2j. The family includes u=1^m.

[The implementation](frontier_reach.py) constructs a full window of
n+m rightmost positions in O(n^2) coordinate operations and O(n)
space, with entries of O(log(n+1)) bits. The middle of this window is
the autonomous history of a smaller word. These are local first-hit
statements. They give no bound on the number of such windows in a
period or on hitting levels above W.

## 1. Head and run

The [head/run decomposition](reflection-order.md) gives, for n>=2,

    I^m x = (W,0,z),       |z|=n-2,   mass(z)=e,
    x = (a, J^m(0,z)),     D x = (m+1, J^(a-1)(0,z*)),
    J(b) = A(b+e_0),       z* = A D z.                        (3)

Here e_0 is a unit at the first site, D is the
[particle retiming involution](family-reversal.md), and z satisfies
all suffix-capacity bounds. J increases the run by one in the stated
range. More precisely, for 0<=s<W,

    A^s(W,0,z) = (W-s, J^s(0,z))

has a positive run of length s+1. The same holds for z*. Width one
has the single state (1) and satisfies (1) immediately.

For one-based mass rank i write p_i for its zero-based position.
Retiming gives

    p_i(I^t x) = p_i(A^(t-i+1) D x)                         (4)

for all integer t. Take t=n-a+j=m+e+j and i=e+j+1. The word
A^m D x has a positive run of length W. Its sites j through W-1
hold at least W-j units, so its first j sites hold at most e+j.
Thus p_i>=j, proving (1).

## 2. A central segment that evolves freely

If e>0 then

    p_(W+i)(I^(m+t) x) = 2 + p_i(I^t z),
        1 <= i <= e,   0 <= t <= i.                         (5)

The [inverse position rule](family-reversal.md) updates a rank using
only its old position, the preceding rank, the ranks to its right,
and the fixed right boundary. At time m the first particle of z lies
at least two sites to the right of rank W. Its first update is that
of a free first particle. All e ranks therefore agree after one tick.
Each additional tick can discard at most the first remaining rank of
agreement. The fixed right boundary has the same physical position
in the two computations. This gives (5) with the endpoint t=i
included.

In particular, for L_s(v)=1+r(J^s(0,v)), the exact word is

    r(I^t x) = L_(m-t)(z)            for 0 <= t < m,
               2+r(I^(t-m) z)       for m <= t <= m+e if e>0,
               1                     for t=m if e=0,
               L_(t-m-e)(z*)         for m+e < t <= m+n-1.  (6)

The first part follows from (3) and the middle from (5). For the
last part use (4) at rank n. Writing t=m+e+s gives

    A^(t-n+1) D x = A^s(W,0,z*),    1 <= s <= W-1.

In particular, replacing z by z* reverses the word at times
0,...,2m+e, because (4) on z reverses the middle including both ends.

## 3. Changing the head

Let x=(a,u,0,...,0) with a>=2. Up to the m-th inverse sweep, each
step shortens the initial run, increases its head by one and releases
the excess of its last cell beyond the new zero. In formulas, if the
suffix after the first zero was v and the final run cell had b units,
the new suffix is

    (b-1) || I(v).                                           (7)

This follows by applying the inverse gates right to left. Thus z is
built from the entries u_i-1 in reverse order by (7), starting at
0^(a+e-2).

Increasing a appends inert zeros to z. Every inverse and forward
gate preserves the suffix-capacity bounds, including the bound one
at the original final site. The additional zeros are inert under A
and I, and also under D by its particle formula. The same holds
through the first m injections in either flank, since they are
parts of actual width-n states in (3). Formula (6) therefore gives
identical samples through time 2m+e for all a>=2. At time 2m+e+1,
(1) guarantees reach at least m+2 for every such a. This proves
head independence of the first extension and (2).

To see sharpness, put d_i=u_i-1. Suppose every nonempty suffix of
d has mass strictly less than its width. During (7), after inserting
j cells the nonzero part fits in the first j-1 places and satisfies
the suffix-capacity bounds within that shorter width. Indeed the
new head uses the stated inequality for total mass and the rest
follows by invariance under I. Hence there is no extension in the
first m steps. For m>0 the suffix z is supported and parked within
width m-1. So are I^t z and z*. This protects the middle of (6).

For the second flank, undo (7) on z* by removing its first entry
and applying A to the remainder, m times. At each step the remainder
is parked in one fewer place until it is zero. The result is a list
of m excesses with the same strict suffix bounds, since each suffix
sum is exactly the mass before its removal. Thus z* is also obtained
by (7) from a contiguous run of the stated kind. Its first m sweeps
protect the other flank by reversal. This proves equality in (2).
For m=0 the extension takes one tick.

The strict inequality is sufficient only. For example u=(3,3,1,1)
has total mass 8 and still needs 13 ticks.

## Replay

Run `python -m unittest test_frontier_reach`. The tests compare the
entire window and (1) with literal inverse sweeps at every Catalan
state through width nine. They check all positive compositions with
head at least two through mass twelve, including every strict suffix
case and head independence.
