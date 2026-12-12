# Exponentially many candidates for the opposite reflection-fixed state

For n>=64r, r>=1, there are 2^r distinct Catalan states M at the
centers of terminal-free intervals. They all satisfy

    F M = M,      first terminal in either direction at distance n+r-1,

where F is the [contact reflection](reflection-bridge.md). Every
candidate is erodible, in both root colors and in the
[sixteen-zero suspension](section-prefix-recognizer.md). At even n
all are in the alternating sector.

Over the entire closed interval between the two terminal visits,
their first floor(n/4) cells are identical at every time. This
common history equals a segment of a packed-root trajectory at
width n-2r. For any 1<=h<=r a subfamily of size at least 2^(r-2h)
also agrees on all of the last h cells at every time. In particular
one can take r=floor(n/64) and h=floor(r/4) for large n.

At most one of the candidates can be on the actual root cycle.
Indeed that cycle already has a reflection-fixed root and can have
only one other reflection-fixed state. The root reaches a terminal
in n-1 steps. More generally, each ordinary cycle contains at most
two of the candidates since F reverses the action. Thus this
construction supplies exponentially many distinct reversible cycles
inside the stated promises.

These are restrictions on selecting the opposite endpoint. They
give no period lower bound for the canonical root. The common
history makes a finite-interval statement, even though its length
and both observed widths are linear in n. It does not assert
agreement of infinite histories or inclusion of a canonical candidate
in any of the classes.

## 1. Place independent choices of schedule packets

Use the [peak notation](cut-time-peaks.md). Set

    d=floor(2n/3),      m=d+10r,     s=2r,     H=n-s.

Construct an n-entry schedule q, initially all zero. In each ten-cell
window beginning at d+10i for i=0,...,r-1 put a single entry 2.
Use either the first four or the next four locations in the window
according to an arbitrary input bit. In the chosen four there is a
unique valid location.

Indeed append the schedule in order by U((),q). Every zero appends
one physical singleton. On the first two deletion bits of the
already constructed prefix this performs the four-cycle
00,10,01,11 by [single-cell insertion](cut-time-sparse.md).
A wait of two is valid exactly when the bits before appending are
11. This proves existence and uniqueness, including at the first
window. Each 2 has two subsequent zeros in its own window, so the
nonempty Catalan packets are all 20.

Every positive entry is at an odd zero-based index. Inductively,
the prefix just after a positive wait is of even width in the
aligned sector. This holds initially for the empty word with the
obvious convention. Appending an even number of ones preserves
this sector. A further single one would then remain terminal
after a sweep, since the even prefix sweeps to the staggered sector
and ends in zero. Thus a positive wait requires an odd number of
intervening singletons. Its own append reaches even width, and
two sweeps restore the aligned sector.

By [packet factorization](cut-time-peaks.md#6-direct-tests-for-terminal-gaps)
each packet sees rho at an odd phase. It fixes 20. Hence
rho(q)=q, and applying K to q replaces every 20 by 11 since K
applies one inverse sweep per preceding cell and the packet starts
at an odd index. In the following equations a power denotes
ordinary physical evolution.

    P = Gamma(q) = (H,0) || K(q[:-2]),
    M = I^r P,            Y = U((),q) = A^(n-1) P.

Thus P consists of a large head and r isolated pairs of ones
beginning two cells later than the packet starts. All P have the
same occupancy histogram. At even n, P is in the staggered sector.
Its first seventeen coordinates are (H,0^16), proving the section
and color promises. It is erodible since Y is constructed by
append-one and sweep. All these orbit promises pass to M.

The reflection rule for peaks gives A^s F P=P and therefore
F M=M. The [exact gap](cut-time-peaks.md#6-direct-tests-for-terminal-gaps)
from F Y to Y has length 2n+s-2. Its midpoint is M. All chosen
schedules and peaks are distinct, and the same power takes the
peaks to their centers.

## 2. Left histories

Align time zero at P and compare with time zero at the root R_H
of width H. The full time range of interest is

    -(n+s-1) <= time <= n-1.

In either direction an updated cell depends on at most one more
cell to the right. This is immediate from the forward scan. In
the inverse scan the left output of a gate preserves positivity
of the left input. Its result there depends on the right operand
only through positivity, so dependence on the right still extends
at most one cell.

For nonnegative times through H-1 use the [prime ramp](cut-time-peaks.md#1-a-schedule-for-a-right-prime).
Since the first d schedule entries vanish, the first d coordinates
agree with the root ramp. After H-1, at most s additional sweeps
are needed. The first floor(n/4) cells still agree since
d-s>=floor(n/4).

In the inverse direction through d sweeps, the part left of the
packets is just the inverse packed-root ramp. Its support reaches
at most site d, and the packets evolve separately behind a separating
zero. Indeed each is either 11 or 20 and has an inert gate into
the next zero. Thus the first d cells still agree. The remaining
n+s-1-d sweeps can lose at most that many common cells, and
2d-n-s+1>=floor(n/4). This proves the claimed left history.

## 3. Right histories

Through forward time H-1 the last h coordinates are common by
the same ramp formula. Until the ramp has consumed m entries the
packets lie no farther than site m. After that all packet-dependent
entries are confined to the first m+1 cells. For the last s
forward sweeps, reason backwards from Y. It has at least n-m
trailing ones. A suffix of length h in an inverse sweep needs only
the previous h+1 rightmost cells, and n-m>=s+h.

For the negative times use a [drain](frontier-retention.md).
One inverse step gives

    (1,H-1) || I K(q[:-2]).

Track the distinguished positive value H-1, with left word x
initially (1). The right residual has drain code

    K^(-1) D I K(q[:-2]) = rho(q[:-2]) = q[:-2].

For every code entry a, perform a holds then an advance. A hold
increases the distinguished value by one and acts by I on x.
An advance moves the distinguished value one cell to the right,
decreases it by one and acts by B(x)=I(x || 1) on the left word.

To check these assertions, the hold action takes a unit from the
right residual. No unit passes into x since at every hold x ends
in zero. In fact x tracks E of the prefix built by U. An advance
effects the append since E(u || 1)=B(E u). A hold effects one
forward sweep by reversal, and its incoming x has terminal equal
to the outgoing terminal of that sweep, zero by validity. At an
advance the next cell is empty and receives all but one unit.
There is enough mass since the first m entries finish before the
distinguished value can fall below H-1-m>=2. All subsequent
actions are advances ending at distinguished value one.

In the first m entries at least n-m-2 untouched zeros remain
on the right. Initially they are appended to a parked residual.
Each hold or advance preserves parking to their left and their
boundary stays inert. At inverse time 1+s+m the physical state is

    x || (n-m-1) || 0^(n-m-2),       |x|=m+1.

Only the last h entries of x are needed to follow the final h
sites throughout the remaining advances. Indeed the last h entries
of B(x) depend only on the last h entries of x. The stored entries
are a parked suffix and have at most Catalan(h+1)<=4^h choices.
Taking a largest class proves the two-sided result.

The [constructor](cut_time_centers.py) uses O(n²) coordinate work
for a chosen schedule and center. Its optional largest-class helper
enumerates the choices for small tests. Run
`python -m unittest test_cut_time_centers` to check the full
trajectories and physical reflection at odd and even widths.
