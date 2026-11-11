# Complete exchange dynamics through four cells

Every positive-head word of width at most four has exact exchange
membership, phase, primitive period, arbitrary-time endpoint, cumulative
input-head sum and terminal-one count in polynomial work in binary mass
and time. Construction uses at most nine exchange evaluations, at most
81 local gates. No mass-sized cycle is constructed.

At width four and mass M the only cycles that can be long are:

* one embedded two-cell sweep, of period M-1, for M>=2;
* one cyclic counter, of period 4M-14, for M>=4.

Every other primitive period is in {1,2,3,4,6,8,9}. Colliding period
values refer to distinct cycles and must be added in a census.
The counter's accumulated input-head sum is M^2-12. This is an exact
branch-changing arithmetic block, rather than a repeat with one fixed
gate itinerary.

Here E(a,z)=J^a(0,z), J=A L. An E step is **not** one ordinary sweep:
its input-head sum counts its injection operations. Terminal observations
in this note are at E-input states. Neither this sum nor this observation
is identified with a physical pulse count without an additional reduction.
Width is fixed; this result does not solve the growing-width canonical
problem. The [general exchange embedding](exchange-sweep-embedding.md)
still applies at larger widths.

Implementation: [four_cell_exchange.py](four_cell_exchange.py).

## 1. An exact local table

For x=(a,b,c,d), let (C,D)=A_2(c,d). Saturated injection gives

    E(1,b,c,d) = (b+1,0,C,D),
    E(2,b,c,d) = (b+1,C+1,0,D),
    E(a,b,c,d) = (b+1,C+1,D+1,a-3),    a>=3.             (1)

The pair used here is

    (C,D)=(0,d) if c=0;
         =(d+1,0) if c=1;
         =(c-1,d+1) if c>=2.

The tail's first sweep matters: replacing C,D by c,d would give a
wrong map. Equation (1) follows by explicitly performing at most three
injections; subsequent ones increment only the final cell.

## 2. All cycles that meet head one

The family (1,0,c,d) is invariant and E acts there as A_2 on (c,d).
The c=0 state is fixed. If c>=1, all M-1 states form one pair cycle,
with canonical address d modulo M-1.

For a state (1,b,c,d) with b>=1, its first return to head one takes
exactly two E steps. In the three remaining coordinates it is

    Q=E_3 P^2,                                         (2)

where P sweeps only the last two coordinates. Indeed the first step
is (b+1,0,A_2(c,d)); the second gives E_3(b,A_2^2(c,d)) in the tail.
The intermediate head b+1 is greater than one. The positive-head
domain of Q has the following disjoint, exhaustive invariant pieces.

### A three-coordinate rotation

If b>=2,c>=3, put u=(b-2,c-3,d). Then Q rotates u left. Its least
period is one or three; the corresponding E_4 period is twice that.
The shifted mass is M-6.

### A boundary of period at most four

The remaining boundary is c=0 or b=1. The state (1,0,d) is Q-fixed.
Every other such orbit meets (b,0,d) with b>=2, and

    Q(b,0,d)=(1,d+1,b-2).

For d>=2, two Q steps swap b and d. For d=0,b>=3, two Q steps give
(b-1,0,1), and two further steps return. The d=1 states are the other
half of these same four-cycles. The exceptional (b,d)=(2,0) has Q
period two. This proves the claimed bound without traversing a
mass-sized list.

### One long counter

The last piece is b>=2,c in {1,2}. It has a section

    X_b=(1,b,1,d),       b+d=M-2,       2<=b<=M-2.

For d>=1, its exact E path is

    (1,b,1,d)
    (b+1,0,d+1,0)
    (1,d+1,2,b-2)
    (d+2,0,1,b-1)
    (1,b+1,1,d-1).                                      (3)

For d=0 its path is only

    (1,M-2,1,0) -> (M-1,0,1,0) -> (1,2,1,M-4).         (4)

There are L=M-3 section states. The parameter b increases by one
until wrapping to two. Every nonwrap return takes four E steps, and
the wrap takes two. The intermediate states in (3)--(4) are outside
this section, so these are first returns. Therefore the whole piece
is one primitive cycle of length 4(L-1)+2=4M-14.

Its canonical phase zero is X_2. The phase of X_b is 4(b-2). The
other head-one states (1,b,2,d) have phase 4d+2. Equation (3) supplies
every intermediate state directly.

## 3. All cycles that avoid head one

Two rotation chambers are invariant under E:

| Conditions | Shifted word, rotated left | Shifted mass |
| --- | --- | ---: |
| a>=3,b>=2,c>=2 | (a-3,b-2,c-2,d) | M-7 |
| a>=3,b>=2,c=1 | (a-3,b-2,d) | M-6 |

Their periods divide four and three, respectively. Any state outside
these chambers with a>=3 reaches head one or head two within two E
steps: b<=1 gives that immediately; otherwise c=0 gives second
coordinate one and then head two.

At head two, b=0 leads to head one. All b>=1 states are covered by
the following sections and their intermediate states, obtained from
(1):

| Section | First return | Number of E steps |
| --- | --- | ---: |
| (2,1,0,d) | fixed | 1 |
| (2,b,1,d), b>=1 | fixed | 3 |
| (2,1,c,d), c>=2 | swap (c-2,d) | 3 |
| (2,b,c,d), b,c>=2 | rotate (b-2,c-2,d) right | 3 |

For the third row the intermediate states are (2,c,0,d+1) and
(c+1,1,0,d+1). For the fourth they are
(b+1,c,0,d+1) and (c+1,1,d+2,b-2). Neither path revisits its section
before the third step. For the second row, the intermediate states
have third coordinate zero or a head greater than two, so its return
is also first. A head-two state with b>=2,c=0 enters the second or
third row after two steps. These cases exhaust all head-two states.

The associated periods are one, three, three or six, and three or nine.
All sections are periodic, and E is a permutation, so their preceding
states belong to the same cycles; there are no transient entrances.
This completes the all-mass classification and proves the constructor's
nine-step bound.

At widths one and two, E is respectively the identity and the swap
of (a-1,b). At width three the chamber a>=2,b>=1 rotates (a-2,b-1,c).
The a=1,b=0 state is fixed; every other boundary cycle visits (a,0,c),
a>=2, and its two-step return swaps (a-2,c). Thus every width-three
period divides three or four. The same bounded constructor covers them.

## 4. Complete period census

Let N_r(S;d) count nonnegative r-coordinate necklaces of mass S and
primitive rotation period d. It is zero if S<0, d does not divide r,
or r/d does not divide S. Otherwise it is obtained in increasing d by

    d N_r(S;d) = binom(S/(r/d)+d-1,d-1)
                   - sum_(e|d,e<d) e N_r(S;e).          (5)

Only r=3,4 occurs, so this takes a constant number of binary arithmetic
operations. Add the following disjoint contributions to the E_4 census:

| Domain | Period and number of cycles |
| --- | --- |
| head-one, second zero | one fixed; one period M-1 if M>=2 |
| Q boundary | one period 2 if M>=2; one period 4 if odd M>=3; floor((M-2)/2) period-8 cycles if M>=2 |
| Q counter | one period 4M-14 if M>=4 |
| Q rotation | N_3(M-6;d) cycles of period 2d |
| four-coordinate chamber | N_4(M-7;d) cycles of period d |
| three-coordinate chamber | N_3(M-6;d) cycles of period d |
| (2,1,0,d) | one fixed if M>=3 |
| head-two, third one | M-3 period-3 cycles if M>=4 |
| head-two swap | one period 3 if odd M>=5; floor((M-4)/2) period-6 cycles if M>=5 |
| head-two rotation | N_3(M-6;d) cycles of period 3d |

The census counts all binom(M+2,3) positive-head states when weighted
by their periods. It remains valid when different rows have the same
numeric period. The implementation also supplies the simpler censuses
at widths one through three.

## 5. Exact additive observations and clock inversion

In the counter, each nonwrap macro has input heads

    1, b+1, 1, d+2,

whose sum is M+3. The wrap has heads 1,M-1, whose sum is M. Therefore
the exchange clock per complete cycle is

    (M-4)(M+3)+M = M^2-12.                              (6)

For a phase t=4j+r inside one lap, its cumulative head sum is

    j(M+3) + (0,1,b+2,b+3)_r,       b=j+2.             (7)

Only r=0,1 occurs in the final macro. Whole laps are handled by quotient
and remainder. To invert a cumulative clock, first divide by M^2-12,
then by M+3, and compare the remaining value with at most four local
prefix weights. The shortened last macro is handled explicitly. There
is no binary search over a mass-sized table.

Terminal occupancy is one at precisely these counter phases:

    3 and 4(M-5), if M>=5; additionally 6, if M>=6.       (8)

They are distinct, so there are zero, two or three visits per lap at
M=4, M=5 or M>=6. The embedded pair cycle has one such phase, at
address one, when M>=3; otherwise it has none. Short cycles store at
most nine observations. Prefix differences give exact counts and head
sums on every supplied interval, including intervals spanning many laps.

`ExchangeOrbit` assigns a canonical key and phase, and `orbit_shift`
decides membership and the least nonnegative connecting E time.
`state_at`, `interval`, `clock_before` and `locate_clock` use only these
bounded descriptions. The last interface returns an E-step index and
an offset within its head weight; it does not claim a physical state
inside an injection run.

The five dedicated tests exhaust all positive-head mass shells through
mass 21 at widths one through four, independently check primitive
periods, addresses, censuses and both additive observations, and verify
clock inversion at all states through mass twelve. Large controls use
1001-bit coordinates and 5001-bit E times, with independent 100-step
replays. The period and clock formulas follow from the above case
partition, rather than polynomial fitting to those checks.

The [saved joint audit](results/exchange-classification.json) covers
135750 states and 30168 complete cycles across masses 1..40 and widths
1..4. It verifies every canonical address and 259159 clock-inversion
queries. The largest observed constructor uses nine exchanges and
72 gates, within the proved 81-gate bound. Nine huge-parameter controls
use 865 construction gates in total, including repeated membership and
interval-query construction; their 9000 reference exchanges are charged
separately. All 56 related tests pass and all nine source hashes verify.
Reproduce with `python exchange_classification_audit.py`.
