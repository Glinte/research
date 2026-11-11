# Four arithmetic passages for unfinished corner returns

Four new exact passages resolve the complete positive first Q return
for every b>=18 in both Q(b,2,1) and Q(b,2,4), where
Q(b,a,c)=(1,1,b,1,a,c,1). They also expand complete-period counting:
with the separated-family rule below, at mass 64, 1737 of the 1830 Q sources with b>=1 now give full periods.
The remaining 93 produce exact stopped passages.

This adds 154 completions to the [C>=0 transfer counter](seven-boundary-three-extension.md),
retaining all its 1583 complete answers. The construction cap remains
2048 operations per symbolic branch. The improvement comes from exact
summation of previously unbounded repetitions.

```python
from seven_boundary_corner_counter import count

answer = count(100, 2, 1, three_lower=0, extra_transfers=True)
assert answer['event'] == 'cycle'
assert answer['elapsed'] == 17316
```

Both options are explicit. The original defaults remain available for
comparison. The implementation is in
[seven_boundary_corner_transfers.py](seven_boundary_corner_transfers.py),
with native and numerical integration in the existing engines.

## 1. The four primitive identities

In this section M is the total physical mass of the displayed source.
Each passage consists of a fixed number of positive head-one returns
and avoids Q at every intermediate ordinary time. The first passage
may end in Q; the other three also avoid Q at their endpoint.

**Four-unit passage.** For u>=2, A in {2,3}, and d>=4:

    (1,1,u,1,A,1,d) -> (1,1,u+4,1,A,1,d-4).

It takes six head-one returns, has clock M+6 and terminal-one count

    2A-1-[d in {4,5}].

The endpoint is in Q exactly when d=5. Four unbounded cases, split by
A and the small final-departure correction, certify this identity.

**Six-unit passage.** For u>=9 and A>=3:

    (1,1,u,3,A,1,0) -> (1,1,u-6,3,A+6,1,0).

It takes eighteen head-one returns, has clock 3M+28 and terminal-one
count thirteen.

**Front passage with a singleton.** For u>=9 and d>=13:

    (1,u,0,1,3,1,d) -> (1,u+9,0,1,3,1,d-9).

It takes twenty-four head-one returns, has clock 4M+29 and terminal-one
count seventeen.

**Front passage with a pair.** For u>=9 and d>=10:

    (1,u,0,2,3,1,d) -> (1,u+6,0,2,3,1,d-6).

It takes eighteen head-one returns, has clock 3M+22 and terminal-one
count fifteen.

The exact symbolic verifier proves all seven cases on their complete
unbounded domains: 41 final boxes and 192 symbolic pre-states. It checks
the endpoint, clock, terminal observations and exclusion of an earlier
Q visit using native first head-one returns. The formulas are not fitted
from the finite replay controls.

## 2. Exact sums and modulus 36

Every displayed transfer preserves M and all guards except its decreasing
coordinate. Thus maximal repetition counts are:

| Passage | Repetitions r | Final decreasing coordinate |
| --- | --- | --- |
| Four-unit | floor(d/4) | d mod 4, in {0,1,2,3} |
| Six-unit | floor((u-3)/6) | in {3,...,8} |
| Front singleton | floor((d-4)/9) | in {4,...,12} |
| Front pair | floor((d-4)/6) | in {4,...,9} |

Clocks and head-one counts multiply by r. So do the terminal-one counts
of the last three passages. For the first, with delta=d mod 4, the
summed terminal-one count is

    (2A-1)r-[delta<=1].

Only the final primitive passage can have departure d=4 or d=5.
Intermediate repetition endpoints cannot introduce hidden Q visits.

Division by nine requires refining the corner residue profiles from
modulus twelve to modulus 36. The compiler rejects an incompatible
modulus when these transfers are enabled. All floor functions then
become exact affine expressions on each source residue domain.

The two-large interval counter still uses its existing modulus-120
charts. The new passages are evaluated at individual corner states,
then composed with an exact first-corner calculation. No combined
modulus for the interval charts is required.

## 3. Complete first-return families and period examples

The constructor certifies all 36 b-residue classes for each family:

| Source family, b>=18 | Rules | Symbolic pre-states | Maximum operations |
| --- | ---: | ---: | ---: |
| Q(b,2,1) | 37 | 1354 | 120 |
| Q(b,2,4) | 36 | 1761 | 113 |

One residue ray in the first family splits into two pieces. Exact
partition checks cover the whole domain in each case. These are positive
first Q returns; a full period additionally uses the corner-composition
algorithm and may leave the initial source family.

Examples of complete primitive periods are:

| Source | Period | Q returns |
| --- | ---: | ---: |
| Q(100,2,1) | 17316 | 3 |
| Q(100,2,4) | 44930 | 6 |
| Q(25,2,4) | 19974 | 22 |
| Q(1000000,2,1) | 1388921166866 | 3 |
| Q(1000000,2,4) | 3500094333830 | 6 |

The odd-residue example is important: the first two passages alone did
not certify the b=1,7 mod 12 rays of Q(b,2,4). The front-pair passage
resolves those branches. The front-singleton passage resolves the
remaining repetition in Q(b,2,1). No increase in the operation cap was
used to close either family.

At b=100+360*2^1000, the same two starting shapes give periods of 2018
and 2019 bits, with three and six Q returns respectively. Every one of
those Q returns is independently replayed by the numerical engine using
the proved arithmetic transfers. This is stronger than a phase-only
consistency check, but it is not an ordinary-sweep replay of those
enormous periods. The earlier period-425027303144 example also agrees
with its full numerical Q replay; its 3020-bit analogue retains the
previous complete count in a separate guard-comparison check.

## 4. Complexity and validation

The [corner composition theorem](seven-boundary-corners.md) still applies.
At fixed mass there are at most 972 corner states. The enlarged modulus
gives at most

    17*18^2 + 36*(18^2+2*17*18) = 39204

possible native source profiles, independent of M. The fixed branch cap
and finite profile types bound cold certificate construction. New summed
weights have degree at most two; the existing outer transfer keeps the
overall clock-degree bound at three. Total query cost, including native
and interval construction, remains polynomial in log(M+2). The returned
clock remains O(M^4), for accepted cycles or stopped passages.

All 34 related tests pass. The [audit](results/seven-boundary-corner-transfers.json)
records:

* 549 ordinary summed-passage controls, using 287332 sweeps and 1723992
  local gates, including the small correction and stopping boundaries;
* seventeen complete ordinary cycles, using 1162866 sweeps and 6977196
  gates;
* all 1830 mass-64 Q sources compared with independent Q iteration and
  the preceding counter: 1737 cycles, 93 exits, 154 new completions and
  all 1583 previous complete answers retained;
* 1039 ordinary native-rule replays and 1039 binary controls,
  covering every successful profile collected by those reference walks;
  the separated-family binary control uses direct product-cycle arithmetic,
  while the other 1038 use numerical Q iteration;
* complete numerical Q replays of both million-parameter examples,
  both 1009-bit-parameter examples and the earlier long corner cycle.

Of the 93 remaining mass-64 stops, seventeen occur at time zero. At most
58 corner returns are used in this census. The collected native profiles
include 1030 successful certificates and seventeen failures; successful
construction uses 67209 symbolic pre-states, with at most 346 operations
and eight jumps per branch. The native ordinary controls use another
1432041 sweeps and 8592246 gates. Thirty-six source hashes verify, as
do all nine refreshed dependent reports.

These are finite coverage counts. The general counter can still stop at
an uncertified corner. A complete width-seven classification and the
growing-width canonical exp(o(n)) goal remain open.

## 5. The installed separated-family rule

The previous Q(1,0,59) stop is now resolved. Remaining stops include
Q(1,1,58), Q(1,49,10) and Q(1,50,9). The last two are reached from Q(1,2,57) and Q(1,3,56) after
82 sweeps. These are concrete next targets, rather than evidence of
hardness.

The first family has an exact factorization, now installed in
[seven_boundary_separated.py](seven_boundary_separated.py). For every c>=0,

    Q(1,0,c) = (1,1,1,1) || (0) || (c,1).

The four-cell prefix has the six-cycle

    1111 -> 2020 -> 1300 -> 4000 -> 3100 -> 2110 -> 1111.

Its last coordinate is always at most one. Consequently the intervening
zero remains zero: its left gate acts on (0,0) or (1,0), and its right
gate has left occupancy zero. The two blocks evolve independently.
The final pair has primitive period c+1, including its fixed c=0 case,
and its terminal coordinate equals one exactly once per pair cycle.

It follows for every c>=0 that

    p = lcm(6,c+1),
    terminal-one visits = p/(c+1),
    head-one returns = p/3,
    Q returns = Sigma_18 visits = 1.

Only one prefix phase can lie in Q, and the terminal-one condition then
fixes the pair phase. Hence the full-cycle calculation is also the
positive first Q return. Thirteen independent ordinary controls, from
c=0 through c=1000, agree; together with the prefix-cycle check they
use 6762 sweeps / 40554 gates. This all-c formula follows from the
separation proof, not from those controls.

With extra_transfers=True, each source residue ray receives one affine
clock rule, since gcd(6,c+1) is constant on a modulus-36 ray. The rule
composes with the existing corner counter and resolves Q(1,0,59) with
period 60. It also handles arbitrary binary c without traversing the
pair cycle. Tests compare all c from zero through 149 with ordinary
first-Q returns and all 36 residue classes at 1006-bit scale with direct
least-common-multiple arithmetic. The legacy modes retain their results.

The later [first-H reduction](seven-prefix-four.md) now settles all the
other b=1 families as well, using a complete induced return map. The
four-one prefix is not preserved at every head-one return: in tail
coordinates, two returns send
(1,1,1,7,10000,100) to (1,1,3,0,9999,106). The zero separator is an
essential part of the proved factorization.

```sh
python seven_boundary_corner_transfers_audit.py
python -m unittest test_seven_boundary_separated test_seven_boundary_corner_transfers \
  test_seven_boundary_three_extension test_seven_boundary_three_transfer \
  test_seven_boundary_corner test_seven_boundary_threshold \
  test_seven_boundary_interval -q
```
