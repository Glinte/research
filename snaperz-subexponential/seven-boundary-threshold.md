# Extending the seven-cell counter to threshold eighteen

The subsequent [corner-continuation construction](seven-boundary-corners.md)
now closes some orbits stopped by this theorem, including the
Q(5001,3,4992) example. This document records the first-corner interface
used by that construction.

The [period-or-first-corner counter](seven-boundary-interval.md) now works
with threshold 18. For

    Q(b,a,c)=(1,1,b,1,a,c,1),     M=b+a+c+4,

assume b>=1, a,c>=0 and at least two parameters are >=18. In total bit
cost polynomial in log(M+2), including construction, the counter returns:

* the primitive ordinary period, if its Q orbit never has two parameters
  below 18; or
* the exact first ordinary visit to a Q state with two parameters below
  18, together with that endpoint.

Both answers retain the elapsed sweeps, terminal-one visits, head-one
returns, Q returns and visits to

    Sigma_18={Q(b,a,c): b>=1 and min(b,a,c)<18}.

Terminal-one visits count pre-sweep states; the other visit counts count
positive arrivals, including the final checkpoint. Threshold 18 is a
proved sufficient threshold. No minimality claim is made.

The API keeps threshold 64 as its default for earlier computations. Use
the explicit keyword to obtain the extension:

```python
from seven_boundary_interval import count_until_corner

answer = count_until_corner(66, 9871, 59, bound=18)
assert answer['event'] == 'cycle'
assert answer['elapsed'] == 2387601371
```

The bulk, face, bulk-passage and section constructors also accept the
certified thresholds 18 and 64. Other thresholds are rejected.

## 1. The bulk identities extend without changing their formulas

The symbolic constructor covers all 64 unbounded residue boxes modulo
four with b,a,c>=18. Every endpoint and clock/count polynomial is exactly
equal to its threshold-64 counterpart. The certificate has 4387 symbolic
pre-states, at most 150 operations and six wide jumps per branch.

Consequently the same residue controllers apply: 38 residue classes are
periodic and 26 drift, with at most twelve Q returns in a controller.
The nonzero drift sizes are 8, 12 and 20, and the controller weights
remain invariant under their net shifts. Recomputing every intermediate
prefix guard at the new threshold gives maximum guard 33.

The [bulk passage proof](seven-boundary-bulk.md) therefore applies with
18 substituted for 64. One division sums the maximal sequence of full
drifting controllers. A bounded prefix then reaches the first small
parameter, or the periodic case gives a primitive cycle.

## 2. All three faces have complete unbounded certificates

The face constructor uses the same seven source families, now with the
other two parameters at least 18. It invokes the
[extended thin transfer](seven-boundary-thin-transfer.md) at its proved
guard A>=2. The complete partition is:

| Small parameter | Range | Modulus | Return rules |
| --- | --- | ---: | ---: |
| b | 1 through 17 | 4 | 204 |
| c | 0 through 17 | 4 | 214 |
| a | 0 through 2 | 4 | 48 |
| a | 3 | 12 | 154 |
| a | 4 through 6 | 4 | 49 |
| a | 7 | 12 | 144 |
| a | 8 through 17 | 4 | 132 |

These are 945 rules on 576 source residue boxes. Construction checks
74844 symbolic pre-states, with at most 1805 operations and 59 arithmetic
jumps per branch. The clock degree is at most three; terminal-one and
head-one count degrees are at most two. A source residue group has at
most five rules.

Every branch uses native first head-one returns or previously certified
Q-avoiding transfers. The exact box-partition check proves that all
unbounded inputs are covered. The resulting endpoint is a positive first
Q return, rather than a sampled later occurrence. The finite replay
checks below supplement this certificate; they are not its all-mass
justification.

## 3. The interval proof carries over with explicit constants

At fixed mass, a two-large source chart fixes the small parameter s and
writes the other coordinates as

    120t+r,       M-4-s-r-120t,       0<=r<120.

There are at most (17+18+18)*120=6360 charts. The modulus still resolves
every native residue and drift divisor. Each of the at most five face
rules contributes at most 150 first-Sigma pieces by the
[existing prefix-exit argument](seven-boundary-section.md#4-interval-maps-and-a-uniform-construction-bound).
Thus 750 is a uniform raw-piece bound per chart. The smaller observed
piece counts are not used in the complexity proof.

A branch can reduce to a singleton because a bounded source box fixes
one coordinate. In that case its formal affine endpoint away from the
singleton need not conserve mass. The exporter now evaluates each
endpoint coordinate at that one parameter before checking slopes.
This preserves the map and all weights on its domain. The ordinary
replay for Q(40,19,1) checks this case directly.

On nonsingleton branches the target map remains an interval isometry;
injectivity forbids collapsing an interval to a corner. Target refinement
has at most eight pieces per raw piece. At fixed mass there are at most
3*18^2=972 corner states, since choosing two bounded coordinates fixes the
third. This is an upper bound and can count a corner more than once.

These constants replace 22920 charts, 600 raw pieces and 12288 corners
in the threshold-64 proof. Every edge remains a positive first Sigma
return. The forward chart closure, incoming-edge cut and marked weighted
component calculation therefore give the same ordinary minimality and
polynomial bit-cost theorem. Bulk entrance handling is unchanged.

The counted clock is O(M^4): there are O(M) distinct Sigma vertices on
the selected path or cycle, each outgoing clock is O(M^3), and a bulk
entrance also costs O(M^3). Width is fixed at seven throughout this
statement.

## 4. Complete periods and longer passages

The first two examples below previously stopped at threshold-64 corners.
They now yield complete primitive periods:

| Source | Result at threshold 18 | Ordinary sweeps | Terminal-one visits |
| --- | --- | ---: | ---: |
| Q(66,9871,59) | Cycle | 2387601371 | 1192371 |
| Q(67,3,926) | Cycle | 17259012 | 100378 |
| Q(5001,3,4992) | First corner Q(9972,12,12) | 106006117762 | 52969118 |
| Q(9924,11,61) | First corner Q(9972,12,12) | 1052321449 | 525807 |

The first cycle uses 51 charts and 51 interval-reduction rounds. The
second uses 16 charts and 17 rounds. The long first-corner passage uses
84 charts and 88 rounds. Independent numerical Q iteration agrees with
all four endpoints and counts.

For the long passage, the old threshold-64 answer reaches Q(9924,11,61)
after 104953796313 sweeps. Its continuation gives the new total by
addition, also for terminal-one, head-one and Q counts. Sigma counts
depend on the chosen threshold and are not added across thresholds.

## 5. Verification and remaining work

All thirty tests for the bulk, passage, face, section, interval and new
threshold modules pass. The [new audit](results/seven-boundary-threshold.json)
records:

* 945 ordinary face replays, one for every rule, totaling 1534719 sweeps
  and 9208314 local gates;
* 945 binary face controls with parameters up to 1004 bits and clocks
  up to 3010 bits;
* thirteen ordinary counter replays: three cycles and ten exits,
  totaling 48030 sweeps;
* all 894 admissible sources at mass 64, compared with numerical Q
  iteration: 373 cycles and 521 first-corner passages;
* all 6360 charts at each of M=1000 and M=2^500+7, producing respectively
  6528 and 6477 pieces, at most two per chart in these audits;
* four binary closed-family controls using the previously proved period
  formulas, and cross-threshold clock/count transport.

The new report records twenty-six source hashes. All five dependent
threshold-64 audit reports were refreshed and their hashes verify.

The unresolved domain is smaller, but still includes the actual endpoint
Q(M-28,12,12). A useful next target is its outgoing first-Sigma_18 return,
with proof that no intermediate Sigma visit is omitted. Merely knowing
that at most 972 corners occur at fixed mass does not make their outgoing
computations cheap. A complete seven-cell counter and a growing-width
canonical counter remain open.

```sh
python seven_boundary_threshold_audit.py
python -m unittest test_seven_boundary_threshold test_seven_boundary_bulk \
  test_seven_boundary_bulk_passage test_seven_boundary_faces \
  test_seven_boundary_section test_seven_boundary_interval -q
```
