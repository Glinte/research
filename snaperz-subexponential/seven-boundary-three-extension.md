# Using the full three-unit transfer in corner counting

The subsequent [four corner passages](seven-boundary-corner-transfers.md)
resolve the Q(b,2,1) and Q(b,2,4) first-return families left open here.
This document records the earlier mode with extra transfers disabled.

The proved extension from C>=12 to C>=0 is now integrated in the native
symbolic compiler, numerical return engine and corner counter. It closes
the two previously stopped sources:

| Source | Primitive period | Terminal-one visits | Q returns |
| --- | ---: | ---: | ---: |
| Q(19,3,30) | 18576 | 1680 | 8 |
| Q(21,7,24) | 28028 | 2460 | 12 |

At mass 64 it completes 96 additional Q sources, retaining every prior
complete answer. Of all 1830 sources with b>=1, 1583 now give complete
periods and 247 stop at an uncertified corner. These finite coverage
counts do not establish a complete seven-cell counter.

Use the explicit option to enable the extension:

```python
from seven_boundary_corner_counter import count

answer = count(19, 3, 30, three_lower=0)
assert answer['event'] == 'cycle'
assert answer['elapsed'] == 18576
```

The earlier guard remains the default `three_lower=12`, preserving
earlier computations and allowing exact comparisons. The primitive
`transfer` and `verify_certificate` functions use the keyword `c_lower`;
the symbolic, numerical and corner engines use `three_lower`. Only the
certified values zero and twelve are accepted.

## 1. The unbounded identity and its summation

For u>=7, A>=10 and C>=0, the physical state

    (1,1,u,2,2,A,C)

reaches

    (1,1,u+3,2,2,A-3,C)

after exactly sixteen positive head-one returns. The ordinary clock is
2M+21, where M=u+A+C+6, and the terminal-one count is fifteen.
The whole passage avoids Q. The exact certificate in
[seven_boundary_three_transfer.py](seven_boundary_three_transfer.py)
checks eighteen final boxes and 94 symbolic pre-states. The native
head-one return rules and observation identities prove each branch;
the certificate covers unbounded parameters, not a finite sample.

The endpoint preserves the u and C guards. Thus

    r=floor((A-7)/3)

repetitions give an endpoint with A-3r in {7,8,9}, ordinary clock
r(2M+21), terminal-one count 15r and head-one return count 16r.
No Q visit is hidden in this summed passage. The symbolic compiler
already resolves division by three through its modulus-twelve domains;
only the certified last-coordinate guard changes.

The [corner composition proof](seven-boundary-corners.md) consequently
applies unchanged. The number of corner attempts remains at most 972,
construction is included in polynomial bit cost in log(M+2), and the
returned ordinary clock is O(M^4). A stopped answer still makes no
claim about the remaining full period.

## 2. Two complete unbounded first-return families

The new guard constructs the positive first Q return for every b>=18
in both Q(b,3,6) and Q(b,3,10). Each has twelve complete residue rules
modulo twelve:

| Family | Symbolic pre-states | Maximum operations | Maximum jumps |
| --- | ---: | ---: | ---: |
| Q(b,3,6) | 847 | 192 | 4 |
| Q(b,3,10) | 890 | 200 | 4 |

These are complete first-return constructions. They need not remain
within either source family; the corner counter supplies the subsequent
orbit closure or an exact stopped passage. For example, Q(43,3,6) lies
on the period-18576 cycle above, and Q(39,3,10) lies on the period-28028
cycle. Independent ordinary sweeps confirm both full periods.

## 3. Verification

All 24 related tests pass. The [extension audit](results/seven-boundary-three-extension.json)
checks:

* 63 primitive and 70 summed transfer controls, including C=0, using
  90419 ordinary sweeps and 542514 gates;
* fifteen complete ordinary cycles, totaling 1100620 sweeps and
  6603720 gates;
* every mass-64 Q source against an independent numerical Q walk and
  against the old guard's counter;
* all 1016 native rules collected by those reference walks, with an
  ordinary first-return replay and a binary numerical control per rule;
* agreement between guards and starting phases on the existing
  1007-bit-parameter example, whose period has 3020 bits.

The mass-64 census retains all 1487 earlier complete answers and adds
96. Among the remaining 247 stops, 34 occur at time zero. The maximum
number of completed corner returns is 57 in this census.

The collected native profiles comprise 1002 successful certificates
and 34 unfinished profiles. Successful construction uses 65443 symbolic
pre-states, with at most 346 operations and eight jumps per branch.
The native ordinary controls use another 853967 sweeps and 5123802
gates. Thirty-one source hashes verify. All eight dependent earlier
audit reports have been rerun with the preserved default guard, and
their source hashes also verify.

The enormous binary cycle is checked by exact certified construction,
guard comparison and phase transport, not by replaying its ordinary
orbit. The all-mass proof rests on the unbounded native certificates and
the corner-composition theorem.

## 4. Remaining scope

Q(b,2,1) and Q(b,2,4) still have unfinished residue profiles under the
current constructor. The new guard does not resolve them. Their failed
symbolic branches identify more specific repeated passages to sum;
raising the operation cap alone would not supply that explanation.

The full seven-cell problem and the growing-width canonical exp(o(n))
goal remain open. This result expands a proved fixed-width counter;
it gives no general algorithmic lower bound.

```sh
python seven_boundary_three_extension_audit.py
python -m unittest test_seven_boundary_three_extension \
  test_seven_boundary_three_transfer test_seven_boundary_corner \
  test_seven_boundary_threshold test_seven_boundary_interval -q
```
