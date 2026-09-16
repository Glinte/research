# Round 52: test the token-position controller

Date: 2026-09-14.

**Outcome:** no working transaction protocol. A new charge argument rules
out the path registers plus two milestone switches for every B>=3. An
exhaustive finite search also rejects the B=3 template with one arbitrary
persistent scratch switch. All 282,429,536,481 wirings fail by the fifth
gate, the (1,1)->(2,0) reset. An independent Python replay verifies all 60,546
wirings that reach that gate correctly. The general token-position encoding
remains open, but this template does not extend to a fourth cell.

## 1. The simplest path-register controller is impossible

Use three cyclic path registers of any modulus B+1 with B>=3. Their
boundary encodings are the proved prefix-of-ones codes for occupancies.
There are two additional alternating switches q_0,q_1, visited alternately
as gate milestones, exactly once per gate. Start with both milestone bits
zero (other initial bits are equivalent by exchanging their port labels).
All boundary memory is in these registers and the two milestones; there
is no other changing scratch. Endpoint wiring is arbitrary. Incoming edges
may even enter register interiors, whose outgoing path edges stay fixed.

**Theorem.** No such graph implements the canonical length-three execution
indefinitely. The claim does not require other states or gate schedules.

**Path-charge lemma.** In the rotor charge group of Round 50, every bit
in one path register has the same charge delta. Indeed, the harmonic
relation at an internal path vertex is

    2[e_i] = [e_(i-1)] + [e_(i+1)].

Thus consecutive differences agree. At the first endpoint the same
relation identifies [e_0]-[e_left_exit] with [e_1]-[e_0]. The last
endpoint gives the corresponding identity at the right exit. A prefix
of a one bits consequently has charge a*delta. This uses no assumptions
on incoming edges or on endpoint destinations.

Cut every return to q_0 and redirect it to one exit. A full sweep becomes
one fixed-entry invocation. Write g for its charge increment and H for
the sum of the two milestone-bit charges. At sweep boundary k both
milestone bits equal k mod 2. The register triple follows the five-cycle

    x_0=300, x_1=210, x_2=111, x_3=201, x_4=120.

The complete memory has primitive sweep period ten. Round 48's theorem
therefore makes g an element of order ten. After five sweeps the data
return and both milestone bits are one, so H=5g.

But x_0-x_1+x_2-x_3=0 as integer occupancy vectors. By the path-charge
lemma, applying the same combination to full memory charges gives -2H.
Applying the invocation law gives (0-1+2-3)g=-2g. Hence

    2g = 2H = 10g,  so 8g=0,

contradicting order ten. QED.

This is an obstruction for actual path storage and two milestone switches,
not for arbitrary rotor registers or data-dependent persistent scratch.
Moving the token still invalidates the old raw-gate proof; the new argument
uses full-sweep returns and the additional linearity of path-register charge.

`rotor_position.py` checks the finite occupancy relation and boundary cycle.
It also specifies a continuous-walk template with an optional scratch bit.

## 2. The next bounded test allows arbitrary one-bit scratch behavior

For B=3, add one alternating scratch switch to the nine register switches
and two milestones. There are twelve free outgoing ports: six register
exits and six ports at the three other switches. Each can target one of
the six register endpoints, either milestone, or scratch: 9^12 wirings.

Start at q_0 with data 300 and all three other bits zero. Choosing a
different initial scratch/milestone bit is covered by exchanging its
outgoing port labels. Do not prescribe scratch values at any later
boundary. In particular this tests more than Round 50's chosen auxiliary
bit assignment. Memory and token position persist without reinjection.

Require the first milestone reached after q_i to be q_(1-i), with the
correct updated data. The two milestone bits necessarily alternate once
per visit. The data and milestone bits repeat every twenty gates. At
aligned boundaries 0,20,40 only the scratch bit can differ, so two of
these complete configurations coincide. Therefore forty consecutive
correct gate segments certify an indefinitely correct canonical execution
for this template, even if scratch has an initial transient. Internal
loops between milestones are failures.

## 3. Exhaustive result and independent replay

`rotor_position_search.cpp` follows the continuous walk and assigns a free
port only when the token needs it. On failure, every completion of the
remaining ports fails for the same reason, contributing 9^u wirings when
u ports are unassigned. Its depth-first traversal restores both assignments
and loop-detection marks when backtracking. Each segment checks the first
milestone reached and the complete data/milestone bits. Scratch is retained
without constraints. Internal loops are detected exactly by (vertex,memory).

The search completes with zero solutions, covering all 9^12 wirings through
20,422,036 partial assignments and 2,668,462,640 actual rotor steps. The
recorded run took about 15.3 seconds; this is a bounded experiment timing,
not an asymptotic speed claim.

| Gates passed | Last required transition | Remaining complete wirings |
| ---: | --- | ---: |
| 0 | Initial 300 at q_0 | 282,429,536,481 |
| 1 | g_0: 300 -> 210 | 1,412,605,170 |
| 2 | g_1: 210 -> 210 | 181,209,960 |
| 3 | g_0: 210 -> 120 | 22,984,344 |
| 4 | g_1: 120 -> 111 | 60,546 |
| 5 | g_0: 111 -> 201 | 0 |

The fifth-gate failures export as 706 disjoint partial wirings, with zero
to four unassigned ports. `audit_position_survivors.py` expands them into
all 60,546 complete wirings and replays them with the separate Python
simulator. It verifies that every one passes four gates and fails the
fifth. Of these, 57,838 produce incorrect data/control bits and 2,708 hit
the wrong milestone. The replay checks disjointness and records the export
hash, failure counts, and observed scratch prefixes.

This native search is unrestricted **within the stated endpoint-wiring
template**: no potential modulus or auxiliary phase assignment filters it.
It does not include extra controller switches, extra scratch, incoming
access to register interiors, different register encodings, or additional
intermediate visits to the marked control vertices. The theorem in section
1 has a wider incoming-edge scope, but permits no changing scratch.

Stop this template. Increasing its mass bound cannot yield a uniform
family that includes its failed B=3 case with the same specification.
Constructions with different small-case components or representations are
not excluded. A successful alternative still needs the invariant,
compositional fourth cell, initializer, stopping/counting mechanism, and
width bound listed in Round 51. None has been established here, and no
subexponential Snaperz counting consequence follows.

## 4. Validation and reproduction

The complete suite passes: **944 tests, warnings treated as errors**.
New checks cover the finite charge certificate, the twenty-gate data/clock
cycle, continuous traces against independently cut sink segments, native
replays of 203 complete wirings, and lazy-search counts against six fully
enumerated 9^3 subdomains. One subdomain reaches the reset branch; its
export is independently expanded and checked. The 60,546-wiring replay is
a separate completed audit, not a routine full-search unit test.

```sh
c++ -O3 -std=c++17 -Wall -Wextra -pedantic rotor_position_search.cpp -o /tmp/rotor-position-search
/tmp/rotor-position-search --export-fifth /tmp/round52-fifth-failures.jsonl > results/round52-position-search.json
.venv/bin/python audit_position_survivors.py /tmp/round52-fifth-failures.jsonl > results/round52-position-replay.json
.venv/bin/python rotor_position.py > results/round52-path-charge-certificate.json
.venv/bin/python -m pytest -q -W error
```

`--code K` replays one complete base-nine wiring (least significant digit
is the first port). `--prefix a,b,...` restricts the initial port labels.
An optional `--seconds S` bounds exploratory runs; an interrupted result
reports `completed: false` and is not an exhaustive rejection. Both full
search runs completed. The committed result is from the run that generated
the independently replayed export; the replay summary records its hash.
