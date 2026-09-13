# Round 52: test the token-position controller

Date: 2026-09-14. Work in progress.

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

The unrestricted search and its outcome will be recorded here when complete.
