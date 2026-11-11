# Exact period counting through certified corners

The [three-unit transfer extension](seven-boundary-three-extension.md)
subsequently enlarges the certified domain using `three_lower=0`.
This document and its audit retain the original default guard twelve.

The previously stopped orbit from Q(5001,3,4992) now has a complete
primitive ordinary period:

    period             = 425027303144
    terminal-one visits = 212377550
    head-one returns    = 339662100
    Q returns           = 13958
    Sigma_18 visits     = 13958.

Here Q(b,a,c)=(1,1,b,1,a,c,1), with mass M=b+a+c+4. The new
[counter](seven_boundary_corner_counter.py) connects the existing
[threshold-18 interval counter](seven-boundary-threshold.md) through
certified outgoing corner returns. It uses 24 corner returns for this
orbit. An independent numerical walk through all 13958 positive Q
returns confirms the complete period and every count.

The general algorithm accepts any integer b>=1, a,c>=0. It returns either
a complete primitive period or the exact first visit to a corner whose
outgoing profile is not certified by its bounded constructor. A stopped
answer can occur at time zero. Every supplied clock and count is exact;
a stopped answer makes no claim about the remainder of the orbit.

## 1. A finite-section composition lemma

Let A be a permutation of a finite set, Q a section, and K a subset of
Q. Suppose there are weighted exact algorithms for:

* the positive first Q return from each state of a certified subset D
  of K;
* the first K visit from each state of Q outside K, or the primitive
  period if that orbit avoids K.

From x in D, take one positive first Q return. If its endpoint is in
K, this is already the positive first K return. Otherwise invoke the
second algorithm and add its weights. Its answer must be a K visit:
entering a disjoint K-free cycle from x would contradict invertibility.

Consequently this composition is a weighted positive first K return
on D. Starting at K, iterate these returns until reaching K outside D
or returning to the initial K state. At most |K| distinct states are
processed. A repeat at any other state is impossible because a section
return map is a permutation. Closure therefore gives the primitive
ordinary period, including the clock of its final closing edge.

For a source outside K, first compute its K entrance. If the subsequent
corner walk stops, add the entrance weights. If it closes, the complete
period already includes that entrance passage at another phase; adding
the entrance again would overcount. Use the original source as the
returned cycle endpoint.

No K visit is hidden inside a composed edge: its first part avoids Q
and its second part stops at the first K visit. Thus the first
uncertified endpoint is also an ordinary first passage, not merely the
first endpoint found by a coarse sampling scheme.

## 2. Instantiation for the seven-cell counter

Use

    K={Q(b,a,c): b>=1 and at least two of b,a,c are below 18}.

The existing interval algorithm supplies the second interface of the
lemma. At fixed mass, |K|<=3*18^2=972: choose two bounded coordinates
and recover the third from the mass. This upper bound may count some
states more than once.

To construct an outgoing corner return, fix every parameter below 18.
There is at most one remaining parameter. Replace it by the entire ray
of values >=18 with its residue modulo twelve. If all parameters are
small, the source domain is a singleton. The
[native symbolic compiler](seven_boundary_symbolic.py) attempts the
positive first Q return on that entire domain, using the already proved
wide, thin, three-unit and outer transfers.

The construction has a fixed cap of 2048 symbolic operations per branch.
Success requires an exact disjoint partition of the whole source domain
and a positive-first-return certificate for every piece. A cap failure
discards every partial piece from that attempt. It supplies no outgoing
rule, even if the particular query is in an easier bounded subregion.
Other certificate assertion failures propagate as errors; they are not
converted into allegedly valid stopped counts.

This defines D independently of the magnitude of the sole large
parameter, except for its residue. There are at most 16740 possible
profiles: 17*18^2 all-small profiles and
12*(18^2+2*17*18) profiles with one large coordinate. This is a finite
bound on possible constructor inputs, not a claim that all profiles
have been compiled or certified.

For each successful rule, evaluation uses exact affine endpoint
expressions and sparse clock/count polynomials. The counter then
composes the rule with the existing first-corner counter as in the
lemma. The old interval machinery is unchanged.

Terminal-one counts use sweep pre-states. Head-one, Q and Sigma_18
counts use positive arrivals, including the final checkpoint. Sigma_18
is still the threshold-18 section; corner returns do not replace this
observable with a different one.

## 3. Construction cost and scope

All source-profile constants, the residue modulus, branch cap and
number of profiles are fixed independently of M. Thus cold native
construction has a uniform finite cost. Each successful rule has clock
degree at most three, since native steps have affine clocks and the
largest enabled transfer has a quadratic lap clock multiplied by an
affine repetition count. The fixed source profiles and cap bound its
coefficient sizes independently of the query mass.

Each first-corner calculation uses polynomial bit cost in log(M+2),
including its interval construction. There are at most 972 outgoing
corner attempts. The complete new algorithm therefore has polynomial
total bit cost in log(M+2), including certificate construction. Caching
profiles improves repeated calls but is not needed for this bound.

The returned elapsed clock is O(M^4), using the old first-corner bound
and the constant number of corner passages. This is a theorem about
complete cycles accepted by the constructor and stopped passages. It
does not bound the full periods of orbits whose corner walks stop.

In particular, an unresolved profile is a limitation of the chosen
return program, not evidence that its first return is expensive for
every algorithm. The result is at fixed width seven. No controlled
growing-width construction or canonical exp(o(n)) counter follows yet.

## 4. The closed orbit and a binary-mass control

The threshold-18 counter first takes Q(5001,3,4992) to Q(9972,12,12).
The new corner walk closes from that latter phase. Its full 24-edge
trace is in the [audit report](results/seven-boundary-corners.json).
Two edges account for most of the elapsed time:

| Corner passage | Sweeps | Q returns |
| --- | ---: | ---: |
| Q(9972,8,16) to Q(12,16,9968) | 211937495869 | 6963 |
| Q(12,9971,13) to Q(9972,12,12) | 211987515882 | 6964 |

The complete corner-phase calculation builds 420 charts across its
interval calls and uses 288 interval-reduction rounds. These are total
construction counts, not counts of distinct charts across all calls.

Replacing 9972 by 9972+120*2^1000 gives a 1007-bit parameter. This query
also closes through 24 corners, using exactly the same unbounded native
profiles and the same construction counts. Its period has 3020 bits and
its Q return count has 1008 bits. Starting instead from

    Q(5001+60*2^1000, 3, 4992+60*2^1000)

gives the same complete cycle weights. These are certified binary
calculations and phase-transport checks, not an independent ordinary
replay of the enormous cycle. No all-parameter 24-corner classification
is inferred from the two controls.

## 5. Verification and the next missing passages

Six dedicated tests and all sixteen related tests pass. The
[audit](seven_boundary_corner_audit.py) checks:

* fifteen ordinary replays, with thirteen complete cycles and two
  stopped passages, totaling 1070314 sweeps and 6421884 gates;
* every one of the 1830 Q states with b>=1 at mass 64 against an
  independent numerical walk of positive Q returns;
* the two long-cycle phases above against all 13958 Q returns;
* 992 ordinary native-rule replays and 992 binary numerical controls,
  covering all successful profiles collected by the reference walks;
* the binary corner-cycle calculation and four independent binary
  closed-family formulas from the earlier theorem.

At mass 64, 1487 sources give complete periods and 343 give exact
stopped passages. Of the latter, 51 stop at time zero. No query uses
more than 57 corner returns in this census.

The collected source profiles include 978 successful certificates with
992 rules, and 53 unfinished profiles. Successful construction checks
61319 symbolic pre-states, with at most 346 operations and eight jumps
on any branch in this audit. The native ordinary controls use another
805480 sweeps and 4832880 gates. These audit counts are not substituted
for the uniform bounds above. Twenty-nine source hashes verify.

Concrete remaining stops are:

    Q(19,3,30) -> Q(43,3,6) after 8336 sweeps;
    Q(21,7,24) -> Q(39,3,10) after 7962 sweeps.

The first unresolved symbolic ray for these examples starts at b=391
and b=387, respectively, even though the queried endpoints have small
b. This illustrates the conservative whole-profile stopping rule.
The profiles Q(b,2,1) and Q(b,2,4) also remain uncertified. The next
useful construction is an arithmetic transfer for these unfinished
branches, followed by a new closure check; increasing the operation
cap alone would not explain their unbounded repetitions.

## 6. A proved transfer extension, subsequently integrated

After the counter audit, the failed branches suggested that the existing
three-unit transfer's last-coordinate guard was unnecessarily strong.
The following larger domain has now been certified:

    (1,1,u,2,2,A,C) -> (1,1,u+3,2,2,A-3,C),
    u>=7, A>=10, C>=0.

The passage takes exactly sixteen positive head-one returns, has ordinary
clock 2M+21 and terminal-one count fifteen, and avoids Q throughout.
Previously C>=12 was required. The certificate is reproducible with the
existing exact unbounded-domain verifier:

```python
from seven_boundary_certificate import certify

proof = certify(dict(
    kind='three-C>=0',
    box=((1,1), (7,None), (2,2), (2,2), (10,None), (0,None)),
    steps=16,
    target=((-1,1), (1,3), (-1,2), (-1,2), (4,-3), (5,0)),
    clock=(2,2,2,2,2,2,23), visits=15,
    starts_on_boundary=False,
))
```

It checks eighteen final boxes and 94 symbolic pre-states. Separately,
all 63 ordinary controls with u in {7,8,11}, A in {10,11,12}, and
C in {0,1,2,3,6,11,12} verify the endpoint, clock, fifteen observations,
sixteen head-one arrivals and Q avoidance, using 5187 sweeps / 31122
local gates.

A temporary compiler probe replacing only that guard completes the
positive first Q return for every b>=18 in both Q(b,3,6) and Q(b,3,10).
Each family has twelve residue rules modulo twelve; the probes check
847 and 890 symbolic pre-states, respectively. The production counter
and audit above still use the old guard. The
[subsequent integration](seven-boundary-three-extension.md) exposes the
new guard and verifies its additional complete cycles. No broader corner
coverage is inferred from the two probe families alone.

```python
from seven_boundary_corner_counter import count

answer = count(5001, 3, 4992)
assert answer['event'] == 'cycle'
assert answer['elapsed'] == 425027303144
```

```sh
python seven_boundary_corner_audit.py
python -m unittest test_seven_boundary_corner test_seven_boundary_threshold \
  test_seven_boundary_interval -q
```
